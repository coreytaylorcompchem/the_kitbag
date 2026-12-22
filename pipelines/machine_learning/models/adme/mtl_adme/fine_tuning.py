# """Fine-tune a pretrained Kitbag multitask ADME checkpoint.

# Import this module during task registration, alongside modules.train_adme.
# Only load checkpoints from trusted sources (torch.load uses pickle objects).
# """
# import copy
# import json
# from pathlib import Path

# import numpy as np
# import pandas as pd
# import torch
# from torch_geometric.loader import DataLoader

# from pipeline.task_registry import register_task
# from pipeline.logger import setup_logger
# from modules.utils.transforms import ic50_to_pic50, ppb_to_logfu, vd_to_log, bioavailability_to_logit
# from models.adme.mtl_adme.training import train_epoch, eval_epoch, per_task_r2, save_split_metadata

# logger = setup_logger(__name__, debug_mode=False, simple_format=True)


# @register_task("load_adme_checkpoint", category="ADME")
# def load_adme_checkpoint(config, context):
#     path = Path(config["path"])
#     if not path.is_file():
#         raise FileNotFoundError(path)
#     # Checkpoint includes sklearn scaler objects: load ONLY trusted checkpoints.
#     checkpoint = torch.load(path, map_location="cpu", weights_only=False)
#     required = ("model_state_dict", "params", "task_names", "task_groups",
#                 "input_dim", "edge_dim", "global_feat_dim", "fp_dim", "num_tasks",
#                 "label_scalers", "label_transform_metadata", "global_feature_scaler")
#     missing = [key for key in required if key not in checkpoint]
#     if missing:
#         raise KeyError(f"Checkpoint missing required fields: {missing}")
#     if checkpoint["global_feature_scaler"] is None:
#         raise ValueError("Checkpoint has no fitted global_feature_scaler; cannot safely fine-tune")
#     if len(checkpoint["task_names"]) != checkpoint["num_tasks"]:
#         raise ValueError("Checkpoint task_names and num_tasks disagree")
#     context["adme_checkpoint"] = checkpoint
#     context["pretrained_checkpoint_path"] = str(path.resolve())
#     logger.info("Loaded pretrained checkpoint %s", path)
#     return {"adme_checkpoint": checkpoint}


# def _apply_transform(series, metadata):
#     values = pd.to_numeric(series, errors="coerce").astype(float)
#     values = values.where(np.isfinite(values), np.nan)
#     name = metadata["transform"]
#     upper = metadata.get("upper_clip")
#     if name == "identity":
#         bounds = metadata.get("outlier_clip")
#         if bounds is not None:
#             values = values.where(values.between(bounds[0], bounds[1]))
#     elif name == "ic50_to_pic50":
#         values = values.where(values > 0).map(lambda x: ic50_to_pic50(x) if pd.notna(x) else np.nan)
#     elif name == "log":
#         values = values.where(values > 0)
#         if upper is not None:
#             values = values.clip(upper=upper)
#         values = np.log(values.clip(lower=1e-6))
#     elif name == "ppb_to_logfu":
#         values = values.where((values > 0) & (values < 100))
#         values = values.map(lambda x: ppb_to_logfu(x) if pd.notna(x) else np.nan)
#     elif name == "log_vd":
#         values = values.where(values > 0)
#         if upper is not None:
#             values = values.clip(upper=upper)
#         values = values.map(lambda x: vd_to_log(x) if pd.notna(x) else np.nan)
#     elif name == "logit_f":
#         values = values.where((values > 0) & (values < 100))
#         values = values.map(lambda x: bioavailability_to_logit(x) if pd.notna(x) else np.nan)
#     elif name == "log1p":
#         values = np.log1p(values.where(values > -0.999999))
#     else:
#         raise ValueError(f"Unsupported checkpoint label transform: {name}")
#     return values


# @register_task("transform_labels_pretrained", category="ADME")
# def transform_labels_pretrained(config, context):
#     checkpoint = context["adme_checkpoint"]
#     task_names = list(checkpoint["task_names"])
#     configured = config.get("label_cols")
#     if configured is not None and list(configured) != task_names:
#         raise ValueError("Fine-tuning label_cols must exactly match checkpoint task_names AND order")
#     df = context["dataframe"].copy()
#     # Missing endpoints are allowed, but output columns/order must remain fixed.
#     for name in task_names:
#         if name not in df:
#             df[name] = np.nan
#         if name not in checkpoint["label_scalers"] or name not in checkpoint["label_transform_metadata"]:
#             raise ValueError(f"Missing pretrained scaler/transform for task {name}")
#         values = _apply_transform(df[name], checkpoint["label_transform_metadata"][name])
#         mask = values.notna()
#         df[name] = np.nan
#         if mask.any():
#             df.loc[mask, name] = checkpoint["label_scalers"][name].transform(
#                 values.loc[mask].to_numpy().reshape(-1, 1)).ravel()
#     if not df[task_names].notna().any().any():
#         raise ValueError("No valid labels remain after applying pretrained transformations")
#     context.update(dataframe=df, task_names=task_names,
#                    label_scalers=checkpoint["label_scalers"],
#                    label_transform_metadata=checkpoint["label_transform_metadata"])
#     return context


# def _configure_parameters(model, cfg):
#     mode = cfg.get("mode", "heads_only")
#     if mode == "heads_only":
#         prefixes = ["heads"]
#     elif mode == "heads_and_groups":
#         prefixes = ["heads", "group_trunks"]
#     elif mode == "partial_backbone":
#         n = int(cfg.get("unfreeze_last_n_convs", 1))
#         if n < 1 or n > len(model.convs):
#             raise ValueError("unfreeze_last_n_convs outside valid range")
#         prefixes = ["heads", "group_trunks", "shared"]
#         prefixes += [f"convs.{i}" for i in range(len(model.convs)-n, len(model.convs))]
#         prefixes += [f"norms.{i}" for i in range(len(model.norms)-n, len(model.norms))]
#     elif mode == "full_model":
#         prefixes = [""]
#     elif mode == "custom":
#         prefixes = cfg.get("trainable_prefixes", [])
#     else:
#         raise ValueError(f"Unknown fine-tuning mode: {mode}")
#     if not prefixes:
#         raise ValueError("No trainable module prefixes configured")
#     names = []
#     for name, parameter in model.named_parameters():
#         enabled = any(p == "" or name == p or name.startswith(p + ".") for p in prefixes)
#         parameter.requires_grad_(enabled)
#         if enabled:
#             names.append(name)
#     if not names:
#         raise ValueError(f"No trainable parameters match {prefixes}")
#     logger.info("Fine-tuning mode=%s, trainable parameters=%d", mode,
#                 sum(p.numel() for p in model.parameters() if p.requires_grad))
#     return names


# @register_task("finetune_adme_model", category="ADME")
# def finetune_adme_model(config, context):
#     checkpoint = context["adme_checkpoint"]
#     device = torch.device(config.get("device", "cuda" if torch.cuda.is_available() else "cpu"))
#     context["device"] = device
#     task_names = list(checkpoint["task_names"])
#     if list(context["task_names"]) != task_names:
#         raise ValueError("Task ordering differs from checkpoint")
#     sample = context["graphs"][0]
#     for key, actual in (("input_dim", sample.x.shape[-1]),
#                         ("edge_dim", sample.edge_attr.shape[-1]),
#                         ("global_feat_dim", sample.global_features.shape[-1]),
#                         ("fp_dim", sample.fp.shape[-1]), ("num_tasks", sample.y.shape[-1])):
#         if checkpoint[key] != actual:
#             raise ValueError(f"{key}: checkpoint={checkpoint[key]}, current={actual}")
#     groups = checkpoint["task_groups"]
#     flat = [i for group in groups.values() for i in group]
#     if sorted(flat) != list(range(len(task_names))):
#         raise ValueError("Checkpoint task_groups do not cover each task exactly once")
#     params = dict(checkpoint["params"])
#     model_kwargs = {k: params[k] for k in ("hidden_dim", "num_layers", "dropout", "fp_hidden_dim", "loss_name", "huber_delta") if k in params}
#     model = context["model_class"](
#         input_dim=checkpoint["input_dim"], edge_dim=checkpoint["edge_dim"],
#         global_feat_dim=checkpoint["global_feat_dim"], fp_dim=checkpoint["fp_dim"],
#         num_tasks=checkpoint["num_tasks"], task_groups=groups,
#         group_architecture=checkpoint.get("group_architecture"), **model_kwargs
#     ).to(device)
#     model.load_state_dict(checkpoint["model_state_dict"], strict=True)
#     model.use_pcgrad = False
#     names = _configure_parameters(model, config.get("freezing", {}))
#     lr_cfg = config.get("learning_rates", {})
#     backbone_lr = float(lr_cfg.get("backbone", 1e-5))
#     head_lr = float(lr_cfg.get("heads", 1e-4))
#     head_prefixes = ("heads.", "group_trunks.")
#     head_params, backbone_params = [], []
#     for name, p in model.named_parameters():
#         if p.requires_grad:
#             (head_params if name.startswith(head_prefixes) else backbone_params).append(p)
#     groups_opt = []
#     if backbone_params:
#         groups_opt.append({"params": backbone_params, "lr": backbone_lr})
#     if head_params:
#         groups_opt.append({"params": head_params, "lr": head_lr})
#     optimizer = torch.optim.AdamW(groups_opt, weight_decay=float(config.get("weight_decay", 0.01)))
#     scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
#         optimizer, mode="min", factor=0.5, patience=int(config.get("scheduler_patience", 4)))
#     active_names = config.get("active_tasks", task_names)
#     if not active_names or len(set(active_names)) != len(active_names):
#         raise ValueError("active_tasks must be a nonempty list without duplicates")
#     unknown = set(active_names) - set(task_names)
#     if unknown:
#         raise ValueError(f"Unknown fine-tuning tasks: {sorted(unknown)}")
#     active = [task_names.index(t) for t in active_names]
#     train_list = [g for g in context["train_list"] if torch.isfinite(g.y.reshape(-1)[active]).any().item()]
#     val_list = [g for g in context["val_list"] if torch.isfinite(g.y.reshape(-1)[active]).any().item()]
#     if not train_list or not val_list:
#         raise ValueError("Train/validation split has no labelled molecules for selected tasks")
#     batch_size = int(config.get("batch_size", 32))
#     train_loader = DataLoader(train_list, batch_size=batch_size, shuffle=True)
#     val_loader = DataLoader(val_list, batch_size=batch_size, shuffle=False)
#     best_loss, best_state, stale = float("inf"), None, 0
#     history = []
#     epochs = int(config.get("max_epochs", 30))
#     patience = int(config.get("patience", 7))
#     if epochs < 1 or patience < 1:
#         raise ValueError("max_epochs and patience must be positive")
#     for epoch in range(epochs):
#         train_loss, _, _, _, _ = train_epoch(model, train_loader, optimizer, device, active_tasks=active)
#         val_loss, _, _, _ = eval_epoch(model, val_loader, device, active_tasks=active)
#         if not np.isfinite(val_loss):
#             raise RuntimeError(f"Non-finite validation loss at epoch {epoch+1}")
#         scheduler.step(val_loss)
#         history.append({"epoch": epoch+1, "train_loss": float(train_loss), "val_loss": float(val_loss)})
#         logger.info("Fine-tune epoch %d: train=%.5f val=%.5f", epoch+1, train_loss, val_loss)
#         if val_loss < best_loss:
#             best_loss = float(val_loss)
#             best_state = copy.deepcopy({k: v.detach().cpu() for k, v in model.state_dict().items()})
#             stale = 0
#         else:
#             stale += 1
#         if stale >= patience:
#             break
#     model.load_state_dict(best_state)
#     model.to(device)
#     _, val_preds, val_labels, _ = eval_epoch(model, val_loader, device, active_tasks=active)
#     y_pred, y_true = val_preds.numpy(), val_labels.numpy()
#     model_path = Path(config["model_path"])
#     if model_path.resolve() == Path(context["pretrained_checkpoint_path"]):
#         raise ValueError("Fine-tuning output would overwrite pretrained checkpoint")
#     model_path.parent.mkdir(parents=True, exist_ok=True)
#     result_ckpt = {k: v for k, v in checkpoint.items() if k != "model_state_dict"}
#     result_ckpt.update(model_state_dict=copy.deepcopy(best_state),
#                        fine_tuning={"source_checkpoint": context["pretrained_checkpoint_path"],
#                                     "active_tasks": active_names, "trainable_parameters": names,
#                                     "config": config, "best_val_loss": best_loss})
#     torch.save(result_ckpt, model_path)
#     pred_dir = Path(config.get("predictions_dir", "outputs/mtl_adme_finetune/preds"))
#     pred_dir.mkdir(parents=True, exist_ok=True)
#     np.save(pred_dir / "y_pred.npy", y_pred)
#     np.save(pred_dir / "y_true.npy", y_true)
#     pd.DataFrame(history).to_csv(pred_dir / "finetune_history.csv", index=False)
#     save_split_metadata(context, pred_dir, train_list=train_list, val_list=val_list)
#     context.update(trained_model=model, y_pred=y_pred, y_true=y_true,
#                    train_list=train_list, val_list=val_list,
#                    train_loader=train_loader, val_loader=val_loader,
#                    task_groups=groups, predictions_dir=str(pred_dir))
#     return {"model": model, "model_path": str(model_path), "best_val_loss": best_loss,
#             "predictions_dir": str(pred_dir)}
