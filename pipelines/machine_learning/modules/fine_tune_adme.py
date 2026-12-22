import importlib
import copy
# import json

import pandas as pd
import numpy as np
# from joblib import Parallel, delayed
# from tqdm import tqdm

# from rdkit import Chem
# from rdkit.Chem import AllChem
# from rdkit.Chem import Descriptors
# from rdkit.Chem import QED

from pathlib import Path

import torch
from torch_geometric.loader import DataLoader
from models.adme.mtl_adme.training import train_epoch, eval_epoch, per_task_r2, save_split_metadata
# from sklearn.model_selection import train_test_split
# from sklearn.preprocessing import StandardScaler, normalize
# from sklearn.decomposition import PCA

from pipeline.task_registry import register_task

from modules.utils.transforms import (ic50_to_pic50, ppb_to_logfu, vd_to_log, bioavailability_to_logit)

from pipeline.logger import setup_logger

logger = setup_logger(__name__, debug_mode=False, simple_format=True)

from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score,
)


def save_finetuning_metrics(
    y_true,
    y_pred,
    task_names,
    output_path,
):
    rows = []

    for i, task in enumerate(task_names):

        true = y_true[:, i]
        pred = y_pred[:, i]

        mask = np.isfinite(true) & np.isfinite(pred)

        n = int(mask.sum())

        if n == 0:
            continue

        true = true[mask]
        pred = pred[mask]

        rows.append({
            "task": task,
            "n": n,
            "r2": (
                r2_score(true, pred)
                if n >= 2 and np.var(true) > 0
                else np.nan
            ),
            "rmse": np.sqrt(
                mean_squared_error(true, pred)
            ),
            "mae": mean_absolute_error(true, pred),
        })

    metrics_df = pd.DataFrame(
        rows,
        columns=["task", "n", "r2", "rmse", "mae"],
    )

    output_path = Path(output_path)
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    metrics_df.to_csv(
        output_path,
        index=False,
    )

    logger.info(
        f"Saved fine-tuning metrics to {output_path}"
    )

    return metrics_df

def apply_saved_label_transform(series, metadata):
    transform = metadata.get("transform", "identity")

    values = pd.to_numeric(series, errors="coerce").astype(float)

    if transform == "ic50_to_pic50":
        values = values.apply(
            lambda x: ic50_to_pic50(x)
            if pd.notna(x) and x > 0 else np.nan
        )

    elif transform == "identity":
        clip = metadata.get("outlier_clip")
        if clip is not None:
            lower, upper = clip
            values.loc[(values < lower) | (values > upper)] = np.nan

    elif transform == "log":
        values.loc[values <= 0] = np.nan

        upper = metadata.get("upper_clip")
        if upper is not None:
            values.loc[values > upper] = upper

        mask = values.notna()
        values.loc[mask] = np.log(
            np.clip(values.loc[mask], 1e-6, None)
        )

    elif transform == "ppb_to_logfu":
        invalid = (
            values.notna()
            & (
                (values <= 0)
                | (values >= 100)
            )
        )
        values.loc[invalid] = np.nan

        mask = values.notna()
        values.loc[mask] = values.loc[mask].apply(ppb_to_logfu)

    elif transform == "log_vd":
        values.loc[values <= 0] = np.nan

        upper = metadata.get("upper_clip")
        if upper is not None:
            values.loc[values > upper] = upper

        mask = values.notna()
        values.loc[mask] = values.loc[mask].apply(vd_to_log)

    elif transform == "logit_f":
        invalid = (
            values.notna()
            & (
                (values <= 0)
                | (values >= 100)
            )
        )
        values.loc[invalid] = np.nan

        mask = values.notna()
        values.loc[mask] = values.loc[mask].apply(
            bioavailability_to_logit
        )

    elif transform == "log1p":
        invalid_mask = values.notna() & (~np.isfinite(values))
        values.loc[invalid_mask] = np.nan

        too_small = values.notna() & (values <= -0.999999)
        values.loc[too_small] = np.nan

        mask = values.notna()
        values.loc[mask] = np.log1p(values.loc[mask])

    else:
        raise ValueError(f"Unknown saved label transform: {transform}")

    return values


@register_task(
    "transform_labels_finetune",
    category="ADME",
    description="Apply pretrained ADME label transforms/scalers for fine-tuning."
)
def transform_labels_finetune(config, context):
    df = context["dataframe"].copy()

    checkpoint = context.get("adme_checkpoint")

    if checkpoint is None:
        raise RuntimeError(
            "transform_labels_finetune requires load_adme_checkpoint "
            "to run first."
        )

    pretrained_task_names = checkpoint["task_names"]
    requested_label_cols = config.get("label_cols", pretrained_task_names)

    if requested_label_cols != pretrained_task_names:
        raise ValueError(
            "Fine-tuning label_cols must exactly match checkpoint task_names "
            "and order.\n"
            f"YAML label_cols: {requested_label_cols}\n"
            f"Checkpoint task_names: {pretrained_task_names}"
        )

    scalers = checkpoint["label_scalers"]
    transform_metadata = checkpoint["label_transform_metadata"]

    for col in pretrained_task_names:
        if col not in df.columns:
            logger.warning(
                f"Fine-tuning CSV is missing column '{col}'. "
                "Adding it as NaN."
            )
            df[col] = np.nan

        transformed = apply_saved_label_transform(
            df[col],
            transform_metadata.get(col, {"transform": "identity"})
        )

        scaler = scalers.get(col)

        if scaler is None:
            logger.warning(
                f"No pretrained label scaler found for task '{col}'. "
                "Leaving transformed values unscaled."
            )
            df[col] = transformed
            continue

        mask = transformed.notna()

        if mask.sum() == 0:
            df[col] = np.nan
            continue

        scaled = scaler.transform(
            transformed.loc[mask].values.reshape(-1, 1)
        ).flatten()

        df[col] = np.nan
        df.loc[mask, col] = scaled

    context["dataframe"] = df
    context["label_scalers"] = scalers
    context["label_transform_metadata"] = transform_metadata
    context["task_names"] = pretrained_task_names

    label_counts = {
        col: int(df[col].notna().sum())
        for col in pretrained_task_names
    }

    logger.info(f"Fine-tuning label counts: {label_counts}")

    return context

@register_task(
    "load_adme_checkpoint_ft",
    category="ADME",
    description="Load pretrained ADME model checkpoint and preprocessing artifacts."
)
def load_adme_checkpoint(config, context):

    # ==========================================
    # VALIDATE CONFIGURATION
    # ==========================================

    checkpoint_path = config.get("path")

    if not checkpoint_path:
        raise ValueError(
            "Missing 'path' in load_adme_checkpoint_ft YAML.\n"
            "Expected configuration:\n"
            "load_adme_checkpoint_ft:\n"
            "  path: <path_to_checkpoint>"
        )

    if not checkpoint_path:
        raise ValueError(
            "Missing 'checkpoint_path' in load_adme_checkpoint_ft YAML.\n"
            "Expected configuration:\n"
            "load_adme_checkpoint_ft:\n"
            "  checkpoint_path: outputs/mtl_adme/models/mtl_adme_best.pth"
        )

    checkpoint_path = Path(checkpoint_path).expanduser()

    logger.info(f"Checkpoint path configured: {checkpoint_path}")
    logger.info(f"Current working directory: {Path.cwd()}")

    # ==========================================
    # RESOLVE PATH
    # ==========================================

    checkpoint_path = checkpoint_path.resolve()

    logger.info(f"Resolved checkpoint path: {checkpoint_path}")

    if not checkpoint_path.is_file():

        raise FileNotFoundError(
            f"ADME checkpoint not found:\n"
            f"  {checkpoint_path}\n\n"
            f"Working directory: {Path.cwd()}\n"
            "Check the checkpoint_path in your YAML."
        )

    file_size_mb = checkpoint_path.stat().st_size / (1024 ** 2)

    logger.info(
        f"Checkpoint found: {checkpoint_path.name} "
        f"({file_size_mb:.2f} MB)"
    )

    # ==========================================
    # LOAD CHECKPOINT
    # ==========================================

    try:
        checkpoint = torch.load(
            checkpoint_path,
            map_location="cpu",
            weights_only=False,
        )

    except Exception as exc:
        raise RuntimeError(
            f"Failed to load ADME checkpoint: {checkpoint_path}"
        ) from exc

    if not isinstance(checkpoint, dict):
        raise TypeError(
            "Expected checkpoint to be a dictionary, "
            f"received {type(checkpoint).__name__}"
        )

    logger.info("Checkpoint loaded successfully")
    logger.debug(f"Checkpoint keys: {list(checkpoint.keys())}")

    # ==========================================
    # VALIDATE CONTENTS
    # ==========================================

    required_keys = [
        "model_state_dict",
        "task_names",
        "task_groups",
        "params",
        "label_scalers",
        "label_transform_metadata",
        "global_feature_scaler",
        "input_dim",
        "edge_dim",
        "global_feat_dim",
        "fp_dim",
        "num_tasks",
    ]

    missing = [
        key for key in required_keys
        if key not in checkpoint
    ]

    if missing:
        raise KeyError(
            "Checkpoint is missing required keys for fine-tuning: "
            f"{missing}"
        )

    task_names = checkpoint["task_names"]

    if len(task_names) != checkpoint["num_tasks"]:
        raise ValueError(
            "Checkpoint task count mismatch: "
            f"num_tasks={checkpoint['num_tasks']}, "
            f"task_names={len(task_names)}"
        )

    if checkpoint["global_feature_scaler"] is None:
        raise ValueError(
            "Checkpoint contains no fitted global_feature_scaler. "
            "Fine-tuning requires the original feature scaling."
        )

    if not isinstance(checkpoint["model_state_dict"], dict):
        raise TypeError(
            "Checkpoint model_state_dict is not a dictionary."
        )

    logger.info(
        f"Checkpoint validated successfully: "
        f"{checkpoint['num_tasks']} tasks"
    )

    logger.info(
        f"Model hyperparameters: {checkpoint['params']}"
    )

    # ==========================================
    # UPDATE CONTEXT
    # ==========================================

    context["adme_checkpoint"] = checkpoint
    context["pretrained_checkpoint_path"] = str(checkpoint_path)

    context["label_scalers"] = checkpoint["label_scalers"]
    context["label_transform_metadata"] = checkpoint[
        "label_transform_metadata"
    ]

    context["task_names"] = task_names
    context["task_groups"] = checkpoint["task_groups"]

    logger.info(
        f"ADME checkpoint ready for fine-tuning: "
        f"{checkpoint_path}"
    )

    return context

def _configure_parameters(
    model,
    cfg,
    active_tasks=None,
):
    """
    Configure trainable parameters for fine-tuning.

    Supports:
      - heads_only
      - heads_and_groups
      - active_heads_and_groups
      - active_progressive_unfreeze
      - partial_backbone
      - full_model
      - custom
    """

    mode = cfg.get("mode", "heads_only")

    # ==========================================
    # IDENTIFY ACTIVE HEADS AND GROUPS
    # ==========================================

    active_prefixes = []

    if mode in {
        "active_heads_and_groups",
        "active_progressive_unfreeze",
    }:

        if not active_tasks:
            raise ValueError(
                f"{mode} requires at least one active task."
            )

        active_groups = []

        for task_idx in active_tasks:

            if not 0 <= task_idx < model.num_tasks:
                raise ValueError(
                    f"Invalid active task index: {task_idx}"
                )

            active_prefixes.append(
                f"heads.{task_idx}"
            )

        for group_name, task_indices in model.task_groups.items():

            if any(
                task_idx in task_indices
                for task_idx in active_tasks
            ):

                active_groups.append(group_name)

                active_prefixes.append(
                    f"group_trunks.{group_name}"
                )

        if not active_groups:
            raise ValueError(
                "No task groups found for active tasks: "
                f"{active_tasks}"
            )

        logger.info(
            f"Active task indices: {active_tasks}"
        )

        logger.info(
            f"Active task groups: {active_groups}"
        )

    # ==========================================
    # SELECT FREEZING STRATEGY
    # ==========================================

    if mode == "heads_only":

        prefixes = ["heads"]

    elif mode == "heads_and_groups":

        prefixes = [
            "heads",
            "group_trunks",
        ]

    elif mode == "active_heads_and_groups":

        prefixes = active_prefixes

    elif mode == "active_progressive_unfreeze":

        level = int(
            cfg.get("level", 1)
        )

        if level < 0 or level > 4:
            raise ValueError(
                "active_progressive_unfreeze level "
                "must be between 0 and 4."
            )

        prefixes = active_prefixes.copy()

        # --------------------------------------
        # LEVEL 1: shared representation
        # --------------------------------------

        if level >= 1:

            prefixes += [
                "shared",
                "pre_shared_norm",
            ]

        # --------------------------------------
        # LEVEL 2: fingerprint/global pathways
        # --------------------------------------

        if level >= 2:

            prefixes += [
                "fp_mlp",
                "fp_gate",
                "fp_norm",
                "global_proj",
                "global_gate",
                "global_norm",
            ]

        # --------------------------------------
        # LEVEL 3: final GNN layers
        # --------------------------------------

        if level >= 3:

            n = int(
                cfg.get(
                    "unfreeze_last_n_convs",
                    1,
                )
            )

            if n < 1 or n > len(model.convs):
                raise ValueError(
                    "unfreeze_last_n_convs must be "
                    f"between 1 and {len(model.convs)}"
                )

            start = len(model.convs) - n

            prefixes += [
                f"convs.{i}"
                for i in range(
                    start,
                    len(model.convs)
                )
            ]

            prefixes += [
                f"norms.{i}"
                for i in range(
                    start,
                    len(model.norms)
                )
            ]

        # --------------------------------------
        # LEVEL 4: remaining graph backbone
        # --------------------------------------

        if level >= 4:

            prefixes += [
                "input_proj",
                "convs",
                "norms",
                "film",
                "att_pool",
                "graph_norm",
            ]

        logger.info(
            f"Progressive fine-tuning level: {level}"
        )

    elif mode == "partial_backbone":

        n = int(
            cfg.get("unfreeze_last_n_convs", 1)
        )

        if n < 1 or n > len(model.convs):
            raise ValueError(
                "unfreeze_last_n_convs outside valid range"
            )

        prefixes = [
            "heads",
            "group_trunks",
            "shared",
        ]

        prefixes += [
            f"convs.{i}"
            for i in range(
                len(model.convs) - n,
                len(model.convs)
            )
        ]

        prefixes += [
            f"norms.{i}"
            for i in range(
                len(model.norms) - n,
                len(model.norms)
            )
        ]

    elif mode == "full_model":

        prefixes = [""]

    elif mode == "custom":

        prefixes = cfg.get(
            "trainable_prefixes",
            []
        )

    else:

        raise ValueError(
            f"Unknown fine-tuning mode: {mode}"
        )

    if not prefixes:
        raise ValueError(
            "No trainable module prefixes configured."
        )

    # ==========================================
    # APPLY PARAMETER FREEZING
    # ==========================================

    trainable_names = []

    for name, parameter in model.named_parameters():

        enabled = any(
            prefix == ""
            or name == prefix
            or name.startswith(prefix + ".")
            for prefix in prefixes
        )

        parameter.requires_grad_(enabled)

        if enabled:
            trainable_names.append(name)

    if not trainable_names:
        raise ValueError(
            f"No trainable parameters match {prefixes}"
        )

    # ==========================================
    # LOG CONFIGURATION
    # ==========================================

    total_params = sum(
        p.numel()
        for p in model.parameters()
    )

    trainable_params = sum(
        p.numel()
        for p in model.parameters()
        if p.requires_grad
    )

    logger.info(
        f"Fine-tuning mode: {mode}"
    )

    logger.info(
        f"Trainable parameters: "
        f"{trainable_params:,}/{total_params:,} "
        f"({100 * trainable_params / total_params:.2f}%)"
    )

    logger.info(
        f"Trainable modules: {prefixes}"
    )

    return trainable_names

@register_task("finetune_adme_model", category="ADME")
def finetune_adme_model(config, context):
    checkpoint = context["adme_checkpoint"]
    device = torch.device(config.get("device", "cuda" if torch.cuda.is_available() else "cpu"))
    context["device"] = device
    task_names = list(checkpoint["task_names"])
    if list(context["task_names"]) != task_names:
        raise ValueError("Task ordering differs from checkpoint")
    sample = context["graphs"][0]
    for key, actual in (("input_dim", sample.x.shape[-1]),
                        ("edge_dim", sample.edge_attr.shape[-1]),
                        ("global_feat_dim", sample.global_features.shape[-1]),
                        ("fp_dim", sample.fp.shape[-1]), ("num_tasks", sample.y.shape[-1])):
        if checkpoint[key] != actual:
            raise ValueError(f"{key}: checkpoint={checkpoint[key]}, current={actual}")
    groups = checkpoint["task_groups"]
    flat = [i for group in groups.values() for i in group]
    if sorted(flat) != list(range(len(task_names))):
        raise ValueError("Checkpoint task_groups do not cover each task exactly once")
    params = dict(checkpoint["params"])
    model_kwargs = {k: params[k] for k in ("hidden_dim", "num_layers", "dropout", "fp_hidden_dim", "loss_name", "huber_delta") if k in params}
    model = context["model_class"](
        input_dim=checkpoint["input_dim"], edge_dim=checkpoint["edge_dim"],
        global_feat_dim=checkpoint["global_feat_dim"], fp_dim=checkpoint["fp_dim"],
        num_tasks=checkpoint["num_tasks"], task_groups=groups,
        group_architecture=checkpoint.get("group_architecture"), **model_kwargs
    ).to(device)

    model.load_state_dict(
        checkpoint["model_state_dict"],
        strict=True,
    )

    # Snapshot the pretrained parameters before fine-tuning.
    initial_state = {
        name: parameter.detach().cpu().clone()
        for name, parameter in model.named_parameters()
    }

    model.use_pcgrad = False

    # ==========================================
    # RESOLVE ACTIVE TASKS BEFORE FREEZING
    # ==========================================

    active_names = config.get(
        "active_tasks",
        task_names,
    )

    if (
        not active_names
        or len(set(active_names)) != len(active_names)
    ):
        raise ValueError(
            "active_tasks must be a nonempty list "
            "without duplicates"
        )

    unknown = set(active_names) - set(task_names)

    if unknown:
        raise ValueError(
            f"Unknown fine-tuning tasks: {sorted(unknown)}"
        )

    active = [
        task_names.index(name)
        for name in active_names
    ]

    logger.info(
        f"Fine-tuning active tasks: {active_names}"
    )

    # ==========================================
    # CONFIGURE TRAINABLE PARAMETERS
    # ==========================================

    names = _configure_parameters(
        model,
        config.get("freezing", {}),
        active_tasks=active,
    )

    logger.info("=" * 70)
    logger.info("FINE-TUNING PARAMETER CONFIGURATION")

    total_params = sum(
        p.numel() for p in model.parameters()
    )

    trainable_params = sum(
        p.numel()
        for p in model.parameters()
        if p.requires_grad
    )

    logger.info(
        f"Trainable parameters: {trainable_params:,} / "
        f"{total_params:,} "
        f"({100 * trainable_params / total_params:.2f}%)"
    )

    logger.info(
        f"Trainable parameter tensors: {len(names)}"
    )

    for name in names:
        logger.debug(f"TRAINABLE: {name}")

    logger.info("=" * 70)
    
    # ==========================================
    # DIFFERENTIAL LEARNING RATES
    # ==========================================

    lr_cfg = config.get(
        "learning_rates",
        {}
    )

    head_lr = float(
        lr_cfg.get("heads", 1e-4)
    )

    group_lr = float(
        lr_cfg.get("groups", 3e-5)
    )

    backbone_lr = float(
        lr_cfg.get("backbone", 1e-5)
    )

    # ==========================================
    # COLLECT TRAINABLE PARAMETERS
    # ==========================================

    head_params = []
    group_params = []
    shared_params = []
    backbone_params = []

    for name, parameter in model.named_parameters():

        if not parameter.requires_grad:
            continue

        if name.startswith("heads."):

            head_params.append(parameter)

        elif name.startswith("group_trunks."):

            group_params.append(parameter)

        elif (
            name.startswith("shared.")
            or name.startswith("pre_shared_norm.")
        ):

            shared_params.append(parameter)

        else:

            backbone_params.append(parameter)


    shared_lr = float(
        lr_cfg.get("shared", 1e-5)
    )

    optimizer_groups = []

    if head_params:

        optimizer_groups.append({
            "params": head_params,
            "lr": head_lr,
        })

    if group_params:

        optimizer_groups.append({
            "params": group_params,
            "lr": group_lr,
        })

    if shared_params:

        optimizer_groups.append({
            "params": shared_params,
            "lr": shared_lr,
        })

    if backbone_params:

        optimizer_groups.append({
            "params": backbone_params,
            "lr": backbone_lr,
        })

    if not optimizer_groups:
        raise RuntimeError(
            "No trainable parameters available "
            "for fine-tuning optimizer."
        )

    optimizer = torch.optim.AdamW(
        optimizer_groups,
        weight_decay=float(
            config.get("weight_decay", 0.01)
        ),
    )

    # ==========================================
    # LEARNING RATE SCHEDULER
    # ==========================================

    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
        optimizer,
        mode="min",
        factor=0.5,
        patience=int(
            config.get("scheduler_patience", 4)
        ),
    )

    logger.info(
        "Optimiser parameter groups: "
        f"heads={sum(p.numel() for p in head_params):,}, "
        f"groups={sum(p.numel() for p in group_params):,}, "
        f"shared={sum(p.numel() for p in shared_params):,}, "
        f"backbone={sum(p.numel() for p in backbone_params):,}"
    )

    logger.info(
        "Learning rates: "
        f"heads={head_lr}, "
        f"groups={group_lr}, "
        f"shared={shared_lr}, "
        f"backbone={backbone_lr}"
    )
    # active_names = config.get("active_tasks", task_names)
    
    # if not active_names or len(set(active_names)) != len(active_names):
    #     raise ValueError("active_tasks must be a nonempty list without duplicates")
    # unknown = set(active_names) - set(task_names)
    
    # if unknown:
    #     raise ValueError(f"Unknown fine-tuning tasks: {sorted(unknown)}")
    
    # active = [task_names.index(t) for t in active_names]
    
    logger.info("=" * 70)
    logger.info("ACTIVE FINE-TUNING TASKS")

    for name, index in zip(active_names, active):
        logger.info(
            f"Task index {index}: {name}"
        )

    logger.info("=" * 70)

    train_list = [g for g in context["train_list"] if torch.isfinite(g.y.reshape(-1)[active]).any().item()]
    val_list = [g for g in context["val_list"] if torch.isfinite(g.y.reshape(-1)[active]).any().item()]
    
    if not train_list or not val_list:
        raise ValueError("Train/validation split has no labelled molecules for selected tasks")
    
    logger.info(
        f"Fine-tuning dataset: "
        f"{len(train_list)} training compounds, "
        f"{len(val_list)} validation compounds"
    )

    for name, index in zip(active_names, active):

        n_train = sum(
            torch.isfinite(
                graph.y.reshape(-1)[index]
            ).item()
            for graph in train_list
        )

        n_val = sum(
            torch.isfinite(
                graph.y.reshape(-1)[index]
            ).item()
            for graph in val_list
        )

        logger.info(
            f"{name}: "
            f"train labels={n_train}, "
            f"validation labels={n_val}"
        )

    # set up for fine-tuning

    batch_size = int(config.get("batch_size", 32))
    train_loader = DataLoader(train_list, batch_size=batch_size, shuffle=True)
    val_loader = DataLoader(val_list, batch_size=batch_size, shuffle=False)
    best_loss, best_state, stale = float("inf"), None, 0
    
    history = []
    epochs = int(config.get("max_epochs", 30))
    patience = int(config.get("patience", 7))
    
    if epochs < 1 or patience < 1:
        raise ValueError("max_epochs and patience must be positive")
    
    # training loop

    for epoch in range(epochs):

        # ==========================================
        # TRAINING
        # ==========================================

        train_loss, _, _, _, _ = train_epoch(
            model,
            train_loader,
            optimizer,
            device,
            active_tasks=active,
        )

        # ==========================================
        # EVALUATE TRAINING SET
        # ==========================================

        train_eval_loss, train_preds, train_labels, _ = eval_epoch(
            model,
            train_loader,
            device,
            active_tasks=active,
        )

        train_r2 = per_task_r2(
            train_preds,
            train_labels,
        ).detach().cpu().numpy()

        # ==========================================
        # VALIDATION
        # ==========================================

        val_loss, val_preds, val_labels, _ = eval_epoch(
            model,
            val_loader,
            device,
            active_tasks=active,
        )

        if not np.isfinite(val_loss):
            raise RuntimeError(
                f"Non-finite validation loss at epoch {epoch + 1}"
            )

        val_r2 = per_task_r2(
            val_preds,
            val_labels,
        ).detach().cpu().numpy()

        scheduler.step(val_loss)

        # ==========================================
        # HISTORY
        # ==========================================

        row = {
            "epoch": epoch + 1,
            "train_loss": float(train_loss),
            "train_eval_loss": float(train_eval_loss),
            "val_loss": float(val_loss),
        }

        for name, index in zip(active_names, active):

            row[f"train_r2_{name}"] = float(
                train_r2[index]
            )

            row[f"val_r2_{name}"] = float(
                val_r2[index]
            )

        history.append(row)

        logger.info(
            f"Fine-tune epoch {epoch + 1}: "
            f"train_loss={train_loss:.5f}, "
            f"train_eval_loss={train_eval_loss:.5f}, "
            f"val_loss={val_loss:.5f}"
        )

        for name, index in zip(active_names, active):

            logger.info(
                f"  {name}: "
                f"train_R2={train_r2[index]:.4f}, "
                f"val_R2={val_r2[index]:.4f}"
            )

        if val_loss < best_loss:
            best_loss = float(val_loss)
            best_state = copy.deepcopy({k: v.detach().cpu() for k, v in model.state_dict().items()})
            stale = 0
        else:
            stale += 1
        if stale >= patience:
            break
    
    model.load_state_dict(best_state)
    model.to(device)

    # ==========================================
    # PARAMETER CHANGE DIAGNOSTICS
    # ==========================================

    logger.info("=" * 70)
    logger.info("FINE-TUNING PARAMETER CHANGE REPORT")

    changed_trainable = 0
    changed_frozen = 0

    for name, parameter in model.named_parameters():

        before = initial_state[name]
        after = parameter.detach().cpu()

        delta = after - before

        max_change = delta.abs().max().item()
        mean_change = delta.abs().mean().item()

        changed = max_change > 0.0

        if changed:

            if parameter.requires_grad:
                changed_trainable += 1
            else:
                changed_frozen += 1

        logger.info(
            f"{name} | "
            f"trainable={parameter.requires_grad} | "
            f"max_change={max_change:.6e} | "
            f"mean_change={mean_change:.6e}"
        )

    logger.info("-" * 70)

    logger.info(
        f"Changed trainable parameter tensors: "
        f"{changed_trainable}"
    )

    logger.info(
        f"Changed frozen parameter tensors: "
        f"{changed_frozen}"
    )

    if changed_trainable == 0:
        logger.warning(
            "WARNING: No trainable parameters changed "
            "relative to the pretrained checkpoint."
        )

    if changed_frozen > 0:
        logger.warning(
            "WARNING: Frozen parameters changed during fine-tuning."
        )

    logger.info("=" * 70)
    
    _, val_preds, val_labels, _ = eval_epoch(model, val_loader, device, active_tasks=active)
    y_pred, y_true = val_preds.numpy(), val_labels.numpy()
    
    metrics_path = Path(
        config.get(
            "metrics_csv_path",
            "outputs/mtl_adme_finetune/eval/metrics.csv",
        )
    )

    save_finetuning_metrics(
        y_true=y_true,
        y_pred=y_pred,
        task_names=context["task_names"],
        output_path=metrics_path,
    )

    model_path = Path(config["model_path"])

    if model_path.resolve() == Path(context["pretrained_checkpoint_path"]):
        raise ValueError("Fine-tuning output would overwrite pretrained checkpoint")

    model_path.parent.mkdir(parents=True, exist_ok=True)
    result_ckpt = {k: v for k, v in checkpoint.items() if k != "model_state_dict"}
    result_ckpt.update(model_state_dict=copy.deepcopy(best_state),
                       fine_tuning={"source_checkpoint": context["pretrained_checkpoint_path"],
                                    "active_tasks": active_names, "trainable_parameters": names,
                                    "config": config, "best_val_loss": best_loss})
    
    torch.save(result_ckpt, model_path)
    
    pred_dir = Path(config.get("predictions_dir", "outputs/mtl_adme_finetune/preds"))
    pred_dir.mkdir(parents=True, exist_ok=True)
    
    np.save(pred_dir / "y_pred.npy", y_pred)
    np.save(pred_dir / "y_true.npy", y_true)
    
    pd.DataFrame(history).to_csv(pred_dir / "finetune_history.csv", index=False)
    
    save_split_metadata(context, pred_dir, train_list=train_list, val_list=val_list)
    
    context.update(trained_model=model, y_pred=y_pred, y_true=y_true,
                   train_list=train_list, val_list=val_list,
                   train_loader=train_loader, val_loader=val_loader,
                   task_groups=groups, predictions_dir=str(pred_dir))
    
    return {"model": model, "model_path": str(model_path), "best_val_loss": best_loss,
            "predictions_dir": str(pred_dir)}