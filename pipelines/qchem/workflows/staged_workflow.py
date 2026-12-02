from __future__ import annotations

import time
import copy
import os
from pathlib import Path

from workflows import register_workflow, get_workflow
from pipeline.task_registry import get_task
from pipeline.backend_registry import get_backend_class
from pipeline.logger import setup_logger
from modules.molecule_input import prepare_smiles_csv


logger = setup_logger(__name__, debug_mode=False, simple_format=True)


def _write_temp_xyz(xyz_string, step_name, output_dir):
    """
    Writes an XYZ string to a temporary file and returns the file path.
    """
    os.makedirs(output_dir, exist_ok=True)

    temp_path = os.path.join(
        output_dir,
        f"{step_name}_intermediate.xyz",
    )

    with open(temp_path, "w") as file_handle:
        file_handle.write(xyz_string)

    logger.debug(f"Wrote intermediate XYZ file: {temp_path}")

    return temp_path


def _run_single_molecule_workflow(xyz_file, config):
    """
    Execute the configured staged workflow for one XYZ structure.
    """
    steps = config.get("workflow", [])
    global_output_cfg = config.get("output", {})
    output_dir = global_output_cfg.get("directory", "results")

    current_xyz_path = xyz_file
    last_result = {}

    for step in steps:
        logger.info(f">>> Running workflow step: {step} <<<")

        task_func = get_task(step)

        if task_func:
            original_step_config = config.get(step)

            if not original_step_config:
                raise ValueError(
                    f"Missing config block for step: '{step}'"
                )

            # Never mutate the shared/global configuration.
            step_config = copy.deepcopy(original_step_config)

            backend_name = step_config.get("backend")

            if not backend_name:
                raise ValueError(
                    f"Missing 'backend' for step: {step}"
                )

            BackendClass = get_backend_class(backend_name)
            backend = BackendClass(config)

            if last_result and step in ("qtaim", "mesp", "basin", "nci"):
                if last_result.get("wfn_file"):
                    input_for_task = last_result["wfn_file"]
                elif last_result.get("wfn"):
                    input_for_task = last_result["wfn"]
                else:
                    input_for_task = current_xyz_path

                for key in ("method", "basis"):
                    if key not in step_config and key in last_result:
                        step_config[key] = last_result[key]
            else:
                input_for_task = current_xyz_path

            logger.debug(
                f"Passing to task '{step}': "
                f"{type(input_for_task)} - {input_for_task}"
            )

            result = task_func(
                backend,
                input_for_task,
                step_config,
                config,
            )

            logger.debug(f"Result from step '{step}': {result}")

            if step in ("single_point", "optimise"):
                if isinstance(result, dict):
                    last_result = result

                    if result.get("geometry"):
                        current_xyz_path = _write_temp_xyz(
                            result["geometry"],
                            step,
                            output_dir,
                        )

                    elif result.get("wfn"):
                        xyz_string = (
                            result["wfn"]
                            .molecule()
                            .save_string_xyz()
                        )

                        current_xyz_path = _write_temp_xyz(
                            xyz_string,
                            step,
                            output_dir,
                        )

                    else:
                        logger.debug(
                            "No geometry or wavefunction object returned; "
                            "reusing previous XYZ path."
                        )

            elif (
                getattr(task_func, "modifies_geometry", False)
                and isinstance(result, str)
            ):
                current_xyz_path = _write_temp_xyz(
                    result,
                    step,
                    output_dir,
                )
                last_result = {"geometry": result}

            else:
                last_result = result if isinstance(result, dict) else {}

        else:
            workflow_func = get_workflow(step)

            if workflow_func:
                workflow_func(current_xyz_path, config)
            else:
                raise ValueError(
                    f"Step '{step}' is neither a task nor a workflow."
                )

    return last_result


def _make_molecule_config(
    base_config,
    molecule_id,
    molecule_output_dir,
    charge,
    multiplicity,
):
    """
    Build an isolated per-molecule configuration.
    """
    molecule_config = copy.deepcopy(base_config)

    molecule_config.setdefault("output", {})
    molecule_config["output"]["directory"] = str(molecule_output_dir)

    # Charge and multiplicity belong to the relevant ORCA calculations.
    for step_name in ("optimise", "single_point"):
        if step_name in molecule_config:
            molecule_config[step_name].setdefault(
                "charge",
                int(charge),
            )
            molecule_config[step_name].setdefault(
                "multiplicity",
                int(multiplicity),
            )

    molecule_config["molecule_id"] = molecule_id

    return molecule_config


@register_workflow(
    "staged_workflow",
    description="Performs single or multi-stage calculations.",
)
def run_staged_workflow(input_file, config):
    """
    Run the workflow for either:

    1. one XYZ input; or
    2. a CSV containing molecule identifiers and SMILES.
    """
    input_path = Path(input_file)
    suffix = input_path.suffix.lower()

    global_output_cfg = config.get("output", {})
    root_output_dir = Path(
        global_output_cfg.get("directory", "results")
    )

    if suffix == ".xyz":
        result = _run_single_molecule_workflow(
            str(input_path),
            copy.deepcopy(config),
        )

        logger.info("Workflow complete.")

        return result

    if suffix != ".csv":
        raise ValueError(
            "staged_workflow accepts an .xyz file or a .csv file "
            f"containing molecule IDs and SMILES. Received: {input_file}"
        )

    input_config = config.get("input", {})

    id_column = input_config.get("id_column", "name")
    smiles_column = input_config.get("smiles_column", "SMILES")
    charge_column = input_config.get("charge_column")
    multiplicity_column = input_config.get("multiplicity_column")
    random_seed = int(input_config.get("random_seed", 42))

    prepared_input_dir = root_output_dir / "_prepared_inputs"

    prepared_molecules = prepare_smiles_csv(
        csv_file=str(input_path),
        output_dir=str(prepared_input_dir),
        id_column=id_column,
        smiles_column=smiles_column,
        charge_column=charge_column,
        multiplicity_column=multiplicity_column,
        random_seed=random_seed,
    )

    if not prepared_molecules:
        raise RuntimeError(
            "No valid molecules could be prepared from the CSV."
        )

    batch_results = {}

    batch_start_time = time.monotonic()
    total_molecules = len(prepared_molecules)

    for molecule_index, molecule in enumerate(
        prepared_molecules,
        start=1,
    ):
        molecule_start_time = time.monotonic()

        logger.info(
            "===== Molecule "
            f"{molecule_index}/{total_molecules}: "
            f"{molecule.molecule_id} ====="
        )

        molecule_output_dir = (
            root_output_dir / molecule.molecule_id
        )

        molecule_config = _make_molecule_config(
            base_config=config,
            molecule_id=molecule.molecule_id,
            molecule_output_dir=molecule_output_dir,
            charge=molecule.charge,
            multiplicity=molecule.multiplicity,
        )

        try:
            result = _run_single_molecule_workflow(
                molecule.xyz_path,
                molecule_config,
            )

            batch_results[molecule.molecule_id] = {
                "status": "complete",
                "input_xyz": molecule.xyz_path,
                "smiles": molecule.smiles,
                "canonical_smiles": molecule.canonical_smiles,
                "charge": molecule.charge,
                "multiplicity": molecule.multiplicity,
                "output_directory": str(molecule_output_dir),
                "result": result,
            }

        except Exception as exc:
            logger.exception(
                f"Workflow failed for {molecule.molecule_id}: {exc}"
            )

            batch_results[molecule.molecule_id] = {
                "status": "failed",
                "input_xyz": molecule.xyz_path,
                "smiles": molecule.smiles,
                "canonical_smiles": molecule.canonical_smiles,
                "charge": molecule.charge,
                "multiplicity": molecule.multiplicity,
                "output_directory": str(molecule_output_dir),
                "error": str(exc),
            }
        
        molecule_elapsed = time.monotonic() - molecule_start_time

        # logger.info(
        #     "===== Finished molecule "
        #     f"{molecule_index}/{total_molecules}: "
        #     f"{molecule.molecule_id} "
        #     f"| elapsed "
        #     f"{int(molecule_elapsed // 60)}m "
        #     f"{int(molecule_elapsed % 60):02d}s ====="
        # )

        status = batch_results[
            molecule.molecule_id
        ]["status"]

        logger.info(
            "===== Finished molecule "
            f"{molecule_index}/{total_molecules}: "
            f"{molecule.molecule_id} "
            f"| status {status} "
            f"| elapsed "
            f"{int(molecule_elapsed // 60)}m "
            f"{int(molecule_elapsed % 60):02d}s ====="
        )

    n_complete = sum(
        result["status"] == "complete"
        for result in batch_results.values()
    )

    n_failed = len(batch_results) - n_complete

    logger.info(
        f"Batch workflow complete: "
        f"{n_complete} successful, {n_failed} failed."
    )

    return batch_results