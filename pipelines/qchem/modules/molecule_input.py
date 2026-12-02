from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

from pipeline.logger import setup_logger


logger = setup_logger(__name__, debug_mode=False, simple_format=True)


@dataclass
class PreparedMolecule:
    molecule_id: str
    smiles: str
    xyz_path: str
    charge: int
    multiplicity: int
    canonical_smiles: str


def sanitize_identifier(value: object, fallback: str) -> str:
    """
    Convert an arbitrary compound identifier into a safe filename stem.
    """
    if pd.isna(value):
        text = fallback
    else:
        text = str(value).strip()

    if not text:
        text = fallback

    text = re.sub(r"[^\w.-]+", "_", text)
    text = text.strip("._")

    if not text:
        text = fallback

    return text


def make_unique_identifier(
    identifier: str,
    smiles: str,
    used_identifiers: set[str],
) -> str:
    """
    Ensure that duplicate IDs do not overwrite one another.
    """
    if identifier not in used_identifiers:
        used_identifiers.add(identifier)
        return identifier

    digest = hashlib.sha1(smiles.encode("utf-8")).hexdigest()[:8]
    candidate = f"{identifier}_{digest}"
    counter = 2

    while candidate in used_identifiers:
        candidate = f"{identifier}_{digest}_{counter}"
        counter += 1

    used_identifiers.add(candidate)
    return candidate


def infer_multiplicity(mol: Chem.Mol) -> int:
    """
    Infer a simple spin multiplicity from RDKit radical electrons.

    This is suitable for ordinary closed-shell drug-like molecules and simple
    radical inputs. It does not attempt to resolve arbitrary multi-radical
    spin coupling.
    """
    n_radical_electrons = sum(
        atom.GetNumRadicalElectrons()
        for atom in mol.GetAtoms()
    )

    if n_radical_electrons == 0:
        return 1

    return n_radical_electrons + 1


def embed_and_minimize_smiles(
    smiles: str,
    random_seed: int = 42,
    max_embed_attempts: int = 3,
    max_iterations: int = 1000,
) -> Chem.Mol:
    """
    Parse a SMILES string, add hydrogens, generate a 3D conformer, and perform
    an inexpensive force-field minimization before quantum optimization.
    """
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES is empty.")

    mol = Chem.MolFromSmiles(smiles.strip())

    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles}")

    mol = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = int(random_seed)
    params.useRandomCoords = False
    params.enforceChirality = True

    embed_status = -1

    for attempt in range(max_embed_attempts):
        attempt_mol = Chem.Mol(mol)
        params.randomSeed = int(random_seed + attempt)

        embed_status = AllChem.EmbedMolecule(
            attempt_mol,
            params,
        )

        if embed_status == 0:
            mol = attempt_mol
            break

    if embed_status != 0:
        logger.warning(
            "Standard ETKDG embedding failed. Retrying with random coordinates."
        )

        params.useRandomCoords = True
        params.randomSeed = int(random_seed)

        embed_status = AllChem.EmbedMolecule(
            mol,
            params,
        )

    if embed_status != 0:
        raise RuntimeError(
            f"RDKit failed to generate a 3D conformer for SMILES: {smiles}"
        )

    # Prefer MMFF94s when parameters are available for the molecule.
    if AllChem.MMFFHasAllMoleculeParams(mol):
        properties = AllChem.MMFFGetMoleculeProperties(
            mol,
            mmffVariant="MMFF94s",
        )

        if properties is None:
            raise RuntimeError(
                "RDKit reported MMFF parameters were available but did not "
                "return MMFF properties."
            )

        status = AllChem.MMFFOptimizeMolecule(
            mol,
            mmffVariant="MMFF94s",
            maxIters=int(max_iterations),
        )

        force_field = "MMFF94s"
    else:
        status = AllChem.UFFOptimizeMolecule(
            mol,
            maxIters=int(max_iterations),
        )

        force_field = "UFF"

    if status == 1:
        logger.warning(
            "%s minimization reached the iteration limit before convergence.",
            force_field,
        )
    elif status < 0:
        raise RuntimeError(
            f"{force_field} minimization failed for SMILES: {smiles}"
        )

    return mol


def mol_to_xyz_string(
    mol: Chem.Mol,
    comment: str = "",
) -> str:
    """
    Convert an already embedded RDKit molecule to an XYZ string.

    This function deliberately does not re-embed or re-minimize the molecule.
    """
    if mol.GetNumConformers() == 0:
        raise ValueError("Molecule does not contain a 3D conformer.")

    conformer = mol.GetConformer()

    lines = [
        str(mol.GetNumAtoms()),
        comment,
    ]

    for atom in mol.GetAtoms():
        position = conformer.GetAtomPosition(atom.GetIdx())

        lines.append(
            f"{atom.GetSymbol():<3s} "
            f"{position.x: .10f} "
            f"{position.y: .10f} "
            f"{position.z: .10f}"
        )

    return "\n".join(lines) + "\n"


def prepare_smiles_csv(
    csv_file: str,
    output_dir: str,
    id_column: str = "name",
    smiles_column: str = "SMILES",
    charge_column: Optional[str] = None,
    multiplicity_column: Optional[str] = None,
    random_seed: int = 42,
) -> list[PreparedMolecule]:
    """
    Convert the molecules in a CSV file into individual XYZ files.

    Invalid molecules are logged and recorded in the manifest but do not stop
    preparation of the remaining molecules.
    """
    csv_path = Path(csv_file)
    preparation_dir = Path(output_dir)
    preparation_dir.mkdir(parents=True, exist_ok=True)

    dataframe = pd.read_csv(csv_path)

    required_columns = {id_column, smiles_column}
    missing_columns = required_columns.difference(dataframe.columns)

    if missing_columns:
        raise ValueError(
            "CSV is missing required column(s): "
            + ", ".join(sorted(missing_columns))
        )

    if charge_column and charge_column not in dataframe.columns:
        raise ValueError(
            f"Configured charge column '{charge_column}' is not in the CSV."
        )

    if multiplicity_column and multiplicity_column not in dataframe.columns:
        raise ValueError(
            f"Configured multiplicity column '{multiplicity_column}' "
            "is not in the CSV."
        )

    prepared_molecules: list[PreparedMolecule] = []
    manifest_rows = []
    used_identifiers: set[str] = set()

    for row_index, row in dataframe.iterrows():
        smiles_value = row[smiles_column]

        molecule_id = sanitize_identifier(
            row[id_column],
            fallback=f"molecule_{row_index + 1:05d}",
        )

        smiles = "" if pd.isna(smiles_value) else str(smiles_value).strip()

        molecule_id = make_unique_identifier(
            molecule_id,
            smiles,
            used_identifiers,
        )

        manifest_entry = {
            "row_index": int(row_index),
            "molecule_id": molecule_id,
            "input_id": row[id_column],
            "input_smiles": smiles,
            "canonical_smiles": None,
            "charge": None,
            "multiplicity": None,
            "xyz_path": None,
            "status": "failed",
            "error": None,
        }

        try:
            logger.info(
                f"Preparing molecule: {molecule_id} ({smiles})"
            )

            mol = embed_and_minimize_smiles(
                smiles=smiles,
                random_seed=random_seed + int(row_index),
            )

            canonical_smiles = Chem.MolToSmiles(
                Chem.RemoveHs(mol),
                canonical=True,
                isomericSmiles=True,
            )

            if charge_column and not pd.isna(row[charge_column]):
                charge = int(row[charge_column])
            else:
                charge = int(Chem.GetFormalCharge(mol))

            if multiplicity_column and not pd.isna(row[multiplicity_column]):
                multiplicity = int(row[multiplicity_column])
            else:
                multiplicity = infer_multiplicity(mol)

            if multiplicity < 1:
                raise ValueError(
                    f"Invalid multiplicity {multiplicity}; it must be >= 1."
                )

            xyz_path = preparation_dir / f"{molecule_id}.xyz"

            xyz_text = mol_to_xyz_string(
                mol,
                comment=(
                    f"id={molecule_id}; "
                    f"smiles={canonical_smiles}; "
                    f"charge={charge}; "
                    f"multiplicity={multiplicity}"
                ),
            )

            xyz_path.write_text(xyz_text)

            prepared = PreparedMolecule(
                molecule_id=molecule_id,
                smiles=smiles,
                xyz_path=str(xyz_path),
                charge=charge,
                multiplicity=multiplicity,
                canonical_smiles=canonical_smiles,
            )

            prepared_molecules.append(prepared)

            manifest_entry.update(
                {
                    "canonical_smiles": canonical_smiles,
                    "charge": charge,
                    "multiplicity": multiplicity,
                    "xyz_path": str(xyz_path),
                    "status": "prepared",
                }
            )

            logger.info(f"Wrote initial geometry: {xyz_path}")

        except Exception as exc:
            manifest_entry["error"] = str(exc)

            logger.warning(
                f"Skipping {molecule_id}: geometry preparation failed: {exc}"
            )

        manifest_rows.append(manifest_entry)

    manifest_path = preparation_dir / "input_manifest.csv"
    pd.DataFrame(manifest_rows).to_csv(manifest_path, index=False)

    logger.info(
        f"Prepared {len(prepared_molecules)} of {len(dataframe)} molecule(s)."
    )
    logger.info(f"Wrote input manifest: {manifest_path}")

    return prepared_molecules