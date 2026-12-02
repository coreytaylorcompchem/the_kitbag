import os
import csv
import re

from pipeline.task_registry import register_task
from pipeline.logger import setup_logger
from backends.utils.wfn_export import write_wfn_file

logger = setup_logger(__name__, debug_mode=False, simple_format=True)

_FLOAT_PATTERN = (
    r"[-+]?"
    r"(?:\d+(?:\.\d*)?|\.\d+)"
    r"(?:[EeDd][-+]?\d+)?"
)


def _parse_multiwfn_float(value):
    """
    Parse a floating-point value written by Multiwfn.

    Multiwfn commonly uses Fortran-style exponents, for example:
        0.3104712803E+00
        0.3104712803D+00
    """
    return float(
        value.replace("D", "E").replace("d", "e")
    )


def parse_cp_prop_file(cp_prop_path):
    """
    Parse critical-point records from a Multiwfn CPprop.txt file.

    Returns one dictionary per critical point. The fields needed for
    the empirical hydrogen-bond energy estimates are:

      - cp_number
      - cp_type
      - connected atoms
      - electron density at the CP

    Other useful QTAIM properties are retained when present.
    """
    cp_prop_path = os.path.abspath(
        os.path.expanduser(cp_prop_path)
    )

    if not os.path.isfile(cp_prop_path):
        raise FileNotFoundError(
            f"Multiwfn CP property file not found: {cp_prop_path}"
        )

    with open(
        cp_prop_path,
        "r",
        encoding="utf-8",
        errors="replace",
    ) as file_handle:
        text = file_handle.read()

    # Each record begins with:
    #
    # ----------------   CP    94,     Type (3,-1)   ----------------
    #
    header_pattern = re.compile(
        r"\bCP\s+(\d+)\s*,\s*"
        r"Type\s*\(\s*([+-]?\d+)\s*,\s*([+-]?\d+)\s*\)",
        flags=re.IGNORECASE,
    )

    header_matches = list(
        header_pattern.finditer(text)
    )

    if not header_matches:
        raise RuntimeError(
            "No critical-point records were found in "
            f"{cp_prop_path}. The CPprop.txt format may differ "
            "from the expected Multiwfn output."
        )

    records = []

    for match_index, header_match in enumerate(
        header_matches
    ):
        block_start = header_match.start()

        if match_index + 1 < len(header_matches):
            block_end = header_matches[
                match_index + 1
            ].start()
        else:
            block_end = len(text)

        block = text[block_start:block_end]

        cp_number = int(
            header_match.group(1)
        )

        cp_rank = int(
            header_match.group(2)
        )

        cp_signature = int(
            header_match.group(3)
        )

        cp_type = (
            f"({cp_rank},{cp_signature:+d})"
        )

        record = {
            "cp_number": cp_number,
            "cp_type": cp_type,
            "cp_rank": cp_rank,
            "cp_signature": cp_signature,
            "atom1_index": None,
            "atom1_element": None,
            "atom2_index": None,
            "atom2_element": None,
            "connected_atoms": None,
            "x_angstrom": None,
            "y_angstrom": None,
            "z_angstrom": None,
            "rho_au": None,
            "laplacian_rho_au": None,
            "lagrangian_G_au": None,
            "potential_V_au": None,
            "energy_density_H_au": None,
            "ellipticity": None,
        }

        # Example:
        # Connected atoms:    18(N )   --    41(H )
        connected_match = re.search(
            r"Connected atoms:\s*"
            r"(\d+)\s*\(\s*([A-Za-z]{1,3})\s*\)"
            r"\s*--\s*"
            r"(\d+)\s*\(\s*([A-Za-z]{1,3})\s*\)",
            block,
            flags=re.IGNORECASE,
        )

        if connected_match:
            atom1_index = int(
                connected_match.group(1)
            )

            atom1_element = (
                connected_match.group(2)
                .strip()
                .title()
            )

            atom2_index = int(
                connected_match.group(3)
            )

            atom2_element = (
                connected_match.group(4)
                .strip()
                .title()
            )

            record.update(
                {
                    "atom1_index": atom1_index,
                    "atom1_element": atom1_element,
                    "atom2_index": atom2_index,
                    "atom2_element": atom2_element,
                    "connected_atoms": (
                        f"{atom1_index}({atom1_element})"
                        f"--"
                        f"{atom2_index}({atom2_element})"
                    ),
                }
            )

        position_match = re.search(
            rf"Position \(Angstrom\):\s*"
            rf"({_FLOAT_PATTERN})\s+"
            rf"({_FLOAT_PATTERN})\s+"
            rf"({_FLOAT_PATTERN})",
            block,
            flags=re.IGNORECASE,
        )

        if position_match:
            record["x_angstrom"] = (
                _parse_multiwfn_float(
                    position_match.group(1)
                )
            )

            record["y_angstrom"] = (
                _parse_multiwfn_float(
                    position_match.group(2)
                )
            )

            record["z_angstrom"] = (
                _parse_multiwfn_float(
                    position_match.group(3)
                )
            )

        property_patterns = {
            "rho_au": (
                rf"Density of all electrons:\s*"
                rf"({_FLOAT_PATTERN})"
            ),
            "lagrangian_G_au": (
                rf"Lagrangian kinetic energy G\(r\):\s*"
                rf"({_FLOAT_PATTERN})"
            ),
            "potential_V_au": (
                rf"Potential energy density V\(r\):\s*"
                rf"({_FLOAT_PATTERN})"
            ),
            "energy_density_H_au": (
                rf"Energy density E\(r\) or H\(r\):\s*"
                rf"({_FLOAT_PATTERN})"
            ),
            "laplacian_rho_au": (
                rf"Laplacian of electron density:\s*"
                rf"({_FLOAT_PATTERN})"
            ),
            "ellipticity": (
                rf"Ellipticity of electron density:\s*"
                rf"({_FLOAT_PATTERN})"
            ),
        }

        for property_name, pattern in property_patterns.items():
            property_match = re.search(
                pattern,
                block,
                flags=re.IGNORECASE,
            )

            if property_match:
                record[property_name] = (
                    _parse_multiwfn_float(
                        property_match.group(1)
                    )
                )

        records.append(record)

    return records


def write_bcp_hbond_energy_csv(
    cp_prop_path,
    output_path=None,
):
    """
    Parse all bond critical points, type (3,-1), from CPprop.txt and
    estimate H-bond binding energies using both empirical equations
    reported by Emamian et al., J. Comput. Chem. 2019,
    DOI: 10.1002/jcc.26068.

    Neutral-complex equation:
        BE = -223.08 * rho_BCP + 0.7423

    Charged-complex equation:
        BE = -332.34 * rho_BCP - 1.0661

    Energies are in kcal/mol and rho_BCP is in atomic units.

    The equations are evaluated for every BCP, but the resulting
    values should only be interpreted as H-bond binding energies
    after the user identifies that BCP as an actual hydrogen-bond
    interaction.
    """
    cp_prop_path = os.path.abspath(
        os.path.expanduser(cp_prop_path)
    )

    if output_path is None:
        output_path = os.path.join(
            os.path.dirname(cp_prop_path),
            "qtaim_bcp_hbond_energies.csv",
        )

    output_path = os.path.abspath(
        os.path.expanduser(output_path)
    )

    cp_records = parse_cp_prop_file(
        cp_prop_path
    )

    bcp_records = []

    for record in cp_records:
        # Bond critical point:
        # rank = 3, signature = -1
        if (
            record["cp_rank"] != 3
            or record["cp_signature"] != -1
        ):
            continue

        rho_bcp = record.get("rho_au")

        if rho_bcp is None:
            logger.warning(
                "Skipping H-bond energy estimates for "
                f"CP {record['cp_number']}: "
                "electron density was not found."
            )

            neutral_energy = None
            charged_energy = None
        else:
            neutral_energy = (
                -223.08 * rho_bcp
                + 0.7423
            )

            charged_energy = (
                -332.34 * rho_bcp
                - 1.0661
            )

        output_record = dict(record)

        output_record.update(
            {
                "connection_type": _classify_bcp_connection(
                    record
                ),
                "hbond_energy_neutral_kcal_mol": (
                    neutral_energy
                ),
                "hbond_energy_charged_kcal_mol": (
                    charged_energy
                ),
                "energy_model_doi": (
                    "10.1002/jcc.26068"
                ),
                # "interpretation_note": (
                #     "Empirical H-bond estimate; "
                #     "validate that this BCP represents "
                #     "a hydrogen bond before interpretation."
                # ),
            }
        )

        bcp_records.append(
            output_record
        )

    if not bcp_records:
        raise RuntimeError(
            "No bond critical points of type (3,-1) were found "
            f"in: {cp_prop_path}"
        )

    fieldnames = [
        "cp_number",
        "cp_type",
        "connected_atoms",
        "atom1_index",
        "atom1_element",
        "atom2_index",
        "atom2_element",
        "x_angstrom",
        "y_angstrom",
        "z_angstrom",
        "rho_au",
        "laplacian_rho_au",
        "lagrangian_G_au",
        "potential_V_au",
        "energy_density_H_au",
        "ellipticity",
        "hbond_energy_neutral_kcal_mol",
        "hbond_energy_charged_kcal_mol",
        "energy_model_doi",
        "interpretation_note",
    ]

    with open(
        output_path,
        "w",
        newline="",
        encoding="utf-8",
    ) as file_handle:
        writer = csv.DictWriter(
            file_handle,
            fieldnames=fieldnames,
            extrasaction="ignore",
        )

        writer.writeheader()

        for record in bcp_records:
            writer.writerow(record)

    logger.info(
        "Wrote QTAIM BCP H-bond energy table: "
        f"{output_path} "
        f"({len(bcp_records)} bond critical points)"
    )

    return output_path

def _classify_bcp_connection(record):
    """
    Simple compositional annotation of a BCP connection.
    """
    element1 = record.get("atom1_element")
    element2 = record.get("atom2_element")

    elements = {
        element1,
        element2,
    }

    if "H" in elements:
        other = (
            element2 if element1 == "H"
            else element1
        )

        return f"H-{other}"

    if element1 and element2:
        return f"{element1}-{element2}"

    return None

def renumber_cp_pdb_residues(
    pdb_path,
    output_path=None,
):
    """
    Renumber residues in a Multiwfn critical-point PDB so that each
    HETATM record has a unique residue number.

    The residue number is set equal to the PDB atom serial number.

    Multiwfn CPs.pdb:
        HETATM    1  C   CPS A   1 ...
        HETATM    2  C   CPS A   1 ...

    Output:
        HETATM    1  C   CPS A   1 ...
        HETATM    2  C   CPS A   2 ...

    The original CPs.pdb is left unchanged.
    """
    pdb_path = os.path.abspath(pdb_path)

    if not os.path.isfile(pdb_path):
        raise FileNotFoundError(
            f"Critical-point PDB not found: {pdb_path}"
        )

    if output_path is None:
        root, ext = os.path.splitext(pdb_path)
        output_path = f"{root}_renumbered{ext}"

    output_path = os.path.abspath(output_path)

    n_atoms = 0

    with open(pdb_path, "r") as infile, \
            open(output_path, "w") as outfile:

        for line in infile:

            if line.startswith(("ATOM  ", "HETATM")):
                try:
                    # PDB atom serial occupies columns 7-11.
                    atom_serial = int(line[6:11])

                except ValueError as exc:
                    raise ValueError(
                        "Could not parse atom serial number from "
                        f"PDB line:\n{line.rstrip()}"
                    ) from exc

                # PDB residue sequence number occupies columns 23-26
                # (Python slice 22:26).
                #
                # Preserve every other character in the record.
                line = (
                    line[:22]
                    + f"{atom_serial:4d}"
                    + line[26:]
                )

                n_atoms += 1

            outfile.write(line)

    logger.info(
        f"Wrote renumbered critical-point PDB: "
        f"{output_path} "
        f"({n_atoms} critical points)"
    )

    return output_path

@register_task(
    'qtaim',
    description="Performs QTAIM analysis on .molden formatted file.",
    modifies_geometry=False,
    category='Wave function analysis'
)
def run(backend, xyz_file_or_wfn, step_config, global_config=None):
    global_output_cfg = global_config.get("output", {}) if global_config else {}
    output_dir = global_output_cfg.get("directory", "outputs/qtaim")
    overwrite = global_output_cfg.get("overwrite", False)
    os.makedirs(output_dir, exist_ok=True)

    if isinstance(xyz_file_or_wfn, str):
        base_name = os.path.splitext(os.path.basename(xyz_file_or_wfn))[0]
    else:
        base_name = step_config.get("name", "wavefunction")

    wfn_path = os.path.join(output_dir, f"{base_name}.molden")
    log_path = os.path.join(output_dir, f"{base_name}_qtaim.log")

    if os.path.exists(log_path) and not overwrite:
        logger.info(f"Skipping QTAIM - {log_path} already exists.")
        return log_path

    # Handle input wavefunction
    if hasattr(xyz_file_or_wfn, 'molecule'):
        logger.debug("Received wavefunction object directly, writing to file.")
        write_wfn_file(xyz_file_or_wfn, wfn_path, os.path.basename(wfn_path))
    elif (
        isinstance(xyz_file_or_wfn, str)
        and xyz_file_or_wfn.endswith(
            (".wfn", ".wfx", ".molden", ".molden.input")
        )
    ):
        logger.debug(
            f"Using provided wavefunction file: {xyz_file_or_wfn}"
        )
        wfn_path = xyz_file_or_wfn
    else:
        raise ValueError("QTAIM task requires a .wfn or .molden file or wavefunction object.")

    # Prepare Multiwfn script as a string
    script = "\n".join([
        "2",    # Topology analysis
        "2",    # Search CPs from nuclear positions
        "3",    # Search CPs from midpoint of atomic pairs
        "4",    # Search CPs from triangle center of three atoms
        "5",    # Search CPs from pyramid center of four atoms
        "8",    # Generate paths connecting (3,-3) and (3,-1) CPs
        "-4",   # Modify/export CPs
        "6",    # Export CPs as CPs.pdb
        "0",    # Return
        "-5",   # Modify/export paths
        "6",    # Export paths as paths.pdb
        "0",    # Return
        "7",    # Show real space values at CPs
        "0",    # Print all to CPProp.txt
        "-10",  # Return to main menu
        "q"     # Quit
    ]) + "\n"

    logger.info(f"Running Multiwfn on: {wfn_path}")
    
    backend.run_multiwfn(
        input_file=wfn_path,
        output_dir=output_dir,
        ncpu=step_config.get("ncpu", 1),
        log_path=log_path,
        script_input=script
    )


    # -------------------------------------------------------------
    # Parse BCP properties and estimate H-bond energies
    # -------------------------------------------------------------

    hbond_config = step_config.get(
        "hbond_energy",
        {},
    )

    hbond_enabled = hbond_config.get(
        "enabled",
        True,
    )

    hbond_output_name = hbond_config.get(
        "output",
        "qtaim_bcp_hbond_energies.csv",
    )

    cp_prop_path = os.path.join(
        output_dir,
        "CPprop.txt",
    )

    bcp_energy_csv = None

    if hbond_enabled:
        if os.path.isfile(cp_prop_path):
            bcp_energy_csv = write_bcp_hbond_energy_csv(
                cp_prop_path=cp_prop_path,
                output_path=os.path.join(
                    output_dir,
                    hbond_output_name,
                ),
            )
        else:
            logger.warning(
                "H-bond energy analysis was requested, "
                "but CPprop.txt was not found at: "
                f"{cp_prop_path}"
            )

    cp_prop_path = os.path.join(
        output_dir,
        "CPprop.txt",
    )

    bcp_energy_csv = None

    if os.path.isfile(cp_prop_path):
        bcp_energy_csv = write_bcp_hbond_energy_csv(
            cp_prop_path=cp_prop_path,
            output_path=os.path.join(
                output_dir,
                "qtaim_bcp_hbond_energies.csv",
            ),
        )
    else:
        logger.warning(
            "Multiwfn completed but CPprop.txt was not found at: "
            f"{cp_prop_path}"
        )    

    # -------------------------------------------------------------
    # Post-process Multiwfn critical-point PDB for PyMOL
    # -------------------------------------------------------------

    cp_pdb_path = os.path.join(
        output_dir,
        "CPs.pdb"
    )

    cp_pdb_renumbered = None

    if os.path.isfile(cp_pdb_path):
        cp_pdb_renumbered = renumber_cp_pdb_residues(
            cp_pdb_path
        )
    else:
        logger.warning(
            "Multiwfn completed but CPs.pdb was not found at: "
            f"{cp_pdb_path}"
        )

    return {
        "wfn_file": wfn_path,
        "log": log_path,
        "cp_pdb": (
            cp_pdb_path
            if os.path.isfile(cp_pdb_path)
            else None
        ),
        "cp_pdb_renumbered": cp_pdb_renumbered,
        "cp_properties": (
            cp_prop_path
            if os.path.isfile(cp_prop_path)
            else None
        ),
        "bcp_hbond_energy_csv": bcp_energy_csv,
    }
