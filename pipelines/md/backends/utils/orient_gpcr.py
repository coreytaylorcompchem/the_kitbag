import os
import tempfile

import requests
import numpy as np
from Bio.PDB import PDBParser, PDBIO, Superimposer
from Bio.PDB.cealign import CEAligner

from copy import deepcopy

from pipeline.logger import setup_logger

from backends.utils.transforms import compute_rigid_transform

logger = setup_logger(__name__, debug_mode=False, simple_format=True)

## NONE OF THIS SEEMS TO BE NEEDED ANY MORE SINCE WE'RE NO LONGER USING DSSP
# # Simple Kyte–Doolittle hydrophobicity scale - for orientation
# HYDROPHOBICITY = {
#     "ILE": 4.5, "VAL": 4.2, "LEU": 3.8, "PHE": 2.8, "CYS": 2.5,
#     "MET": 1.9, "ALA": 1.8, "GLY": -0.4, "THR": -0.7, "SER": -0.8,
#     "TRP": -0.9, "TYR": -1.3, "PRO": -1.6, "HIS": -3.2,
#     "GLU": -3.5, "GLN": -3.5, "ASP": -3.5, "ASN": -3.5, "LYS": -3.9, "ARG": -4.5
# }

# def helix_hydrophobicity(helix_residues):
#     """Simple hydrophobicity score to find alpha helices
#     """
#     scores = [HYDROPHOBICITY.get(res.resname, 0.0) for res in helix_residues]
#     return np.mean(scores) if scores else 0.0

# def compute_helix_axis(residues):
#     """Compute axis of a helix via PCA of Cα coordinates."""
#     coords = np.array([atom.coord for res in residues for atom in res if atom.name == "CA"])
#     if coords.shape[0] < 2:
#         return np.array([0, 0, 1])
#     coords -= coords.mean(axis=0)
#     _, _, vh = np.linalg.svd(coords)
#     return vh[0]

# def compute_bundle_axis(helices):
#     axes = [compute_helix_axis(h) for h in helices if h]
#     if not axes:
#         return np.array([0, 0, 1])
#     avg_axis = np.mean(axes, axis=0)
#     return avg_axis / np.linalg.norm(avg_axis)

# def align_to_z(coords, axis):
#     """Rotate coordinates so that 'axis' aligns with Z = (0,0,1).
#     This is a necessary condition for OpenMMs addMembrane() module (coords will fall to nan otherwise).
#     """
#     z = np.array([0, 0, 1])
#     axis = axis / np.linalg.norm(axis)
#     v = np.cross(axis, z)
#     c = np.dot(axis, z)
#     if np.linalg.norm(v) < 1e-6:
#         return coords
#     vx = np.array([[0, -v[2], v[1]],
#                    [v[2], 0, -v[0]],
#                    [-v[1], v[0], 0]])
#     rot = np.eye(3) + vx + vx @ vx * (1 / (1 + c))
#     return np.dot(coords, rot.T)

# def detect_helices_fallback(structure, window_size=6, elongation_ratio=2.0):
#     """Fallback helix detection using sliding window PCA along backbone."""
#     helices = []
#     residues = [res for res in structure.get_residues()]
#     for i in range(len(residues) - window_size + 1):
#         window = residues[i:i+window_size]
#         ca_coords = np.array([atom.coord for res in window for atom in res if atom.name == "CA"])
#         if ca_coords.shape[0] < 2:
#             continue
#         coords_centered = ca_coords - ca_coords.mean(axis=0)
#         _, s, _ = np.linalg.svd(coords_centered)
#         if s[0] / max(s[1], 1e-6) > elongation_ratio:
#             helices.append(window)
#     return helices

def fetch_opm_pdb(opm_id, output_path):
    url = f"https://opm-assets.storage.googleapis.com/pdb/{opm_id.lower()}.pdb"
    r = requests.get(url)
    if r.status_code != 200:
        raise RuntimeError(f"Failed to download OPM structure {opm_id}")
    with open(output_path, "w") as f:
        f.write(r.text)
    return output_path

# def get_opm_membrane_boundaries(structure):
#     """
#     Extract membrane boundary planes from an OPM PDB structure.

#     OPM structures contain dummy atoms defining the extracellular
#     and intracellular membrane boundaries.

#     Returns
#     -------
#     lower_z : float
#         Lower membrane boundary in Angstrom.
#     upper_z : float
#         Upper membrane boundary in Angstrom.
#     midplane_z : float
#         Membrane midplane in Angstrom.
#     """

#     dummy_z = []

#     for atom in structure.get_atoms():
#         residue = atom.get_parent()

#         if residue.resname.strip().upper() == "DUM":
#             dummy_z.append(atom.coord[2])

#     if not dummy_z:
#         raise RuntimeError(
#             "No DUM membrane-boundary atoms found in OPM structure"
#         )

#     dummy_z = np.asarray(dummy_z, dtype=float)

#     lower = dummy_z[dummy_z < 0]
#     upper = dummy_z[dummy_z > 0]

#     if len(lower) == 0 or len(upper) == 0:
#         raise RuntimeError(
#             "Could not identify both OPM membrane boundary planes"
#         )

#     lower_z = float(np.median(lower))
#     upper_z = float(np.median(upper))
#     midplane_z = 0.5 * (lower_z + upper_z)

#     logger.info(
#         f"OPM membrane boundaries: "
#         f"{lower_z:.2f} to {upper_z:.2f} A "
#         f"(midplane={midplane_z:.2f} A, "
#         f"thickness={upper_z - lower_z:.2f} A)"
#     )

#     return lower_z, upper_z, midplane_z

def align_to_opm_reference(
    pdb_path,
    output_path,
    opm_pdb,
    target_chain,
    opm_align_chain=None,
    ligand_resnames=None,
    z_offset=0.0,
):

    # Resolve OPM reference
    if os.path.isfile(opm_pdb):
        ref_path = opm_pdb
    else:
        tmp_dir = tempfile.gettempdir()
        ref_path = os.path.join(tmp_dir, f"{opm_pdb.lower()}_opm.pdb")

        if not os.path.exists(ref_path):
            logger.info(f"Downloading OPM structure: {opm_pdb}")
            fetch_opm_pdb(opm_pdb, ref_path)
        else:
            logger.debug(f"Using cached OPM structure: {ref_path}")

    parser = PDBParser(QUIET=True)

    mobile = parser.get_structure("mobile", pdb_path)
    ref = parser.get_structure("ref", ref_path)

    # opm_lower_z, opm_upper_z, opm_midplane_z = (
    #     get_opm_membrane_boundaries(ref)
    # )

    # Default to same chain if not specified
    if opm_align_chain is None:
        opm_align_chain = target_chain

    # Get CA atoms for target GPCR chain 
    mob_atoms = [
        a for a in mobile.get_atoms()
        if a.get_parent().get_parent().id == target_chain and a.name == "CA"
    ]

    ref_atoms = [
        a for a in ref.get_atoms()
        if a.get_parent().get_parent().id == opm_align_chain
        and a.name == "CA"
    ]

    # # Determine how the reference receptor is positioned relative
    # # to the OPM membrane midplane.
    # ref_ca_coords = np.array([
    #     a.coord for a in ref_atoms
    # ])

    # ref_center_z = float(np.median(ref_ca_coords[:, 2]))

    # ref_offset_from_membrane = (
    #     ref_center_z - opm_midplane_z
    # )

    # logger.info(
    #     f"OPM reference receptor Z centre: "
    #     f"{ref_center_z:.2f} A"
    # )

    # logger.info(
    #     f"OPM reference receptor offset from membrane midplane: "
    #     f"{ref_offset_from_membrane:+.2f} A"
    # )

    # if len(mob_atoms) < 10 or len(ref_atoms) < 10:
    #     raise RuntimeError("Not enough CA atoms for stable alignment")

    if len(mob_atoms) < 10 or len(ref_atoms) < 10:
        raise RuntimeError("Not enough CA atoms for stable alignment")

    # The downloaded OPM structure is already positioned in the
    # OPM membrane coordinate frame, with the membrane centred
    # around Z = 0.
    #
    # Use the median receptor CA position to capture the vertical
    # placement of the OPM reference while reducing sensitivity
    # to long loops and termini.
    ref_ca_coords = np.array([
        a.coord for a in ref_atoms
    ])

    ref_center_z = float(
        np.median(ref_ca_coords[:, 2])
    )

    logger.info(
        f"OPM reference receptor median Z: "
        f"{ref_center_z:.2f} A"
    )    

    # ---------------------------------------------------------
    # Structural alignment to OPM reference
    # ---------------------------------------------------------
    #
    # Use combinatorial extension (CE) to align the GPCR
    # structure onto the OPM-oriented reference receptor.
    #
    # Unlike PCA, this uses structural correspondence rather
    # than assuming a principal component is the membrane axis.
    #
    # The transformation is subsequently applied to the entire
    # mobile complex, preserving the GPCR-VHH interface.
    # ---------------------------------------------------------

    logger.info(
        "Performing structural alignment to OPM reference"
    )

    mobile_chain = mobile[0][target_chain]
    reference_chain = ref[0][opm_align_chain]

    # Create temporary structures containing only the GPCR chains.
    # CEAligner requires a Structure or Model, not a Chain.

    from Bio.PDB import Structure, Model

    mobile_structure = Structure.Structure("mobile_gpcr")
    mobile_model = Model.Model(0)
    mobile_structure.add(mobile_model)
    mobile_model.add(deepcopy(mobile_chain))

    reference_structure = Structure.Structure("reference_gpcr")
    reference_model = Model.Model(0)
    reference_structure.add(reference_model)
    reference_model.add(deepcopy(reference_chain))

    # Align the GPCR structures
    aligner = CEAligner()

    aligner.set_reference(reference_structure)

    aligner.align(
        mobile_structure,
        transform=True
    )

    # Retrieve the aligned GPCR chain for transformation recovery
    mobile_chain_copy = mobile_structure[0][target_chain]

    logger.info(
        f"CE structural alignment RMSD: "
        f"{aligner.rms:.2f} A"
    )

    # Recover the rigid-body transformation by comparing
    # the original GPCR coordinates with the CE-aligned copy.
    #
    # The two chains have identical atom ordering because
    # one is a deep copy of the other.

    original_atoms = list(mobile_chain.get_atoms())
    aligned_atoms = list(mobile_chain_copy.get_atoms())

    if len(original_atoms) != len(aligned_atoms):
        raise RuntimeError(
            "Atom count mismatch after CE alignment"
        )

    # Use CA atoms to recover the transformation.
    original_ca = [
        atom for atom in original_atoms
        if atom.name == "CA"
    ]

    aligned_ca = [
        atom for atom in aligned_atoms
        if atom.name == "CA"
    ]

    if len(original_ca) != len(aligned_ca):
        raise RuntimeError(
            "CA atom count mismatch after CE alignment"
        )

    if len(original_ca) < 10:
        raise RuntimeError(
            "Insufficient CA atoms for rigid transformation"
        )

    sup = Superimposer()

    # Fixed coordinates are the CE-aligned copy.
    # Moving coordinates are the original GPCR.
    sup.set_atoms(
        aligned_ca,
        original_ca
    )

    rotation, translation = sup.rotran

    logger.info(
        f"Rigid transformation recovery RMSD: "
        f"{sup.rms:.6f} A"
    )

    if sup.rms > 0.01:
        raise RuntimeError(
            "Failed to recover CE rigid transformation"
        )

    # Apply the SAME transformation to every atom.
    #
    # This includes:
    # - GPCR
    # - VHH
    # - Any bound ligand
    #
    # Bio.PDB uses row-vector coordinates:
    # new_coord = old_coord @ rotation + translation

    for atom in mobile.get_atoms():
        atom.coord = (
            atom.coord @ rotation + translation
        )

    logger.info(
        "Applied OPM structural alignment to entire complex"
    )

    gpcr_ca = np.array([
        a.coord for a in mobile.get_atoms()
        if (
            a.name == "CA"
            and a.get_parent().get_parent().id == target_chain
        )
    ])

    target_center_z = float(
        np.median(gpcr_ca[:, 2])
    )

    target_z_shift = (
        ref_center_z
        - target_center_z
        + z_offset
    )

    logger.info(
        f"Applying OPM-derived Z translation: "
        f"{target_z_shift:+.2f} A "
        f"(manual offset={z_offset:+.2f} A)"
    )

    logger.info(
        f"Applying OPM-derived Z translation: "
        f"{target_z_shift:+.2f} A"
    )

    # Apply the same translation to the entire complex so that
    # GPCR, VHH and any bound ligand remain rigidly associated.
    for atom in mobile.get_atoms():
        atom.coord[2] += target_z_shift

    # Verify final placement
    gpcr_ca_final = np.array([
        a.coord for a in mobile.get_atoms()
        if (
            a.name == "CA"
            and a.get_parent().get_parent().id == target_chain
        )
    ])

    final_center_z = float(
        np.median(gpcr_ca_final[:, 2])
    )

    expected_center_z = ref_center_z + z_offset

    logger.info(
        f"Expected final receptor median Z: "
        f"{expected_center_z:.2f} Å"
    )

    logger.info(
        f"Actual final receptor median Z: "
        f"{final_center_z:.2f} Å"
    )

    if not np.isclose(
        final_center_z,
        expected_center_z,
        atol=0.01
    ):
        raise RuntimeError(
            "OPM Z-offset was not applied correctly"
        )


    logger.info(
        f"Final target receptor median Z: "
        f"{final_center_z:.2f} A"
    )

    logger.info(
        f"OPM reference receptor median Z: "
        f"{ref_center_z:.2f} A"
    )    

    # Safety check 
    coords = np.array([a.coord for a in mobile.get_atoms()])
    if not np.isfinite(coords).all():
        raise RuntimeError("NaNs detected after OPM alignment")

    if np.max(np.linalg.norm(coords, axis=1)) > 1e4:
        raise RuntimeError("Structure exploded after alignment")

    io = PDBIO()
    io.set_structure(mobile)
    io.save(output_path)

    return output_path

## CODE TO ALIGN WITHOUT OPM - TO BE DEPRECATED

def orient_gpcr_with_ligand(pdb_path, output_path, ligand_resnames=None, center_z=True):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("prot", pdb_path)

    # CA atoms
    protein_atoms = [a for a in structure.get_atoms() if a.get_parent().get_id()[0] == " " and a.name=="CA"]
    coords_protein = np.array([a.coord for a in protein_atoms])

    # PCA : protein principal axis
    coords_centered = coords_protein - coords_protein.mean(axis=0)
    _, _, vh = np.linalg.svd(coords_centered)
    axis = vh[0]
    if coords_protein[:,2].mean() < 0:
        axis = -axis  # point "up"

    # Rotation matrix to align axis with Z
    z_axis = np.array([0,0,1])
    v = np.cross(axis, z_axis)
    s = np.linalg.norm(v)
    if s < 1e-6:
        R = np.eye(3)
    else:
        c = np.dot(axis, z_axis)
        vx = np.array([[0, -v[2], v[1]],
                       [v[2], 0, -v[0]],
                       [-v[1], v[0], 0]])
        R = np.eye(3) + vx + np.dot(vx, vx) * ((1-c)/(s**2))

    # COM of entire complex (protein + ligand)
    if ligand_resnames:
        complex_atoms = [a for a in structure.get_atoms() if (a.get_parent().get_id()[0] == " " or a.get_parent().resname in ligand_resnames)]
    else:
        complex_atoms = [a for a in structure.get_atoms() if a.get_parent().get_id()[0] == " "]
    com = np.mean([a.coord for a in complex_atoms], axis=0)

    # Rotate all atoms around COM
    for atom in complex_atoms:
        atom.coord = np.dot(R, atom.coord - com) + com

    if center_z:
        # Center TM bundle midplane at Z=0 using protein CA atoms
        ca_coords = np.array([a.coord for a in protein_atoms])
        z_mid = (ca_coords[:,2].max() + ca_coords[:,2].min()) / 2
        for atom in complex_atoms:
            atom.coord[2] -= z_mid

    io = PDBIO()
    io.set_structure(structure)
    io.save(output_path)

    ligand_atoms_debug = [
        a for a in structure.get_atoms()
        if a.get_parent().resname in (ligand_resnames or [])
    ]
    
    logger.debug(f"Ligand atoms seen by orienter: {len(ligand_atoms_debug)}")

    return output_path