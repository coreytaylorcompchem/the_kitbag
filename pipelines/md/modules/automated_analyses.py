import os
import warnings
import json
import h5py
import re
import requests

import subprocess
import parmed as pmd

import networkx as nx

from tqdm import tqdm
import numpy as np
import pandas as pd

from collections import Counter

from typing import List, Optional, Dict, Any

import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from rdkit import Chem

from deeptime.decomposition import TICA
from deeptime.clustering import KMeans
from deeptime.markov.msm import MaximumLikelihoodMSM
from deeptime.markov import TransitionCountEstimator

from modules.utils.mda_utils import _bit_to_color_value, _get_inv_color_mapper, _get_color_mapper
from modules.utils.component_detection import ComponentDetector

import prolif as plf
from prolif.plotting.utils import separated_interaction_colors

# suppress MDA warnings.

warnings.filterwarnings("ignore", category=UserWarning, module="MDAnalysis")
warnings.filterwarnings("ignore", category=DeprecationWarning, module="MDAnalysis")

import MDAnalysis as mda
from MDAnalysis.analysis import rms, align
from MDAnalysis.lib.distances import distance_array, calc_dihedrals
from MDAnalysis.lib.mdamath import make_whole
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis as HBA
from MDAnalysis.transformations import unwrap, center_in_box, wrap
from MDAnalysis.analysis.rms import rmsd

from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1

from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import IncrementalPCA, PCA
from sklearn.manifold import TSNE
from sklearn.cluster import DBSCAN, AgglomerativeClustering

from scipy.spatial import cKDTree

from node2vec import Node2Vec
import community as community_louvain

from pipeline.task_registry import register_task
from pipeline.logger import setup_logger

logger = setup_logger(__name__, debug_mode=False, simple_format=True)


@register_task(
    "solvent_hbonds",
    category="Post-proc; graph analyses",
    description="Compute direct and water-mediated hbonds with ligand."
)
class HydrogenBondAnalysisTask:
    """
    Task to calculate both direct and water-mediated hydrogen bonds
    between binding site and ligand, then plot summary results.
    """

    def __init__(self,
                 topology: str,
                 trajectory: str,
                 binding_site_resids: Optional[List[int]] = None,
                 ligand_resname: str = "LIG",
                 water_resname: str = "HOH",
                 top_n: int = 20,
                 start: int = 0,
                 stop: int = -1,
                 step: int = 1,
                 binding_site_cutoff: float = 5.0,
                 output_dir: str = "output",
                 context: Optional[Dict[str, Any]] = None
                 ):
        self.topology = topology
        self.trajectory = trajectory
        self.binding_site_resids = binding_site_resids
        self.ligand_resname = ligand_resname
        self.water_resname = water_resname
        self.start = start
        self.stop = stop
        self.step = step
        self.binding_site_cutoff = binding_site_cutoff
        self.output_dir = output_dir
        self.context = context or {}
        self.top_n = top_n

        self.u = mda.Universe(self.topology, self.trajectory)

        # Automatically detect binding site if not provided
        if not self.binding_site_resids:
            self.u.trajectory[0]
            sel = self.u.select_atoms(f"protein and around {self.binding_site_cutoff} resname {self.ligand_resname}")
            self.binding_site_resids = list(sel.resids)
            logger.info(f"Detected {len(self.binding_site_resids)} binding site residues.")

        self.direct_paths = []
        self.water_paths = []
        self.detector = ComponentDetector(
            self.u,
            ligand_resname=self.ligand_resname if hasattr(self, "ligand_resname") else "UNK"
        )

        self.components = self.context.get("components")

        if self.components is None:
            self.components = self.detector.detect()
            self.context["components"] = self.components

    def _compute_hbonds(self, water_mediated: bool = False):
        paths = []
        binding_site_atoms = self.u.select_atoms(
            "protein and resid " + " ".join(str(r) for r in self.binding_site_resids)
        )

        for ts in tqdm(self.u.trajectory[self.start:self.stop:self.step],
                            desc="Direct HBonds" if not water_mediated else "Water-mediated HBonds"):
            if water_mediated:
                donors_sel = f"prop mass > 13 and resname {self.ligand_resname} " \
                             f"or (prop mass > 13 and resname {self.water_resname} and around 10 resname {self.ligand_resname}) " \
                             f"or (prop mass > 13 and protein and index {' '.join(map(str, binding_site_atoms.indices))})"
                hydrogens_sel = f"prop mass < 2 and resname {self.ligand_resname} " \
                                f"or (prop mass < 2 and resname {self.water_resname} and around 10 resname {self.ligand_resname}) " \
                                f"or (prop mass < 2 and protein and index {' '.join(map(str, binding_site_atoms.indices))})"
                acceptors_sel = donors_sel
                between = [f"protein or resname {self.ligand_resname}", f"resname {self.water_resname}"]
                path_length = 3
            else:
                donors_sel = f"prop mass > 13 and resname {self.ligand_resname} " \
                             f"or (prop mass > 13 and protein and index {' '.join(map(str, binding_site_atoms.indices))})"
                hydrogens_sel = f"prop mass < 2 and resname {self.ligand_resname} " \
                                f"or (prop mass < 2 and protein and index {' '.join(map(str, binding_site_atoms.indices))})"
                acceptors_sel = donors_sel
                between = ["protein", f"resname {self.ligand_resname}"]
                path_length = 2

            hba = HBA(
                universe=self.u,
                donors_sel=donors_sel,
                hydrogens_sel=hydrogens_sel,
                acceptors_sel=acceptors_sel,
                between=between,
                d_h_cutoff=1.2,
                d_h_a_angle_cutoff=120,
                d_a_cutoff=3.0
            )

            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore",
                    message=r"No hydrogen bonds were found given angle of",
                    category=UserWarning,
                    module="MDAnalysis.analysis.hydrogenbonds.hbond_analysis"
                )
            hba.run(start=ts.frame, stop=ts.frame + 1)
            unique_hbs = [list(i) for i in hba.hbonds[:, 1:-2] if i[0] != i[1]]

            G = nx.Graph()
            for edge in unique_hbs:
                donor = f"{self.u.atoms[int(edge[0])].resname}{self.u.atoms[int(edge[0])].resid}"
                acceptor = f"{self.u.atoms[int(edge[2])].resname}{self.u.atoms[int(edge[2])].resid}"
                if self.u.atoms[int(edge[0])].resname != self.water_resname:
                    donor += f": {self.u.atoms[int(edge[0])].name}"
                if self.u.atoms[int(edge[2])].resname != self.water_resname:
                    acceptor += f": {self.u.atoms[int(edge[2])].name}"
                G.add_edge(donor, acceptor)

            sources = [n for n in G.nodes if self.ligand_resname not in n and self.water_resname not in n]
            targets = [n for n in G.nodes if self.ligand_resname in n]

            for target in targets:
                if G.has_node(target):
                    for s in sources:
                        if nx.has_path(G, source=s, target=target):
                            paths_iter = nx.all_shortest_paths(G, source=s, target=target)
                            for p in paths_iter:
                                if len(p) == path_length:
                                    paths.append([list(p), ts.frame])
        return paths

    def _plot_summary(self, results):
        """Generate and save summary plot of water-mediated HBond probabilities."""
        if not results["water_mediated"]:
            logger.warning("No water-mediated hbonds found — skipping plot.")
            return None

        logger.info(f"Number of water-mediated paths: {len(results['water_mediated'])}")

        df = pd.DataFrame({
            "path": [" -- ".join(p[0]) for p in results["water_mediated"]],
            "frame": [p[1] for p in results["water_mediated"]],
        })

        frame_count = len(self.u.trajectory[self.start:self.stop:self.step])
        counts = df["path"].value_counts(normalize=True) * 100
        df_plot = counts.reset_index()
        df_plot.columns = ["Water bridge", "Probability (%)"]

        df_plot = df_plot.head(self.top_n)

        # Plot water-mediated interactions

        sns.set(style="whitegrid", context="talk")
        plt.figure(figsize=(8, max(4, len(df_plot) * 0.3)))
        sns.barplot(data=df_plot, y="Water bridge", x="Probability (%)", color="#5DADE2")
        plt.title("Water-mediated Hydrogen Bonds")
        plt.xlabel("Occurrence probability (%)")
        plt.ylabel("Residue ↔ Ligand Water Bridge")
        plt.tight_layout()

        out_plot = os.path.join(self.output_dir, "solvent_hbond_summary.png")
        plt.savefig(out_plot, bbox_inches="tight", dpi=300)
        plt.close()
        logger.info(f"Saved solvent hydrogen bond summary plot to {out_plot}")
        
        # Plot direct h-bonds
        
        if results["direct"]:
            df_direct = pd.DataFrame({
                "path": [" -- ".join(p[0]) for p in results["direct"]],
                "frame": [p[1] for p in results["direct"]],
            })
            counts = df_direct["path"].value_counts(normalize=True) * 100
            df_direct_plot = counts.reset_index()
            df_direct_plot.columns = ["Direct H-bond", "Probability (%)"]

            df_direct_plot = df_direct_plot[df_direct_plot["Probability (%)"] > 1.0]
            df_direct_plot = df_direct_plot.head(20)

            plt.figure(figsize=(8, max(4, len(df_direct_plot) * 0.3)))
            sns.barplot(data=df_direct_plot, y="Direct H-bond", x="Probability (%)", color="#58D68D")
            plt.title("Direct Hydrogen Bonds (Protein ↔ Ligand)")
            plt.xlabel("Occurrence probability (%)")
            plt.ylabel("Residue ↔ Ligand H-Bond")
            plt.tight_layout()

            out_plot_direct = os.path.join(self.output_dir, "direct_hbond_summary.png")
            plt.savefig(out_plot_direct, bbox_inches="tight", dpi=300)
            plt.close()
            logger.info(f"Saved direct hydrogen bond summary plot to {out_plot_direct}")
        else:
            logger.warning("No direct hydrogen bonds found — skipping direct plot.")

        return out_plot


    def run(self):
        logger.info("Calculating direct hydrogen bonds...")
        self.direct_paths = self._compute_hbonds(water_mediated=False)

        logger.info("Calculating water-mediated hydrogen bonds...")
        self.water_paths = self._compute_hbonds(water_mediated=True)

        results = {
            "direct": self.direct_paths,
            "water_mediated": self.water_paths,
            "binding_site_resids": self.binding_site_resids
        }

        plot_path = self._plot_summary(results)
        results["plot_file"] = plot_path

        # Dump JSON of plotted data for later use (all probs will be dumped here).

        out_json = os.path.join(self.output_dir, "solvent_hbonds.json")
        def _json_safe(obj):
            if isinstance(obj, (np.integer, np.int64, np.int32)):
                return int(obj)
            if isinstance(obj, (np.floating, np.float64, np.float32)):
                return float(obj)
            if isinstance(obj, np.ndarray):
                return obj.tolist()
            raise TypeError(f"Object of type {obj.__class__.__name__} is not JSON serializable")

        with open(out_json, "w") as f:
            json.dump(results, f, indent=2, default=_json_safe)
        logger.info(f"Saved solvent hydrogen bond data to {out_json}")

        return results

@register_task(
    "rmsd_analysis",
    category="Post-proc; traj analyses",
    description="Compute and plot RMSDs by component (protein, ligand, antibody, etc.)"
)
class RMSDAnalysisTask:
    """
    Compute RMSD for protein backbone and ligand (if present) relative to the first frame.
    """

    def __init__(self,
                 topology: str,
                 trajectory: str,
                 ligand_resname: str = "LIG",
                 analysis_components=None,
                 start: int = 0,
                 stop: int = -1,
                 step: int = 1,
                 output_dir: str = "output_rmsd",
                 context: Optional[Dict[str, Any]] = None):
        self.topology = topology
        self.trajectory = trajectory
        self.ligand_resname = ligand_resname
        self.analysis_components = analysis_components or []
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.context = context or {}

        os.makedirs(self.output_dir, exist_ok=True)
        # Show trajectory loading progress
        if isinstance(self.trajectory, list):
            logger.info(f"Preparing to load {len(self.trajectory)} trajectory files...")

            for traj_file in tqdm(self.trajectory, desc="Loading trajectories", unit="file"):
                logger.debug(f"Queued: {traj_file}")

        # Now load as usual
        self.u = mda.Universe(self.topology, self.trajectory)
        logger.debug(
            f"Available segids: {sorted(set(self.u.atoms.segids))}"
        )

        protein = self.u.select_atoms("protein")

        if len(protein) == 0:
            raise ValueError(
                "No protein atoms found while preparing RMSD transformations."
            )

        if hasattr(self.u, "bonds") and len(self.u.bonds) > 0:
            logger.info(
                "Topology contains %d bonds; enabling trajectory unwrapping.",
                len(self.u.bonds),
            )

            self.u.trajectory.add_transformations(
                unwrap(self.u.atoms),
                center_in_box(protein, wrap=True),
            )

        else:
            logger.warning(
                "Topology contains no bonds, so fragment-based unwrapping "
                "cannot be applied. Continuing with protein centering only."
            )

            self.u.trajectory.add_transformations(
                center_in_box(protein, wrap=True),
            )
        
        # Detect system type automatically
        self.detector = ComponentDetector(
            self.u,
            ligand_resname=self.ligand_resname if hasattr(self, "ligand_resname") else "UNK"
        )

        self.components = self.context.get("components")

        if self.components is None:
            self.components = self.detector.detect()
            self.context["components"] = self.components
        # Build default analysis components automatically
        if not self.analysis_components:

            receptor_chains = self.components.get("receptor_chains", [])

            if receptor_chains:
                self.analysis_components.append({
                    "name": "Receptor",
                    "chains": receptor_chains
                })

            partner_chains = self.components.get("partner_chains", [])

            if partner_chains:
                self.analysis_components.append({
                    "name": "Partner",
                    "chains": partner_chains
                })

    def _component_selection(self, chains, backbone=False):

        topology_attrs = self.u.atoms._u._topology.attrs
        attr_names = [attr.attrname for attr in topology_attrs]

        selections = []

        # Prefer chainIDs if available
        if "chainIDs" in attr_names:
            selections = [f"chainID {c}" for c in chains]

        # Fallback to segids
        elif "segids" in attr_names:
            selections = [f"segid {c}" for c in chains]

        else:
            raise ValueError(
                "Topology contains neither chainIDs nor segids."
            )

        chain_sel = " or ".join(selections)

        if backbone:
            return f"({chain_sel}) and backbone"

        return f"({chain_sel})"
    
    def run(self):

        logger.debug("Starting RMSD analysis...")

        # Use detected components
        
        system_components = self.components
        ligand = system_components["ligand"]

        protein = self.u.select_atoms("protein and backbone")

        if len(protein) == 0:
            raise ValueError("No protein atoms found in topology for RMSD calculation.")

        # Final selection strings (MDAnalysis weirdness)
        
        component_selections = {}

        for comp in self.analysis_components:

            name = comp["name"]
            chains = comp["chains"]

            component_selections[name] = {
                "selection": self._component_selection(
                    chains,
                    backbone=True
                ),
                "chains": chains
            }

        lig_sel = (
            f"resname {self.ligand_resname}"
            if system_components["has_ligand"]
            else None
        )

        # Safer alignment selection string from receptor segments

        align_selection = self._component_selection(
            self.analysis_components[0]["chains"],
            backbone=True
        )

        logger.info("Starting trajectory alignment (this may take a few minutes)...")

        # --- Reference frame (frame 0) ---
        self.u.trajectory[0]
        ref_atoms = self.u.select_atoms(align_selection)
        ref_pos = ref_atoms.positions.copy()

        # Preselect mobile atoms once
        mobile_atoms = self.u.select_atoms(align_selection)

        align_traj = self.u.trajectory[self.start:self.stop:self.step]

        n_frames = len(align_traj)

        for ts in tqdm(
            align_traj,
            total=n_frames,
            desc="Aligning trajectory",
            unit="frame"
        ):
            R, rmsd_val = align.rotation_matrix(
                mobile_atoms.positions - mobile_atoms.center_of_mass(),
                ref_pos - ref_atoms.center_of_mass()
            )

            self.u.atoms.positions = np.dot(
                self.u.atoms.positions - mobile_atoms.center_of_mass(),
                R.T
            ) + ref_atoms.center_of_mass()

        logger.info("Alignment complete.")

        # Ligand detection
        if ligand is None:
            logger.warning("No ligand detected. Skipping ligand RMSD.")

        # Reference (frame0)
        ref = mda.Universe(self.topology, self.trajectory)
        ref.trajectory[0]

        # Align reference once
        ref_atoms = {}

        for comp in self.analysis_components:

            name = comp["name"]

            sel = component_selections[name]["selection"]

            ref_atoms[name] = ref.select_atoms(sel)

        if lig_sel:
            ref_atoms["Ligand"] = ref.select_atoms(lig_sel)

        dfs = []

        # Receptor RMSD by AtomGroups
        times = []

        rmsd_data = {
            comp["name"]: []
            for comp in self.analysis_components
        }

        if lig_sel:
            rmsd_data[f"Ligand ({self.ligand_resname})"] = []

        # Frame indices
        traj = self.u.trajectory[self.start:self.stop:self.step]
        n_frames = len(traj)

        logger.info(f"Processing {n_frames} frames for RMSD...")

        for ts in tqdm(
                traj,
                desc="RMSD (all trajectories)",
                unit="frame",
                mininterval=1.0
            ):

            dt_ns = self.u.trajectory.dt / 1000.0  # ps → ns
            frame_index = len(times)
            time_ns = frame_index * dt_ns * self.step
            times.append(time_ns)

            for component in self.analysis_components:
                name = component["name"]
                sel = component_selections[name]["selection"]
                mob = self.u.select_atoms(sel)
                ref_sel = ref_atoms[name]

                val = rms.rmsd(
                    mob.positions,
                    ref_sel.positions,
                    center=True,
                    superposition=True
                )

                rmsd_data[name].append(val)

            if lig_sel:
                mob = self.u.select_atoms(lig_sel)
                ref_sel = ref_atoms["Ligand"]

                val = rms.rmsd(
                    mob.positions,
                    ref_sel.positions,
                    center=True,
                    superposition=True
                )

                rmsd_data[f"Ligand ({self.ligand_resname})"].append(val)

        # Build dataframes here
        for component_name, values in rmsd_data.items():

            if len(values) == 0:
                continue

            dfs.append(
                pd.DataFrame({
                    "Time (ns)": times,
                    "RMSD (Å)": values,
                    "Component": [component_name] * len(values)
                })
            )

        df_rmsd = pd.concat(dfs, ignore_index=True)

        # Dump plot data to JSON
        out_json = os.path.join(self.output_dir, "rmsd_data.json")
        df_rmsd.to_json(out_json, orient="records", indent=2)
        logger.info(f"Saved RMSD data to {out_json}")

        sns.set(style="whitegrid", context="talk")
        plt.figure(figsize=(8, 5))
        sns.lineplot(data=df_rmsd, x="Time (ns)", y="RMSD (Å)", hue="Component", lw=2)
        plt.title("RMSD over Time")
        plt.xlabel("Simulation Time (ns)")

        out_plot = os.path.join(self.output_dir, "rmsd_plot.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved RMSD plot to {out_plot}")

        return {"rmsd_data": out_json, "rmsd_plot": out_plot}

@register_task(
    "rmsf_analysis",
    category="Post-proc; traj analyses",
    description="Compute per-residue RMSF for protein (all atoms and Cα)."
)
class RMSFAnalysisTask:
    """
    Compute the Root Mean Square Fluctuation (RMSF) per residue for:
      - all protein atoms (averaged by residue)
      - alpha carbons (Cα only)
    
    Trajectory is aligned to the protein backbone reference before RMSF
    to remove overall rotational and translational motion.
    """

    def __init__(self,
                 topology: str,
                 trajectory: str,
                 analysis_components=None,
                 start: int = 0,
                 stop: int = -1,
                 step: int = 1,
                 output_dir: str = "output_rmsf",
                 context: Optional[Dict[str, Any]] = None):
        self.topology = topology
        self.trajectory = trajectory
        self.analysis_components = analysis_components or []
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.context = context or {}

        os.makedirs(self.output_dir, exist_ok=True)
        self.u = mda.Universe(self.topology, self.trajectory)
        
        # Detect system type automatically
        self.detector = ComponentDetector(
            self.u,
            ligand_resname=self.ligand_resname if hasattr(self, "ligand_resname") else "UNK"
        )

        self.components = self.context.get("components")

        if self.components is None:
            self.components = self.detector.detect()
            self.context["components"] = self.components

    def _component_selection(self, chains, backbone=False):

        topology_attrs = self.u.atoms._u._topology.attrs
        attr_names = [attr.attrname for attr in topology_attrs]

        selections = []

        # Prefer chainIDs if actually present in topology
        if "chainIDs" in attr_names:
            selections = [f"chainID {c}" for c in chains]

        # Fallback to segids
        elif "segids" in attr_names:
            selections = [f"segid {c}" for c in chains]

        else:
            raise ValueError(
                "Topology contains neither chainIDs nor segids."
            )

        chain_sel = " or ".join(selections)

        if backbone:
            return f"({chain_sel}) and backbone"

        return f"({chain_sel})"

    def run(self):
        logger.debug("Starting RMSF analysis...")

        comp = self.components

        protein = self.u.select_atoms("protein")
        calphas = self.u.select_atoms("protein and name CA")

        if len(protein) == 0:
            raise ValueError("No protein atoms found for RMSF calculation.")

        # Align trajectory to bb reference
        logger.debug("Preparing RMSF reference structure...")

        # Reference structure = first frame
        ref = mda.Universe(self.topology, self.trajectory)
        ref.trajectory[0]

        logger.info(
            f"Aligning trajectory for RMSF "
            f"(start={self.start}, stop={self.stop}, step={self.step})..."
        )

        align.AlignTraj(
            self.u,
            ref,
            select="protein and backbone",
            in_memory=True
        ).run(
            start=self.start,
            stop=self.stop,
            step=self.step
        )

        logger.info("RMSF alignment complete.")

        # Per-residue RMSF
        dfs = []

        # helper; compute RMSF safely
        def compute_rmsf(atomgroup, label):
            atoms = atomgroup.atoms
            rmsf_vals = rms.RMSF(atoms).run(
                start=self.start,
                stop=self.stop,
                step=self.step
            )

            if len(atoms) != len(rmsf_vals.rmsf):
                raise ValueError(
                    f"Mismatch: {len(atoms)} atoms vs {len(rmsf_vals.rmsf)} RMSF values"
                )

            df_atoms = pd.DataFrame({
                "Residue": [int(atom.resid) for atom in atoms],
                "Chain": [str(atom.segid) for atom in atoms],
                "RMSF (Å)": rmsf_vals.rmsf,
            })

            df_res = df_atoms.groupby(["Chain", "Residue"], as_index=False).mean()
            df_res["Component"] = label

            return df_res
    
        # Cα RMSF per component
        def compute_rmsf_ca(atomgroup, label):
            if atomgroup is None or len(atomgroup) == 0:
                return None
            atoms = atomgroup.select_atoms("name CA")
            if len(atoms) == 0:
                return None

            rmsf_vals = rms.RMSF(atoms).run(
                start=self.start,
                stop=self.stop,
                step=self.step
            )

            df_atoms = pd.DataFrame({
                "Residue": [int(atom.resid) for atom in atoms],
                "Chain": [str(atom.segid) for atom in atoms],
                "RMSF (Å)": rmsf_vals.rmsf,
                "Component": label
            })

            # Group only the RMSF values by Chain+Residue
            df_res = df_atoms.groupby(["Chain", "Residue"], as_index=False)[["RMSF (Å)"]].mean()
            df_res["Component"] = label  # re-add the label after aggregation

            return df_res

        for comp in self.analysis_components:

            name = comp["name"]

            sel = self._component_selection(comp["chains"])

            ag = self.u.select_atoms(sel)

            logger.debug(
                f"RMSF component '{name}' selection '{sel}' "
                f"-> {len(ag)} atoms"
            )

            df_all = compute_rmsf(
                ag,
                f"{name} (all atoms)"
            )

            if df_all is not None and not df_all.empty:
                dfs.append(df_all)

            df_ca = compute_rmsf_ca(
                ag,
                f"{name} (Cα only)"
            )

            if df_ca is not None and not df_ca.empty:
                dfs.append(df_ca)

        df_rmsf = pd.concat(dfs, ignore_index=True)

        # ============================================================
        # Combine residue indexing across chains
        # ============================================================

        df_rmsf = df_rmsf.sort_values(["Chain", "Residue"]).reset_index(drop=True)

        chain_offsets = {}
        offset = 0

        for chain in df_rmsf["Chain"].unique():
            chain_df = df_rmsf[df_rmsf["Chain"] == chain]

            chain_min = chain_df["Residue"].min()
            chain_max = chain_df["Residue"].max()

            chain_offsets[chain] = offset - chain_min + 1
            offset += (chain_max - chain_min + 1)

        df_rmsf["Residue_cont"] = (
            df_rmsf["Residue"]
            + df_rmsf["Chain"].map(chain_offsets)
        )

        logger.debug(f"Computed RMSF for {len(df_rmsf)} total entries.")

        # Save data
        out_json = os.path.join(self.output_dir, "rmsf_data.json")
        df_rmsf.to_json(out_json, orient="records", indent=2)
        logger.info(f"Saved RMSF data to {out_json}")

        # ============================================================
        # Plotting
        # ============================================================

        sns.set(style="whitegrid", context="talk")
        plt.figure(figsize=(12, 5))

        # Plot RMSF lines
        sns.lineplot(
            data=df_rmsf,
            x="Residue_cont",
            y="RMSF (Å)",
            hue="Component",
            lw=2
        )

        # Build chain:resid labels for x-axis
        df_rmsf["Label"] = df_rmsf["Chain"] + ":" + df_rmsf["Residue"].astype(str)

        # Use all protein components for ticks
        protein_components = [
            f"{comp['name']} (all atoms)"
            for comp in self.analysis_components
        ]

        df_ticks = df_rmsf[df_rmsf["Component"].isin(protein_components)]
        df_ticks = df_ticks.drop_duplicates(subset=["Residue_cont"]).sort_values("Residue_cont")

        # Subsample ticks to avoid overcrowding
        n_ticks = 20
        step = max(1, len(df_ticks) // n_ticks)
        tick_positions = df_ticks["Residue_cont"].iloc[::step]
        tick_labels = df_ticks["Label"].iloc[::step]

        plt.xticks(tick_positions, tick_labels, rotation=45, ha="right", fontsize=8)

        # Show chain boundaries
        for chain, off in chain_offsets.items():
            plt.axvline(off, linestyle="--", alpha=0.3)

        plt.grid(True, axis="y")
        plt.grid(False, axis="x")
        plt.title("Per-Residue RMSF")
        plt.xlabel("Residue (chain:resid)")
        plt.tight_layout()

        out_plot = os.path.join(self.output_dir, "rmsf_plot.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()

        logger.info(f"Saved RMSF plot to {out_plot}")

        return {"rmsf_data": out_json, "rmsf_plot": out_plot}

def _bit_to_color_value(series):
    return series.astype(int)

@register_task(
    "interaction_fingerprint",
    category="Post-proc; traj analyses",
    description="Compute and plot protein-ligand IFPs (Prolif)."
)
class InteractionFingerprintTask:
    """
    Generate a time-series interaction 'barcode' plot using ProLIF.
    """

    def __init__(
        self,
        topology: str,
        trajectory: str,
        ligand_selection: str = "resname UNK",
        protein_selection: str = "(protein or resname WAT) and byres around 20.0 group ligand",
        start: int = 0,
        stop: int = -1,
        step: int = 1,
        output_dir: str = "output_fp",
        n_frame_ticks: int = 10,
        residues_tick_location: str = "top",
        figsize: tuple = (8, 10),
        dpi: int = 100,
        context: Optional[Dict[str, Any]] = None,
    ):
        self.topology = topology
        self.trajectory = trajectory
        self.ligand_selection = ligand_selection
        self.protein_selection = protein_selection
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.n_frame_ticks = n_frame_ticks
        self.residues_tick_location = residues_tick_location
        self.figsize = figsize
        self.dpi = dpi
        self.context = context or {}

        os.makedirs(self.output_dir, exist_ok=True)
        self.u = mda.Universe(self.topology, self.trajectory)

        self.detector = ComponentDetector(self.u)

        self.components = self.context.get("components")

        if self.components is None:
            self.components = self.detector.detect()
            self.context["components"] = self.components

    def run(self):
        logger.debug("Starting ProLIF interaction fingerprint analysis...")

        comp = self.components

        if comp["has_ligand"]:
            ligand = comp["ligand"]
            protein = self.u.select_atoms(
                "(protein or resname WAT) and byres around 20.0 group ligand",
                ligand=ligand
            )
            mode = "ligand"
        else:
            if not comp["has_partner"]:
                raise ValueError("No ligand or partner detected for interaction analysis.")

            # Treat VHH as ligand
            ligand = comp["partner"]
            protein = comp["receptor"]
            mode = "protein-protein"

        if len(protein) == 0:
            raise ValueError("No atoms found for interaction partner selection.")

        # Prolif FP calculation
        logger.debug("Running ProLIF fingerprint calculation...")

        fp = plf.Fingerprint()

        # Let Prolif figure out bonds.
        protein.guess_bonds()

        traj_slice = self.u.trajectory[self.start:self.stop:self.step]

        # =========================
        # Attempt 1: native approach
        # =========================
        try:
            logger.info("Attempting native MDAnalysis ligand (no bond guessing)")
            
            fp.run(traj_slice, ligand, protein)
            fp_df = fp.to_dataframe()

        # =========================
        # Attempt 2: SDF-informed ligand
        # =========================
        except Exception as e:
            logger.warning(f"Native MDA ligand approach failed: {e}")
            logger.info("Retrying ProLIF using SDF of ligand")

            try:
                sdf_path = os.path.join("input", "LIG_extracted.sdf")

                rdkit_mol = Chem.SDMolSupplier(sdf_path, removeHs=False)[0]
                if rdkit_mol is None:
                    raise RuntimeError("Failed to load ligand SDF")

                # Convert RDKit → ProLIF Molecule
                ligand_plf = plf.Molecule.from_rdkit(rdkit_mol)

                # Convert protein normally
                protein_plf = plf.Molecule.from_mda(protein)

                fp.run(traj_slice, ligand_plf, protein_plf)
                fp_df = fp.to_dataframe()

            # =========================
            # Attempt 3: brute-force fallback
            # =========================
            except Exception as e2:
                logger.warning(f"SDF approach failed: {e2}")
                logger.info("Final fallback: skipping problematic frames")

                valid_frames = []
                data = []

                for ts in traj_slice:
                    try:
                        fp.run([ts], ligand, protein)
                        valid_frames.append(ts.frame)
                        data.append(fp.to_dataframe())
                    except Exception:
                        continue

                if not data:
                    raise RuntimeError("ProLIF failed completely: no valid interaction frames.")

                fp_df = pd.concat(data, axis=1)

        logger.debug("ProLIF completed successfully")

        # =========================
        # Post-processing + exports
        # =========================

        # Ensure consistent column ordering across runs
        fp_df.sort_index(axis=1, inplace=True)

        # Metadata
        fp_df.attrs["topology"] = self.topology
        fp_df.attrs["trajectory"] = self.trajectory
        fp_df.attrs["ligand_selection"] = self.ligand_selection
        fp_df.attrs["mode"] = mode

        # File base path
        base = os.path.join(self.output_dir, "fp_data")

        # Save raw dataframe
        fp_df.to_pickle(base + ".pkl")
        fp_df.to_parquet(base + ".parquet")
        fp_df.to_csv(base + ".csv")

        # Flattened version (ML-friendly)
        def flatten_fp(df):
            df_flat = df.copy()
            df_flat.columns = [
                f"{lig}_{prot}_{inter}"
                for lig, prot, inter in df.columns
            ]
            return df_flat

        fp_flat = flatten_fp(fp_df)
        fp_flat["frame"] = fp_flat.index
        fp_flat["ligand_id"] = ligand_str if "ligand_str" in locals() else "unknown"

        fp_flat.to_parquet(base + "_flat.parquet")

        # Long / tidy format
        def to_long(df):
            df_long = (
                df.stack([0, 1, 2])
                .rename("present")
                .reset_index()
            )
            df_long.columns = ["frame", "ligand", "protein", "interaction_type", "present"]
            return df_long

        fp_long = to_long(fp_df)
        fp_long["ligand_id"] = ligand_str if "ligand_str" in locals() else "unknown"

        fp_long.to_parquet(base + "_long.parquet")

        logger.info(f"Saved fingerprint data (pickle, parquet, csv, flat, long) to {self.output_dir}")
        
        logger.debug(fp_df.columns.get_level_values(2).unique()) #debug to check all interactions are being found

        out_data_path = os.path.join(self.output_dir, "fp_data.pkl")

        # Generate barcode plot
        logger.info("Generating interaction barcode plot...")

        # As Prolif output doesn't return time in ps, we need to reconstruct it from the trajectories
        # And then convert to ns for plotting.
        logger.debug("Reconstructing continuous simulation time across trajectory segments...")

        times_ns = []
        offset_ns = 0.0

        traj = self.u.trajectory[self.start:self.stop:self.step]

        dt_ns = self.u.trajectory.dt / 1000.0

        times_ns = np.array([
            (self.start + i * self.step) * dt_ns
            for i, _ in enumerate(traj)
        ])

        fp_transposed = fp_df.astype(np.uint8).T.apply(_bit_to_color_value, axis=1)

        ligands = sorted({lig[:3] for lig, prot, inter in fp_transposed.index})
        ligand_str = ", ".join(ligands)

        color_mapper = _get_color_mapper()  
        inv_color_mapper = _get_inv_color_mapper()

        # Convert MultiIndex df to integer array for plotting
        plot_data = fp_transposed.copy()

        for idx in plot_data.index:
            interaction_type = idx[2]  # i.e. third level of MultiIndex
            color_mapper.get(interaction_type, 0)
            plot_data.loc[idx] = plot_data.loc[idx] * color_mapper.get(interaction_type, 0)

        plot_data_array = plot_data.values.astype(int)

        interaction_order = [None] + list(separated_interaction_colors.keys())

        cmap = ListedColormap(
            ["white"] + [separated_interaction_colors[name] for name in separated_interaction_colors]
        )

        sns.set(style="whitegrid", context="talk")
        fig, ax = plt.subplots(1, 1, figsize=self.figsize, dpi=self.dpi)

        im = ax.imshow(
            plot_data_array,
            aspect="auto",
            interpolation="none",
            cmap=cmap,
            vmin=0,
            vmax=max(color_mapper.values()),
        )

        # Format X-axis: nicer frame ticks
        frames = fp_transposed.columns.astype(int)
        num_ticks = min(self.n_frame_ticks, len(frames)) 
        tick_indices = np.round(np.linspace(0, len(frames) - 1, num_ticks)).astype(int)

        times_ns_int = np.round(times_ns).astype(int)

        ax.set_xticks(tick_indices)
        ax.set_xticklabels(times_ns_int[tick_indices])
        ax.set_xlabel("Simulation Time (ns)")

        # Format Y-axis
        residues = [f"{prot}" for lig, prot, inter in fp_transposed.index]
        ax.set_yticks(np.arange(len(residues)))
        ax.set_yticklabels(residues)

        # Legend
        unique_values = np.unique(plot_data_array)
        unique_values = [v for v in unique_values if v != 0]
        legend_colors = {inv_color_mapper[v]: im.cmap(v) for v in unique_values}
        patches = [Patch(color=color, label=interaction) for interaction, color in legend_colors.items()]
        ax.legend(handles=patches, loc='upper center', bbox_to_anchor=(0.5, -0.15),
          fancybox=True, shadow=False, ncol=3)
        
        plt.tight_layout(rect=[0, 0.05, 1, 1])  # leave 5% at bottom for legend

        out_plot_path = os.path.join(self.output_dir, "interaction_barcode.png")

        if mode == "ligand":
            ax.set_title(f"Ligand interaction fingerprint for ligand {ligand_str}.")
        else:
            ax.set_title("Protein–protein interaction fingerprint (receptor vs partner).")
        plt.tight_layout()
        plt.savefig(out_plot_path, dpi=300, bbox_inches="tight")
        plt.close(fig)

        logger.info(f"Saved interaction barcode plot to {out_plot_path}")

        return {"fp_data": out_data_path, "fp_plot": out_plot_path}
    
@register_task(
    "protein_protein_interaction_fingerprint",
    category="Post-proc; traj analyses",
    description="Compute and plot protein-protein IFPs (Prolif)."
)
class ProteinProteinInteractionFingerprintTask:

    def __init__(
        self,
        topology: str,
        trajectory,
        systems,
        start: int = 0,
        stop: int = -1,
        step: int = 1,
        cutoff: float = 6.0,
        frequency_cutoff: float = 0.1,
        output_dir: str = "output_ppi",
    ):
        self.topology = topology
        self.trajectory = trajectory

        self.systems = systems

        self.start = start
        self.stop = stop
        self.step = step
        self.cutoff = cutoff
        self.frequency_cutoff = frequency_cutoff
        self.output_dir = output_dir

        os.makedirs(self.output_dir, exist_ok=True)

        self.u = mda.Universe(self.topology, self.trajectory)

    def _chain_selection(self, chains):
        return " or ".join([f"segid {c} or chainID {c}" for c in chains])
    
    def _run_single_system(
        self,
        system_name,
        receptor_chains,
        partner_chains,
        receptor_name=None,
        partner_name=None,
    ):

        logger.info(f"Running PPI analysis for system: {system_name}")

        receptor_label = receptor_name or "Receptor"
        partner_label = partner_name or "Partner"

        receptor_chain_str = ",".join(receptor_chains)
        partner_chain_str = ",".join(partner_chains)

        receptor_sel = self._chain_selection(receptor_chains)
        partner_sel = self._chain_selection(partner_chains)

        receptor = self.u.select_atoms(receptor_sel)
        partner = self.u.select_atoms(partner_sel)

        if len(receptor) == 0:
            raise ValueError(f"No atoms found for receptor chains {receptor_chains}")

        if len(partner) == 0:
            raise ValueError(f"No atoms found for partner chains {partner_chains}")

        # Optional interface restriction
        if self.cutoff:
            receptor = self.u.select_atoms(
                f"({receptor_sel}) and byres around {self.cutoff} group partner",
                partner=partner
            )

        logger.debug(f"[{system_name}] Receptor atoms: {len(receptor)}")
        logger.debug(f"[{system_name}] Partner atoms: {len(partner)}")

        receptor.guess_bonds()
        partner.guess_bonds()

        fp = plf.Fingerprint()

        logger.info(f"[{system_name}] Computing fingerprint...")

        fp.run(
            self.u.trajectory[self.start:self.stop:self.step],
            partner,
            receptor
        )

        fp_df = fp.to_dataframe()

        logger.info(
            f"[{system_name}] Filtering interactions with "
            f"frequency < {self.frequency_cutoff:.2f}"
        )

        interaction_freq = fp_df.mean(axis=0)

        mask = interaction_freq >= self.frequency_cutoff
        fp_df = fp_df.loc[:, mask]

        logger.info(
            f"[{system_name}] Retained "
            f"{mask.sum()} / {len(mask)} interactions"
        )

        # ----------------------------------------------------------
        # Output paths
        # ----------------------------------------------------------

        system_dir = os.path.join(self.output_dir, system_name)
        os.makedirs(system_dir, exist_ok=True)

        out_data_path = os.path.join(system_dir, "ppi_fp.pkl")
        out_plot_path = os.path.join(system_dir, "ppi_barcode.png")

        fp_df.to_pickle(out_data_path)

        # ----------------------------------------------------------
        # Time reconstruction
        # ----------------------------------------------------------

        times_ns = np.array([
            ts.time / 1000.0
            for ts in self.u.trajectory[self.start:self.stop:self.step]
        ])

        fp_transposed = fp_df.astype(np.uint8).T.apply(
            _bit_to_color_value,
            axis=1
        )

        color_mapper = _get_color_mapper()
        inv_color_mapper = _get_inv_color_mapper()

        plot_data = fp_transposed.copy()

        for idx in plot_data.index:
            interaction_type = idx[2]
            plot_data.loc[idx] = (
                plot_data.loc[idx]
                * color_mapper.get(interaction_type, 0)
            )

        plot_data_array = plot_data.values.astype(int)

        cmap = ListedColormap(
            ["white"] +
            [
                separated_interaction_colors[name]
                for name in separated_interaction_colors
            ]
        )

        sns.set(style="whitegrid", context="talk")

        n_rows = len(fp_transposed)

        height_per_row = 0.25
        min_height = 6
        max_height = 60

        fig_height = min(
            max(n_rows * height_per_row, min_height),
            max_height
        )

        fig_width = 14 if n_rows > 100 else 12
        dpi = 200 if n_rows > 150 else 150

        fig, ax = plt.subplots(
            1,
            1,
            figsize=(fig_width, fig_height),
            dpi=dpi
        )

        im = ax.imshow(
            plot_data_array,
            aspect="auto",
            interpolation="none",
            cmap=cmap,
            vmin=0,
            vmax=max(color_mapper.values()),
        )

        # ----------------------------------------------------------
        # X axis
        # ----------------------------------------------------------

        frames = fp_transposed.columns.astype(int)

        num_ticks = min(10, len(frames))

        tick_indices = np.round(
            np.linspace(0, len(frames) - 1, num_ticks)
        ).astype(int)

        times_ns_int = np.round(times_ns).astype(int)

        ax.set_xticks(tick_indices)
        ax.set_xticklabels(times_ns_int[tick_indices])

        ax.set_xlabel("Simulation Time (ns)")

        # ----------------------------------------------------------
        # Y axis
        # ----------------------------------------------------------

        labels = [
            f"{partner} → {receptor} ({interaction})"
            for partner, receptor, interaction in fp_transposed.index
        ]

        ax.set_yticks(np.arange(len(labels)))

        if n_rows > 200:
            y_fontsize = 4
        elif n_rows > 100:
            y_fontsize = 6
        else:
            y_fontsize = 8

        ax.set_yticklabels(labels, fontsize=y_fontsize)

        # ----------------------------------------------------------
        # Legend
        # ----------------------------------------------------------

        unique_values = np.unique(plot_data_array)
        unique_values = [v for v in unique_values if v != 0]

        legend_colors = {
            inv_color_mapper[v]: im.cmap(v)
            for v in unique_values
        }

        patches = [
            Patch(color=color, label=interaction)
            for interaction, color in legend_colors.items()
        ]

        ax.legend(
            handles=patches,
            loc='upper center',
            bbox_to_anchor=(0.5, -0.15),
            ncol=3
        )

        ax.set_title(
            f"Protein–protein interaction fingerprint (segment name (CHAIN IDS))\n"
            f"{partner_label} ({partner_chain_str}) "
            f"vs "
            f"{receptor_label} ({receptor_chain_str})"
        )

        plt.tight_layout(rect=[0.15, 0.05, 1, 1])

        plt.savefig(
            out_plot_path,
            dpi=300,
            bbox_inches="tight"
        )

        plt.close(fig)

        logger.info(
            f"[{system_name}] Saved plot to {out_plot_path}"
        )

        return {
            "fp_data": out_data_path,
            "fp_plot": out_plot_path,
        }

    def run(self):

        all_results = {}

        for system in self.systems:

            system_name = system.get("name")

            if system_name is None:
                raise ValueError(
                    "Each PPI system must define a 'name'"
                )

            receptor_chains = system["receptor_chains"]
            partner_chains = system["partner_chains"]

            result = self._run_single_system(
                system_name=system_name,

                receptor_chains=receptor_chains,
                partner_chains=partner_chains,

                receptor_name=system.get("receptor_name"),
                partner_name=system.get("partner_name"),
            )

            all_results[system_name] = result

        return all_results


@register_task(
    "cluster_analysis",
    category="Post-proc; traj analyses",
    description="Cluster trajectory (KNN) and output centroid structures."
)
class ClusterAnalysisTask:
    """
    Perform RMSD-based clustering on a trajectory and output:
      - cluster populations
      - centroid structures (PDB)
    """

    def __init__(
            self,
            topology: str,
            trajectory: str,
            selection: str = "protein and backbone",
            output_selection: str = "protein",
            n_clusters: int = 5,
            start: int = 0,
            stop: int = -1,
            step: int = 1,
            output_dir: str = "output_clusters",
            context: Optional[Dict[str, Any]] = None,
        ):

        self.topology = topology
        self.trajectory = trajectory
        self.selection = selection
        self.output_selection = output_selection
        self.n_clusters = n_clusters
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.context = context or {}

        os.makedirs(self.output_dir, exist_ok=True)

        self.u = mda.Universe(self.topology, self.trajectory)

    def run(self):
        logger.info("Starting cluster analysis...")

        # --------------------------------------------------
        # Align trajectory
        # --------------------------------------------------
        logger.debug("Aligning trajectory...")

        ref = mda.Universe(
            self.topology,
            self.trajectory,
        )

        ref.trajectory[0]

        align.AlignTraj(
            self.u,
            ref,
            select=self.selection,
            in_memory=True,
        ).run()

        atoms = self.u.select_atoms(self.selection)

        # --------------------------------------------------
        # Collect coordinates
        # --------------------------------------------------
        coords = []
        frame_indices = []

        for ts in self.u.trajectory[self.start:self.stop:self.step]:
            coords.append(atoms.positions.copy())
            frame_indices.append(ts.frame)

        coords = np.array(coords)  # shape: (n_frames, n_atoms, 3)

        n_frames = coords.shape[0]
        logger.info(f"Collected {n_frames} frames for clustering.")

        # --------------------------------------------------
        # Compute RMSD distance matrix
        # --------------------------------------------------
        logger.debug("Computing RMSD distance matrix...")

        dist_matrix = np.zeros((n_frames, n_frames))

        for i in range(n_frames):
            for j in range(i + 1, n_frames):
                d = rms.rmsd(coords[i], coords[j], superposition=False)
                dist_matrix[i, j] = d
                dist_matrix[j, i] = d

        # --------------------------------------------------
        # Clustering (Agglomerative)
        # --------------------------------------------------
        logger.debug("Running agglomerative clustering...")

        clustering = AgglomerativeClustering(
            n_clusters=self.n_clusters,
            metric="precomputed",
            linkage="average"
        )

        labels = clustering.fit_predict(dist_matrix)

        # --------------------------------------------------
        # Cluster statistics
        # --------------------------------------------------
        df = pd.DataFrame({
            "Frame": frame_indices,
            "Cluster": labels
        })

        cluster_counts = df["Cluster"].value_counts().sort_index()
        cluster_props = cluster_counts / cluster_counts.sum()

        df_summary = pd.DataFrame({
            "Cluster": cluster_counts.index,
            "Count": cluster_counts.values,
            "Proportion": cluster_props.values
        })

        out_json = os.path.join(self.output_dir, "cluster_summary.json")
        df_summary.to_json(out_json, orient="records", indent=2)

        logger.info(f"Saved cluster summary to {out_json}")

        # --------------------------------------------------
        # Find centroids
        # --------------------------------------------------
        logger.debug("Extracting cluster centroids...")

        centroids = {}

        for clust_id in sorted(df["Cluster"].unique()):
            cluster_frames = np.where(labels == clust_id)[0]

            submatrix = dist_matrix[np.ix_(cluster_frames, cluster_frames)]

            # centroid = frame with minimal average distance
            avg_dist = submatrix.mean(axis=1)
            centroid_idx_local = np.argmin(avg_dist)
            centroid_idx_global = cluster_frames[centroid_idx_local]

            centroids[clust_id] = frame_indices[centroid_idx_global]

        centroid_atoms = self.u.select_atoms(
            self.output_selection
        )

        if len(centroid_atoms) == 0:
            raise ValueError(
                "Cluster centroid output selection returned zero atoms: "
                f"{self.output_selection!r}"
            )

        logger.info(
            "Centroid output selection '%s' contains %d atoms.",
            self.output_selection,
            len(centroid_atoms),
        )

        # --------------------------------------------------
        # Write centroid PDBs
        # --------------------------------------------------
        logger.debug("Writing centroid structures...")

        for clust_id, frame_idx in centroids.items():
            self.u.trajectory[frame_idx]

            out_pdb = os.path.join(
                self.output_dir,
                f"cluster_{clust_id}_centroid.pdb"
            )

            positions = centroid_atoms.positions

            logger.debug(
                "Cluster %d centroid coordinate range: %.3f to %.3f Å",
                clust_id,
                positions.min(),
                positions.max(),
            )
            with mda.Writer(
                out_pdb,
                centroid_atoms.n_atoms
            ) as W:
                W.write(centroid_atoms)

            logger.info(f"Saved centroid for cluster {clust_id} → {out_pdb}")

        return {
            "cluster_summary": out_json,
            "labels": labels.tolist()
        }

@register_task(
    "free_energy_landscape",
    category="Post-proc; traj analyses",
    description="Compute 2D free energy landscape (PCA)."
)
class FreeEnergyLandscapeTask:
    """
    Compute a 2D Free Energy Landscape (FEL) using PCA.

    Outputs:
      - FEL grid (numpy)
      - raw projection data (JSON)
      - contour plot (PNG)
    """

    def __init__(self,
                 topology: str,
                 trajectory: str,
                 selection: str = "protein and backbone",
                 n_bins: int = 50,
                 temperature: float = 298.0,
                 start: int = 0,
                 stop: int = -1,
                 step: int = 1,
                 output_dir: str = "output_fel",
                 context: Optional[Dict[str, Any]] = None):

        self.topology = topology
        self.trajectory = trajectory
        self.selection = selection
        self.n_bins = n_bins
        self.temperature = temperature
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.context = context or {}

        os.makedirs(self.output_dir, exist_ok=True)

        self.u = mda.Universe(self.topology, self.trajectory)

    def run(self):
        logger.info("Starting free energy landscape analysis...")
        cluster_labels = self.context.get("cluster_labels", None)

        # --------------------------------------------------
        # Align trajectory
        # --------------------------------------------------
        logger.debug("Aligning trajectory...")
        align.AlignTraj(
            self.u, self.u,
            select=self.selection,
            in_memory=True
        ).run()

        atoms = self.u.select_atoms(self.selection)

        # --------------------------------------------------
        # Collect coordinates
        # --------------------------------------------------
        coords = []

        for ts in self.u.trajectory[self.start:self.stop:self.step]:
            coords.append(atoms.positions.flatten())

        coords = np.array(coords)
        logger.info(f"Collected {coords.shape[0]} frames.")

        # --------------------------------------------------
        # PCA
        # --------------------------------------------------
        logger.debug("Running PCA...")

        pca = PCA(n_components=2)
        proj = pca.fit_transform(coords)

        x = proj[:, 0]
        y = proj[:, 1]

        # --------------------------------------------------
        # Histogram → probability
        # --------------------------------------------------
        logger.debug("Computing probability density...")
        H, xedges, yedges = np.histogram2d(
            x, y,
            bins=self.n_bins,
            density=True
        )

        # --------------------------------------------------
        # Free energy
        # --------------------------------------------------
        kB = 0.0019872041  # kcal/mol/K
        kT = kB * self.temperature

        F = -kT * np.log(H + 1e-12)
        F -= np.nanmin(F)

        # --------------------------------------------------
        # Save data
        # --------------------------------------------------
        np.save(os.path.join(self.output_dir, "fel_grid.npy"), F)

        df = pd.DataFrame({
            "PC1": x,
            "PC2": y
        })

        out_json = os.path.join(self.output_dir, "fel_projection.json")
        df.to_json(out_json, orient="records", indent=2)

        logger.info(f"Saved FEL projection to {out_json}")

        # ==================================================
        # Cluster thermodynamics
        # ==================================================
        if cluster_labels is not None:
            logger.debug("Computing cluster free energies...")

            cluster_labels = np.array(cluster_labels)

            counts = pd.Series(cluster_labels).value_counts().sort_index()
            probs = counts / counts.sum()

            free_energy = -kT * np.log(probs)

            df_clusters = pd.DataFrame({
                "Cluster": counts.index,
                "Population": probs.values,
                "FreeEnergy (kcal/mol)": free_energy.values
            })

            out_clusters = os.path.join(self.output_dir, "cluster_fel_summary.json")
            df_clusters.to_json(out_clusters, orient="records", indent=2)

            logger.info(f"Saved cluster FEL summary to {out_clusters}")

        # --------------------------------------------------
        # Plot
        # --------------------------------------------------
        logger.debug("Plotting FEL...")

        X, Y = np.meshgrid(xedges[:-1], yedges[:-1])

        plt.figure(figsize=(7, 6))

        contour = plt.contourf(
            X, Y, F.T,
            levels=50
        )

        plt.colorbar(contour, label="Free Energy (kcal/mol)")
        plt.xlabel("PC1")
        plt.ylabel("PC2")
        plt.title("Free Energy Landscape")

        # ==================================================
        # Overlay clusters
        # ==================================================
        if cluster_labels is not None:
            logger.debug("Overlaying cluster labels on FEL...")

            plt.scatter(
                x, y,
                c=cluster_labels,
                s=5,
                alpha=0.5
            )

            # ----------------------------------------------
            # Cluster centroids
            # ----------------------------------------------

            centroids = {}

            for clust_id in np.unique(cluster_labels):
                mask = cluster_labels == clust_id
                cx = x[mask].mean()
                cy = y[mask].mean()

                centroids[clust_id] = (cx, cy)

                plt.text(
                    cx, cy,
                    str(clust_id),
                    fontsize=12,
                    weight="bold",
                    ha="center"
                )

            # ==================================================
            # Transition arrows between clusters
            # ==================================================
            logger.debug("Computing cluster transitions...")

            # Count transitions
            transition_counts = {}

            for i in range(len(cluster_labels) - 1):
                a = cluster_labels[i]
                b = cluster_labels[i + 1]

                if a == b:
                    continue  # skip self-transitions

                key = (a, b)
                transition_counts[key] = transition_counts.get(key, 0) + 1

            if transition_counts:
                max_count = max(transition_counts.values())

                for (a, b), count in transition_counts.items():
                    x1, y1 = centroids[a]
                    x2, y2 = centroids[b]

                    # Normalise arrow thickness
                    width = 1.0 + 4.0 * (count / max_count)

                    plt.arrow(
                        x1, y1,
                        x2 - x1,
                        y2 - y1,
                        alpha=0.4,
                        width=0.0,
                        linewidth=width,
                        length_includes_head=True,
                        head_width=0.1 * np.std(x),
                        head_length=0.1 * np.std(y),
                        color="black"
                    )

        out_plot = os.path.join(self.output_dir, "fel_plot.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()

        logger.info(f"Saved FEL plot to {out_plot}")

        return {
            "fel_projection": out_json,
            "fel_plot": out_plot,
            "fel_grid": os.path.join(self.output_dir, "fel_grid.npy")
        }

@register_task(
    "msm_analysis",
    category="Post-proc; kinetics",
    description="MSM using TICA + clustering + MLE."
)
class MSMAnalysisTask:

    def __init__(self,
                 topology,
                 trajectory,
                 selection="protein and backbone",
                 lagtime=10,
                 n_clusters=100,
                 output_dir="output_msm",
                 context=None):

        self.topology = topology
        self.trajectory = trajectory
        self.selection = selection
        self.lagtime = lagtime
        self.n_clusters = n_clusters
        self.output_dir = output_dir
        self.context = context or {}

        os.makedirs(self.output_dir, exist_ok=True)
        self.u = mda.Universe(self.topology, self.trajectory)

    def run(self):
        logger.info("Starting MSM analysis (deeptime)...")

        atoms = self.u.select_atoms(self.selection)

        # --------------------------------------------------
        # Alignment before featurisation
        # --------------------------------------------------

        align.AlignTraj(
            self.u, self.u,
            select=self.selection,
            in_memory=True
        ).run()

        # --------------------------------------------------
        # Featurisation (flattened coords for now)
        # --------------------------------------------------
        X = []
        for ts in self.u.trajectory:
            X.append(atoms.positions.flatten())
        X = np.array(X)

        # --------------------------------------------------
        # TICA
        # --------------------------------------------------
        tica = TICA(lagtime=self.lagtime, dim=5)
        X_tica = tica.fit_transform(X)

        # --------------------------------------------------
        # Clustering
        # --------------------------------------------------
        kmeans = KMeans(n_clusters=self.n_clusters)
        dtrajs = kmeans.fit_fetch(X_tica)

        # --------------------------------------------------
        # Count matrix
        # --------------------------------------------------
        counts_estimator = TransitionCountEstimator(lagtime=self.lagtime)
        counts = counts_estimator.fit_fetch(dtrajs)

        # --------------------------------------------------
        # MSM
        # --------------------------------------------------
        msm = MaximumLikelihoodMSM(reversible=True)
        model = msm.fit_fetch(counts)

        # --------------------------------------------------
        # Outputs
        # --------------------------------------------------
        np.save(os.path.join(self.output_dir, "transition_matrix.npy"),
                model.transition_matrix)

        np.save(os.path.join(self.output_dir, "stationary_distribution.npy"),
                model.stationary_distribution)

        np.save(os.path.join(self.output_dir, "timescales.npy"),
                model.timescales())

        logger.info("MSM analysis complete.")

        return {
            "transition_matrix": "transition_matrix.npy",
            "stationary_distribution": "stationary_distribution.npy",
            "timescales": "timescales.npy"
        }

@register_task(
    "protein_ligand_communities",
    category="Post-proc; graph analyses",
    description="Detect cooperative residue clusters (communities) in the protein–ligand interaction network."
)
class ProteinLigandCommunityTask:
    def __init__(self,
                 topology: str,
                 trajectory: str,
                 ligand_resname: str = "UNK",
                 start: int = 0,
                 stop: int = -1,
                 step: int = 10,
                 binding_site_cutoff: float = 5.0,
                 output_dir: str = "output_plin_communities",
                 context: Optional[Dict[str, Any]] = None):
        self.topology = topology
        self.trajectory = trajectory
        self.ligand_resname = ligand_resname
        self.start = start
        self.stop = stop
        self.step = step
        self.binding_site_cutoff = binding_site_cutoff
        self.output_dir = output_dir
        self.context = context or {}
        os.makedirs(self.output_dir, exist_ok=True)
        self.u = mda.Universe(self.topology, self.trajectory)

    def run(self):
        logger.info("Building time-averaged residue–ligand interaction network...")
        ligand = self.u.select_atoms(f"resname {self.ligand_resname}")
        if len(ligand) == 0:
            raise ValueError(f"No ligand found for resname {self.ligand_resname}")
        protein = self.u.select_atoms("protein")

        contact_matrix = {}  # resid -> list of 0/1 contacts over time
        frames = list(self.u.trajectory[self.start:self.stop:self.step])

        for res in protein.residues:
            contact_matrix[res.resid] = []

        for ts in tqdm(frames, desc="Contacts"):
            for res in protein.residues:
                d = mda.lib.distances.distance_array(
                    res.atoms.positions, ligand.positions
                ).min()

                # Smooth contact score instead of binary
                contact_matrix[res.resid].append(d)

        contact_freq = {
            resid: np.mean(vals)
            for resid, vals in contact_matrix.items()
        }
        
        # ============================================================
        # Contact persistence
        # ============================================================

        logger.info("Computing residue–ligand contact persistence...")

        contact_counts = {}
        n_frames = 0

        for ts in tqdm(self.u.trajectory[self.start:self.stop:self.step], desc="Contacts"):
            n_frames += 1

            for res in protein.residues:
                d = mda.lib.distances.distance_array(
                    res.atoms.positions, ligand.positions
                ).min()

                if d < self.binding_site_cutoff:
                    key = (res.segid, res.resid, res.resname)
                    contact_counts[key] = contact_counts.get(key, 0) + 1

        data = []

        for (chain, resid, resname), count in contact_counts.items():
            persistence = count / n_frames

            data.append({
                "Chain": chain,
                "Residue": resid,
                "Resname": resname,
                "Label": f"{resname}{resid}:{chain}",
                "Persistence": persistence
            })

        df = pd.DataFrame(data)

        if df.empty:
            raise ValueError("No contacts detected. Check ligand selection or cutoff.")

        # Sort by importance
        df = df.sort_values("Persistence", ascending=False)

        # Save JSON

        out_json = os.path.join(self.output_dir, "contact_persistence.json")
        df.to_json(out_json, orient="records", indent=2)
        logger.info(f"Saved contact persistence data to {out_json}")


        # Plot

        sns.set(style="whitegrid", context="talk")
        plt.figure(figsize=(10, 6))

        # Only show meaningful residues (adjust threshold if needed)
        df_plot = df[df["Persistence"] > 0.1]

        # Fallback: if nothing passes threshold, show top 20
        if df_plot.empty:
            df_plot = df.head(20)

        sns.barplot(
            data=df_plot,
            x="Label",
            y="Persistence",
            hue="Chain"
        )

        plt.xticks(rotation=90)
        plt.ylabel("Contact Persistence")
        plt.xlabel("Residue")
        plt.title("Ligand Binding Hotspots")

        plt.tight_layout()

        out_plot = os.path.join(self.output_dir, "contact_persistence_plot.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()

        logger.info(f"Saved contact persistence plot to {out_plot}")


        return {
            "contacts_data": out_json,
            "contacts_plot": out_plot
        }

@register_task(
    "hydration_site_energy",
    category="Post-proc; graph analyses",
    description="Identify hydration sites and rank them by approximate free energy."
)
class HydrationSiteEnergyTask:
    def __init__(self,
                 topology: str,
                 trajectory: str,
                 water_resname: str = "HOH",
                 ligand_resname: str = "UNK",
                 cutoff: float = 5.0,
                 grid_spacing: float = 0.5,
                 start: int = 0,
                 stop: int = -1,
                 step: int = 1,
                 output_dir: str = "output_hydration_energy",
                 context: Optional[Dict[str, Any]] = None):
        self.topology = topology
        self.trajectory = trajectory
        self.water_resname = water_resname
        self.ligand_resname = ligand_resname
        self.cutoff = cutoff
        self.grid_spacing = grid_spacing
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.context = context or {}
        os.makedirs(self.output_dir, exist_ok=True)
        self.u = mda.Universe(self.topology, self.trajectory)

    def run(self):
        def wrap_like_vmd(ts):
            box = ts.dimensions[:3]

            # center on protein
            com = protein.center_of_mass()
            shift = box / 2.0 - com
            self.u.atoms.positions += shift

            # wrap residues consistently
            for res in self.u.residues:
                res_com = res.atoms.center_of_mass()
                delta = (res_com // box) * box * -1
                res.atoms.positions += delta

            return ts

        logger.info("Detecting hydration sites via water oxygen clustering...")

        ligand = self.u.select_atoms(f"resname {self.ligand_resname}")
        protein = self.u.select_atoms("protein")
        solvent = self.u.select_atoms(f"resname {self.water_resname}")

        if len(protein) == 0:
            raise ValueError(
                "No protein atoms found while preparing RMSD transformations."
            )

        if hasattr(self.u, "bonds") and len(self.u.bonds) > 0:
            logger.info(
                "Topology contains %d bonds; enabling trajectory unwrapping.",
                len(self.u.bonds),
            )

            self.u.trajectory.add_transformations(
                unwrap(self.u.atoms),
                center_in_box(protein, wrap=True),
            )

        else:
            logger.warning(
                "Topology contains no bonds, so fragment-based unwrapping "
                "cannot be applied. Continuing with protein centering only."
            )

            self.u.trajectory.add_transformations(
                center_in_box(protein, wrap=True),
            )
        
        # align once
        logger.info("Aligning trajectory...")
        align.AlignTraj(
            self.u,
            self.u,
            select="protein and backbone",
            in_memory=True
        ).run()

        # Extract reference from aligned universe
        ref_pdb_path = os.path.join(self.output_dir, "reference_structure.pdb")

        self.u.trajectory[0]

        ref = self.u.select_atoms(f"protein or resname {self.ligand_resname}").copy()

        with mda.Writer(ref_pdb_path, ref.n_atoms) as W:
            W.write(ref)

        coords = []

        for ts in self.u.trajectory[self.start:self.stop:self.step]:

            water_oxygens = self.u.select_atoms(
                f"resname {self.water_resname} and name O and around {self.cutoff} group ligand",
                ligand=ligand
            )

            coords.append(water_oxygens.positions.copy())
        
        logger.info(f"Water selection atoms: {len(water_oxygens)}")
        logger.info(f"Ligand atoms: {len(ligand)}")

        coords = np.concatenate(coords, axis=0)

        db = DBSCAN(eps=1.5, min_samples=5).fit(coords)
        labels = db.labels_
        clusters = {}

        for label in set(labels):
            if label == -1:
                continue  # noise

            cluster_points = coords[labels == label]
            centroid = cluster_points.mean(axis=0)

            clusters[label] = {
                "centroid": centroid,
                "count": len(cluster_points)
            }

        df = pd.DataFrame(coords, columns=["x", "y", "z"])
        df["Cluster"] = labels
        site_counts = df["Cluster"].value_counts()
        site_probs = site_counts / site_counts.sum()
        R, T = 8.314, 300.0
        total_points = sum(c["count"] for c in clusters.values())

        data = []

        for label, info in clusters.items():
            occupancy = info["count"] / total_points
            dG = -R * T * np.log(occupancy)

            data.append({
                "Site": label,
                "x": info["centroid"][0],
                "y": info["centroid"][1],
                "z": info["centroid"][2],
                "Occupancy": occupancy,
                "DeltaG_kJmol": dG
            })

        df_energy = pd.DataFrame(data).sort_values("Occupancy", ascending=False)

        pdb_lines = []
        for i, row in df_energy.iterrows():
            pdb_lines.append(
                "HETATM{:5d}  O   HOH A{:4d}    {:8.3f}{:8.3f}{:8.3f}  1.00{:6.2f}           O\n".format(
                    int(i),
                    int(row["Site"]),
                    row["x"], row["y"], row["z"],
                    row["Occupancy"] * 100
                )
            )

        pdb_path = os.path.join(self.output_dir, "hydration_sites.pdb")
        with open(pdb_path, "w") as f:
            f.writelines(pdb_lines)

        logger.info(f"Saved hydration sites PDB to {pdb_path}")

        out_json = os.path.join(self.output_dir, "hydration_sites.json")
        df_energy.to_json(out_json, orient="records", indent=2)
        logger.info(f"Saved hydration site free energies to {out_json}")

        plt.figure(figsize=(8, 5))

        sns.scatterplot(
            data=df_energy,
            x="Occupancy",
            y="DeltaG_kJmol",
            size="Occupancy",
            sizes=(50, 300)
        )

        for _, row in df_energy.head(10).iterrows():
            plt.text(row["Occupancy"], row["DeltaG_kJmol"], f"{int(row['Site'])}")

        plt.xlabel("Occupancy")
        plt.ylabel("ΔG (kJ/mol)")
        plt.title("Hydration Site Stability")

        plt.tight_layout()
        out_plot = os.path.join(self.output_dir, "hydration_sites_energy.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved hydration site energy plot to {out_plot}")

        return {"hydration_data": out_json, "hydration_plot": out_plot}

@register_task(
    "temporal_motif_persistence",
    category="Post-proc; graph analyses",
    description="Detect persistence of small recurring solvent-mediated motifs."
)
class TemporalMotifPersistenceTask:
    def __init__(self,
                 topology: str,
                 trajectory: str,
                 ligand_resname: str = "UNK",
                 water_resname: str = "HOH",
                 cutoff: float = 3.5,
                 start: int = 0,
                 stop: int = -1,
                 step: int = 10,
                 output_dir: str = "output_motif_persistence",
                 top_n_motifs: int = 100,
                 smoothing_window: int = 20,
                 context: Optional[Dict[str, Any]] = None):
        self.topology = topology
        self.trajectory = trajectory
        self.ligand_resname = ligand_resname
        self.water_resname = water_resname
        self.cutoff = cutoff
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.top_n_motifs = top_n_motifs
        self.smoothing_window = smoothing_window
        self.context = context or {}
        os.makedirs(self.output_dir, exist_ok=True)
        self.u = mda.Universe(self.topology, self.trajectory)

    def run(self):
        logger.info("Analysing protein-ligand temporal motif persistence...")
        ligand = self.u.select_atoms(f"resname {self.ligand_resname}")
        waters = self.u.select_atoms(f"resname {self.water_resname} and name O")
        protein = self.u.select_atoms("protein")

        motif_history = {}

        for ts in tqdm(self.u.trajectory[self.start:self.stop:self.step], desc="Frames"):
            ligand_atoms = ligand.atoms.positions
            water_atoms = waters.positions
            prot_atoms = protein.positions
            
            lw_dist = distance_array(ligand_atoms, water_atoms)
            pw_dist = distance_array(prot_atoms, water_atoms)

            ligand_near_wat = np.where(lw_dist < self.cutoff)
            prot_near_wat = np.where(pw_dist < self.cutoff)

            for l_idx, w_idx in zip(*ligand_near_wat):
                for p_idx, w2_idx in zip(*prot_near_wat):
                    if w_idx == w2_idx:
                        motif = (int(l_idx), int(w_idx), int(p_idx))
                        motif_history.setdefault(motif, []).append(ts.frame)

        lifetimes = []
        filtered_motifs = {}
        for motif, frames in motif_history.items():
            if len(frames) > 1:
                lifetime = frames[-1] - frames[0]
                lifetimes.append(lifetime)
                filtered_motifs[motif] = frames

        if not lifetimes:
            logger.warning("No motifs with persistence > 1 frame found.")
            return {}

        # Group motifs by core identity: (LigandRes, WaterIndex, ProteinResNum, ProteinResName)
        grouped_motifs = {}

        for motif in filtered_motifs:
            l_idx, w_idx, p_idx = motif
            ligand_res = ligand.atoms[l_idx].resname
            water_index = w_idx
            prot_atom = protein.atoms[p_idx]
            prot_resnum = prot_atom.resid
            prot_resname = prot_atom.resname
            
            key = (ligand_res, water_index, prot_resnum, prot_resname)
            frames = filtered_motifs[motif]

            if key not in grouped_motifs:
                grouped_motifs[key] = set()
            grouped_motifs[key].update(frames)

        for key in grouped_motifs:
            grouped_motifs[key] = sorted(grouped_motifs[key])

        # Limit to top_n_motifs by lifetime (max span of frames)
        top_grouped_keys = sorted(
            grouped_motifs.keys(),
            key=lambda k: grouped_motifs[k][-1] - grouped_motifs[k][0],
            reverse=True
        )[:self.top_n_motifs]

        top_motifs_data = []
        for key in top_grouped_keys:
            ligand_res, water_index, prot_resnum, prot_resname = key
            frames = grouped_motifs[key]
            start_frame = frames[0]
            end_frame = frames[-1]
            lifetime = end_frame - start_frame + 1

            top_motifs_data.append({
                "LigandRes": ligand_res,
                "WaterIndex": water_index,
                "ProteinResNum": prot_resnum,
                "ProteinResName": prot_resname,
                "StartFrame": start_frame,
                "EndFrame": end_frame,
                "LifetimeFrames": lifetime,
            })

        top_motifs_df = pd.DataFrame(top_motifs_data)

        # Save summary CSV and JSON
        out_csv = os.path.join(self.output_dir, "motif_persistence.csv")
        out_json = os.path.join(self.output_dir, "motif_persistence.json")
        top_motifs_df.to_csv(out_csv, index=False)
        top_motifs_df.to_json(out_json, orient="records", indent=2)
        logger.info(f"Saved grouped motif persistence data to {out_csv} and {out_json}")

        # Prepare heatmap presence matrix
        # Collect all unique frames across grouped motifs
        all_frames_set = set()
        for key in top_grouped_keys:
            all_frames_set.update(grouped_motifs[key])
        all_frames_sorted = sorted(all_frames_set)
        frame_to_col = {frame: idx for idx, frame in enumerate(all_frames_sorted)}

        presence_matrix = np.zeros((len(top_grouped_keys), len(all_frames_sorted)), dtype=np.float32)

        for i, key in enumerate(top_grouped_keys):
            frames_present = grouped_motifs[key]
            cols = [frame_to_col[f] for f in frames_present if f in frame_to_col]
            presence_matrix[i, cols] = 1.0

        # Smooth presence matrix
        window = self.smoothing_window
        smoothed_matrix = np.zeros_like(presence_matrix)
        for i in range(presence_matrix.shape[0]):
            row = presence_matrix[i]
            window = min(self.smoothing_window, len(row))
            
            if window < 2:
                smoothed_matrix[i] = row
                continue

            kernel = np.ones(window) / window
            smoothed = np.convolve(row, kernel, mode='same')

            smoothed_matrix[i] = smoothed[:len(row)]

        motif_labels = [f"L:{k[0]} W:{k[1]} P:{k[3]}{k[2]}" for k in top_grouped_keys]

        plt.figure(figsize=(14, 12))
        sns.heatmap(
            smoothed_matrix,
            cmap="Blues",
            cbar_kws={"label": "Fraction of active motif"},
            yticklabels=motif_labels,
            vmin=0, vmax=1
        )

        frame_time_ns = 2.0 * 100 * self.step / 1e6
        num_frames = smoothed_matrix.shape[1]
        tick_positions = list(range(0, num_frames, max(1, num_frames // 10)))
        tick_labels = [f"{pos * frame_time_ns:.2f}" for pos in tick_positions]
        plt.xticks(ticks=tick_positions, labels=tick_labels, rotation=45)

        plt.ylabel(f"Top {self.top_n_motifs} Unique Motifs by Lifetime")
        plt.xlabel("Simulation Time (ns)")
        plt.title("Top Motif Persistence Heatmap (Smoothed & Grouped)")
        plt.tight_layout()
        out_plot = os.path.join(self.output_dir, "motif_persistence_heatmap.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved grouped motif persistence heatmap to {out_plot}")

        plt.figure(figsize=(6, 4))
        sns.histplot(pd.Series(lifetimes), bins=20, color="#58D68D", kde=True)
        plt.xlabel("Lifetime (frames)")
        plt.ylabel("Count")
        plt.title("Temporal Motif Persistence Distribution")
        plt.tight_layout()
        out_hist = os.path.join(self.output_dir, "motif_persistence_hist.png")
        plt.savefig(out_hist, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved motif persistence histogram to {out_hist}")

        return {
            "motif_csv": out_csv,
            "motif_json": out_json,
            "motif_heatmap": out_plot,
            "motif_histogram": out_hist,
        }

@register_task(
    "network_embedding_analysis",
    category="Post-proc; graph analyses",
    description="Network-based visualisation of protein–ligand contact graphs."
)
class NetworkEmbeddingAnalysisTask:
    def __init__(self,
                 topology: str,
                 trajectory: str,
                 ligand_resname: str = "UNK",
                 distance_cutoff: float = 4.0,
                 start: int = 0,
                 stop: int = -1,
                 step: int = 10,
                 output_dir: str = "output_network_embedding",
                 node2vec_dim: int = 64, # reasonable default - add to YAML?
                 node2vec_walk_length: int = 10,
                 node2vec_num_walks: int = 50,
                 node2vec_p: float = 1.0,
                 node2vec_q: float = 1.0,
                 perplexity: float = 30.0,
                 random_state: int = 42,
                 context: Optional[Dict[str, Any]] = None):

        os.makedirs(output_dir, exist_ok=True)
        self.topology = topology
        self.trajectory = trajectory
        self.ligand_resname = ligand_resname
        self.distance_cutoff = distance_cutoff
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.node2vec_dim = node2vec_dim
        self.node2vec_walk_length = node2vec_walk_length
        self.node2vec_num_walks = node2vec_num_walks
        self.node2vec_p = node2vec_p
        self.node2vec_q = node2vec_q
        self.perplexity = perplexity
        self.random_state = random_state
        self.context = context or {}
        self.u = mda.Universe(topology, trajectory)

    def _frame_to_graph(self, ts):
        ligand = self.u.select_atoms(f"resname {self.ligand_resname}")
        protein = self.u.select_atoms("protein")  # only protein

        # Debug: selections
        if len(ligand) == 0:
            logger.debug(f"Warning: No ligand atoms found for resname {self.ligand_resname} at frame {ts.frame}")
        else:
            logger.debug(f"Found {len(ligand)} ligand atoms at frame {ts.frame}")

        if len(protein) == 0:
            logger.debug(f"Warning: No protein atoms found at frame {ts.frame}")
        
        logger.debug(f"Ligand selection (frame {ts.frame}): {len(ligand)} atoms")
        logger.debug(f"Protein selection (frame {ts.frame}): {len(protein)} atoms")

        lig_center = ligand.center_of_geometry()
        logger.debug(f"Ligand center of geometry (frame {ts.frame}): {lig_center}")
        logger.debug(f"Frame {ts.frame}: Ligand center of geometry: {lig_center}, Protein selection size: {len(protein)}")

        if len(ligand) == 0 or len(protein) == 0:
            return nx.Graph()  # Return empty graph

        G = nx.Graph(frame=ts.frame)

        min_dist = np.min(np.linalg.norm(ligand.positions[:, None, :] - protein.positions[None, :, :], axis=-1))
        logger.debug(f"Frame {ts.frame}: minimum ligand-protein atom distance = {min_dist:.2f} Å")

        G.add_node(self.ligand_resname, type="ligand")

        # Only protein residues within distance_cutoff
        nearby = self.u.select_atoms(f"protein and around {self.distance_cutoff} group ligand", ligand=ligand)
        logger.debug(f"Found {len(nearby.residues)} protein residues within {self.distance_cutoff} Å of ligand at frame {ts.frame}")

        if len(nearby.residues) == 0:
            logger.info(f"Warning: No residues found within {self.distance_cutoff} Å of the ligand at frame {ts.frame}")

        for res in nearby.residues:
            resid_label = f"{res.resname}{res.resid}"
            G.add_node(resid_label, type="residue")
            G.add_edge(resid_label, self.ligand_resname, weight=1.0)

        # Residue–residue edges
        res_list = [f"{res.resname}{res.resid}" for res in nearby.residues]
        for i, r1 in enumerate(res_list):
            for r2 in res_list[i + 1:]:
                G.add_edge(r1, r2, weight=0.5)

        logger.debug(f"Graph at frame {ts.frame} has {len(G.nodes)} nodes and {len(G.edges)} edges")
        return G

    def _generate_graphs(self):
        graphs = []
        for ts in tqdm(self.u.trajectory[self.start:self.stop:self.step], desc="Building contact graphs"):
            G = self._frame_to_graph(ts)
            graphs.append(G)
        return graphs

    def _compute_node2vec_embeddings(self, graphs):

        embeddings_file = os.path.join(self.output_dir, "node2vec_embeddings.h5")

        with h5py.File(embeddings_file, 'w') as f:
            emb_dataset = f.create_dataset("embeddings", 
                                        shape=(len(graphs), self.node2vec_dim), 
                                        dtype=np.float32)

            for i, G in tqdm(enumerate(graphs), total=len(graphs), desc="Node2Vec embeddings"):
                if G.number_of_nodes() < 2:
                    emb_dataset[i] = np.zeros(self.node2vec_dim, dtype=np.float32)
                    logger.info(f"Skipping frame {i} because the graph has fewer than 2 nodes")
                    continue

                logger.debug(f"Processing frame {i} with {G.number_of_nodes()} nodes and {G.number_of_edges()} edges")

                n2v = Node2Vec(G, dimensions=self.node2vec_dim, walk_length=self.node2vec_walk_length, 
                            num_walks=self.node2vec_num_walks, p=self.node2vec_p, q=self.node2vec_q, 
                            workers=1, seed=self.random_state, quiet=True)

                # Debugging: Check graph info before fitting
                logger.debug(f"Graph {i}: number of nodes = {len(G.nodes)}, number of edges = {len(G.edges)}")

                model = n2v.fit(window=5, min_count=1, batch_words=4)
                
                # Compute the mean of node embeddings
                emb = np.mean([model.wv[node] for node in G.nodes if node in model.wv], axis=0)

                if np.isnan(emb).any():
                    logger.debug(f"Warning: NaN values encountered in embedding for frame {i}")

                emb_dataset[i] = emb

                # Debug: Check embedding
                logger.debug(f"Embedding saved for frame {i}: {emb[:5]}...")

            logger.info(f"Embeddings saved to {embeddings_file}")
        return embeddings_file

    def _load_node2vec_embeddings_in_chunks(self, embeddings_file, chunk_size=100):
        with h5py.File(embeddings_file, 'r') as f:
            total_frames = len(f['embeddings'])
            embeddings = []

            for start_idx in range(0, total_frames, chunk_size):
                end_idx = min(start_idx + chunk_size, total_frames)
                chunk = f['embeddings'][start_idx:end_idx]
                chunk = np.nan_to_num(chunk, nan=0.0, posinf=0.0, neginf=0.0)  # Clean NaN/Inf
                embeddings.append(chunk)
        
        return np.concatenate(embeddings, axis=0)

    def _incremental_pca(self, embeddings, chunk_size=100):
        ipca = IncrementalPCA(n_components=50)
        for start_idx in range(0, len(embeddings), chunk_size):
            end_idx = min(start_idx + chunk_size, len(embeddings))
            ipca.partial_fit(embeddings[start_idx:end_idx])
        
        reduced_embeddings = ipca.transform(embeddings)
        return reduced_embeddings

    def _incremental_tsne(self, embeddings, chunk_size=100):
        tsne = TSNE(n_components=2, perplexity=self.perplexity, random_state=self.random_state, init="pca", learning_rate="auto")
        n_frames = len(embeddings)
        tsne_embeddings = []

        for start_idx in range(0, n_frames, chunk_size):
            end_idx = min(start_idx + chunk_size, n_frames)
            chunk = embeddings[start_idx:end_idx]
            tsne_embeddings.append(tsne.fit_transform(chunk))
        
        return np.concatenate(tsne_embeddings, axis=0)

    def _cluster_embeddings(self, emb_2d):
        # TODO: DBSCAN can be tuned; eps may need adjustment depending on t-SNE scale
        db = DBSCAN(eps=2.0, min_samples=5)
        cluster_labels = db.fit_predict(emb_2d)
        return cluster_labels

    def _compute_cluster_contact_frequencies(self, graphs, cluster_labels):
        """
        Count how often each protein residue appears in each cluster.
        Only residues (type="residue") are counted.
        """

        cluster_res_counts = {}
        for i, G in enumerate(graphs):
            cluster = cluster_labels[i]
            if cluster not in cluster_res_counts:
                cluster_res_counts[cluster] = Counter()

            if self.ligand_resname not in G:
                logger.debug(f"Frame {i}: ligand not in graph, skipping")
                continue

            for neighbor in G.neighbors(self.ligand_resname):
                if G.nodes[neighbor].get("type") == "residue":
                    cluster_res_counts[cluster][neighbor] += 1

        all_residues = sorted({res for c in cluster_res_counts for res in cluster_res_counts[c]})
        df = pd.DataFrame(0, index=sorted(cluster_res_counts.keys()), columns=all_residues)

        for cluster, counter in cluster_res_counts.items():
            for res, count in counter.items():
                df.loc[cluster, res] = count
                logger.debug(f"Cluster {cluster}: Residue {res} count = {count}")

        return df

    def run(self):
        logger.info("Starting network embedding analysis...")
        graphs = self._generate_graphs()

        embeddings_file = self._compute_node2vec_embeddings(graphs)
        frame_embeddings = self._load_node2vec_embeddings_in_chunks(embeddings_file, chunk_size=100)

        # Apply Incremental PCA
        reduced_embeddings = self._incremental_pca(frame_embeddings, chunk_size=100)

        # Apply Incremental t-SNE
        emb_2d = self._incremental_tsne(reduced_embeddings, chunk_size=100)

        df_emb = pd.DataFrame({
            "Frame": np.arange(len(emb_2d)),
            "Dim1": emb_2d[:, 0],
            "Dim2": emb_2d[:, 1],
        })

        # Plot
        sns.set(style="whitegrid", context="talk")
        plt.figure(figsize=(7, 6))
        sc = plt.scatter(df_emb["Dim1"], df_emb["Dim2"],
                         c=df_emb["Frame"], cmap="viridis",
                         s=60, alpha=0.9, edgecolors="k")
        plt.colorbar(sc, label="Frame index / time progression")
        plt.xlabel("t-SNE 1")
        plt.ylabel("t-SNE 2")
        plt.title("Network Embedding Evolution (contact graph)")
        plt.tight_layout()

        out_plot = os.path.join(self.output_dir, "network_embedding_tsne.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved t-SNE embedding plot to {out_plot}")

        #  Clustering 
        cluster_labels = self._cluster_embeddings(emb_2d)
        df_emb["Cluster"] = cluster_labels

        out_json = os.path.join(self.output_dir, "network_embedding_tsne.json")
        df_emb.to_json(out_json, orient="records", indent=2)
        logger.info(f"Saved t-SNE embedding + cluster data to {out_json}")

        #  Plot t-SNE colored by cluster 
        sns.set(style="whitegrid", context="talk")
        plt.figure(figsize=(7, 6))
        sc = plt.scatter(df_emb["Dim1"], df_emb["Dim2"],
                         c=df_emb["Cluster"], cmap="tab10",
                         s=60, alpha=0.9, edgecolors="k")
        plt.colorbar(sc, label="Cluster ID")
        plt.xlabel("t-SNE 1")
        plt.ylabel("t-SNE 2")
        plt.title("Network Embedding Clusters (contact graph)")
        plt.tight_layout()
        out_plot = os.path.join(self.output_dir, "network_embedding_tsne_clusters.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved cluster-colored t-SNE plot to {out_plot}")

        # Compute cluster-specific residue contact frequencies
        cluster_contact_freq = self._compute_cluster_contact_frequencies(graphs, cluster_labels)
        df_heatmap = pd.DataFrame(cluster_contact_freq).fillna(0).T

        # Helper - sort by residue number for plotting.

        def resid_sort_key(res_label):
            """
            Sort residue labels by numeric residue number.
            Example: ARG15 -> 15, GLY2 -> 2
            """
            match = re.search(r'(\d+)$', res_label)
            if match:
                return int(match.group(1))
            else:
                return float('inf')  # in case label has no number, push to end

        df_heatmap = df_heatmap.loc[sorted(df_heatmap.index, key=resid_sort_key)]

        plt.figure(figsize=(10, 8))
        sns.heatmap(df_heatmap,
                    annot=False,        # show counts
                    fmt="d",           # format as integers
                    cmap="YlGnBu",
                    cbar_kws={"label": "Contact frequency"})  # colorbar label

        plt.ylabel("Cluster")
        plt.xlabel("Residue Pair")
        plt.title("Residue-Ligand Contact Frequency per Cluster")
        plt.tight_layout()

        heatmap_plot = os.path.join(self.output_dir, "cluster_contact_frequencies.png")
        plt.savefig(heatmap_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved cluster contact frequency heatmap to {heatmap_plot}")
        
        # Save numeric data to disk
        out_csv = os.path.join(self.output_dir, "cluster_contact_frequencies.csv")
        df_heatmap.to_csv(out_csv)
        logger.info(f"Saved cluster contact frequencies to {out_csv}")

        return {
            "embedding_data": out_json,
            "embedding_plot": out_plot,
            "cluster_contact_heatmap": heatmap_plot,
            "cluster_contact_csv": out_csv
        }

@register_task(
    "protein_protein_network_embedding",
    category="Post-proc; graph analyses",
    description="Network-based visualisation of protein–protein contact graphs."
)
class ProteinProteinNetworkEmbeddingTask:
    def __init__(self,
                 topology: str,
                 trajectory: str,
                 distance_cutoff: float = 4.0,
                 start: int = 0,
                 stop: int = -1,
                 step: int = 10,
                 output_dir: str = "output_protein_protein_network",
                 node2vec_dim: int = 64,
                 node2vec_walk_length: int = 10,
                 node2vec_num_walks: int = 50,
                 node2vec_p: float = 1.0,
                 node2vec_q: float = 1.0,
                 perplexity: float = 30.0,
                 random_state: int = 42,
                 context: Optional[Dict[str, Any]] = None):

        os.makedirs(output_dir, exist_ok=True)
        self.topology = topology
        self.trajectory = trajectory
        self.distance_cutoff = distance_cutoff
        self.start = start
        self.stop = stop
        self.step = step
        self.output_dir = output_dir
        self.node2vec_dim = node2vec_dim
        self.node2vec_walk_length = node2vec_walk_length
        self.node2vec_num_walks = node2vec_num_walks
        self.node2vec_p = node2vec_p
        self.node2vec_q = node2vec_q
        self.perplexity = perplexity
        self.random_state = random_state
        self.context = context or {}
        self.u = mda.Universe(topology, trajectory)

    def _compute_node2vec_embeddings(self, graphs):

        embeddings_file = os.path.join(self.output_dir, "node2vec_embeddings.h5")

        with h5py.File(embeddings_file, 'w') as f:
            emb_dataset = f.create_dataset("embeddings", 
                                        shape=(len(graphs), self.node2vec_dim), 
                                        dtype=np.float32)

            for i, G in tqdm(enumerate(graphs), total=len(graphs), desc="Node2Vec embeddings"):
                if G.number_of_nodes() < 2:
                    emb_dataset[i] = np.zeros(self.node2vec_dim, dtype=np.float32)
                    logger.info(f"Skipping frame {i} because the graph has fewer than 2 nodes")
                    continue

                logger.debug(f"Processing frame {i} with {G.number_of_nodes()} nodes and {G.number_of_edges()} edges")

                n2v = Node2Vec(G, dimensions=self.node2vec_dim, walk_length=self.node2vec_walk_length, 
                            num_walks=self.node2vec_num_walks, p=self.node2vec_p, q=self.node2vec_q, 
                            workers=1, seed=self.random_state, quiet=True)

                # Debug: Check graph info before fitting
                logger.debug(f"Graph {i}: number of nodes = {len(G.nodes)}, number of edges = {len(G.edges)}")

                model = n2v.fit(window=5, min_count=1, batch_words=4)
                
                # Compute the mean of node embeddings
                emb = np.mean([model.wv[node] for node in G.nodes if node in model.wv], axis=0)

                if np.isnan(emb).any():
                    logger.debug(f"Warning: NaN values encountered in embedding for frame {i}")

                emb_dataset[i] = emb

                # Debug: Check embedding
                logger.debug(f"Embedding saved for frame {i}: {emb[:5]}...")

            logger.info(f"Embeddings saved to {embeddings_file}")
        return embeddings_file
    
    def _load_node2vec_embeddings_in_chunks(self, embeddings_file, chunk_size=100):
        with h5py.File(embeddings_file, 'r') as f:
            total_frames = len(f['embeddings'])
            embeddings = []

            for start_idx in range(0, total_frames, chunk_size):
                end_idx = min(start_idx + chunk_size, total_frames)
                chunk = f['embeddings'][start_idx:end_idx]
                chunk = np.nan_to_num(chunk, nan=0.0, posinf=0.0, neginf=0.0) 
                embeddings.append(chunk)
        
        return np.concatenate(embeddings, axis=0)

    def _incremental_pca(self, embeddings, chunk_size=100):
        ipca = IncrementalPCA(n_components=50)
        for start_idx in range(0, len(embeddings), chunk_size):
            end_idx = min(start_idx + chunk_size, len(embeddings))
            ipca.partial_fit(embeddings[start_idx:end_idx])
        
        reduced_embeddings = ipca.transform(embeddings)
        return reduced_embeddings

    def _tsne(self, embeddings):
        tsne = TSNE(
            n_components=2,
            perplexity=min(self.perplexity, len(embeddings)//3),
            random_state=self.random_state,
            init="pca",
            learning_rate="auto"
        )
        return tsne.fit_transform(embeddings)

    def _cluster_embeddings(self, emb_2d):

        emb_scaled = StandardScaler().fit_transform(emb_2d)

        db = DBSCAN(eps=0.5, min_samples=5)
        return db.fit_predict(emb_scaled)


    def _frame_to_graph_pp(self, ts):
        protein = self.u.select_atoms("protein")

        if len(protein) == 0:
            logger.debug(f"Warning: No protein atoms found at frame {ts.frame}")
            return nx.Graph()

        G = nx.Graph(frame=ts.frame)

        residues = protein.residues

        # Add nodes
        for res in residues:
            resid_label = f"{res.resname}{res.resid}"
            G.add_node(resid_label, type="residue")

        # Add edges
        for i, res_i in enumerate(residues):
            label_i = f"{res_i.resname}{res_i.resid}"

            for j, res_j in enumerate(residues[i + 1:], start=i + 1):
                label_j = f"{res_j.resname}{res_j.resid}"

                # Remove trivial local contacts
                seq_sep = abs(res_i.resid - res_j.resid)
                if seq_sep < 5:
                    continue

                # CA–CA distance
                ca_i = res_i.atoms.select_atoms("name CA")
                ca_j = res_j.atoms.select_atoms("name CA")

                if len(ca_i) == 0 or len(ca_j) == 0:
                    continue

                dist = np.linalg.norm(ca_i.positions[0] - ca_j.positions[0])

                if dist <= 8.0:
                    G.add_edge(label_i, label_j, weight=1.0)

        return G

    def _generate_graphs_pp(self):
        graphs = []
        for ts in tqdm(self.u.trajectory[self.start:self.stop:self.step], desc="Building protein-protein graphs"):     
            G = self._frame_to_graph_pp(ts)
            graphs.append(G)
        return graphs
    
    def _graphs_to_adjacency_embeddings(self, graphs):
        """
        Convert each graph into a flattened adjacency matrix vector.
        Ensures consistent node ordering across frames.
        """
        # Use node list from first graph (assumes consistent residue set)
        node_list = sorted(graphs[0].nodes())

        embeddings = []
        for G in graphs:
            # Ensure all nodes exist
            for node in node_list:
                if node not in G:
                    G.add_node(node)

            A = nx.to_numpy_array(G, nodelist=node_list)
            vec = A[np.triu_indices(len(node_list), k=1)]  # upper triangle
            embeddings.append(vec)

        return np.array(embeddings, dtype=np.float32)

    def run(self):
        logger.info("Starting protein-protein network embedding analysis...")
        graphs = self._generate_graphs_pp()

        # Compute top contacts across trajectory
        from collections import Counter

        contact_counts = Counter()
        for G in graphs:
            for u, v in G.edges:
                pair = tuple(sorted((u, v)))
                contact_counts[pair] += 1

        df_contacts = pd.DataFrame.from_dict(contact_counts, orient="index", columns=["Count"])
        df_contacts["Frequency"] = df_contacts["Count"] / len(graphs)
        df_contacts = df_contacts.sort_values("Frequency", ascending=False).head(30)

        out_csv_contacts = os.path.join(self.output_dir, "top_contacts.csv")
        df_contacts.to_csv(out_csv_contacts)
        logger.info(f"Saved top contacts to {out_csv_contacts}")

        embeddings = self._graphs_to_adjacency_embeddings(graphs)

        # Reduce dimensionality before t-SNE
        pca = PCA(n_components=min(50, embeddings.shape[1]))
        reduced_embeddings = pca.fit_transform(embeddings)

        # t-SNE (global)
        emb_2d = self._tsne(reduced_embeddings)

        df_emb = pd.DataFrame({
            "Frame": np.arange(len(emb_2d)),
            "Dim1": emb_2d[:, 0],
            "Dim2": emb_2d[:, 1],
        })

        # Plot t-SNE
        sns.set(style="whitegrid", context="talk")
        plt.figure(figsize=(7, 6))
        sc = plt.scatter(df_emb["Dim1"], df_emb["Dim2"],
                         c=df_emb["Frame"], cmap="viridis",
                         s=60, alpha=0.9, edgecolors="k")
        plt.colorbar(sc, label="Frame index / time progression")
        plt.xlabel("t-SNE 1")
        plt.ylabel("t-SNE 2")
        plt.title("Protein-Protein Network Embedding Evolution")
        plt.tight_layout()
        out_plot = os.path.join(self.output_dir, "protein_protein_network_tsne.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved t-SNE embedding plot to {out_plot}")

        # Clustering
        cluster_labels = self._cluster_embeddings(emb_2d)
        df_emb["Cluster"] = cluster_labels
        out_json = os.path.join(self.output_dir, "protein_protein_network_tsne.json")
        df_emb.to_json(out_json, orient="records", indent=2)
        logger.info(f"Saved t-SNE embedding + cluster data to {out_json}")

        # Cluster-coloured t-SNE
        sns.set(style="whitegrid", context="talk")
        plt.figure(figsize=(7, 6))
        sc = plt.scatter(df_emb["Dim1"], df_emb["Dim2"],
                         c=df_emb["Cluster"], cmap="tab10",
                         s=60, alpha=0.9, edgecolors="k")
        plt.colorbar(sc, label="Cluster ID")
        plt.xlabel("t-SNE 1")
        plt.ylabel("t-SNE 2")
        plt.title("Protein-Protein Network Embedding Clusters")
        plt.tight_layout()
        out_plot = os.path.join(self.output_dir, "protein_protein_network_tsne_clusters.png")
        plt.savefig(out_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved cluster-colored t-SNE plot to {out_plot}")

        # Compute cluster-specific residue contact frequencies
        cluster_res_counts = self._compute_cluster_contact_frequencies_pp(graphs, cluster_labels)
        df_heatmap = pd.DataFrame(cluster_res_counts).fillna(0)

        # Keep only top N most frequent contacts
        top_n = 50
        total_counts = df_heatmap.sum(axis=0)
        top_pairs = total_counts.sort_values(ascending=False).head(top_n).index
        df_heatmap = df_heatmap[top_pairs]

        plt.figure(figsize=(10, 6))
        sns.heatmap(df_heatmap, annot=False, cmap="YlGnBu")
        plt.xlabel("Cluster")
        plt.ylabel("Residue")
        plt.title("Residue-Residue Contact Frequency per Cluster")
        plt.tight_layout()
        heatmap_plot = os.path.join(self.output_dir, "protein_protein_cluster_contact_frequencies.png")
        plt.savefig(heatmap_plot, dpi=300, bbox_inches="tight")
        plt.close()
        logger.info(f"Saved protein-protein cluster contact frequency heatmap to {heatmap_plot}")

        out_csv = os.path.join(self.output_dir, "protein_protein_cluster_contact_frequencies.csv")
        df_heatmap.to_csv(out_csv)
        logger.info(f"Saved protein-protein cluster contact frequencies to {out_csv}")

        return {
            "embedding_data": out_json,
            "embedding_plot": out_plot,
            "cluster_contact_heatmap": heatmap_plot,
            "cluster_contact_csv": out_csv
        }

    def _compute_cluster_contact_frequencies_pp(self, graphs, cluster_labels):
        """
        Count how often each residue appears in contacts within its cluster.
        """
        from collections import Counter
        cluster_res_counts = {}
        for i, G in enumerate(graphs):
            cluster = cluster_labels[i]
            if cluster not in cluster_res_counts:
                cluster_res_counts[cluster] = Counter()
            for u, v in G.edges:
                pair = tuple(sorted((u, v)))
                cluster_res_counts[cluster][pair] += 1

        all_pairs = sorted({
            pair for c in cluster_res_counts for pair in cluster_res_counts[c]
        })
        df = pd.DataFrame(0, index=cluster_res_counts.keys(), columns=all_pairs)

        for cluster, counter in cluster_res_counts.items():
            for res, count in counter.items():
                df.loc[cluster, res] = count
        
        # Normalise by number of frames
        n_frames = len(graphs)
        df = df / n_frames

        return df

@register_task(
    "mmpbsa",
    category="Post-proc; free energy",
    description="Compute MM/GB(PB)SA binding free energies at beginning and end of trajectory (WIP)."
)
class MMPBSATask:

    def __init__(
        self,
        topology: str,
        trajectory,
        ligand_resname: str = "UNK",
        receptor_selection: str = "protein",
        method: str = "GB",
        igb: int = 8,
        start: int = 0,
        stop: int = -1,
        step: int = 1,
        frame_selection: dict = None,
        decomposition: bool = False,
        entropy: bool = False,
        bootstrap_samples: int = 1000,
        n_threads: int = 4,
        output_dir: str = "output_mmpbsa",
        context: Optional[Dict[str, Any]] = None,
    ):

        self.topology = topology
        self.trajectory = trajectory
        self.ligand_resname = ligand_resname
        self.receptor_selection = receptor_selection

        self.method = method.upper()
        self.igb = igb

        self.start = start
        self.stop = stop
        self.step = step

        self.frame_selection = frame_selection or {}
        self.decomposition = decomposition
        self.entropy = entropy
        self.bootstrap_samples = bootstrap_samples
        self.n_threads = n_threads

        self.output_dir = output_dir
        self.context = context or {}

        os.makedirs(self.output_dir, exist_ok=True)

        self.u = mda.Universe(self.topology, self.trajectory)

    def _write_frames(self, selected_frames, out_xtc):

        with mda.Writer(out_xtc, multiframe=True) as W:

            for frame in tqdm(selected_frames, desc="Writing MMPBSA frames"):

                self.u.trajectory[frame]
                W.write(self.u.atoms)

    def _select_frames_uniform(self):

        traj = self.u.trajectory[self.start:self.stop:self.step]

        total_frames = len(traj)

        mode = self.frame_selection.get("mode", "uniform")

        if mode != "uniform":
            raise ValueError(f"Unsupported frame selection mode: {mode}")

        n_windows = self.frame_selection.get("n_windows", 4)

        indices = np.linspace(
            0,
            total_frames - 1,
            n_windows,
            dtype=int
        )

        selected_frames = [
            self.start + idx * self.step
            for idx in indices
        ]

        logger.info(
            f"Selected {len(selected_frames)} frames "
            f"for MM/PBSA calculation."
        )

        return selected_frames
    
    def _generate_receptor_ligand_topologies(
        self,
        complex_prmtop,
        complex_inpcrd,
    ):
        structure = pmd.load_file(
            complex_prmtop,
            xyz=complex_inpcrd
        )

        ligand = structure[f":{self.ligand_resname}"]

        if len(ligand.atoms) == 0:
            raise RuntimeError(
                f"Ligand {self.ligand_resname} not found"
            )

        receptor = structure[f"!(:{self.ligand_resname})"]

        receptor_prmtop = os.path.join(
            self.output_dir,
            "receptor.prmtop"
        )

        ligand_prmtop = os.path.join(
            self.output_dir,
            "ligand.prmtop"
        )

        receptor.save(
            receptor_prmtop,
            overwrite=True
        )

        ligand.save(
            ligand_prmtop,
            overwrite=True
        )

        return receptor_prmtop, ligand_prmtop

    def run(self):

        logger.info("Starting MM/PBSA analysis...")

        ligand_sel = f"resname {self.ligand_resname}"

        ligand = self.u.select_atoms(ligand_sel)

        if len(ligand) == 0:
            raise ValueError(
                f"No ligand found with selection '{ligand_sel}'"
            )

        receptor = self.u.select_atoms(
            self.receptor_selection
        )

        if len(receptor) == 0:
            raise ValueError("No receptor atoms found.")

        selected_frames = self._select_frames_uniform()

        traj_nc = os.path.join(
            self.output_dir,
            "mmpbsa.nc"
        )

        logger.info("Writing reduced trajectory for MM/PBSA...")

        self._write_frames(
            selected_frames,
            traj_nc
        )

        # ============================================================
        # Build gmx_MMPBSA input
        # ============================================================

        if self.method == "GB":

            input_text = f"""
&general
  interval=1,
  verbose=2,
  keep_files=0,
  entropy={1 if self.entropy else 0},
/

&gb
  igb={self.igb},
/
"""

        elif self.method == "PB":

            input_text = """
&general
  interval=1,
  verbose=2,
  keep_files=0,
/

&pb
/
"""

        else:
            raise ValueError(
                f"Unsupported MMPBSA method: {self.method}"
            )

        input_file = os.path.join(
            self.output_dir,
            "mmpbsa.in"
        )

        with open(input_file, "w") as f:
            f.write(input_text)

        # ============================================================
        # Generate AMBER topologies
        # ============================================================

        (
            complex_prmtop,
            receptor_prmtop,
            ligand_prmtop,
        ) = self._generate_amber_topologies()

        # ============================================================
        # Run AmberTools MMPBSA.py
        # ============================================================

        logger.info("Running AmberTools MMPBSA.py...")

        output_prefix = os.path.join(
            self.output_dir,
            "FINAL_RESULTS"
        )

        cmd = [
            "MMPBSA.py",

            "-O",

            "-i",
            input_file,

            "-sp",
            complex_prmtop,

            "-cp",
            complex_prmtop,

            "-rp",
            receptor_prmtop,

            "-lp",
            ligand_prmtop,

            "-y",
            traj_nc,

            "-o",
            output_prefix + ".dat",

            "-eo",
            output_prefix + ".csv",
        ]

        if self.decomposition:

            cmd.extend([
                "-do",
                os.path.join(
                    self.output_dir,
                    "decomposition.dat"
                )
            ])

        logger.debug("Executing command:")
        logger.debug(" ".join(cmd))

        subprocess.run(
            cmd,
            check=True
        )

        # ============================================================
        # Parse results
        # ============================================================

        csv_file = output_prefix + ".csv"

        if not os.path.exists(csv_file):
            raise FileNotFoundError(
                f"MMPBSA results not found: {csv_file}"
            )

        df = pd.read_csv(csv_file)

        mean_dg = None

        for col in df.columns:

            if "TOTAL" in col.upper():

                mean_dg = df[col].mean()
                break

        summary = {
            "method": self.method,
            "igb": self.igb,
            "frames": len(selected_frames),
            "mean_binding_energy_kcal_mol": (
                float(mean_dg)
                if mean_dg is not None
                else None
            ),
        }

        summary_json = os.path.join(
            self.output_dir,
            "summary.json"
        )

        with open(summary_json, "w") as f:
            json.dump(summary, f, indent=2)

        logger.info(
            f"MM/PBSA complete. "
            f"Mean ΔG = {summary['mean_binding_energy_kcal_mol']}"
        )

        return {
            "summary": summary_json,
            "results_csv": csv_file,
            "results_dat": output_prefix + ".dat",
        }

class GPCRGenericNumberMapper:
    """
    Map GPCRdb generic positions onto an MDAnalysis receptor
    selection using sequence alignment.

    The mapping is based on sequence identity, not on assuming
    that topology residue numbers equal UniProt positions.
    """

    def __init__(self, receptor, entry_name="gpr75_human"):

        self.receptor = receptor
        self.entry_name = entry_name

        self.residues = list(receptor.residues)

        self.topology_sequence = "".join(
            seq1(res.resname, custom_map={"HID": "H",
                                          "HIE": "H",
                                          "HIP": "H",
                                          "CYX": "C",
                                          "ASH": "D",
                                          "GLH": "E",
                                          "LYN": "K"})
            for res in self.residues
        )

        self.mapping = self._build_mapping()

    @staticmethod
    def _generic_label(record):

        # Prefer GPCRdb's structural generic numbering.
        generic = record.get("generic_number")

        if isinstance(generic, dict):
            generic = generic.get("label")

        if generic:
            match = re.fullmatch(
                r"(\d+)x(\d+)",
                str(generic),
            )

            if match:
                return (
                    f"{match.group(1)}x{match.group(2)}"
                )

        # Fallback: display numbering may contain
        # combined Ballesteros-Weinstein and GPCRdb labels,
        # e.g. "3.50x50".
        display = record.get("display_generic_number")

        if isinstance(display, dict):
            display = display.get("label")

        if display:

            match = re.fullmatch(
                r"(\d+)\.(\d+)x(\d+)",
                str(display),
            )

            if match:

                helix = match.group(1)
                gpcr_position = match.group(3)

                return f"{helix}x{gpcr_position}"

        return None

    def _build_mapping(self):

        url = (
            "https://gpcrdb.org/services/residues/extended/"
            f"{self.entry_name}/"
        )

        response = requests.get(url, timeout=30)
        response.raise_for_status()

        records = response.json()

        if not isinstance(records, list) or not records:
            raise ValueError("GPCRdb returned no residue records.")

        records = sorted(
            records,
            key=lambda r: int(r["sequence_number"]),
        )

        reference_sequence = "".join(
            r["amino_acid"] for r in records
        )

        aligner = PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score = 2.0
        aligner.mismatch_score = -2.0
        aligner.open_gap_score = -5.0
        aligner.extend_gap_score = -0.5

        alignment = aligner.align(
            reference_sequence,
            self.topology_sequence,
        )[0]

        ref_indices, topology_indices = alignment.indices

        mapping = {}
        matched = 0
        compared = 0

        for ref_idx, top_idx in zip(
            ref_indices,
            topology_indices,
        ):

            if ref_idx < 0 or top_idx < 0:
                continue

            compared += 1

            record = records[int(ref_idx)]
            residue = self.residues[int(top_idx)]

            if (
                reference_sequence[int(ref_idx)]
                != self.topology_sequence[int(top_idx)]
            ):
                continue

            matched += 1

            generic = self._generic_label(record)

            if generic is not None:
                mapping[generic] = residue

        identity = matched / max(compared, 1)

        if identity < 0.80:
            raise ValueError(
                "Poor GPCRdb-to-topology sequence mapping: "
                f"identity={identity:.3f}"
            )

        if not mapping:
            raise ValueError(
                "No generic positions mapped to topology."
            )

        required_positions = [
            "3x40",
            "3x50",
            "5x50",
            "6x44",
            "6x48",
            "7x49",
            "7x53",
        ]

        mapped_positions = [
            position
            for position in required_positions
            if position in mapping
        ]

        missing_positions = [
            position
            for position in required_positions
            if position not in mapping
        ]

        logger.info(
            "GPCRdb microswitch mapping: %d/%d positions mapped.",
            len(mapped_positions),
            len(required_positions),
        )

        for position in mapped_positions:

            residue = mapping[position]

            logger.info(
                "GPCRdb %s -> topology residue %s %d",
                position,
                residue.resname,
                residue.resid,
            )

        if missing_positions:

            logger.warning(
                "Missing GPCRdb microswitch positions: %s",
                missing_positions,
            )

        if not mapped_positions:

            raise ValueError(
                "No canonical microswitch positions mapped. "
                "Check GPCRdb generic-number parsing and "
                "receptor sequence alignment."
            )


        return mapping

    def get(self, generic_position):

        return self.mapping.get(generic_position)

    def report(self):

        return {
            position: {
                "resid": int(res.resid),
                "resname": str(res.resname),
                "resindex": int(res.ix),
            }
            for position, res in self.mapping.items()
        }

@register_task(
    "vhh_structural_descriptors",
    category="Post-proc; traj analyses",
    description=(
        "Calculate VHH compatibility, ECL state, "
        "ECL geometry and global receptor descriptors."
    ),
)
class VHHStructuralDescriptorsTask:

    def __init__(
        self,
        topology,
        trajectory,
        receptor_chains,
        vhh_chains,
        ecl_regions,
        tm_regions=None,
        contact_cutoff=4.5,
        clash_cutoff=2.5,
        intraloop_sequence_separation=3,
        start=0,
        stop=-1,
        step=1,
        output_dir="output_vhh_descriptors",
    ):

        self.topology = topology
        self.trajectory = trajectory

        self.receptor_chains = receptor_chains
        self.vhh_chains = vhh_chains

        self.ecl_regions = ecl_regions
        self.tm_regions = tm_regions or {}

        self.contact_cutoff = float(contact_cutoff)
        self.clash_cutoff = float(clash_cutoff)

        self.intraloop_sequence_separation = int(
            intraloop_sequence_separation
        )

        self.start = start
        self.stop = stop
        self.step = step

        self.output_dir = output_dir

        os.makedirs(self.output_dir, exist_ok=True)

        self.u = mda.Universe(
            self.topology,
            self.trajectory,
        )

        self.ref = mda.Universe(
            self.topology,
            self.trajectory,
        )

        self._prepare_selections()

        self.gpcr_mapper = GPCRGenericNumberMapper(
            receptor=self.receptor,
            entry_name="gpr75_human",
        )

    # --------------------------------------------------
    # Atom selections
    # --------------------------------------------------

    @staticmethod
    def _chain_selection(chains):

        if not chains:
            raise ValueError("At least one chain must be specified.")

        return "(" + " or ".join(
            f"(segid {chain} or chainID {chain})"
            for chain in chains
        ) + ")"

    @staticmethod
    def _heavy_atoms(group):

        return group.select_atoms(
            "not name H* and not type H"
        )

    @staticmethod
    def _ca_atoms(group):

        return group.select_atoms("name CA")

    @staticmethod
    def _centroid(group):

        return group.positions.mean(axis=0)

    def _prepare_selections(self):

        receptor_sel = self._chain_selection(
            self.receptor_chains
        )

        vhh_sel = self._chain_selection(
            self.vhh_chains
        )

        self.receptor = self.u.select_atoms(
            f"({receptor_sel}) and protein"
        )

        self.vhh = self.u.select_atoms(
            f"({vhh_sel}) and protein"
        )

        if not len(self.receptor):
            raise ValueError("Receptor selection is empty.")

        if not len(self.vhh):
            raise ValueError("VHH selection is empty.")

        self.receptor_ca = self._ca_atoms(
            self.receptor
        )

        self.vhh_ca = self._ca_atoms(
            self.vhh
        )

        if not len(self.receptor_ca) or not len(self.vhh_ca):
            raise ValueError(
                "Both receptor and VHH require C-alpha atoms."
            )

        self.receptor_heavy = self._heavy_atoms(
            self.receptor
        )

        self.vhh_heavy = self._heavy_atoms(
            self.vhh
        )

        # Reference selections use identical atom ordering.

        self.ref_receptor_ca = self.ref.atoms[
            self.receptor_ca.indices
        ]

        self.ref_vhh_ca = self.ref.atoms[
            self.vhh_ca.indices
        ]

        # ECL selections.

        self.ecl = {}

        for name, bounds in self.ecl_regions.items():

            if len(bounds) != 2:
                raise ValueError(
                    f"{name}: expected [start_resid, end_resid]"
                )

            first, last = bounds

            if first > last:
                raise ValueError(
                    f"{name}: residue range is reversed."
                )

            group = self.receptor.select_atoms(
                f"resid {first}:{last}"
            )

            ca = self._ca_atoms(group)

            if len(ca) < 3:
                raise ValueError(
                    f"{name}: fewer than three CA atoms found."
                )

            self.ecl[name] = {
                "all": group,
                "heavy": self._heavy_atoms(group),
                "ca": ca,
            }

        # Optional TM selections.

        self.tm = {}

        for name, bounds in self.tm_regions.items():

            first, last = bounds

            group = self.receptor.select_atoms(
                f"resid {first}:{last} and name CA"
            )

            if not len(group):
                raise ValueError(
                    f"{name}: no CA atoms found."
                )

            self.tm[name] = group

        logger.info(
            "Prepared selections: receptor=%d atoms, "
            "VHH=%d atoms, ECL regions=%s",
            len(self.receptor),
            len(self.vhh),
            list(self.ecl),
        )

    # --------------------------------------------------
    # Geometry utilities
    # --------------------------------------------------

    @staticmethod
    def _distance(a, b):

        return float(
            np.linalg.norm(a - b)
        )

    @staticmethod
    def _radius_of_gyration(positions):

        centroid = positions.mean(axis=0)

        return float(
            np.sqrt(
                np.mean(
                    np.sum(
                        (positions - centroid) ** 2,
                        axis=1,
                    )
                )
            )
        )

    @staticmethod
    def _minimum_distance(group_a, group_b):

        if not len(group_a) or not len(group_b):
            return np.nan

        tree = cKDTree(group_b.positions)

        distances, _ = tree.query(
            group_a.positions,
            k=1,
        )

        return float(np.min(distances))

    @staticmethod
    def _atom_contact_count(group_a, group_b, cutoff):

        if not len(group_a) or not len(group_b):
            return 0

        tree_a = cKDTree(group_a.positions)
        tree_b = cKDTree(group_b.positions)

        return int(
            tree_a.count_neighbors(tree_b, cutoff)
        )

    @staticmethod
    def _residue_contact_pairs(group_a, group_b, cutoff):

        tree_a = cKDTree(group_a.positions)
        tree_b = cKDTree(group_b.positions)

        neighbours = tree_a.query_ball_tree(
            tree_b,
            cutoff,
        )

        pairs = set()

        for i, indices in enumerate(neighbours):

            atom_a = group_a[i]

            for j in indices:

                atom_b = group_b[j]

                pairs.add(
                    (
                        int(atom_a.resid),
                        int(atom_b.resid),
                    )
                )

        return pairs

    def _intraloop_contacts(self, ca):

        positions = ca.positions

        tree = cKDTree(positions)

        pairs = tree.query_pairs(
            self.contact_cutoff
        )

        count = 0

        for i, j in pairs:

            sequence_separation = abs(
                int(ca[i].resid) -
                int(ca[j].resid)
            )

            if (
                sequence_separation
                >= self.intraloop_sequence_separation
            ):
                count += 1

        return count

    @staticmethod
    def _tip_atoms(ca):

        # Operational definition:
        # the middle three CA atoms in sequence order.

        n = len(ca)

        middle = n // 2

        start = max(0, middle - 1)
        stop = min(n, start + 3)

        return ca[start:stop]

    # --------------------------------------------------
    # Reference preparation
    # --------------------------------------------------

    def _prepare_reference(self, first_frame):

        self.ref.trajectory[first_frame]

        self.reference_receptor = (
            self.ref_receptor_ca.positions.copy()
        )

        self.reference_vhh_centroid = (
            self._centroid(self.ref_vhh_ca)
        )

        self.reference_ecl = {}

        for name, groups in self.ecl.items():

            ref_ca = self.ref.atoms[
                groups["ca"].indices
            ]

            ref_tip = self.ref.atoms[
                self._tip_atoms(groups["ca"]).indices
            ]

            self.reference_ecl[name] = {
                "ca": ref_ca.positions.copy(),
                "centroid": self._centroid(ref_ca),
                "tip": self._centroid(ref_tip),
            }

    # --------------------------------------------------
    # VHH compatibility
    # --------------------------------------------------

    def _vhh_compatibility(self):

        results = {}

        results["interface_atom_contacts"] = (
            self._atom_contact_count(
                self.receptor_heavy,
                self.vhh_heavy,
                self.contact_cutoff,
            )
        )

        results["interface_clashes"] = (
            self._atom_contact_count(
                self.receptor_heavy,
                self.vhh_heavy,
                self.clash_cutoff,
            )
        )

        results["interface_min_distance_A"] = (
            self._minimum_distance(
                self.receptor_heavy,
                self.vhh_heavy,
            )
        )

        pairs = self._residue_contact_pairs(
            self.receptor_heavy,
            self.vhh_heavy,
            self.contact_cutoff,
        )

        results["interface_residue_pairs"] = len(pairs)

        for name, groups in self.ecl.items():

            prefix = name.lower()

            results[
                f"{prefix}_vhh_atom_contacts"
            ] = self._atom_contact_count(
                groups["heavy"],
                self.vhh_heavy,
                self.contact_cutoff,
            )

            results[
                f"{prefix}_vhh_min_distance_A"
            ] = self._minimum_distance(
                groups["heavy"],
                self.vhh_heavy,
            )

            results[
                f"{prefix}_vhh_residue_pairs"
            ] = len(
                self._residue_contact_pairs(
                    groups["heavy"],
                    self.vhh_heavy,
                    self.contact_cutoff,
                )
            )

        return results, pairs

    # --------------------------------------------------
    # ECL state and geometry
    # --------------------------------------------------

    def _ecl_descriptors(self):

        results = {}

        for name, groups in self.ecl.items():

            prefix = name.lower()

            ca = groups["ca"]

            reference = self.reference_ecl[name]

            centroid = self._centroid(ca)

            tip = self._tip_atoms(ca)

            tip_centroid = self._centroid(tip)

            # ECL state.

            results[f"{prefix}_rmsd_A"] = float(
                rmsd(
                    ca.positions,
                    reference["ca"],
                    center=False,
                    superposition=False,
                )
            )

            results[f"{prefix}_rg_A"] = (
                self._radius_of_gyration(
                    ca.positions
                )
            )

            results[f"{prefix}_intraloop_contacts"] = (
                self._intraloop_contacts(ca)
            )

            # Contacts with receptor excluding the loop itself.

            other_receptor = self.receptor_heavy[
                ~np.isin(
                    self.receptor_heavy.indices,
                    groups["heavy"].indices,
                )
            ]

            results[
                f"{prefix}_receptor_contacts"
            ] = self._atom_contact_count(
                groups["heavy"],
                other_receptor,
                self.contact_cutoff,
            )

            # ECL geometry.

            results[
                f"{prefix}_centroid_displacement_A"
            ] = self._distance(
                centroid,
                reference["centroid"],
            )

            results[
                f"{prefix}_tip_displacement_A"
            ] = self._distance(
                tip_centroid,
                reference["tip"],
            )

            results[
                f"{prefix}_tip_vhh_distance_A"
            ] = self._minimum_distance(
                tip,
                self.vhh_heavy,
            )

            results[
                f"{prefix}_tip_core_distance_A"
            ] = self._distance(
                tip_centroid,
                self._centroid(self.receptor_ca),
            )

        return results

    # --------------------------------------------------
    # Global state
    # --------------------------------------------------

    def _global_descriptors(self):

        results = {}

        results["receptor_rmsd_A"] = float(
            rmsd(
                self.receptor_ca.positions,
                self.reference_receptor,
                center=False,
                superposition=False,
            )
        )

        vhh_centroid = self._centroid(
            self.vhh_ca
        )

        receptor_centroid = self._centroid(
            self.receptor_ca
        )

        results["vhh_centroid_displacement_A"] = (
            self._distance(
                vhh_centroid,
                self.reference_vhh_centroid,
            )
        )

        results["vhh_receptor_centroid_distance_A"] = (
            self._distance(
                vhh_centroid,
                receptor_centroid,
            )
        )

        if "TM3" in self.tm and "TM6" in self.tm:

            results["tm3_tm6_distance_A"] = (
                self._distance(
                    self._centroid(self.tm["TM3"]),
                    self._centroid(self.tm["TM6"]),
                )
            )

        else:

            results["tm3_tm6_distance_A"] = np.nan

        return results

    @staticmethod
    def _residue_atom(residue, atom_name):

        if residue is None:
            return None

        atoms = residue.atoms.select_atoms(
            f"name {atom_name}"
        )

        if len(atoms) != 1:
            return None

        return atoms[0]


    @staticmethod
    def _atom_distance(atom_a, atom_b):

        if atom_a is None or atom_b is None:
            return np.nan

        return float(
            np.linalg.norm(
                atom_a.position - atom_b.position
            )
        )


    @staticmethod
    def _dihedral_atoms(a, b, c, d):

        if any(x is None for x in (a, b, c, d)):
            return np.nan

        angle = calc_dihedrals(
            a.position,
            b.position,
            c.position,
            d.position,
        )

        return float(np.degrees(angle))


    @classmethod
    def _chi1(cls, residue):

        if residue is None:
            return np.nan

        # Most residues use CG; branched and sulfur-containing
        # side chains require different fourth atoms.
        fourth = {
            "VAL": "CG1",
            "ILE": "CG1",
            "THR": "OG1",
            "SER": "OG",
            "CYS": "SG",
            "CYX": "SG",
        }.get(residue.resname, "CG")

        atoms = [
            cls._residue_atom(residue, name)
            for name in ("N", "CA", "CB", fourth)
        ]

        return cls._dihedral_atoms(*atoms)


    @classmethod
    def _chi2(cls, residue):

        if residue is None:
            return np.nan

        fourth = {
            "PHE": "CD1",
            "TYR": "CD1",
            "TRP": "CD1",
            "HIS": "ND1",
            "ILE": "CD1",
            "LEU": "CD1",
            "ASN": "OD1",
            "ASP": "OD1",
            "GLN": "CD",
            "GLU": "CD",
            "ARG": "CD",
            "LYS": "CD",
            "MET": "SD",
        }.get(residue.resname)

        if fourth is None:
            return np.nan

        third = "CG1" if residue.resname == "ILE" else "CG"

        atoms = [
            cls._residue_atom(residue, name)
            for name in ("CA", "CB", third, fourth)
        ]

        return cls._dihedral_atoms(*atoms)


    @staticmethod
    def _minimum_residue_distance(residue_a, residue_b):

        if residue_a is None or residue_b is None:
            return np.nan

        atoms_a = residue_a.atoms.select_atoms(
            "not name H* and not type H"
        )

        atoms_b = residue_b.atoms.select_atoms(
            "not name H* and not type H"
        )

        if not len(atoms_a) or not len(atoms_b):
            return np.nan

        return VHHStructuralDescriptorsTask._minimum_distance(
            atoms_a,
            atoms_b,
        )

    def _microswitch_descriptors(self):

        results = {}

        positions = {
            "HRL_R": "3x50",
            "CLF_L": "3x40",
            "CLF_C": "5x50",
            "CLF_F": "6x44",
            "CWXP_W": "6x48",
            "NPXXY_N": "7x49",
            "NPXXY_Y": "7x53",
        }

        residues = {
            name: self.gpcr_mapper.get(position)
            for name, position in positions.items()
        }

        # Individual side-chain rotamers.
        for name, residue in residues.items():

            prefix = name.lower()

            results[f"{prefix}_chi1_deg"] = (
                self._chi1(residue)
            )

            results[f"{prefix}_chi2_deg"] = (
                self._chi2(residue)
            )

        # PIF network.
        pif_pairs = [
            ("CLF_L", "CLF_C"),
            ("CLF_L", "CLF_F"),
            ("CLF_C", "CLF_F"),
        ]

        for first, second in pif_pairs:

            results[
                f"{first.lower()}_{second.lower()}_min_distance_A"
            ] = self._minimum_residue_distance(
                residues[first],
                residues[second],
            )

        # DRY arginine to the nominal TM6 ionic-lock partner.
        # This is only meaningful when the actual residue at
        # 6x30 is acidic.
        arg = residues["HRL_R"]
        partner = self.gpcr_mapper.get("6x30")

        if (
            arg is not None
            and arg.resname == "ARG"
            and partner is not None
            and partner.resname in ("ASP", "GLU")
        ):

            arg_atoms = arg.atoms.select_atoms(
                "name NH1 NH2 NE"
            )

            acid_names = (
                "OD1 OD2"
                if partner.resname == "ASP"
                else "OE1 OE2"
            )

            acid_atoms = partner.atoms.select_atoms(
                f"name {acid_names}"
            )

            results["ionic_lock_distance_A"] = (
                self._minimum_distance(
                    arg_atoms,
                    acid_atoms,
                )
            )

        else:

            results["ionic_lock_distance_A"] = np.nan

        # NPxxY region.
        results["np_xxy_n_y_distance_A"] = (
            self._minimum_residue_distance(
                residues["NPXXY_N"],
                residues["NPXXY_Y"],
            )
        )

        return results

    def _ecl_backbone_dihedrals(self):

        results = {}

        for region_name, groups in self.ecl.items():

            residues = list(groups["all"].residues)

            for i, residue in enumerate(residues):

                prefix = (
                    f"{region_name.lower()}_"
                    f"res{int(residue.resid)}"
                )

                phi = np.nan
                psi = np.nan

                # Phi: C(i-1), N(i), CA(i), C(i)
                if i > 0:

                    previous = residues[i - 1]

                    if int(residue.resid) - int(previous.resid) == 1:

                        phi = self._dihedral_atoms(
                            self._residue_atom(previous, "C"),
                            self._residue_atom(residue, "N"),
                            self._residue_atom(residue, "CA"),
                            self._residue_atom(residue, "C"),
                        )

                # Psi: N(i), CA(i), C(i), N(i+1)
                if i < len(residues) - 1:

                    following = residues[i + 1]

                    if int(following.resid) - int(residue.resid) == 1:

                        psi = self._dihedral_atoms(
                            self._residue_atom(residue, "N"),
                            self._residue_atom(residue, "CA"),
                            self._residue_atom(residue, "C"),
                            self._residue_atom(following, "N"),
                        )

                results[f"{prefix}_phi_deg"] = phi
                results[f"{prefix}_psi_deg"] = psi

        return results

    # --------------------------------------------------
    # Main execution
    # --------------------------------------------------

    def run(self):

        logger.info(
            "Starting VHH structural descriptor analysis..."
        )

        frame_indices = list(
            range(len(self.u.trajectory))[
                slice(
                    self.start,
                    self.stop,
                    self.step,
                )
            ]
        )

        if not frame_indices:
            raise ValueError(
                "No trajectory frames selected."
            )

        first_frame = frame_indices[0]

        self._prepare_reference(first_frame)

        # --------------------------------------------------
        # Reconstruct continuous simulation time
        # --------------------------------------------------

        # MDAnalysis concatenates the DCD segments into a
        # single trajectory with globally indexed frames.
        #
        # Individual DCD files may reset their timestamps,
        # so use the global frame index and frame spacing.

        dt_ps = float(self.u.trajectory.dt)

        if not np.isfinite(dt_ps) or dt_ps <= 0:
            raise ValueError(
                f"Invalid trajectory frame spacing: {dt_ps} ps"
            )

        # Preserve the timestamp of the first trajectory frame.
        self.u.trajectory[0]
        initial_time_ps = float(self.u.trajectory.ts.time)

        logger.info(
            "Reconstructing continuous trajectory time: "
            "dt=%.3f ps, initial_time=%.3f ps",
            dt_ps,
            initial_time_ps,
        )

        rows = []

        contact_records = []

        # Align using receptor CA atoms.
        #
        # This alignment changes only this task's Universe.
        # Other post-processing tasks create their own Universes.

        for frame_idx in frame_indices:

            ts = self.u.trajectory[frame_idx]

            # Continuous simulation time across DCD segments.
            time_ns = (
                initial_time_ps + frame_idx * dt_ps
            ) / 1000.0

            align.alignto(
                self.receptor_ca,
                self.ref_receptor_ca,
                select="all",
            )

            row = {
                "frame": int(frame_idx),
                "time_ns": float(time_ns),
            }

            compatibility, pairs = (
                self._vhh_compatibility()
            )

            row.update(compatibility)

            row.update(
                self._ecl_descriptors()
            )

            row.update(
                self._global_descriptors()
            )

            row.update(
                self._microswitch_descriptors()
            )

            row.update(
                self._ecl_backbone_dihedrals()
            )

            rows.append(row)

            for receptor_resid, vhh_resid in sorted(pairs):

                contact_records.append(
                    {
                        "frame": int(frame_idx),
                        "time_ns": float(time_ns),
                        "receptor_resid": receptor_resid,
                        "vhh_resid": vhh_resid,
                    }
                )

        # --------------------------------------------------
        # Save frame-level descriptors
        # --------------------------------------------------

        df = pd.DataFrame(rows)

        descriptor_path = os.path.join(
            self.output_dir,
            "frame_descriptors.csv",
        )

        df.to_csv(
            descriptor_path,
            index=False,
        )

        # --------------------------------------------------
        # Save residue contact data
        # --------------------------------------------------

        contacts_df = pd.DataFrame(
            contact_records,
            columns=[
                "frame",
                "time_ns",
                "receptor_resid",
                "vhh_resid",
            ],
        )

        contacts_path = os.path.join(
            self.output_dir,
            "residue_contacts.csv",
        )

        contacts_df.to_csv(
            contacts_path,
            index=False,
        )

        # --------------------------------------------------
        # Save descriptor summary
        # --------------------------------------------------

        summary = df.drop(
            columns=["frame", "time_ns"]
        ).describe().T

        summary_path = os.path.join(
            self.output_dir,
            "descriptor_summary.csv",
        )

        summary.to_csv(summary_path)

        # --------------------------------------------------
        # Save metadata
        # --------------------------------------------------

        metadata = {
            "topology": self.topology,
            "trajectory": self.trajectory,
            "receptor_chains": self.receptor_chains,
            "vhh_chains": self.vhh_chains,
            "ecl_regions": self.ecl_regions,
            "tm_regions": self.tm_regions,
            "contact_cutoff_A": self.contact_cutoff,
            "clash_cutoff_A": self.clash_cutoff,
            "intraloop_sequence_separation":
                self.intraloop_sequence_separation,
            "start": self.start,
            "stop": self.stop,
            "step": self.step,
            "reference_frame": first_frame,
            "n_frames": len(df),
            "alignment": "receptor_CA",
            "reference": "first_analysed_frame",
            "time_reconstruction": {
                "method": "global_frame_index",
                "dt_ps": dt_ps,
                "initial_time_ps": initial_time_ps,
                "continuous_across_segments": True,
            },
            "gpcrdb_entry": "gpr75_human",
            "gpcrdb_mapping": self.gpcr_mapper.report(),
        }

        metadata_path = os.path.join(
            self.output_dir,
            "metadata.json",
        )

        with open(metadata_path, "w") as f:

            json.dump(
                metadata,
                f,
                indent=2,
            )

        logger.info(
            "VHH descriptor analysis complete: %d frames",
            len(df),
        )

        return {
            "frame_descriptors": descriptor_path,
            "residue_contacts": contacts_path,
            "summary": summary_path,
            "metadata": metadata_path,
        }

@register_task(
    "vhh_replicate_analysis",
    category="Post-proc; replicate analyses",
    description=(
        "Combine and visualise VHH structural descriptors "
        "across independent MD replicates."
    ),
)
class VHHReplicateAnalysisTask:

    def __init__(
        self,
        replicates,
        output_dir,
        descriptor_subdir="vhh_structural_descriptors",
        rolling_window=10,
        top_contacts=30,
        plot_descriptors="all",
        dpi=200,
        ensemble_plots=None,
    ):

        self.replicates = replicates
        self.output_dir = output_dir
        self.descriptor_subdir = descriptor_subdir

        self.rolling_window = int(rolling_window)
        self.top_contacts = int(top_contacts)
        self.plot_descriptors = plot_descriptors
        self.dpi = int(dpi)

        self.ensemble_plots = ensemble_plots or {}

        if not isinstance(self.replicates, dict) or not self.replicates:
            raise ValueError(
                "'replicates' must be a non-empty mapping."
            )

        if self.rolling_window < 1:
            raise ValueError("rolling_window must be >= 1.")

        if self.top_contacts < 1:
            raise ValueError("top_contacts must be >= 1.")

        if self.dpi < 1:
            raise ValueError("dpi must be >= 1.")

        if (
            self.plot_descriptors != "all"
            and not isinstance(self.plot_descriptors, list)
        ):
            raise TypeError(
                "plot_descriptors must be 'all' or a list."
            )

        os.makedirs(self.output_dir, exist_ok=True)

        # --------------------------------------------------
        # Plot directory organisation
        # --------------------------------------------------

        self.plot_dir = os.path.join(
            self.output_dir,
            "plots",
        )

        self.plot_dirs = {}

        for analysis_type in ["replicates", "ensemble"]:

            for plot_type in [
                "timeseries",
                "distributions",
                "summary",
                "contacts",
                "microswitches",
                "ecl2_dihedrals",
            ]:

                path = os.path.join(
                    self.plot_dir,
                    analysis_type,
                    plot_type,
                )

                os.makedirs(
                    path,
                    exist_ok=True,
                )

                self.plot_dirs[
                    (analysis_type, plot_type)
                ] = path

    # ==========================================================
    # Input loading
    # ==========================================================

    def _load_replicates(self):

        descriptor_tables = []
        contact_tables = []
        metadata = {}

        logger.info(
            "Loading %d replicate datasets...",
            len(self.replicates),
        )

        for replicate, directory in self.replicates.items():

            analysis_dir = os.path.join(
                directory,
                self.descriptor_subdir,
            )

            descriptor_path = os.path.join(
                analysis_dir,
                "frame_descriptors.csv",
            )

            contact_path = os.path.join(
                analysis_dir,
                "residue_contacts.csv",
            )

            metadata_path = os.path.join(
                analysis_dir,
                "metadata.json",
            )

            required_files = [
                descriptor_path,
                contact_path,
                metadata_path,
            ]

            for path in required_files:

                if not os.path.isfile(path):
                    raise FileNotFoundError(
                        f"Missing file for {replicate}: {path}"
                    )

            df = pd.read_csv(descriptor_path)
            contacts = pd.read_csv(contact_path)

            with open(metadata_path, "r") as f:
                meta = json.load(f)

            required_columns = {"frame", "time_ns"}

            if not required_columns.issubset(df.columns):
                raise ValueError(
                    f"{replicate}: missing frame/time columns."
                )

            if df.empty:
                raise ValueError(
                    f"{replicate}: descriptor table is empty."
                )

            if df["frame"].duplicated().any():
                raise ValueError(
                    f"{replicate}: duplicate frame identifiers."
                )

            if df[["frame", "time_ns"]].isna().any().any():
                raise ValueError(
                    f"{replicate}: missing frame/time values."
                )

            if not df["time_ns"].is_monotonic_increasing:
                raise ValueError(
                    f"{replicate}: time is not increasing."
                )

            if df["time_ns"].duplicated().any():
                raise ValueError(
                    f"{replicate}: duplicate timestamps."
                )

            if int(meta.get("n_frames", -1)) != len(df):
                raise ValueError(
                    f"{replicate}: metadata frame count "
                    "does not match descriptor table."
                )

            required_contact_columns = {
                "frame",
                "receptor_resid",
                "vhh_resid",
            }

            if not required_contact_columns.issubset(
                contacts.columns
            ):
                raise ValueError(
                    f"{replicate}: invalid contact table."
                )

            if not contacts.empty:

                if contacts[
                    ["frame", "receptor_resid", "vhh_resid"]
                ].isna().any().any():
                    raise ValueError(
                        f"{replicate}: null contact identifiers."
                    )

                if not contacts["frame"].isin(df["frame"]).all():
                    raise ValueError(
                        f"{replicate}: contacts reference "
                        "frames absent from descriptor table."
                    )

            df["replicate"] = replicate
            contacts["replicate"] = replicate

            descriptor_tables.append(df)
            contact_tables.append(contacts)

            metadata[replicate] = meta

            logger.info(
                "Loaded %s: %d frames, %d contact records",
                replicate,
                len(df),
                len(contacts),
            )

        # ------------------------------------------------------
        # Validate compatible descriptor definitions
        # ------------------------------------------------------

        reference = next(iter(metadata.values()))

        compatibility_keys = [
            "receptor_chains",
            "vhh_chains",
            "ecl_regions",
            "tm_regions",
            "contact_cutoff_A",
            "clash_cutoff_A",
            "intraloop_sequence_separation",
            "alignment",
            "reference",
            "gpcrdb_entry",
            "gpcrdb_mapping",
        ]

        for replicate, meta in metadata.items():

            for key in compatibility_keys:

                if meta.get(key) != reference.get(key):
                    raise ValueError(
                        f"Incompatible metadata for {replicate}: "
                        f"'{key}' differs between replicates."
                    )

        reference_columns = set(
            descriptor_tables[0].columns
        )

        for replicate, df in zip(
            self.replicates,
            descriptor_tables,
        ):

            if set(df.columns) != reference_columns:
                raise ValueError(
                    f"{replicate}: descriptor columns differ "
                    "from the first replicate."
                )

        # Ensure descriptor columns are numeric.
        descriptor_columns = sorted(
            reference_columns - {"frame", "time_ns", "replicate"}
        )

        for replicate, df in zip(
            self.replicates,
            descriptor_tables,
        ):

            for column in descriptor_columns:

                if not pd.api.types.is_numeric_dtype(df[column]):
                    raise TypeError(
                        f"{replicate}: descriptor '{column}' "
                        "is not numeric."
                    )

                values = df[column].to_numpy(dtype=float)

                if np.isinf(values).any():
                    raise ValueError(
                        f"{replicate}: descriptor '{column}' "
                        "contains infinite values."
                    )

        combined = pd.concat(
            descriptor_tables,
            ignore_index=True,
        )

        combined_contacts = pd.concat(
            contact_tables,
            ignore_index=True,
        )

        return combined, combined_contacts, metadata

    # ==========================================================
    # Descriptor statistics
    # ==========================================================

    @staticmethod
    def _descriptor_columns(df):

        excluded = {
            "replicate",
            "frame",
            "time_ns",
        }

        return [
            col
            for col in df.select_dtypes(
                include=[np.number]
            ).columns
            if col not in excluded
        ]

    def _calculate_statistics(self, df):

        descriptors = self._descriptor_columns(df)

        records = []

        for replicate, group in df.groupby(
            "replicate",
            sort=False,
        ):

            for descriptor in descriptors:

                values = group[descriptor].dropna()

                records.append({
                    "replicate": replicate,
                    "descriptor": descriptor,
                    "n_frames": len(values),
                    "mean": values.mean(),
                    "median": values.median(),
                    "std": values.std(),
                    "min": values.min(),
                    "p05": values.quantile(0.05),
                    "p25": values.quantile(0.25),
                    "p75": values.quantile(0.75),
                    "p95": values.quantile(0.95),
                    "max": values.max(),
                })

        replicate_summary = pd.DataFrame(records)

        # Between-replicate statistics.
        #
        # Each replicate contributes one mean value.
        # Frames are not treated as independent replicates.

        overall = (
            replicate_summary
            .groupby("descriptor")["mean"]
            .agg(
                n_replicates="count",
                mean="mean",
                std="std",
                min="min",
                max="max",
            )
            .reset_index()
        )

        overall = overall.rename(
            columns={
                "mean": "mean_of_replicate_means",
                "std": "std_between_replicates",
            }
        )

        return replicate_summary, overall

    # ==========================================================
    # Residue contact frequencies
    # ==========================================================

    def _calculate_contact_frequencies(
        self,
        descriptors,
        contacts,
    ):

        records = []

        frame_counts = (
            descriptors
            .groupby("replicate")
            .size()
            .to_dict()
        )

        # One residue pair contributes at most one contact
        # per frame, irrespective of its atom-contact count.

        unique_contacts = contacts.drop_duplicates(
            subset=[
                "replicate",
                "frame",
                "receptor_resid",
                "vhh_resid",
            ]
        )

        all_pairs = (
            unique_contacts[
                ["receptor_resid", "vhh_resid"]
            ]
            .drop_duplicates()
        )

        pair_counts = (
            unique_contacts
            .groupby(
                [
                    "replicate",
                    "receptor_resid",
                    "vhh_resid",
                ]
            )
            .size()
            .to_dict()
        )

        for replicate, n_frames in frame_counts.items():

            for pair in all_pairs.itertuples(index=False):

                receptor_resid = pair.receptor_resid
                vhh_resid = pair.vhh_resid

                count = pair_counts.get(
                    (
                        replicate,
                        receptor_resid,
                        vhh_resid,
                    ),
                    0,
                )

                records.append({
                    "replicate": replicate,
                    "receptor_resid": receptor_resid,
                    "vhh_resid": vhh_resid,
                    "contact_frames": count,
                    "n_frames": n_frames,
                    "frequency": count / n_frames,
                })

        frequencies = pd.DataFrame(
            records,
            columns=[
                "replicate",
                "receptor_resid",
                "vhh_resid",
                "contact_frames",
                "n_frames",
                "frequency",
            ],
        )

        if frequencies.empty:

            aggregate = pd.DataFrame(
                columns=[
                    "receptor_resid",
                    "vhh_resid",
                    "mean_frequency",
                    "std_frequency",
                    "min_frequency",
                    "max_frequency",
                ]
            )

            return frequencies, aggregate

        aggregate = (
            frequencies
            .groupby(
                ["receptor_resid", "vhh_resid"]
            )["frequency"]
            .agg(
                mean_frequency="mean",
                std_frequency="std",
                min_frequency="min",
                max_frequency="max",
            )
            .reset_index()
        )

        aggregate["std_frequency"] = (
            aggregate["std_frequency"].fillna(0.0)
        )

        aggregate = aggregate.sort_values(
            "mean_frequency",
            ascending=False,
        )

        return frequencies, aggregate

    # ==========================================================
    # Time-series plots
    # ==========================================================

    def _plot_time_series(self, df, descriptors):

        for descriptor in descriptors:

            fig, ax = plt.subplots(
                figsize=(12, 5)
            )

            for replicate, group in df.groupby(
                "replicate",
                sort=False,
            ):

                group = group.sort_values("time_ns")

                ax.plot(
                    group["time_ns"],
                    group[descriptor],
                    alpha=0.25,
                    linewidth=0.8,
                )

                smoothed = (
                    group[descriptor]
                    .rolling(
                        window=self.rolling_window,
                        min_periods=1,
                        center=True,
                    )
                    .mean()
                )

                ax.plot(
                    group["time_ns"],
                    smoothed,
                    linewidth=1.8,
                    label=replicate,
                )

            ax.set_xlabel("Simulation time (ns)")
            ax.set_ylabel(descriptor)
            ax.set_title(descriptor)

            ax.legend(title="Replicate")

            fig.tight_layout()

            fig.savefig(
                os.path.join(
                    self.plot_dirs[("replicates", "timeseries")],
                    f"timeseries_{descriptor}.png",
                ),
                dpi=self.dpi,
            )

            plt.close(fig)

    def _plot_ensemble_time_series(
        self,
        df,
        descriptors,
        cfg,
    ):

        """
        Plot ensemble-averaged time series across independent
        MD replicates.

        Each replicate is smoothed independently before
        calculating ensemble statistics.

        Outputs:
            ensemble_timeseries_<descriptor>.png
            ensemble_timeseries_<descriptor>.csv
        """

        statistic = cfg.get("statistic", "mean")
        uncertainty = cfg.get("uncertainty", "std")

        rolling_window = int(
            cfg.get("rolling_window", 10)
        )

        min_replicates = int(
            cfg.get("min_replicates", 2)
        )

        if statistic != "mean":
            raise ValueError(
                "Currently supported ensemble statistic: 'mean'."
            )

        if uncertainty != "std":
            raise ValueError(
                "Currently supported uncertainty: 'std'."
            )

        if rolling_window < 1:
            raise ValueError(
                "ensemble rolling_window must be >= 1."
            )

        if min_replicates < 2:
            raise ValueError(
                "ensemble min_replicates must be >= 2."
            )

        for descriptor in descriptors:

            replicate_series = []

            for replicate, group in df.groupby(
                "replicate",
                sort=False,
            ):

                group["time_ns"] = group["time_ns"].round(4)

                # Smooth each replicate independently.
                group["smoothed"] = (
                    group[descriptor]
                    .rolling(
                        window=rolling_window,
                        min_periods=1,
                        center=True,
                    )
                    .mean()
                )

                replicate_series.append(
                    group[
                        ["replicate", "time_ns", "smoothed"]
                    ]
                )

            combined = pd.concat(
                replicate_series,
                ignore_index=True,
            )

            # Group by matching simulation times.
            ensemble = (
                combined
                .groupby("time_ns")["smoothed"]
                .agg(
                    mean="mean",
                    std="std",
                    n_replicates="count",
                )
                .reset_index()
            )

            ensemble = ensemble[
                ensemble["n_replicates"] >= min_replicates
            ].copy()

            ensemble = ensemble.dropna(
                subset=["mean", "std"]
            )

            if ensemble.empty:

                logger.warning(
                    "No overlapping time points for %s",
                    descriptor,
                )

                continue

            ensemble["lower"] = (
                ensemble["mean"] - ensemble["std"]
            )

            ensemble["upper"] = (
                ensemble["mean"] + ensemble["std"]
            )

            # Save numerical ensemble results.
            csv_path = os.path.join(
                self.output_dir,
                f"ensemble_timeseries_{descriptor}.csv",
            )

            ensemble.to_csv(
                csv_path,
                index=False,
            )

            # Plot.
            fig, ax = plt.subplots(
                figsize=(12, 5)
            )

            x = ensemble["time_ns"].to_numpy()

            mean = ensemble["mean"].to_numpy()
            lower = ensemble["lower"].to_numpy()
            upper = ensemble["upper"].to_numpy()

            ax.plot(
                x,
                mean,
                color="tab:blue",
                linewidth=2,
                label="Replicate mean",
            )

            ax.fill_between(
                x,
                lower,
                upper,
                color="tab:blue",
                alpha=0.25,
                label="Mean ± 1 SD",
            )

            ax.set_xlabel(
                "Simulation time (ns)"
            )

            ax.set_ylabel(descriptor)

            ax.set_title(
                f"Ensemble time series: {descriptor}"
            )

            ax.legend()

            fig.tight_layout()

            plot_path = os.path.join(
                self.plot_dirs[("ensemble", "timeseries")],
                f"ensemble_timeseries_{descriptor}.png",
            )

            fig.savefig(
                plot_path,
                dpi=self.dpi,
            )

            plt.close(fig)

            logger.info(
                "Saved ensemble plot: %s",
                plot_path,
            )

    # ==========================================================
    # Descriptor distributions
    # ==========================================================

    def _plot_distributions(self, df, descriptors):

        for descriptor in descriptors:

            # Remove undefined values for this descriptor.
            plot_df = df[
                ["replicate", descriptor]
            ].dropna(subset=[descriptor]).copy()

            # Some microswitches and terminal backbone dihedrals
            # may be undefined for every frame.
            if plot_df.empty:

                logger.info(
                    "Skipping distribution for %s: "
                    "no valid values.",
                    descriptor,
                )

                continue

            fig, ax = plt.subplots(
                figsize=(9, 5)
            )

            sns.boxplot(
                data=plot_df,
                x="replicate",
                y=descriptor,
                ax=ax,
                showfliers=False,
            )

            ax.set_title(
                f"Replicate distributions: {descriptor}"
            )

            ax.set_xlabel("Replicate")
            ax.set_ylabel(descriptor)

            fig.tight_layout()

            fig.savefig(
                os.path.join(
                    self.plot_dirs[
                        ("replicates", "distributions")
                    ],
                    f"distribution_{descriptor}.png",
                ),
                dpi=self.dpi,
            )

            plt.close(fig)

    # ==========================================================
    # Replicate mean plots
    # ==========================================================

    def _plot_replicate_means(
        self,
        replicate_summary,
        descriptors,
    ):

        for descriptor in descriptors:

            subset = replicate_summary[
                replicate_summary["descriptor"] == descriptor
            ].dropna(subset=["mean"]).copy()

            if subset.empty:

                logger.info(
                    "Skipping replicate means for %s: "
                    "no valid values.",
                    descriptor,
                )

                continue

            fig, ax = plt.subplots(
                figsize=(8, 5)
            )

            x = np.arange(len(subset))

            ax.scatter(
                x,
                subset["mean"],
                s=70,
                zorder=3,
            )

            overall_mean = subset["mean"].mean()

            ax.axhline(
                overall_mean,
                linestyle="--",
                color="black",
                label="Mean of replicate means",
            )

            ax.set_xticks(x)
            ax.set_xticklabels(subset["replicate"])

            ax.set_xlabel("Replicate")
            ax.set_ylabel(descriptor)

            ax.set_title(
                f"Replicate means: {descriptor}"
            )

            ax.legend()

            fig.tight_layout()

            fig.savefig(
                os.path.join(
                    self.plot_dirs[("replicates", "summary")],
                    f"replicate_means_{descriptor}.png",
                ),
                dpi=self.dpi,
            )

            plt.close(fig)

    # ==========================================================
    # Contact heatmaps
    # ==========================================================

    def _plot_contact_heatmaps(
        self,
        frequencies,
        aggregate,
    ):

        if aggregate.empty:
            logger.warning(
                "No residue contacts available for heatmaps."
            )
            return

        top = aggregate.head(
            self.top_contacts
        )

        top_pairs = list(
            zip(
                top["receptor_resid"],
                top["vhh_resid"],
            )
        )

        top_labels = [
            f"{r}-{v}"
            for r, v in top_pairs
        ]

        # Replicate-specific contact frequencies.

        for replicate in self.replicates:

            subset = frequencies[
                frequencies["replicate"] == replicate
            ]

            lookup = {
                (
                    row.receptor_resid,
                    row.vhh_resid,
                ): row.frequency
                for row in subset.itertuples()
            }

            values = [
                lookup.get(pair, 0.0)
                for pair in top_pairs
            ]

            fig, ax = plt.subplots(
                figsize=(
                    max(10, len(top_pairs) * 0.4),
                    3,
                )
            )

            sns.heatmap(
                np.array(values)[None, :],
                cmap="viridis",
                vmin=0,
                vmax=1,
                xticklabels=top_labels,
                yticklabels=[replicate],
                cbar_kws={"label": "Contact frequency"},
                ax=ax,
            )

            ax.set_xlabel(
                "Receptor residue - VHH residue"
            )

            ax.set_title(
                f"Contact frequencies: {replicate}"
            )

            plt.xticks(rotation=90)

            fig.tight_layout()

            fig.savefig(
                os.path.join(
                    self.plot_dirs[("replicates", "contacts")],
                    f"contacts_{replicate}.png",
                ),
                dpi=self.dpi,
            )

            plt.close(fig)

        # Combined replicate heatmap.

        matrix = []

        for replicate in self.replicates:

            subset = frequencies[
                frequencies["replicate"] == replicate
            ]

            lookup = {
                (
                    row.receptor_resid,
                    row.vhh_resid,
                ): row.frequency
                for row in subset.itertuples()
            }

            matrix.append([
                lookup.get(pair, 0.0)
                for pair in top_pairs
            ])

        matrix = np.array(matrix)

        fig, ax = plt.subplots(
            figsize=(
                max(12, len(top_pairs) * 0.4),
                max(4, len(self.replicates) * 0.7),
            )
        )

        sns.heatmap(
            matrix,
            cmap="viridis",
            vmin=0,
            vmax=1,
            xticklabels=top_labels,
            yticklabels=list(self.replicates),
            cbar_kws={"label": "Contact frequency"},
            ax=ax,
        )

        ax.set_xlabel(
            "Receptor residue - VHH residue"
        )

        ax.set_ylabel("Replicate")

        ax.set_title(
            "Receptor-VHH contact frequencies across replicates"
        )

        plt.xticks(rotation=90)

        fig.tight_layout()

        fig.savefig(
            os.path.join(
                self.plot_dirs[("replicates", "contacts")],
                "contact_frequency_comparison.png",
            ),
            dpi=self.dpi,
        )

        plt.close(fig)

    @staticmethod
    def _circular_mean_deg(values, axis=None):
        """Circular mean of angles in degrees, ignoring NaNs."""
        values = np.asarray(values, dtype=float)
        radians = np.deg2rad(values)

        with np.errstate(invalid="ignore"):
            s = np.nanmean(np.sin(radians), axis=axis)
            c = np.nanmean(np.cos(radians), axis=axis)

        result = np.rad2deg(np.arctan2(s, c))
        resultant = np.hypot(s, c)

        return np.where(
            resultant > 1e-8,
            result,
            np.nan,
        )

    @staticmethod
    def _circular_difference_deg(a, b):
        """Signed shortest angular difference, in degrees."""
        return (
            (np.asarray(a) - np.asarray(b) + 180.0)
            % 360.0
        ) - 180.0

    @classmethod
    def _classify_rotamer(cls, angle):

        if not np.isfinite(angle):
            return None

        centres = {
            "gauche_minus": -60.0,
            "gauche_plus": 60.0,
            "trans": 180.0,
        }

        distances = {
            name: abs(
                float(
                    cls._circular_difference_deg(
                        angle,
                        centre,
                    )
                )
            )
            for name, centre in centres.items()
        }

        return min(
            distances,
            key=distances.get,
        )

    @staticmethod
    def _circular_dispersion_deg(values, axis=None):
        """
        Circular standard deviation in degrees.

        Returns NaN when no valid angular information exists.
        """
        values = np.asarray(values, dtype=float)
        radians = np.deg2rad(values)

        with np.errstate(invalid="ignore"):
            s = np.nanmean(np.sin(radians), axis=axis)
            c = np.nanmean(np.cos(radians), axis=axis)

        resultant = np.hypot(s, c)

        with np.errstate(divide="ignore", invalid="ignore"):
            dispersion = np.rad2deg(
                np.sqrt(
                    -2.0 * np.log(
                        np.clip(resultant, 1e-12, 1.0)
                    )
                )
            )

        return np.where(
            resultant > 1e-8,
            dispersion,
            np.nan,
        )

    # @staticmethod
    # def _microswitch_label(descriptor):

    #     residue_labels = {
    #         "dry_r": "R3x50",
    #         "pif_i": "I3x40",
    #         "pif_p": "P5x50",
    #         "pif_f": "F6x44",
    #         "cwxp_w": "W6x48",
    #         "npxxy_n": "N7x49",
    #         "npxxy_y": "Y7x53",
    #     }

    #     special_labels = {
    #         "ionic_lock_distance_A":
    #             "Ionic lock: R3x50–TM6 acidic partner",

    #         "np_xxy_n_y_distance_A":
    #             "NPxxY: N7x49–Y7x53 distance",
    #     }

    #     if descriptor in special_labels:
    #         return special_labels[descriptor]

    #     label = descriptor

    #     # Replace longer keys first to avoid partial matches.
    #     for key in sorted(
    #         residue_labels,
    #         key=len,
    #         reverse=True,
    #     ):
    #         label = label.replace(
    #             key,
    #             residue_labels[key],
    #         )

    #     label = label.replace(
    #         "_chi1_deg",
    #         " χ1",
    #     )

    #     label = label.replace(
    #         "_chi2_deg",
    #         " χ2",
    #     )

    #     label = label.replace(
    #         "_min_distance_A",
    #         " distance (Å)",
    #     )

    #     label = label.replace("_", "–")

    #     return label    

    @staticmethod
    def _three_to_one(resname):

        mapping = {
            "ALA": "A",
            "ARG": "R",
            "ASN": "N",
            "ASP": "D",
            "CYS": "C",
            "CYX": "C",
            "GLN": "Q",
            "GLU": "E",
            "GLY": "G",
            "HIS": "H",
            "HID": "H",
            "HIE": "H",
            "HIP": "H",
            "ILE": "I",
            "LEU": "L",
            "LYS": "K",
            "MET": "M",
            "PHE": "F",
            "PRO": "P",
            "SER": "S",
            "THR": "T",
            "TRP": "W",
            "TYR": "Y",
            "VAL": "V",
        }

        return mapping.get(
            str(resname).upper(),
            str(resname),
        )


    def _microswitch_label(self, descriptor):

        positions = {
            "hrl_r": "3x50",
            "clf_l": "3x40",
            "clf_c": "5x50",
            "clf_f": "6x44",
            "cwxp_w": "6x48",
            "npxxy_n": "7x49",
            "npxxy_y": "7x53",
        }

        def residue_label(key):

            generic = positions[key]

            residue = self.gpcrdb_mapping.get(
                generic
            )

            if residue is None:
                return generic

            aa = self._three_to_one(
                residue["resname"]
            )

            resid = residue["resid"]

            return f"{aa}{generic} (res {resid})"

        if descriptor == "ionic_lock_distance_A":

            partner = self.gpcrdb_mapping.get("6x30")

            if partner is not None:

                aa = self._three_to_one(
                    partner["resname"]
                )

                partner_label = (
                    f"{aa}6x30 "
                    f"(res {partner['resid']})"
                )

            else:
                partner_label = "6x30"

            return (
                f"Ionic lock: "
                f"{residue_label('hrl_r')} – "
                f"{partner_label}"
            )

        if descriptor == "np_xxy_n_y_distance_A":

            return (
                f"{residue_label('npxxy_n')} – "
                f"{residue_label('npxxy_y')} "
                "distance"
            )

        for suffix, label in (
            ("_chi1_deg", "χ1"),
            ("_chi2_deg", "χ2"),
        ):

            if descriptor.endswith(suffix):

                key = descriptor[:-len(suffix)]

                if key in positions:
                    return (
                        f"{residue_label(key)} {label}"
                    )

        suffix = "_min_distance_A"

        if descriptor.endswith(suffix):

            pair = descriptor[:-len(suffix)]

            for first in positions:

                for second in positions:

                    if pair == f"{first}_{second}":

                        return (
                            f"{residue_label(first)} – "
                            f"{residue_label(second)} "
                            "distance"
                        )

        return descriptor.replace("_", " ")

    def _plot_microswitch_panels(self, df):

        output_dir = self.plot_dirs[
            ("replicates", "microswitches")
        ]

        os.makedirs(output_dir, exist_ok=True)

        motif_groups = {
            "dry_ionic_lock": (
                "DRY / ionic lock",
                ("dry_", "ionic_lock_"),
            ),
            "pif": (
                "PIF",
                ("pif_",),
            ),
            "cwxp": (
                "CWxP",
                ("cwxp_",),
            ),
            "npxxy": (
                "NPxxY",
                ("npxxy_", "np_xxy_"),
            ),
        }

        numeric_columns = set(
            self._descriptor_columns(df)
        )

        for motif_name, (title, prefixes) in motif_groups.items():

            columns = sorted(
                col
                for col in numeric_columns
                if col.startswith(prefixes)
                and df[col].notna().any()
            )

            if not columns:
                logger.info(
                    "Skipping %s: no valid descriptors.",
                    title,
                )
                continue

            ncols = 2
            nrows = int(np.ceil(len(columns) / ncols))

            fig, axes = plt.subplots(
                nrows,
                ncols,
                figsize=(14, max(3.5, 3.0 * nrows)),
                squeeze=False,
            )

            axes = axes.ravel()

            for ax, descriptor in zip(axes, columns):

                is_angle = descriptor.endswith("_deg")

                for replicate, group in df.groupby(
                    "replicate",
                    sort=False,
                ):

                    group = group.sort_values("time_ns")

                    x = group["time_ns"].to_numpy(dtype=float)
                    y = group[descriptor].to_numpy(dtype=float)

                    if not np.isfinite(y).any():
                        continue

                    if is_angle:

                        radians = np.deg2rad(y)

                        window = self.rolling_window

                        sin_mean = (
                            pd.Series(np.sin(radians))
                            .rolling(
                                window=window,
                                center=True,
                                min_periods=1,
                            )
                            .mean()
                            .to_numpy()
                        )

                        cos_mean = (
                            pd.Series(np.cos(radians))
                            .rolling(
                                window=window,
                                center=True,
                                min_periods=1,
                            )
                            .mean()
                            .to_numpy()
                        )

                        smoothed = np.rad2deg(
                            np.arctan2(
                                sin_mean,
                                cos_mean,
                            )
                        )

                    else:

                        smoothed = (
                            pd.Series(y)
                            .rolling(
                                window=self.rolling_window,
                                center=True,
                                min_periods=1,
                            )
                            .mean()
                            .to_numpy()
                        )

                    ax.plot(
                        x,
                        smoothed,
                        linewidth=1.2,
                        label=str(replicate),
                    )

                ax.set_title(
                    self._microswitch_label(descriptor),
                    fontsize=11,
                )
                ax.set_xlabel("Time (ns)")
                ax.set_ylabel(
                    "Angle (degrees)"
                    if is_angle
                    else "Distance (Å)"
                )

                if is_angle:
                    ax.set_ylim(-180, 180)

                ax.grid(alpha=0.2)

            for ax in axes[len(columns):]:
                ax.set_visible(False)

            handles, labels = axes[0].get_legend_handles_labels()

            if handles:
                fig.legend(
                    handles,
                    labels,
                    loc="upper right",
                    title="Replicate",
                )

            fig.suptitle(
                f"{title}: replicate trajectories",
                fontsize=15,
            )

            fig.tight_layout(
                rect=(0, 0, 0.94, 0.96)
            )

            fig.savefig(
                os.path.join(
                    output_dir,
                    f"{motif_name}.png",
                ),
                dpi=self.dpi,
            )

            plt.close(fig)

            logger.info(
                "Saved microswitch panel: %s",
                motif_name,
            )

    def _plot_ensemble_microswitch_panels(self, df):

        output_dir = self.plot_dirs[
            ("ensemble", "microswitches")
        ]

        motif_groups = {
            "hrl_ionic_lock": (
                "HRL / ionic lock",
                ("hrl_", "ionic_lock_"),
            ),
            "clf": (
                "CLF transmission network",
                ("clf_",),
            ),
            "cwxp": (
                "CWxP region",
                ("cwxp_",),
            ),
            "npxxy": (
                "NPxxY",
                ("npxxy_", "np_xxy_"),
            ),
        }

        numeric_columns = set(
            self._descriptor_columns(df)
        )

        for motif_name, (title, prefixes) in motif_groups.items():

            columns = sorted(
                col
                for col in numeric_columns
                if col.startswith(prefixes)
                and df[col].notna().any()
            )

            if not columns:
                continue

            ncols = 2
            nrows = int(np.ceil(len(columns) / ncols))

            fig, axes = plt.subplots(
                nrows,
                ncols,
                figsize=(14, max(3.5, 3.0 * nrows)),
                squeeze=False,
            )

            axes = axes.ravel()

            for ax, descriptor in zip(axes, columns):

                is_angle = descriptor.endswith("_deg")

                replicate_series = []

                for replicate, group in df.groupby(
                    "replicate",
                    sort=False,
                ):

                    group = group.sort_values("time_ns")

                    x = group["time_ns"].round(4).to_numpy()
                    y = group[descriptor].to_numpy(dtype=float)

                    if is_angle:

                        radians = np.deg2rad(y)

                        sin_mean = (
                            pd.Series(np.sin(radians))
                            .rolling(
                                window=self.rolling_window,
                                center=True,
                                min_periods=1,
                            )
                            .mean()
                            .to_numpy()
                        )

                        cos_mean = (
                            pd.Series(np.cos(radians))
                            .rolling(
                                window=self.rolling_window,
                                center=True,
                                min_periods=1,
                            )
                            .mean()
                            .to_numpy()
                        )

                        smoothed = np.rad2deg(
                            np.arctan2(
                                sin_mean,
                                cos_mean,
                            )
                        )

                    else:

                        smoothed = (
                            pd.Series(y)
                            .rolling(
                                window=self.rolling_window,
                                center=True,
                                min_periods=1,
                            )
                            .mean()
                            .to_numpy()
                        )

                    replicate_series.append(
                        pd.DataFrame({
                            "time_ns": x,
                            "replicate": replicate,
                            "value": smoothed,
                        })
                    )

                combined = pd.concat(
                    replicate_series,
                    ignore_index=True,
                )

                times = []
                means = []
                dispersions = []

                rotamer_populations = {
                    "gauche_minus": [],
                    "gauche_plus": [],
                    "trans": [],
                }

                for time_ns, group in combined.groupby("time_ns"):

                    values = group["value"].dropna().to_numpy()

                    if len(values) < 2:
                        continue

                    times.append(time_ns)

                    if is_angle:

                        states = [
                            self._classify_rotamer(angle)
                            for angle in values
                        ]

                        states = [
                            state
                            for state in states
                            if state is not None
                        ]

                        for state_name in rotamer_populations:

                            rotamer_populations[state_name].append(
                                sum(s == state_name for s in states)
                                / len(states)
                            )

                    else:

                        means.append(
                            float(np.mean(values))
                        )

                        dispersions.append(
                            float(np.std(values, ddof=1))
                        )

                if not times:
                    ax.set_visible(False)
                    continue

                times = np.asarray(times)

                if is_angle:

                    ax.stackplot(
                        times,
                        rotamer_populations["gauche_minus"],
                        rotamer_populations["gauche_plus"],
                        rotamer_populations["trans"],
                        labels=[
                            "gauche−",
                            "gauche+",
                            "trans",
                        ],
                        alpha=0.75,
                    )

                    ax.set_ylim(0, 1)
                    ax.set_ylabel("Rotamer population")

                    ax.legend(
                        loc="upper right",
                        fontsize=8,
                    )

                else:

                    means = np.asarray(means)
                    dispersions = np.asarray(dispersions)

                    ax.plot(
                        times,
                        means,
                        linewidth=2,
                        color="tab:blue",
                        label="Ensemble mean",
                    )

                    ax.fill_between(
                        times,
                        means - dispersions,
                        means + dispersions,
                        color="tab:blue",
                        alpha=0.25,
                        label="Mean ± SD",
                    )

                    ax.set_ylabel("Distance (Å)")


                ax.set_title(
                    self._microswitch_label(descriptor),
                    fontsize=11,
                )

                ax.set_xlabel("Time (ns)")
                # ax.set_ylabel(
                #     "Angle (degrees)"
                #     if is_angle
                #     else "Distance (Å)"
                # )

                ax.grid(alpha=0.2)

            for ax in axes[len(columns):]:
                ax.set_visible(False)

            fig.suptitle(
                f"{title}: ensemble",
                fontsize=15,
            )

            fig.tight_layout(
                rect=(0, 0, 1, 0.96)
            )

            fig.savefig(
                os.path.join(
                    output_dir,
                    f"{motif_name}.png",
                ),
                dpi=self.dpi,
            )

            plt.close(fig)

            logger.info(
                "Saved ensemble microswitch panel: %s",
                motif_name,
            )


    def _plot_ecl2_dihedral_analysis(self, df):

        replicate_dir = self.plot_dirs[
            ("replicates", "ecl2_dihedrals")
        ]

        ensemble_dir = self.plot_dirs[
            ("ensemble", "ecl2_dihedrals")
        ]

        pattern = re.compile(
            r"^ecl2_res(\d+)_(phi|psi)_deg$"
        )

        residue_columns = {}

        for column in self._descriptor_columns(df):

            match = pattern.match(column)

            if not match:
                continue

            resid = int(match.group(1))
            angle_type = match.group(2)

            residue_columns.setdefault(
                resid, {}
            )[angle_type] = column

        if not residue_columns:

            logger.warning(
                "No ECL2 phi/psi descriptors found."
            )
            return

        residues = sorted(residue_columns)

        replicate_groups = {
            replicate: group.sort_values("time_ns")
            for replicate, group in df.groupby(
                "replicate",
                sort=False,
            )
        }

        # --------------------------------------------------
        # Angular-deviation heatmaps
        # --------------------------------------------------

        for angle_type in ("phi", "psi"):

            valid_residues = [
                resid
                for resid in residues
                if angle_type in residue_columns[resid]
                and df[
                    residue_columns[resid][angle_type]
                ].notna().any()
            ]

            if not valid_residues:
                continue

            # Use common time points across replicas.
            common_times = None

            for group in replicate_groups.values():

                times = set(
                    group["time_ns"].round(4)
                )

                common_times = (
                    times
                    if common_times is None
                    else common_times.intersection(times)
                )

            times = np.array(
                sorted(common_times),
                dtype=float,
            )

            if len(times) == 0:
                logger.warning(
                    "No common time points for ECL2 heatmap."
                )
                continue

            matrix = np.full(
                (len(valid_residues), len(times)),
                np.nan,
            )

            for row_idx, resid in enumerate(valid_residues):

                column = residue_columns[resid][angle_type]

                replicate_differences = []

                for group in replicate_groups.values():

                    temp = group[
                        ["time_ns", column]
                    ].copy()

                    temp["time_ns"] = (
                        temp["time_ns"].round(4)
                    )

                    temp = (
                        temp.drop_duplicates("time_ns")
                        .set_index("time_ns")
                        .reindex(times)
                    )

                    angles = temp[column].to_numpy(
                        dtype=float
                    )

                    valid = np.flatnonzero(
                        np.isfinite(angles)
                    )

                    if len(valid) == 0:
                        continue

                    reference_angle = angles[valid[0]]

                    differences = (
                        self._circular_difference_deg(
                            angles,
                            reference_angle,
                        )
                    )

                    replicate_differences.append(
                        differences
                    )

                if not replicate_differences:
                    continue

                replicate_differences = np.asarray(
                    replicate_differences
                )

                # Circular mean of signed deviations.
                matrix[row_idx] = (
                    self._circular_mean_deg(
                        replicate_differences,
                        axis=0,
                    )
                )

            fig, ax = plt.subplots(
                figsize=(
                    14,
                    max(5, 0.28 * len(valid_residues)),
                )
            )

            sns.heatmap(
                matrix,
                cmap="coolwarm",
                center=0,
                vmin=-180,
                vmax=180,
                xticklabels=False,
                yticklabels=valid_residues,
                cbar_kws={
                    "label": "Angular deviation (degrees)"
                },
                ax=ax,
            )

            # Label approximate simulation times.
            tick_positions = np.linspace(
                0,
                len(times) - 1,
                min(6, len(times)),
                dtype=int,
            )

            ax.set_xticks(
                tick_positions + 0.5
            )

            ax.set_xticklabels(
                [f"{times[i]:.0f}" for i in tick_positions]
            )

            ax.set_xlabel("Simulation time (ns)")
            ax.set_ylabel("ECL2 residue")

            ax.set_title(
                f"ECL2 {angle_type.upper()} angular deviation "
                "from first analysed frame"
            )

            fig.tight_layout()

            fig.savefig(
                os.path.join(
                    ensemble_dir,
                    f"ecl2_{angle_type}_heatmap.png",
                ),
                dpi=self.dpi,
            )

            plt.close(fig)

        # --------------------------------------------------
        # Residue-wise circular variability
        # --------------------------------------------------

        variability_records = []

        for resid in residues:

            record = {"resid": resid}

            for angle_type in ("phi", "psi"):

                column = residue_columns[resid].get(
                    angle_type
                )

                if column is None:
                    record[angle_type] = np.nan
                    continue

                replicate_dispersions = []

                for group in replicate_groups.values():

                    values = group[column].dropna()

                    if values.empty:
                        continue

                    dispersion = (
                        self._circular_dispersion_deg(
                            values.to_numpy()
                        )
                    )

                    if np.isfinite(dispersion):
                        replicate_dispersions.append(
                            float(dispersion)
                        )

                record[angle_type] = (
                    float(np.mean(replicate_dispersions))
                    if replicate_dispersions
                    else np.nan
                )

            variability_records.append(record)

        variability = pd.DataFrame(
            variability_records
        )

        variability.to_csv(
            os.path.join(
                ensemble_dir,
                "ecl2_circular_variability.csv",
            ),
            index=False,
        )

        fig, ax = plt.subplots(
            figsize=(12, 5)
        )

        ax.plot(
            variability["resid"],
            variability["phi"],
            marker="o",
            label="Phi",
        )

        ax.plot(
            variability["resid"],
            variability["psi"],
            marker="o",
            label="Psi",
        )

        ax.set_xlabel("ECL2 residue")
        ax.set_ylabel(
            "Mean within-replicate circular SD (degrees)"
        )

        ax.set_title(
            "ECL2 backbone conformational variability"
        )

        ax.legend()
        ax.grid(alpha=0.2)

        fig.tight_layout()

        fig.savefig(
            os.path.join(
                ensemble_dir,
                "ecl2_circular_variability.png",
            ),
            dpi=self.dpi,
        )

        plt.close(fig)

        # --------------------------------------------------
        # Selected Ramachandran plots
        # --------------------------------------------------

        variability["combined"] = (
            variability[["phi", "psi"]]
            .mean(axis=1)
        )

        selected = (
            variability.dropna(subset=["combined"])
            .sort_values(
                "combined",
                ascending=False,
            )
            .head(3)
        )

        for resid in selected["resid"]:

            columns = residue_columns[int(resid)]

            if (
                "phi" not in columns
                or "psi" not in columns
            ):
                continue

            phi_column = columns["phi"]
            psi_column = columns["psi"]

            fig, ax = plt.subplots(
                figsize=(7, 6)
            )

            for replicate, group in replicate_groups.items():

                valid = group[
                    [phi_column, psi_column]
                ].dropna()

                if valid.empty:
                    continue

                ax.scatter(
                    valid[phi_column],
                    valid[psi_column],
                    s=8,
                    alpha=0.2,
                    label=str(replicate),
                )

            ax.set_xlim(-180, 180)
            ax.set_ylim(-180, 180)

            ax.set_xlabel("Phi (degrees)")
            ax.set_ylabel("Psi (degrees)")

            ax.set_title(
                f"ECL2 residue {resid}: Ramachandran"
            )

            ax.legend(title="Replicate")
            ax.grid(alpha=0.2)

            fig.tight_layout()

            fig.savefig(
                os.path.join(
                    replicate_dir,
                    f"ecl2_ramachandran_res{resid}.png",
                ),
                dpi=self.dpi,
            )

            plt.close(fig)

        logger.info(
            "Completed ECL2 dihedral analysis."
        )

    # ==========================================================
    # Main execution
    # ==========================================================

    def run(self):

        logger.info(
            "Starting VHH multi-replicate analysis..."
        )

        descriptors, contacts, metadata = (
            self._load_replicates()
        )

        reference_metadata = next(
            iter(metadata.values())
        )

        self.gpcrdb_mapping = (
            reference_metadata.get(
                "gpcrdb_mapping",
                {}
            )
        )

        if not self.gpcrdb_mapping:

            raise ValueError(
                "GPCRdb mapping missing from "
                "replicate metadata."
            )

        descriptor_columns = (
            self._descriptor_columns(descriptors)
        )

        motif_prefixes = (
            "hrl_",
            "clf_",
            "ionic_lock_",
            "cwxp_",
            "npxxy_",
            "np_xxy_",
        )

        for column in descriptors.columns:

            if column.startswith(motif_prefixes):

                logger.info(
                    "Microswitch %-45s valid=%d/%d",
                    column,
                    descriptors[column].notna().sum(),
                    len(descriptors),
                )        

        def is_motif_descriptor(name):

            if name.startswith(motif_prefixes):
                return True

            if (
                name.startswith("ecl2_res")
                and (
                    name.endswith("_phi_deg")
                    or name.endswith("_psi_deg")
                )
            ):
                return True

            return False

        if self.plot_descriptors == "all":

            plot_columns = [
                col
                for col in descriptor_columns
                if not is_motif_descriptor(col)
            ]

        else:

            plot_columns = self.plot_descriptors

            unknown = set(plot_columns) - set(
                descriptor_columns
            )

            if unknown:
                raise ValueError(
                    f"Unknown descriptors requested: {unknown}"
                )

        # ------------------------------------------------------
        # Calculate statistics
        # ------------------------------------------------------

        replicate_summary, overall_summary = (
            self._calculate_statistics(descriptors)
        )

        contact_frequencies, aggregate_contacts = (
            self._calculate_contact_frequencies(
                descriptors,
                contacts,
            )
        )

        # ------------------------------------------------------
        # Save numerical results
        # ------------------------------------------------------

        outputs = {
            "combined_descriptors": os.path.join(
                self.output_dir,
                "combined_descriptors.csv",
            ),
            "replicate_summary": os.path.join(
                self.output_dir,
                "replicate_summary.csv",
            ),
            "overall_summary": os.path.join(
                self.output_dir,
                "overall_summary.csv",
            ),
            "contact_frequencies": os.path.join(
                self.output_dir,
                "contact_frequencies.csv",
            ),
            "aggregate_contacts": os.path.join(
                self.output_dir,
                "aggregate_contacts.csv",
            ),
            "metadata": os.path.join(
                self.output_dir,
                "replicate_metadata.json",
            ),
        }

        descriptors.to_csv(
            outputs["combined_descriptors"],
            index=False,
        )

        replicate_summary.to_csv(
            outputs["replicate_summary"],
            index=False,
        )

        overall_summary.to_csv(
            outputs["overall_summary"],
            index=False,
        )

        contact_frequencies.to_csv(
            outputs["contact_frequencies"],
            index=False,
        )

        aggregate_contacts.to_csv(
            outputs["aggregate_contacts"],
            index=False,
        )

        with open(outputs["metadata"], "w") as f:

            json.dump(
                {
                    "replicates": self.replicates,
                    "source_metadata": metadata,
                    "rolling_window": self.rolling_window,
                    "top_contacts": self.top_contacts,
                    "plot_descriptors": plot_columns,
                },
                f,
                indent=2,
            )

        # ======================================================
        # Replicate-level plots
        # ======================================================

        logger.info(
            "Generating replicate time-series plots..."
        )

        self._plot_time_series(
            descriptors,
            plot_columns,
        )

        logger.info(
            "Generating replicate distributions..."
        )

        self._plot_distributions(
            descriptors,
            plot_columns,
        )

        logger.info(
            "Generating replicate summary plots..."
        )

        self._plot_replicate_means(
            replicate_summary,
            plot_columns,
        )

        logger.info(
            "Generating replicate contact heatmaps..."
        )

        self._plot_contact_heatmaps(
            contact_frequencies,
            aggregate_contacts,
        )


        # ======================================================
        # Consolidated GPCR structural analysis
        # ======================================================

        logger.info(
            "Generating microswitch panels..."
        )

        self._plot_microswitch_panels(
            descriptors
        )

        logger.info(
            "Generating ECL2 dihedral analysis..."
        )

        self._plot_ecl2_dihedral_analysis(
            descriptors
        )

        # ======================================================
        # Ensemble-level plots
        # ======================================================

        if self.ensemble_plots.get("enabled", False):

            logger.info(
                "Generating ensemble microswitch panels..."
            )

            self._plot_ensemble_microswitch_panels(
                descriptors
            )

            logger.info(
                "Generating ensemble time-series plots..."
            )

            self._plot_ensemble_time_series(
                descriptors,
                plot_columns,
                self.ensemble_plots,
            )

            logger.info(
                "Generating ensemble distributions..."
            )

            self._plot_ensemble_distributions(
                descriptors,
                plot_columns,
            )

            logger.info(
                "Generating ensemble summary plots..."
            )

            self._plot_ensemble_summary(
                replicate_summary,
                plot_columns,
            )

            logger.info(
                "Generating ensemble contact-frequency map..."
            )

            self._plot_ensemble_contact_heatmap(
                aggregate_contacts,
            )

        return outputs

    def _plot_ensemble_distributions(
        self,
        df,
        descriptors,
    ):

        """
        Plot pooled descriptor distributions across replicates.

        Individual replicate means are overlaid to preserve
        information about between-replicate variability.

        Pooled frames are descriptive and are not treated as
        statistically independent observations.
        """

        for descriptor in descriptors:

            fig, ax = plt.subplots(
                figsize=(10, 5)
            )

            values = df[descriptor].dropna()

            if values.empty:
                plt.close(fig)
                continue

            # --------------------------------------------------
            # Pooled distribution
            # --------------------------------------------------

            sns.histplot(
                values,
                bins=40,
                stat="density",
                color="tab:blue",
                alpha=0.35,
                ax=ax,
            )

            # --------------------------------------------------
            # Replicate means
            # --------------------------------------------------

            replicate_means = (
                df.groupby("replicate")[descriptor]
                .mean()
                .dropna()
            )

            colors = plt.cm.tab10(
                np.linspace(
                    0,
                    1,
                    len(replicate_means),
                )
            )

            for (replicate, mean), color in zip(
                replicate_means.items(),
                colors,
            ):

                ax.axvline(
                    mean,
                    color=color,
                    linestyle="--",
                    linewidth=1.5,
                    label=f"{replicate} mean",
                )

            # --------------------------------------------------
            # Ensemble mean
            # --------------------------------------------------

            ensemble_mean = replicate_means.mean()

            ax.axvline(
                ensemble_mean,
                color="black",
                linewidth=2.5,
                label="Mean of replicate means",
            )

            ax.set_xlabel(descriptor)
            ax.set_ylabel("Density")

            ax.set_title(
                f"Ensemble distribution: {descriptor}"
            )

            ax.legend()

            fig.tight_layout()

            output_path = os.path.join(
                self.plot_dirs[("ensemble", "distributions")],
                f"ensemble_distribution_{descriptor}.png",
            )

            fig.savefig(
                output_path,
                dpi=self.dpi,
            )

            plt.close(fig)

    def _plot_ensemble_summary(
        self,
        replicate_summary,
        descriptors,
    ):

        """
        Plot ensemble descriptor means with between-replicate
        standard deviations.

        Each replicate contributes one mean value.
        """

        records = []

        for descriptor in descriptors:

            subset = replicate_summary[
                replicate_summary["descriptor"] == descriptor
            ]

            if subset.empty:
                continue

            means = subset["mean"].dropna()

            if means.empty:

                logger.info(
                    "Skipping ensemble summary for %s: "
                    "no valid replicate means.",
                    descriptor,
                )

                continue

            records.append({
                "descriptor": descriptor,
                "mean": means.mean(),
                "std": means.std(ddof=1),
                "n_replicates": len(means),
            })

        summary = pd.DataFrame(records)

        if summary.empty:
            return

        # --------------------------------------------------
        # Individual descriptor plots
        # --------------------------------------------------

        for row in summary.itertuples():

            fig, ax = plt.subplots(
                figsize=(6, 5)
            )

            error = (
                row.std
                if np.isfinite(row.std)
                else 0.0
            )

            ax.errorbar(
                [0],
                [row.mean],
                yerr=[error],
                fmt="o",
                markersize=9,
                capsize=6,
                linewidth=2,
                color="tab:blue",
            )

            ax.set_xlim(-0.5, 0.5)

            ax.set_xticks([0])
            ax.set_xticklabels(["Ensemble"])

            ax.set_ylabel(row.descriptor)

            ax.set_title(
                f"{row.descriptor}\n"
                f"Mean ± SD across {row.n_replicates} replicates"
            )

            fig.tight_layout()

            output_path = os.path.join(
                self.plot_dirs[("ensemble", "summary")],
                f"ensemble_summary_{row.descriptor}.png",
            )

            fig.savefig(
                output_path,
                dpi=self.dpi,
            )

            plt.close(fig)
    
    def _plot_ensemble_contact_heatmap(
        self,
        aggregate_contacts,
    ):

        """
        Plot the mean receptor-VHH residue contact frequency
        across independent replicates.

        Rows: receptor residues
        Columns: VHH residues
        Values: mean contact frequency across replicates
        """

        if aggregate_contacts.empty:

            logger.warning(
                "No aggregate contacts available."
            )

            return

        matrix = aggregate_contacts.pivot(
            index="receptor_resid",
            columns="vhh_resid",
            values="mean_frequency",
        )

        matrix = matrix.fillna(0.0)

        matrix = matrix.sort_index(
            axis=0
        ).sort_index(
            axis=1
        )

        # --------------------------------------------------
        # Plot
        # --------------------------------------------------

        fig_width = max(
            10,
            matrix.shape[1] * 0.3,
        )

        fig_height = max(
            7,
            matrix.shape[0] * 0.3,
        )

        fig, ax = plt.subplots(
            figsize=(fig_width, fig_height)
        )

        sns.heatmap(
            matrix,
            cmap="viridis",
            vmin=0,
            vmax=1,
            cbar_kws={
                "label": "Mean contact frequency"
            },
            ax=ax,
        )

        ax.set_xlabel(
            "VHH residue"
        )

        ax.set_ylabel(
            "GPR75 residue"
        )

        ax.set_title(
            "Ensemble receptor-VHH contact frequency"
        )

        fig.tight_layout()

        output_path = os.path.join(
            self.plot_dirs[("ensemble", "contacts")],
            "ensemble_contact_frequency_map.png",
        )

        fig.savefig(
            output_path,
            dpi=self.dpi,
            bbox_inches="tight",
        )

        plt.close(fig)

        logger.info(
            "Saved ensemble contact map: %s",
            output_path,
        )