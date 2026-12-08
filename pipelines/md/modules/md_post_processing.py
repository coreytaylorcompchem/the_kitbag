import os
import re
from natsort import natsorted  # pip install natsort
from modules.automated_analyses import (
    HydrogenBondAnalysisTask,
    RMSDAnalysisTask,
    RMSFAnalysisTask,
    InteractionFingerprintTask,
    ProteinProteinInteractionFingerprintTask,
    ClusterAnalysisTask,
    FreeEnergyLandscapeTask,
    MSMAnalysisTask,
    ProteinLigandCommunityTask,        
    HydrationSiteEnergyTask,        
    TemporalMotifPersistenceTask,     
    NetworkEmbeddingAnalysisTask,    
    ProteinProteinNetworkEmbeddingTask,
    VHHStructuralDescriptorsTask,
    VHHReplicateAnalysisTask,
    MMPBSATask,
)
from pipeline.logger import setup_logger

logger = setup_logger(__name__, debug_mode=False, simple_format=True)


class MDPostProcessingWorkflow:
    """Handles post-processing analyses for MD workflows."""

    def __init__(self, config, context=None):
        self.config = config
        self.context = context or {}

    def _collect_trajectories(self, traj_path):
        """Detect and return trajectory files in numerical order."""
        if os.path.isdir(traj_path):
            traj_dir = traj_path
        else:
            traj_dir = os.path.dirname(traj_path)
            if traj_dir == "":
                traj_dir = "."

        traj_base = os.path.splitext(os.path.basename(traj_path))[0]
        traj_ext = os.path.splitext(traj_path)[1]                   

        # Collect all trajs files
        pattern = re.compile(rf"{re.escape(traj_base)}[_-]?(\d+){re.escape(traj_ext)}$")
        all_files = [
            os.path.join(traj_dir, f)
            for f in os.listdir(traj_dir)
            if f.endswith(traj_ext) and pattern.match(f)
        ]

        if not all_files:
            # Fallback for single traj.dcd
            if os.path.exists(traj_path):
                return [traj_path]
            raise FileNotFoundError(f"No trajectory files found matching pattern {traj_base}*.{traj_ext}")

        # Numerical sort
        traj_files = natsorted(all_files)
        logger.info(f"Detected {len(traj_files)} trajectory files.")
        for f in traj_files:
            logger.debug(f"  {f}")
        return traj_files
    
    def _prepare_chain_topology(self, topology, output_dir):
        """
        Create the chain-annotated PDB used for post-processing analyses
        that do not require explicit bond connectivity.

        The source PDB is not modified.
        """

        if not topology.lower().endswith(".pdb"):
            raise ValueError(
                "Chain topology must be a PDB file: "
                f"{topology}"
            )

        topology_out = os.path.join(
            output_dir,
            "topology_no_conect.pdb",
        )

        if os.path.abspath(topology) == os.path.abspath(topology_out):
            logger.info(
                "Using existing chain topology: %s",
                topology,
            )
            return topology

        conect_count = 0

        with open(topology, "r") as infile, open(topology_out, "w") as outfile:
            for line in infile:
                if line.startswith("CONECT"):
                    conect_count += 1
                    continue

                outfile.write(line)

        logger.info(
            "Prepared chain topology: %s "
            "(removed %d CONECT records)",
            topology_out,
            conect_count,
        )

        return topology_out

    def post_processing(self):
        post_cfg = self.config.get("post_processing", {})

        # --------------------------------------------------------------
        # Validate required analysis component definitions
        # --------------------------------------------------------------

        analysis_components = post_cfg.get("analysis_components")

        if not analysis_components:
            raise ValueError(
                "Missing required 'post_processing.analysis_components' "
                "in YAML configuration.\n\n"
                "Example:\n"
                "post_processing:\n"
                "  analysis_components:\n"
                "    - name: \"GPCR\"\n"
                "      chains: [\"A\", \"B\", \"C\"]"
            )

        if not isinstance(analysis_components, list):
            raise TypeError(
                "'post_processing.analysis_components' must be a list."
            )

        for i, comp in enumerate(analysis_components):

            if not isinstance(comp, dict):
                raise TypeError(
                    f"analysis_components[{i}] must be a dictionary."
                )

            if "name" not in comp:
                raise ValueError(
                    f"analysis_components[{i}] missing required key 'name'."
                )

            if "chains" not in comp:
                raise ValueError(
                    f"analysis_components[{i}] missing required key 'chains'."
                )

            if not isinstance(comp["chains"], list) or len(comp["chains"]) == 0:
                raise ValueError(
                    f"analysis_components[{i}].chains must be a non-empty list."
                )

        # --------------------------------------------------------------
        # General / shared parameters
        # --------------------------------------------------------------
        output_dir = post_cfg.get("output_dir", "output_postproc")
        ligand_resname = post_cfg.get("ligand_resname", "UNK")
        water_resname = post_cfg.get("water_resname", "HOH")
        start = post_cfg.get("start", 0)
        stop = post_cfg.get("stop", -1)
        step = post_cfg.get("step", 1)

        os.makedirs(output_dir, exist_ok=True)

        # --------------------------------------------------------------
        # Determine topology and trajectory inputs
        # --------------------------------------------------------------

        source_topology = post_cfg.get("topology")
        bonded_topology = post_cfg.get("bonded_topology")
        trajectory = post_cfg.get("trajectory")

        if not source_topology:
            prep_cfg = self.config.get("prepare_system", {})
            prep_out = prep_cfg.get("output_trajectory", "output")
            source_topology = os.path.join(prep_out, "topology.pdb")

        if not bonded_topology:
            topology_dir = os.path.dirname(source_topology) or "."
            psf_candidate = os.path.join(
                topology_dir,
                "topology.psf",
            )

            if os.path.exists(psf_candidate):
                bonded_topology = psf_candidate

        if not trajectory:
            prod_cfg = self.config.get("production", {})
            trajectory = prod_cfg.get(
                "output_trajectory",
                os.path.join(output_dir, "trajectory.dcd"),
            )

        # --------------------------------------------------------------
        # Validate source files
        # --------------------------------------------------------------

        if not os.path.exists(source_topology):
            raise FileNotFoundError(
                f"Topology PDB not found: {source_topology}"
            )

        if bonded_topology and not os.path.exists(bonded_topology):
            raise FileNotFoundError(
                f"Bonded topology not found: {bonded_topology}"
            )

        # Create the PDB topology used by chain-ID-based analyses.
        chain_topology = self._prepare_chain_topology(
            topology=source_topology,
            output_dir=output_dir,
        )

        # Preserve the old local name if most downstream tasks currently
        # refer to `topology`.
        topology = chain_topology

        logger.info(
            "Chain topology: %s",
            chain_topology,
        )

        if bonded_topology:
            logger.info(
                "Bonded topology: %s",
                bonded_topology,
            )
        else:
            logger.warning(
                "No bonded topology was found. Analyses requiring bonds "
                "or molecular fragments cannot run."
            )

        # Sanity checks
        if not os.path.exists(topology):
            raise FileNotFoundError(f"Topology file not found: {topology}")

        # Prepare topology for post-processing.
        # This creates a copy without CONECT records and leaves the
        # original simulation topology untouched.
        topology = self._prepare_chain_topology(
            topology=topology,
            output_dir=output_dir,
        )

        # Collect all traj files
        trajectories = self._collect_trajectories(trajectory)

        # Try to auto-detect wrapped trajectory
        traj_dir = os.path.dirname(trajectory) or "."
        traj_base = os.path.splitext(os.path.basename(trajectory))[0]

        wrapped_pattern = os.path.join(traj_dir, f"{traj_base}*wrapped*.xtc")

        wrapped_files = [
            os.path.join(traj_dir, f)
            for f in os.listdir(traj_dir)
            if "wrapped" in f and f.endswith(".xtc")
        ]

        wrapped_trajectories = natsorted(wrapped_files) if wrapped_files else None

        if wrapped_trajectories:
            logger.info(f"Detected wrapped trajectories: {len(wrapped_trajectories)} file(s)")
        else:
            logger.warning("No wrapped trajectories found; falling back to raw DCD (may break contact analyses if not already wrapped)")

        logger.info(f"Topology: {topology}")
        logger.info(f"Trajectories: {len(trajectories)} file(s)")
        if len(trajectories) == 1:
            logger.info(f"Using trajectory: {trajectories[0]}")
        else:
            logger.info("Using multiple trajectories in sorted order.")

        results = {}

        # ==============================================================
        # Time-series analyses (RMSD, RMSF, interactions, etc.)
        # ==============================================================
        traj_analysis_cfg = post_cfg.get("trajectory_analysis", {})
        time_series = traj_analysis_cfg.get("time_series", [])

        logger.info(
            "Post-processing trajectory_analysis config: %s",
            traj_analysis_cfg,
        )

        logger.info(
            "Requested time-series analyses: %s",
            time_series,
        )

        if not isinstance(time_series, list):
            raise TypeError(
                "'post_processing.trajectory_analysis.time_series' "
                "must be a list."
            )

        if not time_series:
            logger.warning(
                "No time-series analyses requested. "
                "Check post_processing.trajectory_analysis.time_series."
            )


        if "rmsd" in time_series:
            logger.info("Next stage:: RMSD analysis...")
            rmsd_outdir = os.path.join(output_dir, "rmsd")
            os.makedirs(rmsd_outdir, exist_ok=True)
            if not bonded_topology:
                raise ValueError(
                    "RMSD analysis requires a bonded topology because it applies "
                    "MDAnalysis unwrap(). Set "
                    "'post_processing.bonded_topology' to the matching PSF."
                )

            rmsd_task = RMSDAnalysisTask(
                topology=topology,
                trajectory=trajectories,
                analysis_components=analysis_components,
                start=start,
                stop=stop,
                step=step,
                output_dir=rmsd_outdir,
                ligand_resname=ligand_resname,
            )
            results["rmsd"] = rmsd_task.run()

        if "rmsf" in time_series:
            logger.info("Next stage:: RMSF analysis...")
            rmsf_outdir = os.path.join(output_dir, "rmsf")
            os.makedirs(rmsf_outdir, exist_ok=True)
            rmsf_task = RMSFAnalysisTask(
                topology=topology,
                trajectory=trajectories,
                analysis_components=post_cfg.get("analysis_components", []),
                start=start,
                stop=stop,
                step=step,
                output_dir=rmsf_outdir,
            )
            results["rmsf"] = rmsf_task.run()

        if "interactions" in time_series:
            logger.info("Next stage:: interaction analysis...")
            interactions_outdir = os.path.join(output_dir, "interactions")
            os.makedirs(interactions_outdir, exist_ok=True)
            interactions_task = InteractionFingerprintTask(
                topology=topology,
                trajectory=wrapped_trajectories or trajectories,
                ligand_selection=f"resname {ligand_resname}",
                protein_selection="(protein or resname WAT) and byres around 20.0 group ligand",
                start=start,
                stop=stop,
                step=step,
                output_dir=interactions_outdir,
            )
            results["interactions"] = interactions_task.run()

        if "vhh_structural_descriptors" in time_series:

            logger.info(
                "Next stage:: VHH structural descriptor analysis..."
            )

            vhh_cfg = post_cfg.get(
                "vhh_structural_descriptors",
                {}
            )

            vhh_outdir = os.path.join(
                output_dir,
                "vhh_structural_descriptors"
            )

            os.makedirs(
                vhh_outdir,
                exist_ok=True
            )

            task = VHHStructuralDescriptorsTask(

                topology=topology,

                trajectory=wrapped_trajectories or trajectories,

                receptor_chains=vhh_cfg["receptor_chains"],

                vhh_chains=vhh_cfg["vhh_chains"],

                ecl_regions=vhh_cfg["ecl_regions"],

                tm_regions=vhh_cfg.get(
                    "tm_regions",
                    {}
                ),

                contact_cutoff=vhh_cfg.get(
                    "contact_cutoff",
                    4.5
                ),

                clash_cutoff=vhh_cfg.get(
                    "clash_cutoff",
                    2.5
                ),

                intraloop_sequence_separation=vhh_cfg.get(
                    "intraloop_sequence_separation",
                    3
                ),

                start=start,
                stop=stop,
                step=step,

                output_dir=vhh_outdir,

            )

            results["vhh_structural_descriptors"] = task.run()


        if "protein_protein_interactions" in time_series:
            logger.info("Next stage:: protein–protein interaction analysis...")

            ppi_cfg = post_cfg.get("protein_protein_interactions", {})

            if not ppi_cfg:
                logger.warning(
                    "No 'post_processing.protein_protein_interactions' block found. "
                    "Using fallback/default PPI system definition."
                )

            systems = ppi_cfg.get("systems")

            if not systems:
                logger.warning(
                    "No PPI systems defined under "
                    "'post_processing.protein_protein_interactions.systems'. "
                    "Using fallback default_ppi system: receptor_chains=['A'], partner_chains=['B']."
                )
                systems = [
                    {
                        "name": "default_ppi",
                        "receptor_chains": ["A"],
                        "partner_chains": ["B"],
                    }
                ]

            logger.info(f"Configured PPI systems: {[s.get('name') for s in systems]}")
            for s in systems:
                logger.info(
                    "PPI system '%s': receptor=%s chains=%s; partner=%s chains=%s",
                    s.get("name"),
                    s.get("receptor_name", "Receptor"),
                    s.get("receptor_chains"),
                    s.get("partner_name", "Partner"),
                    s.get("partner_chains"),
                )

            task = ProteinProteinInteractionFingerprintTask(
                topology=topology,
                trajectory=wrapped_trajectories or trajectories,

                systems=ppi_cfg.get(
                    "systems",
                    [
                        {
                            "name": "default_ppi",
                            "receptor_chains": ["A"],
                            "partner_chains": ["B"],
                        }
                    ],
                ),

                cutoff=ppi_cfg.get("cutoff", 6.0),
                frequency_cutoff=ppi_cfg.get("frequency_cutoff", 0.1),

                start=start,
                stop=stop,
                step=step,

                output_dir=os.path.join(
                    output_dir,
                    "protein_protein_interactions"
                ),
            )

            results["protein_protein_interactions"] = task.run()
            
        if "clusters" in time_series:
            logger.info("Next stage:: cluster analysis...")

            clusters_outdir = os.path.join(
                output_dir,
                "clusters"
            )
            os.makedirs(clusters_outdir, exist_ok=True)

            cluster_cfg = post_cfg.get(
                "clustering",
                {}
            )

            task = ClusterAnalysisTask(
                topology=topology,
                trajectory=trajectories,
                selection=cluster_cfg.get(
                    "selection",
                    "protein and backbone"
                ),
                output_selection=cluster_cfg.get(
                    "output_selection",
                    "protein"
                ),
                n_clusters=cluster_cfg.get(
                    "n_clusters",
                    5
                ),
                start=start,
                stop=stop,
                step=step,
                output_dir=clusters_outdir,
            )

            results["clusters"] = task.run()
            self.context["cluster_labels"] = results["clusters"]["labels"]
        
        if "fel" in time_series:
            logger.info("Next stage:: free energy landscape analysis...")
            fel_outdir = os.path.join(output_dir, "free_energy_landscape")
            os.makedirs(fel_outdir, exist_ok=True)

            task = FreeEnergyLandscapeTask(
                topology=topology,
                trajectory=trajectories,
                selection="protein and backbone",
                n_bins=60,
                temperature=298,
                start=start,
                stop=stop,
                step=step,
                output_dir=fel_outdir,
            )

            results["fel"] = task.run()

        # ==============================================================
        # Graph / Network Analyses
        # ==============================================================
        graph_analyses = traj_analysis_cfg.get("graph_analyses", [])

        if "protein_ligand_communities" in graph_analyses:
            logger.info("Next stage:: protein–ligand community analysis...")
            task = ProteinLigandCommunityTask(
                topology=topology,
                trajectory=wrapped_trajectories or trajectories,
                ligand_resname=ligand_resname,
                start=start,
                stop=stop,
                step=step,
                output_dir=os.path.join(output_dir, "protein_ligand_communities"),
            )
            results["protein_ligand_communities"] = task.run()

        if "hydration_site_energy" in graph_analyses:
            logger.info("Next stage:: hydration site energy analysis...")
            task = HydrationSiteEnergyTask(
                topology=topology,
                trajectory=wrapped_trajectories or trajectories,
                ligand_resname=ligand_resname,
                water_resname=water_resname,
                start=start,
                stop=stop,
                step=step,
                output_dir=os.path.join(output_dir, "hydration_site_energy"),
            )
            results["hydration_site_energy"] = task.run()

        if "temporal_motif_persistence" in graph_analyses:
            logger.info("Next stage:: temporal motif persistence analysis...")
            task = TemporalMotifPersistenceTask(
                topology=topology,
                trajectory=trajectories,
                ligand_resname=ligand_resname,
                start=start,
                stop=stop,
                step=step,
                output_dir=os.path.join(output_dir, "temporal_motif_persistence"),
            )
            results["temporal_motif_persistence"] = task.run()

        if "network_embedding_analysis" in graph_analyses:
            logger.info("Next stage:: network embedding analysis...")
            task = NetworkEmbeddingAnalysisTask(
                topology=topology,
                trajectory=trajectories,
                ligand_resname=ligand_resname,
                start=start,
                stop=stop,
                step=step,
                output_dir=os.path.join(output_dir, "network_embedding_analysis"),
            )
            results["network_embedding_analysis"] = task.run()

        if "protein_protein_network_embedding" in graph_analyses:
            logger.info("Next stage:: protein-protein network embedding analysis...")
            task = ProteinProteinNetworkEmbeddingTask(
                topology=topology,
                trajectory=trajectories,
                start=start,
                stop=stop,
                step=step,
                output_dir=os.path.join(output_dir, "protein_protein_network_embedding_analysis"),
            )
            results["protein_protein_network_embedding_analysis"] = task.run()
        
        if "msm" in graph_analyses:
            logger.info("Next stage:: MSM analysis...")

            msm_cfg = post_cfg.get("msm", {})

            msm_outdir = os.path.join(output_dir, "msm")
            os.makedirs(msm_outdir, exist_ok=True)

            task = MSMAnalysisTask(
                topology=topology,
                trajectory=trajectories,
                selection="protein and backbone",   # or improve later
                lagtime=msm_cfg.get("lagtime", 10),
                n_clusters=msm_cfg.get("n_clusters", 100),
                output_dir=msm_outdir,
                context=self.context
            )

            results["msm"] = task.run()

        # ==============================================================
        # Solvent-mediated hydrogen bond analysis
        # ==============================================================
        solvent_cfg = post_cfg.get("solvent_analyses", {})
        if isinstance(solvent_cfg, bool):
            solvent_cfg = {"enabled": solvent_cfg}

        if solvent_cfg.get("enabled", False):
            logger.info("Next step: solvent hydrogen bond analysis...")
            solvent_outdir = os.path.join(output_dir, "solvent_hbonds")
            os.makedirs(solvent_outdir, exist_ok=True)

            task = HydrogenBondAnalysisTask(
                topology=topology,
                trajectory=wrapped_trajectories or trajectories,
                ligand_resname=ligand_resname,
                water_resname=water_resname,
                start=start,
                stop=stop,
                step=step,
                binding_site_cutoff=solvent_cfg.get("binding_site_cutoff", 5.0),
                top_n=solvent_cfg.get("top_n", 20),
                output_dir=solvent_outdir,
            )
            results["solvent_hbonds"] = task.run()
        else:
            logger.info("Solvent analysis disabled - skipping.")
        
        # ==============================================================
        # MM/PBSA analysis
        # ==============================================================

        mmpbsa_cfg = post_cfg.get("mmpbsa", {})

        if mmpbsa_cfg.get("enabled", False):

            logger.info("Next stage:: MM/PBSA analysis...")

            mmpbsa_outdir = os.path.join(
                output_dir,
                "mmpbsa"
            )

            os.makedirs(
                mmpbsa_outdir,
                exist_ok=True
            )

            task = MMPBSATask(
                topology=topology,

                trajectory=wrapped_trajectories or trajectories,

                ligand_resname=ligand_resname,

                receptor_selection="protein",

                method=mmpbsa_cfg.get(
                    "method",
                    "GB"
                ),

                igb=mmpbsa_cfg.get(
                    "igb",
                    8
                ),

                start=start,
                stop=stop,

                step=mmpbsa_cfg.get(
                    "step",
                    step
                ),

                frame_selection=mmpbsa_cfg.get(
                    "frame_selection",
                    {
                        "mode": "uniform",
                        "n_windows": 4,
                    }
                ),

                decomposition=mmpbsa_cfg.get(
                    "decomposition",
                    False
                ),

                entropy=mmpbsa_cfg.get(
                    "entropy",
                    False
                ),

                bootstrap_samples=mmpbsa_cfg.get(
                    "bootstrap_samples",
                    1000
                ),

                n_threads=mmpbsa_cfg.get(
                    "n_threads",
                    4
                ),

                output_dir=mmpbsa_outdir,
            )

            results["mmpbsa"] = task.run()

        else:
            logger.info(
                "MM/PBSA disabled - skipping."
            )

        return results

    def replicate_analysis(self):

        """
        Combine previously calculated VHH structural descriptors
        across independent MD replicates.

        Does not require topology or trajectory loading.
        """

        cfg = self.config.get(
            "replicate_analysis",
            {}
        )

        if not cfg:
            raise ValueError(
                "Missing 'replicate_analysis' configuration."
            )

        replicates = cfg.get("replicates")

        if not replicates:
            raise ValueError(
                "No replicate directories specified under "
                "'replicate_analysis.replicates'."
            )

        output_dir = cfg.get(
            "output_dir",
            "output_vhh_replicates",
        )

        logger.info(
            "Starting replicate analysis for: %s",
            list(replicates),
        )

        task = VHHReplicateAnalysisTask(

            replicates=replicates,

            output_dir=output_dir,

            descriptor_subdir=cfg.get(
                "descriptor_subdir",
                "vhh_structural_descriptors",
            ),

            rolling_window=cfg.get(
                "rolling_window",
                10,
            ),

            top_contacts=cfg.get(
                "top_contacts",
                30,
            ),

            plot_descriptors=cfg.get(
                "plot_descriptors",
                "all",
            ),

            dpi=cfg.get(
                "dpi",
                200,
            ),

            ensemble_plots=cfg.get(
                "ensemble_plots",
                {}
            ),
        )

        results = task.run()

        logger.info(
            "Replicate analysis completed: %s",
            output_dir,
        )

        return results