import os
import json
import sys
import platform
import re
import csv
import builtins

from collections import deque
from datetime import datetime

from tqdm import tqdm

import numpy as np
import pandas as pd

from openmm.app import *
from openmm.app import PDBFile
from openmm import *
from openmm import MonteCarloBarostat
from openmm import XmlSerializer
from openmm import CustomExternalForce, MonteCarloBarostat, NonbondedForce, HarmonicBondForce
from openmm.unit import *
from openmm.unit import picoseconds
from openmm import Vec3
from openmm.unit import nanometer, kelvin, atmosphere, picoseconds, kilojoule, mole
from openmm import CMMotionRemover
from openmm import CustomCentroidBondForce

import MDAnalysis as mda
from MDAnalysis.transformations import unwrap, center_in_box, wrap

from modules.utils.plotting import save_plot

from modules.utils.constants import protein_resnames

from pipeline.task_registry import register_task
from pipeline.logger import setup_logger

logger = setup_logger(__name__, debug_mode=False, simple_format=True)

# Useful constants

K_PARAM = "k"
PRODUCTION_BACKBONE_K_PARAM = "production_backbone_k"
PRODUCTION_BACKBONE_REFERENCE_FILE = "production_backbone_reference.json"

class MDWorkflow:
    def __init__(self, backend, config):
        self.backend = backend
        self.config = config
        self.integrator = None
        self.simulation = None
    
    def collect_md_diagnostics(
        self,
        phase,
        stage,
        step,
        target_temp,
        top_n=10,
    ):
        """
        Collect MD stability diagnostics.

        Returns
        -------
        diagnostics : dict
            JSON-compatible diagnostic measurements.
        state : openmm.State
            State containing positions, velocities, energies and forces.

        Notes
        -----
        The returned State is retained for failure reporting.
        Temperature is calculated from kinetic energy using an
        approximate effective degrees-of-freedom count.
        """

        state = self.simulation.context.getState(
            getEnergy=True,
            getForces=True,
            getPositions=True,
            getVelocities=True,
            enforcePeriodicBox=False,
        )

        energy_unit = kilojoule / mole
        force_unit = kilojoule / (mole * nanometer)

        potential_energy = (
            state.getPotentialEnergy().value_in_unit(energy_unit)
        )

        kinetic_energy = (
            state.getKineticEnergy().value_in_unit(energy_unit)
        )

        forces = state.getForces(asNumpy=True).value_in_unit(
            force_unit
        )

        positions = state.getPositions(asNumpy=True).value_in_unit(
            nanometer
        )

        velocities = state.getVelocities(asNumpy=True).value_in_unit(
            nanometer / picosecond
        )

        force_norms = np.linalg.norm(forces, axis=1)

        finite_forces = force_norms[np.isfinite(force_norms)]

        if len(finite_forces) > 0:
            max_force = float(np.max(finite_forces))
            rms_force = float(
                np.sqrt(np.mean(finite_forces**2))
            )
            p99_force = float(
                np.percentile(finite_forces, 99)
            )
        else:
            max_force = float("nan")
            rms_force = float("nan")
            p99_force = float("nan")

        # Approximate effective degrees of freedom.
        # Exclude massless particles and virtual sites.
        massive_particles = [
            i
            for i in range(self.system.getNumParticles())
            if (
                self.system.getParticleMass(i).value_in_unit(dalton) > 0
                and not self.system.isVirtualSite(i)
            )
        ]

        massive_set = set(massive_particles)

        constrained_dof = builtins.sum(
            1
            for i in range(self.system.getNumConstraints())
            if (
                self.system.getConstraintParameters(i)[0] in massive_set
                and self.system.getConstraintParameters(i)[1] in massive_set
            )
        )

        dof = 3 * len(massive_particles) - constrained_dof

        has_cmm = any(
            isinstance(
                self.system.getForce(i),
                CMMotionRemover
            )
            for i in range(self.system.getNumForces())
        )

        if has_cmm:
            dof -= 3

        if dof <= 0:
            raise ValueError(
                f"Invalid effective degrees of freedom: {dof}"
            )

        kB = 0.00831446261815324

        temperature = (
            2.0 * kinetic_energy / (dof * kB)
        )

        # Box dimensions and volume.
        box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(
            nanometer
        )

        box_matrix = np.asarray(box, dtype=float)

        volume = float(abs(np.linalg.det(box_matrix)))

        box_lengths = np.linalg.norm(box_matrix, axis=1)

        # Identify highest-force atoms.
        atoms = list(self.topology.atoms())

        valid_indices = np.where(np.isfinite(force_norms))[0]

        sorted_indices = valid_indices[
            np.argsort(force_norms[valid_indices])[::-1]
        ][:top_n]

        top_atoms = []

        for idx in sorted_indices:
            atom = atoms[int(idx)]

            top_atoms.append({
                "index": int(idx),
                "atom": atom.name,
                "residue": atom.residue.name,
                "resid": atom.residue.id,
                "chain": atom.residue.chain.id,
                "force": float(force_norms[idx]),
            })

        # Explicit numerical validity checks.
        finite_state = bool(
            np.all(np.isfinite(positions))
            and np.all(np.isfinite(velocities))
            and np.all(np.isfinite(forces))
            and np.isfinite(potential_energy)
            and np.isfinite(kinetic_energy)
            and np.isfinite(temperature)
            and np.all(np.isfinite(box_matrix))
            and np.isfinite(volume)
            and volume > 0
        )

        diagnostics = {
            "phase": phase,
            "stage": int(stage),
            "step": int(step),
            "target_temperature": float(target_temp),
            "temperature": float(temperature),
            "potential_energy": float(potential_energy),
            "kinetic_energy": float(kinetic_energy),
            "max_force": max_force,
            "rms_force": rms_force,
            "p99_force": p99_force,
            "volume": volume,
            "lx": float(box_lengths[0]),
            "ly": float(box_lengths[1]),
            "lz": float(box_lengths[2]),
            "finite_state": finite_state,
            "top_force_atoms": top_atoms,
        }

        return diagnostics, state

    def evaluate_md_warnings(
        self,
        diagnostics,
        previous=None,
        cfg=None,
    ):
        """
        Evaluate stability warnings from MD diagnostics.

        Returns a list of warning dictionaries.
        """

        cfg = cfg or {}

        warnings = []

        max_force_threshold = cfg.get(
            "force_warning_threshold", 10000.0
        )

        force_spike_factor = cfg.get(
            "force_spike_factor", 5.0
        )

        temp_deviation = cfg.get(
            "temperature_warning_deviation", 100.0
        )

        volume_change_fraction = cfg.get(
            "volume_change_warning_fraction", 0.10
        )

        energy_increase_threshold = cfg.get(
            "energy_increase_threshold", 20000.0
        )

        def add_warning(warning_type, message, severity="WARNING"):
            warnings.append({
                "type": warning_type,
                "severity": severity,
                "message": message,
                "step": diagnostics["step"],
                "phase": diagnostics["phase"],
                "stage": diagnostics["stage"],
            })

        # Non-finite state.
        if not diagnostics["finite_state"]:
            add_warning(
                "non_finite_state",
                "Non-finite coordinates, velocities, forces, "
                "energies or box properties detected.",
                severity="ERROR",
            )

            return warnings

        # Absolute force threshold.
        max_force = diagnostics["max_force"]

        if max_force > max_force_threshold:
            add_warning(
                "high_force",
                f"Maximum force {max_force:.1f} kJ/mol/nm "
                f"exceeds threshold {max_force_threshold:.1f}",
            )

        # Temperature deviation.
        temp = diagnostics["temperature"]
        target = diagnostics["target_temperature"]

        if abs(temp - target) > temp_deviation:
            add_warning(
                "temperature_deviation",
                f"Instantaneous temperature {temp:.1f} K "
                f"deviates from target {target:.1f} K",
            )

        # Changes relative to previous diagnostic sample.
        if previous is not None:

            previous_force = previous["max_force"]

            if (
                np.isfinite(previous_force)
                and previous_force > 0
                and max_force > previous_force * force_spike_factor
            ):
                add_warning(
                    "force_spike",
                    f"Maximum force increased from "
                    f"{previous_force:.1f} to {max_force:.1f} "
                    f"kJ/mol/nm",
                )

            energy_change = (
                diagnostics["potential_energy"]
                - previous["potential_energy"]
            )

            if energy_change > energy_increase_threshold:
                add_warning(
                    "energy_increase",
                    f"Potential energy increased by "
                    f"{energy_change:.1f} kJ/mol",
                )

            previous_volume = previous["volume"]

            if previous_volume > 0:
                relative_volume_change = abs(
                    diagnostics["volume"] - previous_volume
                ) / previous_volume

                if relative_volume_change > volume_change_fraction:
                    add_warning(
                        "volume_change",
                        f"Box volume changed by "
                        f"{relative_volume_change * 100:.1f}%",
                    )

        return warnings

    def save_md_failure_report(
        self,
        output_dir,
        phase,
        stage,
        step,
        exception,
        last_valid_state=None,
        last_valid_diagnostics=None,
        diagnostic_history=None,
    ):
        """
        Save diagnostic information following an MD failure.

        Attempts to preserve the last valid state without querying
        a potentially corrupted OpenMM Context.
        """

        failure_dir = os.path.join(
            output_dir,
            "failure_diagnostics"
        )

        os.makedirs(failure_dir, exist_ok=True)

        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")

        prefix = f"{phase}_stage{stage}_step{step}_{timestamp}"

        report = {
            "timestamp": datetime.now().isoformat(),
            "phase": phase,
            "stage": int(stage),
            "step": int(step),
            "exception": str(exception),
            "exception_type": type(exception).__name__,
            "last_valid_diagnostics": last_valid_diagnostics,
            "diagnostic_history": list(
                diagnostic_history or []
            ),
            "saved_files": {},
        }

        # Save last valid OpenMM State.
        if last_valid_state is not None:

            state_path = os.path.join(
                failure_dir,
                f"{prefix}_last_valid_state.xml"
            )

            try:
                with open(state_path, "w") as f:
                    f.write(
                        XmlSerializer.serialize(last_valid_state)
                    )

                report["saved_files"]["state"] = state_path

            except Exception as save_error:
                logger.error(
                    f"Could not save last valid State: {save_error}"
                )

            # Save coordinates for visual inspection.
            pdb_path = os.path.join(
                failure_dir,
                f"{prefix}_last_valid.pdb"
            )

            try:
                with open(pdb_path, "w") as f:
                    PDBFile.writeFile(
                        self.topology,
                        last_valid_state.getPositions(),
                        f,
                        keepIds=True,
                    )

                report["saved_files"]["pdb"] = pdb_path

            except Exception as save_error:
                logger.error(
                    f"Could not save diagnostic PDB: {save_error}"
                )

        report_path = os.path.join(
            failure_dir,
            f"{prefix}_report.json"
        )

        with open(report_path, "w") as f:
            json.dump(
                report,
                f,
                indent=2,
                allow_nan=False,
            )

        logger.error(
            f"MD failure report saved: {report_path}"
        )

        return report_path

    def load_prepared_system(self, directory):
        topology_path = os.path.join(directory, "topology.pdb")
        system_path = os.path.join(directory, "system.xml")

        if not os.path.exists(topology_path) or not os.path.exists(system_path):
            raise FileNotFoundError(
                "Prepared system not found. Run prepare_system first or provide topology.pdb and system.xml"
            )

        pdb = PDBFile(topology_path)

        with open(system_path) as f:
            system = XmlSerializer.deserialize(f.read())

        self.topology = pdb.topology
        self.positions = pdb.positions
        self.system = system

        logger.info(f"Loaded prepared {system_path} from disk")

    @register_task("prepare_system", category='Molecular dynamics',
                   description="Load inputs, cap chains, parameterise ligand and protein, solvate and save final topology.")
    def prepare_system(self):
        self.backend.prepare_system(self.config["prepare_system"])
        self.system = self.backend.system
        self.topology = self.backend.topology
        self.positions = self.backend.positions

    @register_task(
        "setup_simulation",
        category="Molecular dynamics",
        description="Set up integrator and simulation."
    )
    def setup_simulation(self):

        if not hasattr(self, "system"):
            output_dir = self.config.get("prepare_system", {}).get(
                "output_trajectory",
                "output"
            )
            self.load_prepared_system(output_dir)

        # if not hasattr(self, "platform"):
        #     platform_name = self.config.get("setup_simulation", {}).get("platform", "CPU")
        #     self.platform = Platform.getPlatformByName(platform_name)
        
        # # Set GPU precision: "single", "mixed", or "double"
        # if self.platform.getName() in ["CUDA", "OpenCL"]:
        #     self.platform.setPropertyDefaultValue("Precision", "mixed")

        # cfg = self.config["setup_simulation"]

        cfg = self.config["setup_simulation"]

        if not hasattr(self, "platform"):
            platform_name = cfg.get("platform", "CPU")
            self.platform = Platform.getPlatformByName(platform_name)

        # Platform properties are passed when the OpenMM Context is created.
        platform_properties = {}

        if self.platform.getName() in {"CUDA", "OpenCL"}:
            platform_properties["Precision"] = str(
                cfg.get("precision", "mixed")
            )

            device_index = cfg.get("device_index")

            if device_index is not None:
                platform_properties["DeviceIndex"] = str(device_index)

        logger.info(
            f"OpenMM platform: {self.platform.getName()}"
        )

        if platform_properties:
            logger.info(
                "OpenMM platform properties: "
                + ", ".join(
                    f"{key}={value}"
                    for key, value in platform_properties.items()
                )
            )        

        # -----------------------------
        # Hydrogen Mass Repartitioning helper
        # -----------------------------
        def apply_hmr(system, topology, target_h_mass=3.0*dalton):
            for bond in topology.bonds():
                atom1, atom2 = bond[0], bond[1]
                mass1 = system.getParticleMass(atom1.index)
                mass2 = system.getParticleMass(atom2.index)
                
                # Check if one atom is hydrogen and the other is heavy
                if mass1.value_in_unit(dalton) < 1.2 and mass2.value_in_unit(dalton) > 1.5:
                    delta = target_h_mass.value_in_unit(dalton) - mass1.value_in_unit(dalton)
                    system.setParticleMass(atom1.index, target_h_mass)
                    system.setParticleMass(atom2.index, mass2 - delta * dalton)
                elif mass2.value_in_unit(dalton) < 1.2 and mass1.value_in_unit(dalton) > 1.5:
                    delta = target_h_mass.value_in_unit(dalton) - mass2.value_in_unit(dalton)
                    system.setParticleMass(atom2.index, target_h_mass)
                    system.setParticleMass(atom1.index, mass1 - delta * dalton)
            return system

        if cfg.get("hmr", True):
            self.system = apply_hmr(self.system, self.topology)
            logger.info("Hydrogen Mass Repartitioning (HMR) applied")

        # Create integrator with larger timestep
        timestep_fs = cfg["timestep"] * femtoseconds
        if cfg.get("hmr", True):
            timestep_fs *= 2  # safe doubling of timestep
        self.integrator = LangevinIntegrator(cfg["temperature"] * kelvin, 1.0/picoseconds, timestep_fs)

        self.simulation = Simulation(
            self.topology,
            self.system,
            self.integrator,
            self.platform,
            platform_properties
        )
        self.simulation.context.setPositions(self.positions)

        context = self.simulation.context
        context_platform = context.getPlatform()

        logger.info(
            f"OpenMM Context created using platform: "
            f"{context_platform.getName()}"
        )

        for property_name in context_platform.getPropertyNames():
            if property_name in {
                "DeviceIndex",
                "DeviceName",
                "Precision",
                "CudaCompiler",
                "UseBlockingSync",
                "DeterministicForces",
                "UseCpuPme",
            }:
                try:
                    property_value = context_platform.getPropertyValue(
                        context,
                        property_name
                    )
                    logger.info(
                        f"OpenMM Context property: "
                        f"{property_name}={property_value}"
                    )
                except Exception:
                    pass

    @register_task("minimize", category='Molecular dynamics',
                   description="Configurable staged minimisation of protein systems.")
    def minimize(self):

        logger.info("Running staged minimisation")

        min_cfg = self.config.get("minimize", {})

        stages = min_cfg.get(
            "stages",
            [
                {
                    "description": "Default minimisation",
                    "k_prot": 0,
                    "k_prot": 0,
                    "iter": 5000,
                    "tolerance": 10,
                }
            ]
        )

        if not stages:
            raise ValueError(
                "No minimization stages defined in config['minimize']['stages']"
            )

        progress_update_interval = min_cfg.get(
            "progress_update_interval",
            5
        )

        diagnostic_interval = min_cfg.get(
            "diagnostic_interval",
            200
        )

        warning_force_threshold = min_cfg.get(
            "warning_force_threshold",
            50000
        )

        atoms = list(self.topology.atoms())

        # Minimisation groups

        protein_atoms = [a.index for a in atoms if a.residue.name in protein_resnames]
        ligand_atoms = [a.index for a in atoms if a.residue.name == "UNK"]
        lipid_atoms = [a.index for a in atoms if a.residue.name == "POP"]

        logger.debug(f"Protein atoms: {len(protein_atoms)}")
        logger.debug(f"Ligand atoms: {len(ligand_atoms)}")
        logger.debug(f"Lipid atoms: {len(lipid_atoms)}")


        # Add restraints

        prot_force = CustomExternalForce("k_prot*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        prot_force.addGlobalParameter("k_prot", 0.0)
        prot_force.addPerParticleParameter("x0")
        prot_force.addPerParticleParameter("y0")
        prot_force.addPerParticleParameter("z0")
        lig_force = CustomExternalForce("k_lig*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        lig_force.addGlobalParameter("k_lig", 0.0)
        lig_force.addPerParticleParameter("x0")
        lig_force.addPerParticleParameter("y0")
        lig_force.addPerParticleParameter("z0")

        # Get current positions
        state = self.simulation.context.getState(getPositions=True)
        pos = state.getPositions()

        for idx in protein_atoms:
            p = pos[idx]
            prot_force.addParticle(idx, [p.x, p.y, p.z])
        for idx in ligand_atoms:
            p = pos[idx]
            lig_force.addParticle(idx, [p.x, p.y, p.z])

        # Add forces once before minimisation loop
        prot_idx = self.system.addForce(prot_force)
        lig_idx = self.system.addForce(lig_force)

        # Reinitialise context once and preserve positions
        self.simulation.context.reinitialize(preserveState=True)
        self.simulation.context.setPositions(pos)


        # Map restrained particles for diagnostics

        restrained_atoms = protein_atoms + ligand_atoms
        particle_to_atom = {idx: atoms[idx] for idx in restrained_atoms}

        # -------------------------
        # Staged minimisation
        # -------------------------

        for i, stage in enumerate(stages, 1):
            logger.info(f"Stage {i}: {stage['description']}")

            # Update restraint strengths via global parameters
            self.simulation.context.setParameter("k_prot", stage["k_prot"] * kilojoule/(mole*nanometer**2))
            self.simulation.context.setParameter("k_lig", stage["k_lig"] * kilojoule/(mole*nanometer**2))
            logger.debug(f"Applied restraints: protein={stage['k_prot']}, ligand={stage['k_lig']}")

            # Display minimisation loop with chunking
            total_iter = stage["iter"]
            
            minim_chunk = min(
                progress_update_interval,
                total_iter
            ) # how often to output updates

            tolerance = stage.get("tolerance", 10) * kilojoule/(mole*nanometer)
            with tqdm(total=total_iter, desc=f"Stage {i} minimisation", unit="iter") as pbar:
                steps_done = 0
                while steps_done < total_iter:
                    n = min(minim_chunk, total_iter - steps_done)
                    self.simulation.minimizeEnergy(tolerance=tolerance, maxIterations=n)
                    steps_done += n
                    pbar.update(n)

                    # Periodic diagnostics
                    if (
                        steps_done % diagnostic_interval == 0
                        or steps_done == total_iter
                    ):
                        state = self.simulation.context.getState(getEnergy=True, getForces=True)
                        energy_val = state.getPotentialEnergy().value_in_unit(kilojoule/mole)
                        forces = state.getForces(asNumpy=True) / (kilojoule/mole/nanometer)
                        max_force = np.max(np.linalg.norm(forces, axis=1))

                        logger.info(
                            f"[Stage {i} | {steps_done}/{total_iter}] "
                            f"Energy: {energy_val:.1f} kJ/mol | Max force: {max_force:.1f}"
                        )

            # Diagnostics restricted to restrained atoms
            state = self.simulation.context.getState(getEnergy=True, getForces=True)
            forces = state.getForces(asNumpy=True) / (kilojoule/mole/nanometer)
            force_norms = np.linalg.norm(forces, axis=1)
            restrained_forces = {idx: force_norms[idx] for idx in restrained_atoms}
            max_idx = max(restrained_forces, key=restrained_forces.get)
            max_force = restrained_forces[max_idx]
            atom = particle_to_atom[max_idx]

            logger.debug(
                f"Worst restrained atom: {atom.name} in residue {atom.residue.name} "
                f"(resid {atom.residue.id}, chain {atom.residue.chain.id})"
            )
            logger.debug(f"Max restrained force: {max_force:.2f} kJ/mol/nm")

            # Warn if unrestrained atoms have very high forces
            unrestrained_indices = np.setdiff1d(np.arange(len(forces)), restrained_atoms)
            if len(unrestrained_indices) > 0:
                unres_forces = force_norms[unrestrained_indices]
                if np.max(unres_forces) > warning_force_threshold:
                    logger.warning(f"High forces on unrestrained atoms: max {np.max(unres_forces):.1f} kJ/mol/nm")


        # Remove restraints

        self.system.removeForce(lig_idx)
        self.system.removeForce(prot_idx)
        self.simulation.context.reinitialize(preserveState=True)

        # Final check

        state = self.simulation.context.getState(getEnergy=True, getForces=True, getPositions=True)
        forces = state.getForces(asNumpy=True) / (kilojoule/mole/nanometer)
        max_force = np.max(np.linalg.norm(forces, axis=1))
        logger.info(f"Final max force: {max_force:.2f} kJ/mol/nm")
        if max_force > warning_force_threshold:
            logger.warning(
                "Forces are too high - check your prepared system.."
            )

        output_dir = self.config.get("heat_and_equilibrate", {}).get("output_dir", ".")
        os.makedirs(output_dir, exist_ok=True)

        minimised_pdb_path = os.path.join(output_dir, "minimised_system.pdb")
        PDBFile.writeFile(self.topology, state.getPositions(), open(minimised_pdb_path, "w"))
        
        logger.info(f"Minimised PDB written: {minimised_pdb_path}")
    
    def add_protein_membrane_z_restraint(self, k_value):

        atoms = list(self.topology.atoms())

        protein_atoms = [
            a.index for a in atoms
            if a.residue.name in protein_resnames
        ]

        membrane_atoms = [
            a.index for a in atoms
            if a.residue.name in {"POP"}
        ]

        if len(protein_atoms) == 0 or len(membrane_atoms) == 0:
            raise ValueError("Protein or membrane atoms not found for COM restraint")

        force = CustomCentroidBondForce(2, "k * (z1 - z2 - z0)^2")

        force.addGlobalParameter(K_PARAM, k_value * kilojoule/(mole*nanometer**2))
        force.addGlobalParameter("z0", 0.0)

        g1 = force.addGroup(protein_atoms)
        g2 = force.addGroup(membrane_atoms)

        force.addBond([g1, g2], [])

        return force, len(protein_atoms), len(membrane_atoms)

    @register_task("heat_and_equilibrate", category='Molecular dynamics',
               description="Configurable staged heating and NPT equilibration with diagnostic plots.")
    def heat_and_equilibrate(self):

        ligand_resname = 'LIG' # TODO: should avoid hard-coding this here.
        atoms_list = list(self.topology.atoms())

        # -------------------------------
        # MD diagnostics
        # -------------------------------

        workflow_cfg = self.config.get(
            "heat_and_equilibrate", {}
        )

        diag_cfg = workflow_cfg.get("diagnostics", {})

        diagnostics_enabled = diag_cfg.get("enabled", True)

        diagnostic_interval = int(
            diag_cfg.get("interval_steps", 50)
        )

        if diagnostic_interval < 1:
            raise ValueError(
                "diagnostics.interval_steps must be >= 1"
            )

        history_length = int(
            diag_cfg.get("history_length", 20)
        )

        if history_length < 1:
            raise ValueError(
                "diagnostics.history_length must be >= 1"
            )

        output_dir = workflow_cfg.get("output_dir") or "."

        diagnostic_dir = os.path.join(
            output_dir,
            "heat_equil_diagnostics"
        )

        os.makedirs(diagnostic_dir, exist_ok=True)

        diagnostic_csv = os.path.join(
            diagnostic_dir,
            "md_diagnostics.csv"
        )

        diagnostic_history = deque(
            maxlen=history_length
        )

        last_valid_state = None
        last_valid_diagnostics = None
        previous_diagnostics = None

        diagnostic_columns = [
            "phase",
            "stage",
            "step",
            "target_temperature",
            "temperature",
            "potential_energy",
            "kinetic_energy",
            "max_force",
            "rms_force",
            "p99_force",
            "volume",
            "lx",
            "ly",
            "lz",
            "finite_state",
        ]

        if diagnostics_enabled:
            with open(diagnostic_csv, "w", newline="") as f:
                writer = csv.DictWriter(
                    f,
                    fieldnames=diagnostic_columns
                )
                writer.writeheader()

            logger.info(
                f"MD diagnostics enabled: {diagnostic_csv}"
            )

        # -------------------------------
        # REMOVE COM DRIFT
        # -------------------------------

        has_cmm = any(
            isinstance(self.system.getForce(i), CMMotionRemover)
            for i in range(self.system.getNumForces())
        )

        if not has_cmm:
            self.system.addForce(CMMotionRemover())
            logger.info("Added CMMotionRemover to system")
            
        ligand_atoms = [atom.index for atom in atoms_list if atom.residue.name == ligand_resname]

        # -------------------------------
        # 0. Check ligand parameters
        # -------------------------------
        for force_index in range(self.system.getNumForces()):
            force = self.system.getForce(force_index)
            if isinstance(force, NonbondedForce):
                for i in range(force.getNumParticles()):
                    atom = atoms_list[i]
                    if atom.residue.name == ligand_resname:
                        charge, sigma, epsilon = force.getParticleParameters(i)
                        if sigma <= 0*nanometer or epsilon < 0*kilojoule/mole:
                            logger.warning(f"Ligand atom {i} ({atom.name}) bad sigma/epsilon: {sigma}, {epsilon}")
            elif isinstance(force, HarmonicBondForce):
                for i in range(force.getNumBonds()):
                    p1, p2, length, k = force.getBondParameters(i)
                    atom1, atom2 = atoms_list[p1], atoms_list[p2]
                    if atom1.residue.name == ligand_resname or atom2.residue.name == ligand_resname:
                        if length < 0.05*nanometer or k > 400000*kilojoule/mole/nanometer**2:
                            logger.warning(f"Ligand bond {p1}-{p2} suspicious: length={length}, k={k}")

        # -------------------------------
        # 1. HEATING PHASE
        # -------------------------------
        heating_cfg = self.config.get("heat_and_equilibrate", {}).get("heating", {})
        num_rounds = heating_cfg.get("num_steps", 8)
        steps_per_round = heating_cfg.get("steps_per_round", 5000)
        target_temp = heating_cfg.get("target_temp", 300)
        restraints = heating_cfg.get("restraint_strengths", [2.0, 1.5, 1.0, 0.5, 0.25, 0.1, 0.05, 0.0])

        logger.info(f"Heating with {num_rounds} rounds up to {target_temp} K")
        
        initial_k = restraints[0]

        z_restraint, n_prot, n_mem = self.add_protein_membrane_z_restraint(initial_k)

        restraint_index = self.system.addForce(z_restraint)

        # Reinitialise once
        self.simulation.context.reinitialize(preserveState=True)
        self.simulation.context.setVelocitiesToTemperature(10*kelvin)

        # -------------------------------
        # Heating loop
        # -------------------------------
        original_dt = self.integrator.getStepSize()
        small_dt = 0.00025 * picoseconds  # 0.25 fs initially
        heat_step_chunk = 50 # how often to update and record data (too small does slow this down) TODO: tweak it a bit

        heating_data = {
            "step": [],
            "temperature": [],
            "potential_energy": [],
        }

        for i in range(num_rounds):
            temp = 10 + (target_temp - 10) * (i + 1) / num_rounds
            k_value = restraints[i] if i < len(restraints) else 0.0
            self.integrator.setTemperature(temp * kelvin)
            self.simulation.context.setParameter(K_PARAM, k_value * kilojoule/(mole*nanometer**2))
            self.integrator.setStepSize(small_dt if i < 3 else original_dt)

            previous_diagnostics = None

            logger.info(
                f"Heating round {i+1}: "
                f"target={temp:.1f} K, "
                f"k={k_value}, "
                f"dt={self.integrator.getStepSize().value_in_unit(femtoseconds):.3f} fs"
            )

            steps_done = 0
            with tqdm(total=steps_per_round, desc=f"Heating round {i+1}", unit="steps") as pbar:
                # while steps_done < steps_per_round:
                #     n = min(heat_step_chunk, steps_per_round - steps_done)
                #     try:
                #         self.simulation.step(n)
                #     except Exception as e:
                #         # Force check immediately on crash
                #         state = self.simulation.context.getState(getForces=True)
                #         forces = state.getForces(asNumpy=True) / (kilojoule/mole/nanometer)
                #         max_force = np.max(np.linalg.norm(forces, axis=1))
                #         top5_idx = np.argsort(np.linalg.norm(forces, axis=1))[-5:]
                #         logger.error(f"Crash during heating round {i+1} at step {steps_done}")
                #         logger.error(f"Max force before crash: {max_force:.2f} kJ/mol/nm")
                #         for idx in top5_idx:
                #             atom = atoms_list[idx]
                #             fval = np.linalg.norm(forces[idx])
                #             logger.error(f"Atom {atom.name} (res {atom.residue.name}, idx {idx}) force: {fval:.2f} kJ/mol/nm")
                #         raise e

                while steps_done < steps_per_round:

                    n = min(
                        heat_step_chunk,
                        steps_per_round - steps_done
                    )

                    if diagnostics_enabled:
                        n = min(n, diagnostic_interval)

                    global_step = (
                        i * steps_per_round + steps_done
                    )

                    try:
                        self.simulation.step(n)

                        steps_done += n
                        pbar.update(n)

                        global_step = (
                            i * steps_per_round + steps_done
                        )

                        if diagnostics_enabled:

                            diagnostics, state = (
                                self.collect_md_diagnostics(
                                    phase="heating",
                                    stage=i + 1,
                                    step=global_step,
                                    target_temp=temp,
                                    top_n=diag_cfg.get(
                                        "top_force_atoms", 10
                                    ),
                                )
                            )

                            warnings = self.evaluate_md_warnings(
                                diagnostics,
                                previous=previous_diagnostics,
                                cfg=diag_cfg,
                            )

                            # Record numerical measurements.
                            csv_record = {
                                key: diagnostics[key]
                                for key in diagnostic_columns
                            }

                            with open(
                                diagnostic_csv,
                                "a",
                                newline=""
                            ) as f:

                                writer = csv.DictWriter(
                                    f,
                                    fieldnames=diagnostic_columns
                                )

                                writer.writerow(csv_record)

                            diagnostic_history.append(diagnostics)

                            # Report warnings.
                            for warning in warnings:

                                log_function = (
                                    logger.error
                                    if warning["severity"] == "ERROR"
                                    else logger.warning
                                )

                                log_function(
                                    f"[Heating round {i+1} | "
                                    f"step {global_step}] "
                                    f"{warning['message']}"
                                )

                            if warnings:

                                for atom in diagnostics["top_force_atoms"]:

                                    logger.warning(
                                        f"  Atom {atom['index']} "
                                        f"{atom['atom']} "
                                        f"{atom['residue']}"
                                        f"{atom['resid']} "
                                        f"chain {atom['chain']}: "
                                        f"{atom['force']:.1f} kJ/mol/nm"
                                    )

                            # Reject invalid states.
                            if not diagnostics["finite_state"]:
                                raise RuntimeError(
                                    "Non-finite MD state detected "
                                    "during heating"
                                )

                            # Preserve the last valid state.
                            last_valid_state = state
                            last_valid_diagnostics = diagnostics
                            previous_diagnostics = diagnostics

                            temp_inst = diagnostics["temperature"]
                            pot_energy = diagnostics["potential_energy"]

                        else:

                            state = self.simulation.context.getState(
                                getEnergy=True
                            )

                            temp_inst = (
                                self.integrator.getTemperature()
                                .value_in_unit(kelvin)
                            )

                            pot_energy = (
                                state.getPotentialEnergy()
                                .value_in_unit(kilojoule / mole)
                            )

                        heating_data["step"].append(global_step)
                        heating_data["temperature"].append(temp_inst)
                        heating_data["potential_energy"].append(
                            pot_energy
                        )

                    except Exception as e:

                        logger.exception(
                            f"Heating failed in round {i+1} "
                            f"at approximately step {global_step}"
                        )

                        if diagnostics_enabled:

                            try:
                                self.save_md_failure_report(
                                    output_dir=diagnostic_dir,
                                    phase="heating",
                                    stage=i + 1,
                                    step=global_step,
                                    exception=e,
                                    last_valid_state=last_valid_state,
                                    last_valid_diagnostics=last_valid_diagnostics,
                                    diagnostic_history=diagnostic_history,
                                )

                            except Exception:
                                logger.exception(
                                    "Failed to write MD failure report"
                                )

                        raise                

                    steps_done += n
                    pbar.update(n)

                    # Force debugs in eahc stage
                    state = self.simulation.context.getState(getForces=True)
                    forces = state.getForces(asNumpy=True) / (kilojoule/mole/nanometer)
                    max_force = np.max(np.linalg.norm(forces, axis=1))
                    if max_force > 3000:
                        top5_idx = np.argsort(np.linalg.norm(forces, axis=1))[-5:]
                        logger.debug(f"High force detected: {max_force:.2f} kJ/mol/nm at step {steps_done}")
                        for idx in top5_idx:
                            atom = atoms_list[idx]
                            fval = np.linalg.norm(forces[idx])
                            logger.debug(f"Atom {atom.name} (res {atom.residue.name}, idx {idx}) force: {fval:.2f} kJ/mol/nm")
                    
                    # track diagnostics for plotting

                    state = self.simulation.context.getState(getEnergy=True)
                    temp_inst = self.integrator.getTemperature().value_in_unit(kelvin)
                    pot_energy = state.getPotentialEnergy().value_in_unit(kilojoule/mole)

                    heating_data["step"].append(steps_done + i * steps_per_round)
                    heating_data["temperature"].append(temp_inst)
                    heating_data["potential_energy"].append(pot_energy)


        # Remove heating restraint

        state = self.simulation.context.getState(getPositions=True)

        self.system.removeForce(restraint_index)
        self.simulation.context.reinitialize(preserveState=True)
        self.simulation.context.setVelocitiesToTemperature(target_temp * kelvin)

        logger.info("Heating stage complete")

        # -------------------------------
        # 2. EQUILIBRATION PHASE
        # -------------------------------

        equil_cfg = self.config.get("heat_and_equilibrate", {}).get("equilibration", {})
        ensemble = equil_cfg.get("ensemble", "NPT").upper()
        steps = equil_cfg.get("steps", 100000)
        equil_temp = equil_cfg.get("target_temp", target_temp)

        equil_restraints_cfg = equil_cfg.get("restraint_schedule", [5.0, 1.0, 0.5, 0.1, 0.0])
        equil_stages = len(equil_restraints_cfg)
        steps_per_stage = steps // equil_stages

        logger.info(f"Equilibration with {equil_stages} restraint stages")

        # Backbone atoms (reuse your earlier definition logic)
        backbone_atoms = [
            atom.index for atom in atoms_list
            if atom.residue.name in protein_resnames and atom.name in {"N","CA","C","O"}
        ]

        # Lipid headgroup atoms (POPC: P + N is the minimal choice.)
        # TODO: make this more betterer
        lipid_head_atoms = [
            atom.index for atom in atoms_list
            if atom.residue.name in {"POP"} and atom.name in {"P", "N"}
        ]
        
        logger.debug(f"Protein atoms in COM group: {n_prot}")
        logger.debug(f"Membrane atoms in COM group: {n_mem}")

        # -------------------------------
        # Relative restraint: protein vs membrane (Z)
        # -------------------------------

        initial_k = equil_restraints_cfg[0]

        equil_restraint_force, n_prot, n_mem = self.add_protein_membrane_z_restraint(initial_k)
        equil_restraint_index = self.system.addForce(equil_restraint_force)

        self.simulation.context.reinitialize(preserveState=True)
        self.simulation.context.setVelocitiesToTemperature(equil_temp * kelvin)

        logger.info(
            f"Equil restraint groups: {equil_restraint_force.getNumGroups()}, "
            f"bonds: {equil_restraint_force.getNumBonds()}"
        )

        # Reinitialize context
        self.simulation.context.reinitialize(preserveState=True)
        self.simulation.context.setVelocitiesToTemperature(equil_temp * kelvin)

        # Add barostat
        baro_cfg = equil_cfg.get("barostat", {})
        baro_type = baro_cfg.get("type", "MonteCarlo")
        frequency = baro_cfg.get("frequency", 25)
        pressure = equil_cfg.get("pressure", 1.0) * atmosphere

        has_barostat = any(
            isinstance(self.system.getForce(i), (MonteCarloBarostat, MonteCarloMembraneBarostat))
            for i in range(self.system.getNumForces())
        )

        if ensemble == "NPT" and not has_barostat:

            if baro_type.lower() == "anisotropic":
                logger.info("Using MonteCarloMembraneBarostat (anisotropic)")

                barostat = MonteCarloMembraneBarostat(
                    pressure,                      # lateral pressure (XY)
                    0.0 * bar * nanometer,                    # surface tension (0 = NPT)
                    equil_temp * kelvin,
                    MonteCarloMembraneBarostat.XYIsotropic,
                    MonteCarloMembraneBarostat.ZFree,
                    frequency
                )

            else:
                logger.info("Using isotropic MonteCarloBarostat")

                barostat = MonteCarloBarostat(
                    pressure,
                    equil_temp * kelvin,
                    frequency
                )

            self.system.addForce(barostat)
            self.simulation.context.reinitialize(preserveState=True)
            self.simulation.context.setVelocitiesToTemperature(equil_temp * kelvin)
            self.simulation.context.setVelocitiesToTemperature(equil_temp * kelvin)
            logger.info(f"Added MonteCarloBarostat: {pressure} atm, {equil_temp} K")

        self.integrator.setTemperature(equil_temp * kelvin)

        lipid_resnames = {"POP"}  # should match topology

        lipid_residues = [
            res for res in self.topology.residues()
            if res.name in lipid_resnames
        ]

        n_lipids = len(lipid_residues)

        if n_lipids == 0:
            logger.warning("No lipids detected - APL will be NaN")

        logger.debug(f"Detected {n_lipids} lipids")

        # Prepare DataFrame
        columns = ["step", "temperature", "potential_energy", "volume", "density",
                "lx", "ly", "lz", "apl", "anisotropy"]
        equil_df = pd.DataFrame(columns=columns)

        # Equilibration loop
        equil_step_chunk = (
            min(50, diagnostic_interval)
            if diagnostics_enabled
            else 10
        )

        steps_done = 0

        for stage_idx, k_val in enumerate(equil_restraints_cfg):

            previous_diagnostics = None

            logger.info(
                f"Equil stage {stage_idx+1}: "
                f"target={equil_temp:.1f} K, "
                f"k={k_val}, "
                f"dt={self.integrator.getStepSize().value_in_unit(femtoseconds):.3f} fs"
            )

            logger.info(f"Equil stage {stage_idx+1}/{equil_stages} with k = {k_val}")

            self.simulation.context.setParameter(
                K_PARAM,
                k_val * kilojoule/(mole*nanometer**2)
            )

            stage_steps = steps_per_stage
            steps_done_stage = 0

            with tqdm(total=stage_steps, desc=f"Equil stage {stage_idx+1}", unit="steps") as pbar:

                # while steps_done_stage < stage_steps:
                #     n = min(equil_step_chunk, stage_steps - steps_done_stage)
                #     self.simulation.step(n)

                #     steps_done_stage += n
                #     steps_done += n
                #     pbar.update(n)

                #     # -------------------------------
                #     # Diagnostics
                #     # -------------------------------
                #     state = self.simulation.context.getState(getEnergy=True, getPositions=True)

                #     kinetic_energy = state.getKineticEnergy()

                #     dof = 3 * self.system.getNumParticles() - self.system.getNumConstraints()
                #     dof -= 3
                #     kB = 0.00831446261815324

                #     temp_inst = (2 * kinetic_energy.value_in_unit(kilojoule/mole)) / (dof * kB)
                #     pot_energy = state.getPotentialEnergy().value_in_unit(kilojoule/mole)

                #     box = state.getPeriodicBoxVectors(asNumpy=True)

                #     lx = box[0][0].value_in_unit(nanometer)
                #     ly = box[1][1].value_in_unit(nanometer)
                #     lz = box[2][2].value_in_unit(nanometer)

                #     volume_nm3 = lx * ly * lz

                #     #APL

                #     if n_lipids > 0:
                #         apl = (lx * ly) / (n_lipids / 2.0)
                #     else:
                #         apl = float("nan")

                #     mass = sum([
                #         self.system.getParticleMass(i)
                #         for i in range(self.system.getNumParticles())
                #     ])

                #     mass_g = mass.value_in_unit(dalton) * 1.66054e-24
                #     volume_mL = volume_nm3 * 1e-21
                #     density = mass_g / volume_mL

                #     anisotropy = lz / ((lx + ly) / 2.0)

                #     equil_df.loc[len(equil_df)] = [
                #         steps_done, temp_inst, pot_energy, volume_nm3, density,
                #         lx, ly, lz, apl, anisotropy
                #     ]

                while steps_done_stage < stage_steps:

                    n = min(
                        equil_step_chunk,
                        stage_steps - steps_done_stage
                    )

                    attempted_step = steps_done + n

                    try:
                        self.simulation.step(n)

                        steps_done_stage += n
                        steps_done += n

                        pbar.update(n)

                        if diagnostics_enabled:

                            diagnostics, diagnostic_state = (
                                self.collect_md_diagnostics(
                                    phase="equilibration",
                                    stage=stage_idx + 1,
                                    step=steps_done,
                                    target_temp=equil_temp,
                                    top_n=diag_cfg.get(
                                        "top_force_atoms", 10
                                    ),
                                )
                            )

                            warnings = self.evaluate_md_warnings(
                                diagnostics,
                                previous=previous_diagnostics,
                                cfg=diag_cfg,
                            )

                            csv_record = {
                                key: diagnostics[key]
                                for key in diagnostic_columns
                            }

                            with open(
                                diagnostic_csv,
                                "a",
                                newline=""
                            ) as f:

                                writer = csv.DictWriter(
                                    f,
                                    fieldnames=diagnostic_columns
                                )

                                writer.writerow(csv_record)

                            diagnostic_history.append(diagnostics)

                            for warning in warnings:

                                log_function = (
                                    logger.error
                                    if warning["severity"] == "ERROR"
                                    else logger.warning
                                )

                                log_function(
                                    f"[Equil stage {stage_idx+1} | "
                                    f"step {steps_done}] "
                                    f"{warning['message']}"
                                )

                            if warnings:

                                for atom in diagnostics["top_force_atoms"]:

                                    logger.warning(
                                        f"  Atom {atom['index']} "
                                        f"{atom['atom']} "
                                        f"{atom['residue']}"
                                        f"{atom['resid']} "
                                        f"chain {atom['chain']}: "
                                        f"{atom['force']:.1f} kJ/mol/nm"
                                    )

                            if not diagnostics["finite_state"]:
                                raise RuntimeError(
                                    "Non-finite MD state detected "
                                    "during equilibration"
                                )

                            last_valid_state = diagnostic_state
                            last_valid_diagnostics = diagnostics
                            previous_diagnostics = diagnostics

                            temp_inst = diagnostics["temperature"]
                            pot_energy = diagnostics["potential_energy"]

                            lx = diagnostics["lx"]
                            ly = diagnostics["ly"]
                            lz = diagnostics["lz"]

                            volume_nm3 = diagnostics["volume"]

                        else:

                            state = self.simulation.context.getState(
                                getEnergy=True,
                                getPositions=True
                            )

                            kinetic_energy = (
                                state.getKineticEnergy()
                                .value_in_unit(kilojoule / mole)
                            )

                            dof = (
                                3 * self.system.getNumParticles()
                                - self.system.getNumConstraints()
                                - 3
                            )

                            kB = 0.00831446261815324

                            temp_inst = (
                                2 * kinetic_energy / (dof * kB)
                            )

                            pot_energy = (
                                state.getPotentialEnergy()
                                .value_in_unit(kilojoule / mole)
                            )

                            box = state.getPeriodicBoxVectors(
                                asNumpy=True
                            )

                            lx = box[0][0].value_in_unit(nanometer)
                            ly = box[1][1].value_in_unit(nanometer)
                            lz = box[2][2].value_in_unit(nanometer)

                            volume_nm3 = lx * ly * lz

                        # Existing APL calculation.
                        if n_lipids > 0:
                            apl = (
                                lx * ly
                            ) / (n_lipids / 2.0)
                        else:
                            apl = float("nan")

                        # Existing density calculation.
                        mass = builtins.sum(
                            self.system.getParticleMass(i)
                            for i in range(self.system.getNumParticles())
                        )

                        mass_g = (
                            mass.value_in_unit(dalton)
                            * 1.66054e-24
                        )

                        volume_mL = volume_nm3 * 1e-21

                        density = mass_g / volume_mL

                        anisotropy = (
                            lz / ((lx + ly) / 2.0)
                        )

                        equil_df.loc[len(equil_df)] = [
                            steps_done,
                            temp_inst,
                            pot_energy,
                            volume_nm3,
                            density,
                            lx,
                            ly,
                            lz,
                            apl,
                            anisotropy,
                        ]

                    except Exception as e:

                        logger.exception(
                            f"Equilibration failed in stage "
                            f"{stage_idx+1} at approximately "
                            f"step {attempted_step}"
                        )

                        if diagnostics_enabled:

                            try:
                                self.save_md_failure_report(
                                    output_dir=diagnostic_dir,
                                    phase="equilibration",
                                    stage=stage_idx + 1,
                                    step=attempted_step,
                                    exception=e,
                                    last_valid_state=last_valid_state,
                                    last_valid_diagnostics=last_valid_diagnostics,
                                    diagnostic_history=diagnostic_history,
                                )

                            except Exception:
                                logger.exception(
                                    "Failed to write MD failure report"
                                )

                        raise

        # Diagnostics
        state = self.simulation.context.getState(getEnergy=True, getPositions=True)
        box_vectors = state.getPeriodicBoxVectors(asNumpy=True)
        volume_nm3 = (box_vectors[0][0] * box_vectors[1][1] * box_vectors[2][2]).value_in_unit(nanometer**3)
        mass = sum([self.system.getParticleMass(i) for i in range(self.system.getNumParticles())])
        mass_g = mass.value_in_unit(dalton) * 1.66054e-24
        volume_mL = volume_nm3 * 1e-21
        density = mass_g / volume_mL

        # Remove equilibration restraints
        self.system.removeForce(equil_restraint_index)
        self.simulation.context.reinitialize(preserveState=True)
        logger.info("Equilibration restraints removed")

        logger.info(f"Equilibration stage complete. Box volume: {volume_nm3:.3f} nm³, density: {density:.3f} g/mL")
        
        if abs(density - 1.0) > 0.1:
            logger.warning("Density deviates from expected ~1.0 g/mL. Check for bubbles or equilibration issues.")

        # Save plots

        output_dir = (
            self.config.get("heat_and_equilibrate", {}).get("output_dir")
        )

        # -------------------------------
        # Save diagnostic plots
        # -------------------------------
        output_dir = self.config.get("heat_and_equilibrate", {}).get("output_dir")
        plot_dir = os.path.join(output_dir, "heat_equil_diagnostic_plots")
        os.makedirs(plot_dir, exist_ok=True)
        logger.info(f"Saving heat/equil diagnostic plots to: {plot_dir}")

        plots = [
            # Heating
            {"x": heating_data["step"], "y": heating_data["temperature"], "ylabel": "Temperature (K)", "title": "Heating Temperature", "file": "heating_temperature.png"},
            {"x": heating_data["step"], "y": heating_data["potential_energy"], "ylabel": "Potential Energy (kJ/mol)", "title": "Heating Energy", "file": "heating_energy.png"},
            # Equilibration
            {"x": equil_df["step"], "y": equil_df["temperature"], "ylabel": "Temperature (K)", "title": "Equilibration Temperature", "file": "equil_temperature.png"},
            {"x": equil_df["step"], "y": equil_df["potential_energy"], "ylabel": "Potential Energy (kJ/mol)", "title": "Equilibration Energy", "file": "equil_energy.png"},
            {"x": equil_df["step"], "y": equil_df["density"], "ylabel": "Density (g/mL)", "title": "Equilibration Density", "file": "equil_density.png"},
            {"x": equil_df["step"], "y": equil_df["volume"], "ylabel": "Volume (nm³)", "title": "Equilibration Volume", "file": "equil_volume.png"},
            {"x": equil_df["step"], "y": {"Lx": equil_df["lx"], "Ly": equil_df["ly"], "Lz": equil_df["lz"]}, "ylabel": "Box length (nm)", "title": "Box Dimensions", "file": "equil_box_dimensions.png", "labels": True},
            {"x": equil_df["step"], "y": equil_df["apl"], "ylabel": "Area per lipid (nm²)", "title": "Area per Lipid (APL)", "file": "equil_apl.png"},
            {"x": equil_df["step"], "y": equil_df["anisotropy"], "ylabel": "Z / XY ratio", "title": "Box Anisotropy", "file": "equil_anisotropy.png"},
        ]

        # save plots
        for p in plots:
            save_plot(
                x=p["x"],
                y=p["y"],
                xlabel="Step",
                ylabel=p["ylabel"],
                title=p["title"],
                filepath=os.path.join(plot_dir, p["file"]),
                labels=p.get("labels", False),
            )
        
        # output equilibrated pdb
        
        equilibrated_pdb_path = os.path.join(output_dir, "equilibrated_system.pdb")

        # Write raw coordinates
        raw_pdb = os.path.join(output_dir, "_temp_raw.pdb")
        state = self.simulation.context.getState(getPositions=True, enforcePeriodicBox=False)

        # save box vectors as json for later use 

        box = state.getPeriodicBoxVectors()

        box_data = {
            "box_vectors": [
                [
                    box[0][0].value_in_unit(nanometer),
                    box[0][1].value_in_unit(nanometer),
                    box[0][2].value_in_unit(nanometer),
                ],
                [
                    box[1][0].value_in_unit(nanometer),
                    box[1][1].value_in_unit(nanometer),
                    box[1][2].value_in_unit(nanometer),
                ],
                [
                    box[2][0].value_in_unit(nanometer),
                    box[2][1].value_in_unit(nanometer),
                    box[2][2].value_in_unit(nanometer),
                ],
            ]
        }

        with open(
            equilibrated_pdb_path.replace(
                ".pdb",
                "_box.json"
            ),
            "w"
        ) as f:
            json.dump(box_data, f, indent=2)

        with open(raw_pdb, "w") as f:
            PDBFile.writeFile(self.topology, state.getPositions(), f)

        # Load with correct bonding
        with open(equilibrated_pdb_path, "w") as f:
            PDBFile.writeFile(self.topology, state.getPositions(), f)

        os.remove(raw_pdb)

        logger.info(f"Equilibrated PDB written: {equilibrated_pdb_path}")
    
    def reimage_trajectory(self, traj_path, top_path, output_path):

        logger.info(f"Re-imaging trajectory: {traj_path}")

        u = mda.Universe(top_path, traj_path)

        membrane = u.select_atoms("resname POP")
        protein = u.select_atoms("protein")

        if len(membrane) > 0:
            anchor = membrane
            logger.info("Centering on membrane")
        else:
            anchor = protein
            logger.warning("No membrane found, centering on protein")

        transformations = [
            unwrap(u.atoms),  
            center_in_box(anchor, wrap=False),
            wrap(u.atoms)
        ]

        u.trajectory.add_transformations(*transformations)

        with mda.Writer(output_path, n_atoms=u.atoms.n_atoms) as W:
            for ts in u.trajectory:
                W.write(u.atoms)

        logger.info(f"Saved wrapped trajectory: {output_path}")

    def get_production_backbone_atoms(self, restraint_cfg):
        """
        Return atom indices selected for production backbone restraints.
        """
        atom_names = set(
            restraint_cfg.get(
                "atom_names",
                ["N", "CA", "C", "O"]
            )
        )

        configured_chains = restraint_cfg.get("chains", [])
        selected_chains = set(configured_chains) if configured_chains else None

        backbone_atoms = []

        for atom in self.topology.atoms():
            is_protein = atom.residue.name in protein_resnames
            is_backbone = atom.name in atom_names
            chain_is_selected = (
                selected_chains is None
                or atom.residue.chain.id in selected_chains
            )

            if is_protein and is_backbone and chain_is_selected:
                backbone_atoms.append(atom.index)

        if not backbone_atoms:
            raise ValueError(
                "Production backbone restraints were enabled, but no matching "
                "protein backbone atoms were found. Check chains and atom_names."
            )

        logger.info(
            f"Selected {len(backbone_atoms)} backbone atoms for "
            f"production restraints"
        )

        if selected_chains is not None:
            logger.info(
                "Restrained protein chains: "
                + ", ".join(sorted(selected_chains))
            )

        logger.info(
            "Restrained atom names: "
            + ", ".join(sorted(atom_names))
        )

        return backbone_atoms

    def save_production_restraint_reference(
        self,
        filepath,
        backbone_atoms,
        positions
    ):
        """
        Save production-restraint reference coordinates in nanometers.
        """
        reference_data = {
            "units": "nanometer",
            "particle_indices": backbone_atoms,
            "positions": [
                [
                    positions[idx].x,
                    positions[idx].y,
                    positions[idx].z,
                ]
                for idx in backbone_atoms
            ],
        }

        with open(filepath, "w") as f:
            json.dump(reference_data, f, indent=2)

        logger.info(
            f"Saved production restraint reference coordinates: {filepath}"
        )

    def load_production_restraint_reference(
        self,
        filepath,
        expected_backbone_atoms
    ):
        """
        Load and validate persisted production-restraint coordinates.
        """
        with open(filepath) as f:
            reference_data = json.load(f)

        stored_indices = reference_data["particle_indices"]

        if stored_indices != expected_backbone_atoms:
            raise ValueError(
                "Stored production restraint atom indices do not match the "
                "current topology. Refusing to use incompatible restraint "
                "reference coordinates."
            )

        reference_positions = {
            atom_idx: coordinates
            for atom_idx, coordinates in zip(
                stored_indices,
                reference_data["positions"]
            )
        }

        logger.info(
            f"Loaded production restraint reference coordinates: {filepath}"
        )

        return reference_positions

    def add_production_backbone_restraint(
        self,
        backbone_atoms,
        reference_positions,
        initial_k
    ):
        """
        Add harmonic positional restraints to selected protein backbone atoms.

        Energy:
            U = k * periodicdistance(x, y, z, x0, y0, z0)^2
        """
        force = CustomExternalForce(
            f"{PRODUCTION_BACKBONE_K_PARAM} * "
            "periodicdistance(x, y, z, x0, y0, z0)^2"
        )

        force.addGlobalParameter(
            PRODUCTION_BACKBONE_K_PARAM,
            initial_k * kilojoule / (mole * nanometer**2)
        )

        force.addPerParticleParameter("x0")
        force.addPerParticleParameter("y0")
        force.addPerParticleParameter("z0")

        for atom_idx in backbone_atoms:
            x0, y0, z0 = reference_positions[atom_idx]
            force.addParticle(atom_idx, [x0, y0, z0])

        force_index = self.system.addForce(force)

        logger.info(
            f"Added production backbone restraint to "
            f"{len(backbone_atoms)} atoms with initial k={initial_k} "
            "kJ mol^-1 nm^-2"
        )

        return force_index

    def prepare_production_restraint_schedule(
        self,
        restraint_cfg,
        steps_per_ns
    ):
        """
        Convert a duration-based YAML schedule into cumulative step boundaries.
        """
        raw_schedule = restraint_cfg.get("schedule", [])
        final_k = float(restraint_cfg.get("final_k", 0.0))

        if not raw_schedule:
            raise ValueError(
                "Production backbone restraints are enabled, but no schedule "
                "was provided."
            )

        schedule = []
        cumulative_steps = 0

        for stage_idx, stage in enumerate(raw_schedule, start=1):
            duration_ns = float(stage["duration_ns"])
            k_value = float(stage["k"])

            if duration_ns <= 0:
                raise ValueError(
                    f"Backbone restraint stage {stage_idx} has a non-positive "
                    f"duration_ns: {duration_ns}"
                )

            if k_value < 0:
                raise ValueError(
                    f"Backbone restraint stage {stage_idx} has a negative "
                    f"force constant: {k_value}"
                )

            duration_steps = int(round(duration_ns * steps_per_ns))

            if duration_steps < 1:
                raise ValueError(
                    f"Backbone restraint stage {stage_idx} is shorter than "
                    "one integration step."
                )

            cumulative_steps += duration_steps

            schedule.append(
                {
                    "stage": stage_idx,
                    "end_step": cumulative_steps,
                    "duration_ns": duration_ns,
                    "k": k_value,
                }
            )

        logger.info("Production backbone restraint schedule:")

        stage_start_step = 0
        for stage in schedule:
            logger.info(
                f"  stage {stage['stage']}: "
                f"steps {stage_start_step}-{stage['end_step']} | "
                f"duration={stage['duration_ns']} ns | "
                f"k={stage['k']} kJ mol^-1 nm^-2"
            )
            stage_start_step = stage["end_step"]

        logger.info(
            f"  after step {cumulative_steps}: "
            f"k={final_k} kJ mol^-1 nm^-2"
        )

        return schedule, final_k

    def get_production_restraint_state(
        self,
        production_step,
        schedule,
        final_k
    ):
        """
        Return the active k and the next schedule boundary.

        production_step is the number of completed production integration steps.
        """
        for stage in schedule:
            if production_step < stage["end_step"]:
                return stage["k"], stage["end_step"], stage["stage"]

        return final_k, None, None

    @register_task("production", category='Molecular dynamics', description="Run production NPT simulation.")
    def production(self):

        def find_latest_checkpoint(output_dir):
            pattern = re.compile(r"restart_(\d+)\.chk")
            checkpoints = []

            for fname in os.listdir(output_dir):
                match = pattern.match(fname)
                if match:
                    seg = int(match.group(1))
                    checkpoints.append((seg, os.path.join(output_dir, fname)))

            if not checkpoints:
                return None, None

            checkpoints.sort(key=lambda x: x[0])
            return checkpoints[-1]  # (segment_number, filepath)

        if self.simulation is None or self.integrator is None:
            logger.warning("Simulation not initialised - running setup_simulation()")
            self.setup_simulation()

        # Setup from yaml

        cfg = self.config["production"]
        ns = cfg.get("length_ns", 1)
        ensemble = cfg.get("ensemble", "NPT").upper()
        target_temp = cfg.get("target_temp", self.integrator.getTemperature().value_in_unit(kelvin))
        pressure = cfg.get("pressure", 1.0)
        # timestep = self.integrator.getStepSize()
        # timestep_ns = timestep.value_in_unit(picoseconds) / 1000.0
        # steps_per_ns = int(1.0 / timestep_ns)
        # total_steps = int(ns * steps_per_ns)

        timestep = self.integrator.getStepSize()
        timestep_ns = timestep.value_in_unit(picoseconds) / 1000.0
        steps_per_ns = int(1.0 / timestep_ns)
        total_steps = int(ns * steps_per_ns)

        # Production timing diagnostics.
        # All variables used here have now been defined.
        logger.info(
            f"Production timestep: "
            f"{timestep.value_in_unit(femtoseconds):.3f} fs"
        )
        logger.info(f"Steps per ns: {steps_per_ns:,}")
        logger.info(
            f"Requested production length: {ns:.3f} ns "
            f"({total_steps:,} integration steps)"
        )

        # Output control
        split_ns = cfg.get("output_split_ns", ns)
        split_steps = int(split_ns * steps_per_ns)
        n_segments = int(np.ceil(ns / split_ns))
        output_freq = cfg.get("output_frequency", 1000)

        output_trajectory_base = cfg.get("output_trajectory", "output.dcd")
        output_log_base = cfg.get("output_logfile", "output.log")
        output_dir = os.path.dirname(output_trajectory_base)
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir)

        # Thresholds for event triggers
        max_temp_dev = 100        # K deviation from target
        max_density_dev = 0.5     # g/mL deviation

        # Get current state
        state = self.simulation.context.getState(getPositions=True, getVelocities=True)
        positions = state.getPositions()
        velocities = state.getVelocities()
        box_vectors = state.getPeriodicBoxVectors()

        latest_seg, latest_chk = find_latest_checkpoint(output_dir)

        # ---------------------------------------------------------
        # Production backbone restraints
        # ---------------------------------------------------------
        backbone_restraint_cfg = cfg.get("backbone_restraints", {})
        backbone_restraints_enabled = backbone_restraint_cfg.get(
            "enabled",
            False
        )

        production_restraint_schedule = None
        production_restraint_final_k = 0.0
        backbone_restraint_force_index = None

        if backbone_restraints_enabled:
            backbone_atoms = self.get_production_backbone_atoms(
                backbone_restraint_cfg
            )

            production_restraint_schedule, production_restraint_final_k = (
                self.prepare_production_restraint_schedule(
                    backbone_restraint_cfg,
                    steps_per_ns
                )
            )

            reference_file = os.path.join(
                output_dir,
                PRODUCTION_BACKBONE_REFERENCE_FILE
            )

            if latest_chk is not None:
                if not os.path.exists(reference_file):
                    raise FileNotFoundError(
                        f"Found production checkpoint {latest_chk}, but the "
                        f"restraint reference file is missing: {reference_file}. "
                        "The original restraint centres cannot be reconstructed "
                        "safely."
                    )

                reference_positions = (
                    self.load_production_restraint_reference(
                        reference_file,
                        backbone_atoms
                    )
                )

            else:
                # For a fresh run, use the equilibrated production-start positions.
                reference_positions = {
                    atom_idx: [
                        positions[atom_idx].x,
                        positions[atom_idx].y,
                        positions[atom_idx].z,
                    ]
                    for atom_idx in backbone_atoms
                }

                self.save_production_restraint_reference(
                    reference_file,
                    backbone_atoms,
                    positions
                )

            initial_k, _, _ = self.get_production_restraint_state(
                production_step=0,
                schedule=production_restraint_schedule,
                final_k=production_restraint_final_k
            )

            backbone_restraint_force_index = (
                self.add_production_backbone_restraint(
                    backbone_atoms=backbone_atoms,
                    reference_positions=reference_positions,
                    initial_k=initial_k
                )
            )

            # The System changed, so recreate the Context while preserving state.
            self.simulation.context.reinitialize(preserveState=True)

        # Update context for a fresh run.
        if latest_chk is None:
            self.simulation.context.setPositions(positions)
            self.simulation.context.setVelocities(velocities)
            self.simulation.context.setPeriodicBoxVectors(*box_vectors)
            self.simulation.currentStep = 0

        # Attach barostat if NPT
        # Check for any existing barostat (both types!)
        has_barostat = any(
            isinstance(self.system.getForce(i), (MonteCarloBarostat, MonteCarloMembraneBarostat))
            for i in range(self.system.getNumForces())
        )

        if ensemble == "NPT" and not has_barostat:

            logger.info("Using MonteCarloMembraneBarostat (production)")

            barostat = MonteCarloMembraneBarostat(
                pressure * atmosphere,                      # lateral pressure (XY)
                0.0 * bar * nanometer,                      # surface tension
                target_temp * kelvin,
                MonteCarloMembraneBarostat.XYIsotropic,
                MonteCarloMembraneBarostat.ZFree,
                25
            )

            self.system.addForce(barostat)

            self.simulation.context.reinitialize(preserveState=True)

            state = self.simulation.context.getState(getPositions=True, getVelocities=True)
            self.simulation.context.setPositions(state.getPositions())
            self.simulation.context.setVelocities(state.getVelocities())
            self.simulation.context.setPeriodicBoxVectors(*state.getPeriodicBoxVectors())

            logger.info(f"Added MonteCarloMembraneBarostat: {pressure} atm, {target_temp} K")

        # Check for checkpoint file.

        start_segment = 1

        if latest_chk is not None:
            logger.info(
                f"Found checkpoint: {latest_chk} "
                f"(segment {latest_seg})"
            )

            try:
                self.simulation.loadCheckpoint(latest_chk)
                start_segment = latest_seg + 1

                logger.info(
                    f"Resuming at simulation step "
                    f"{self.simulation.currentStep:,}"
                )

                if backbone_restraints_enabled:
                    restart_k, _, restart_stage = (
                        self.get_production_restraint_state(
                            production_step=self.simulation.currentStep,
                            schedule=production_restraint_schedule,
                            final_k=production_restraint_final_k
                        )
                    )

                    self.simulation.context.setParameter(
                        PRODUCTION_BACKBONE_K_PARAM,
                        restart_k
                        * kilojoule
                        / (mole * nanometer**2)
                    )

            except Exception as e:
                logger.warning(f"Failed to load checkpoint: {e}")
                logger.warning("Starting from scratch instead")
                start_segment = 1
                self.simulation.currentStep = 0
        else:
            logger.info("No checkpoint found - starting fresh simulation")

        # ---------------------------------------------------------
        # Report actual production progress after checkpoint handling.
        # ---------------------------------------------------------

        completed_steps = self.simulation.currentStep
        completed_ns = completed_steps / steps_per_ns

        remaining_steps = max(
            0,
            total_steps - completed_steps
        )
        remaining_ns = remaining_steps / steps_per_ns

        logger.info(
            f"Production starting point: "
            f"{completed_steps:,}/{total_steps:,} steps "
            f"({completed_ns:.3f}/{ns:.3f} ns)"
        )
        logger.info(
            f"Remaining production: "
            f"{remaining_steps:,} steps "
            f"({remaining_ns:.3f} ns)"
        )

        if completed_steps > total_steps:
            logger.warning(
                f"Checkpoint is already beyond the requested production "
                f"length: checkpoint={completed_ns:.3f} ns, "
                f"requested={ns:.3f} ns"
            )

        # set how often to output data to log
        log_multiplier = 1
        energy_log_freq = output_freq * log_multiplier

        logger.info(f"Running PROD simulation for {ns} ns ({total_steps} steps)")
        logger.info(f"Split traj every {split_ns} ns ({n_segments} segments).")
        logger.info(f"Writing frames every {output_freq} steps.")

        # Rolling diagnostic averages to check simulation is running smoothly

        seg = start_segment

        while self.simulation.currentStep < total_steps:
            seg_start_step = self.simulation.currentStep
            seg_end_step = min(seg_start_step + split_steps, total_steps)
            seg_steps = seg_end_step - seg_start_step

            traj_file = os.path.join(
                output_dir,
                f"trajectory_{seg:03d}.dcd"
            )
            log_file = os.path.join(
                output_dir,
                f"log_{seg:03d}.txt"
            )
            chk_file = os.path.join(
                output_dir,
                f"restart_{seg:03d}.chk"
            )

            self.simulation.reporters.clear()
            self.simulation.reporters.append(
                DCDReporter(
                    traj_file,
                    output_freq,
                    enforcePeriodicBox=False
                )
            )
            self.simulation.reporters.append(
                StateDataReporter(
                    log_file,
                    energy_log_freq,
                    step=True,
                    temperature=True,
                    potentialEnergy=True,
                    totalEnergy=True,
                    density=True,
                    progress=True,
                    remainingTime=True,
                    speed=True,
                    totalSteps=seg_steps,
                    separator="\t"
                )
            )

            logger.info(
                f"Segment {seg}: starting at global step "
                f"{seg_start_step:,}, running {seg_steps:,} steps"
            )

            steps_completed_in_segment = 0

            with tqdm(
                total=seg_steps,
                desc=f"Production seg {seg}",
                unit="steps"
            ) as pbar:

                diagnostic_freq = energy_log_freq
                active_restraint_k = None
                active_restraint_stage = None

                while steps_completed_in_segment < seg_steps:
                    remaining_segment_steps = (
                        seg_steps - steps_completed_in_segment
                    )
                    n = min(output_freq, remaining_segment_steps)

                    if backbone_restraints_enabled:
                        production_step = self.simulation.currentStep

                        restraint_k, next_boundary_step, restraint_stage = (
                            self.get_production_restraint_state(
                                production_step=production_step,
                                schedule=production_restraint_schedule,
                                final_k=production_restraint_final_k
                            )
                        )

                        if (
                            restraint_k != active_restraint_k
                            or restraint_stage != active_restraint_stage
                        ):
                            self.simulation.context.setParameter(
                                PRODUCTION_BACKBONE_K_PARAM,
                                restraint_k
                                * kilojoule
                                / (mole * nanometer**2)
                            )

                            active_restraint_k = restraint_k
                            active_restraint_stage = restraint_stage

                        if next_boundary_step is not None:
                            steps_to_boundary = (
                                next_boundary_step - production_step
                            )

                            if steps_to_boundary > 0:
                                n = min(n, steps_to_boundary)

                    self.simulation.step(n)

                    # Update exactly once.
                    steps_completed_in_segment += n
                    pbar.update(n)

                    if (
                        steps_completed_in_segment % diagnostic_freq == 0
                        or steps_completed_in_segment == seg_steps
                    ):
                        state = self.simulation.context.getState(
                            getEnergy=True
                        )

                        # Potential energy check
                        potential_energy = (
                            state.getPotentialEnergy()
                            .value_in_unit(kilojoule / mole)
                        )

                        if potential_energy > 1e6:
                            logger.warning(
                                f"High potential energy detected: "
                                f"{potential_energy:.1f} kJ/mol at global step "
                                f"{self.simulation.currentStep:,}"
                            )

                        # Temperature
                        kinetic_energy = (
                            state.getKineticEnergy()
                            .value_in_unit(kilojoule / mole)
                        )

                        dof = (
                            3 * self.system.getNumParticles()
                            - self.system.getNumConstraints()
                            - 3
                        )

                        kB = 0.00831446261815324

                        temp_inst = (
                            2 * kinetic_energy
                            / (dof * kB)
                        )

                        # Density
                        box_vectors = state.getPeriodicBoxVectors()

                        lx = box_vectors[0][0].value_in_unit(nanometer)
                        ly = box_vectors[1][1].value_in_unit(nanometer)
                        lz = box_vectors[2][2].value_in_unit(nanometer)

                        volume = lx * ly * lz

                        mass = sum([
                            self.system.getParticleMass(i)
                            for i in range(self.system.getNumParticles())
                        ])

                        mass_g = (
                            mass.value_in_unit(dalton)
                            * 1.66054e-24
                        )
                        density = mass_g / (volume * 1e-21)

                        if abs(temp_inst - target_temp) > max_temp_dev:
                            logger.warning(
                                f"Temperature deviation: "
                                f"{temp_inst:.1f} K "
                                f"(target={target_temp} K)"
                            )

                        if abs(density - 1.0) > max_density_dev:
                            logger.warning(
                                f"Density deviation: "
                                f"{density:.2f} g/mL"
                            )

            segment_end_step = self.simulation.currentStep
            segment_actual_steps = segment_end_step - seg_start_step
            segment_actual_ns = segment_actual_steps / steps_per_ns
            cumulative_ns = segment_end_step / steps_per_ns

            logger.info(
                f"Segment {seg} complete: "
                f"{segment_actual_steps:,} integration steps "
                f"({segment_actual_ns:.3f} ns); "
                f"cumulative production={cumulative_ns:.3f} ns"
            )

            if segment_actual_steps != seg_steps:
                raise RuntimeError(
                    f"Segment {seg} executed an unexpected number of steps: "
                    f"expected {seg_steps:,}, "
                    f"executed {segment_actual_steps:,}"
                )

            # self.simulation.saveCheckpoint(chk_file)

            self.simulation.saveCheckpoint(chk_file)
            logger.info(
                f"Checkpoint saved at global step "
                f"{self.simulation.currentStep:,}: {chk_file}"
            )

            seg += 1        

        # ---------------------------------------------------------
        # Verify the actual completed production duration.
        # ---------------------------------------------------------

        actual_steps = self.simulation.currentStep
        actual_ns = actual_steps / steps_per_ns

        logger.info(
            f"Production loop finished at global step "
            f"{actual_steps:,}, equivalent to {actual_ns:.3f} ns"
        )

        if actual_steps != total_steps:
            raise RuntimeError(
                f"Production ended at an unexpected step count: "
                f"completed {actual_steps:,} steps "
                f"({actual_ns:.3f} ns), but requested "
                f"{total_steps:,} steps ({ns:.3f} ns)."
            )

        logger.info(
            f"Verified requested production duration: "
            f"{actual_ns:.3f} ns"
        )

        # Save final checkpoint
        final_chk = os.path.join(output_dir, "restart_final.chk")
        self.simulation.saveCheckpoint(final_chk)
        logger.info(f"Final checkpoint saved: {final_chk}")

        # -------------------------------
        # Save provenance / metadata
        # -------------------------------
        prov_file = os.path.join(output_dir, "provenance.json")
        metadata = {
            "ensemble": ensemble,
            "temperature": target_temp,
            "pressure": pressure,
            "length_ns": ns,
            "timestep_fs": timestep.value_in_unit(femtoseconds),
            "split_ns": split_ns,
            "output_frequency": output_freq,
            "software": {
                "python_version": platform.python_version(),
                "openmm_version": sys.modules['openmm'].__version__,
                "platform": platform.platform()
            },
            "system": {
                "num_particles": self.system.getNumParticles()
            },
            "backbone_restraints": {
            "enabled": backbone_restraints_enabled,
            "configuration": (
                backbone_restraint_cfg
                if backbone_restraints_enabled
                else None
            ),
            "reference_file": (
                PRODUCTION_BACKBONE_REFERENCE_FILE
                if backbone_restraints_enabled
                else None
            ),
        },
        }
        with open(prov_file, "w") as f:
            json.dump(metadata, f, indent=2)
        logger.info(f"Simulation metadata saved: {prov_file}")

        logger.info("Production simulation complete.")