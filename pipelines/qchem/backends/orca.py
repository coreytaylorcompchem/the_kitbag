import threading
import time
import re
import sys
from pathlib import Path
import json
import subprocess
import numpy as np
from pipeline.logger import setup_logger

logger = setup_logger(__name__, debug_mode=False, simple_format=True)

# Core OPI imports
from opi.core import Calculator
from opi.input.structures.structure import Structure
from opi.input.simple_keywords import Task, Dft
from opi.input.blocks.block_scf import BlockScf, DIIS, Shift
from opi.input.blocks.block_cpcm import BlockCpcm


class OrcaBackend:
    def __init__(self, global_config=None):
        self.global_config = global_config or {}

        self.working_dir = Path(
            self.global_config.get("output", {}).get("directory", ".")
        )

        # -------------------------------------------------------------
        # ORCA installation
        # -------------------------------------------------------------
        orca_config = self.global_config.get("orca", {})

        orca_executable = orca_config.get("executable")
        mpi_path = orca_config.get("mpi_path")

        if not orca_executable:
            raise ValueError(
                "ORCA executable is not configured. Add, for example:\n\n"
                "orca:\n"
                "  executable: /path/to/orca_6_1_1/orca"
            )

        self.orca_executable = (
            Path(orca_executable)
            .expanduser()
            .resolve()
        )

        if not self.orca_executable.is_file():
            raise FileNotFoundError(
                f"ORCA executable not found: {self.orca_executable}"
            )

        # Utilities such as orca_2mkl should belong to the same ORCA install.
        self.orca_directory = self.orca_executable.parent

        self.orca_2mkl = self.orca_directory / "orca_2mkl"

        if not self.orca_2mkl.is_file():
            raise FileNotFoundError(
                f"ORCA wavefunction converter not found: {self.orca_2mkl}"
            )

        # -------------------------------------------------------------
        # OpenMPI installation
        # -------------------------------------------------------------
        self.mpi_path = None

        if mpi_path:
            self.mpi_path = (
                Path(mpi_path)
                .expanduser()
                .resolve()
            )

            if not self.mpi_path.exists():
                raise FileNotFoundError(
                    f"OpenMPI path not found: {self.mpi_path}"
                )

    def _export_molden(self, calc):
        """
        Export the final ORCA wavefunction from GBW to Molden format
        using ORCA's orca_2mkl utility.
        """
        working_dir = Path(calc.working_dir)
        basename = calc.basename

        gbw_path = working_dir / f"{basename}.gbw"

        if not gbw_path.is_file():
            raise FileNotFoundError(
                f"Cannot export Molden wavefunction because GBW file "
                f"does not exist: {gbw_path}"
            )

        command = [
            str(self.orca_2mkl),
            basename,
            "-molden",
        ]

        logger.debug(
            f"Exporting ORCA wavefunction to Molden format: "
            f"{' '.join(command)}"
        )

        result = subprocess.run(
            command,
            cwd=str(working_dir),
            capture_output=True,
            text=True,
        )

        if result.returncode != 0:
            raise RuntimeError(
                "orca_2mkl failed while exporting the Molden "
                "wavefunction.\n"
                f"Command: {' '.join(command)}\n"
                f"stdout:\n{result.stdout}\n"
                f"stderr:\n{result.stderr}"
            )

        molden_path = (
            working_dir / f"{basename}.molden.input"
        )

        if not molden_path.is_file():
            raise FileNotFoundError(
                "orca_2mkl completed successfully but the expected "
                f"Molden file was not created: {molden_path}"
            )

        logger.info(
            f"Exported Molden-formatted wavefunction: {molden_path}"
        )

        return molden_path

    @staticmethod
    def _first_scalar(value):
        """
        Return the first numeric scalar found in nested JSON data.
        """
        if isinstance(value, (int, float)):
            return float(value)

        if isinstance(value, list):
            for item in value:
                scalar = OrcaBackend._first_scalar(item)

                if scalar is not None:
                    return scalar

        if isinstance(value, dict):
            for item in value.values():
                scalar = OrcaBackend._first_scalar(item)

                if scalar is not None:
                    return scalar

        return None


    def _extract_energy_from_geometry(self, geometry_record):
        """
        Extract an electronic energy from one OPI geometry record.

        Returns None if that record contains no recognizable energy.
        """
        dft_energy = geometry_record.get("DFT_Energy")

        if isinstance(dft_energy, dict):
            for key in (
                "finalEn",
                "finalEnergy",
                "totalEnergy",
            ):
                if key in dft_energy:
                    value = self._first_scalar(dft_energy[key])

                    if value is not None:
                        return value

        energy_block = geometry_record.get("Energy")

        if energy_block is not None:
            # Prefer the explicitly named total-energy entry.
            if isinstance(energy_block, list):
                for entry in energy_block:
                    if isinstance(entry, dict):
                        for key in (
                            "totalEnergy",
                            "finalEn",
                            "finalEnergy",
                        ):
                            if key in entry:
                                value = self._first_scalar(entry[key])

                                if value is not None:
                                    return value

            elif isinstance(energy_block, dict):
                for key in (
                    "totalEnergy",
                    "finalEn",
                    "finalEnergy",
                ):
                    if key in energy_block:
                        value = self._first_scalar(
                            energy_block[key]
                        )

                        if value is not None:
                            return value

        return None


    def _extract_final_energy(self, geometries):
        """
        Search optimization records from newest to oldest and return
        the last available electronic energy.
        """
        for index in range(len(geometries) - 1, -1, -1):
            energy = self._extract_energy_from_geometry(
                geometries[index]
            )

            if energy is not None:
                logger.debug(
                    "Extracted final energy from geometry record "
                    f"{index}."
                )

                return energy

        available_keys = [
            sorted(record.keys())
            for record in geometries
            if isinstance(record, dict)
        ]

        raise RuntimeError(
            "Could not extract an electronic energy from any "
            "geometry record in the ORCA property JSON. "
            f"Geometry-record keys: {available_keys}"
        )


    def _extract_final_geometry_record(self, geometries):
        """
        Return the newest record containing Cartesian coordinates.
        """
        for index in range(len(geometries) - 1, -1, -1):
            record = geometries[index]

            try:
                cartesians = (
                    record["Geometry"]
                    ["Coordinates"]
                    ["Cartesians"]
                )
            except (KeyError, TypeError):
                continue

            if cartesians:
                logger.debug(
                    "Extracted final Cartesian geometry from record "
                    f"{index}."
                )

                return record

        available_keys = [
            sorted(record.keys())
            for record in geometries
            if isinstance(record, dict)
        ]

        raise RuntimeError(
            "Could not find Cartesian coordinates in any geometry "
            "record in the ORCA property JSON. "
            f"Geometry-record keys: {available_keys}"
        )    

    def _wrap_result(self, calc, output=None):
        prop_path = (
            Path(calc.working_dir)
            / f"{calc.basename}.property.json"
        )

        if not prop_path.is_file():
            raise FileNotFoundError(
                f"Property JSON not found: {prop_path}"
            )

        try:
            with prop_path.open("r") as file_handle:
                data = json.load(file_handle)

        except json.JSONDecodeError as exc:
            raise RuntimeError(
                f"Property JSON is invalid or incomplete: {prop_path}"
            ) from exc

        geometries = data.get("Geometries")

        if not isinstance(geometries, list) or not geometries:
            raise RuntimeError(
                "ORCA property JSON contains no geometry records: "
                f"{prop_path}"
            )

        # The final energy and final Cartesian geometry do not
        # necessarily occur in the same OPI JSON record.
        energy = self._extract_final_energy(geometries)

        geometry_record = self._extract_final_geometry_record(
            geometries
        )

        thermal_data = geometry_record.get(
            "ThermalData",
            {}
        )

        gibbs_energy = energy

        if isinstance(thermal_data, dict):
            raw_gibbs = thermal_data.get(
                "GibbsFreeEnergy"
            )

            if raw_gibbs is not None:
                parsed_gibbs = self._first_scalar(
                    raw_gibbs
                )

                if parsed_gibbs is not None:
                    gibbs_energy = parsed_gibbs

        cart = (
            geometry_record["Geometry"]
            ["Coordinates"]
            ["Cartesians"]
        )

        if not isinstance(cart, list) or not cart:
            raise RuntimeError(
                "Final ORCA geometry contains no Cartesian "
                f"coordinates: {prop_path}"
            )

        try:
            atoms = [row[0] for row in cart]

            coords_bohr = np.asarray(
                [row[1:4] for row in cart],
                dtype=float,
            )

        except (IndexError, TypeError, ValueError) as exc:
            raise RuntimeError(
                "Could not interpret Cartesian coordinates in "
                f"{prop_path}"
            ) from exc

        if coords_bohr.shape != (len(atoms), 3):
            raise RuntimeError(
                "Unexpected Cartesian coordinate shape in "
                f"{prop_path}: {coords_bohr.shape}"
            )

        bohr_to_angstrom = 0.52917721092
        coords_angstrom = (
            coords_bohr * bohr_to_angstrom
        )

        xyz_lines = [
            str(len(atoms)),
            "ORCA optimized geometry",
        ]

        for atom, (x_coord, y_coord, z_coord) in zip(
            atoms,
            coords_angstrom,
        ):
            xyz_lines.append(
                f"{atom:<3s} "
                f"{x_coord: .10f} "
                f"{y_coord: .10f} "
                f"{z_coord: .10f}"
            )

        geometry = "\n".join(xyz_lines) + "\n"

        calculation_info = data.get(
            "Calculation_Info",
            {}
        )

        return {
            "energy": energy,
            "gibbs_energy": gibbs_energy,
            "atoms": atoms,
            "coords": coords_angstrom.tolist(),
            "geometry": geometry,
            "charge": calculation_info.get("Charge"),
            "multiplicity": calculation_info.get("Mult"),
        }

    def _make_calculator(self, xyz_file, basename, ncpu, ram, charge=0, mult=1, working_dir=None):
        calc = Calculator(
            basename=basename,
            working_dir=str(working_dir or self.working_dir)
        )

        structure = Structure.from_xyz(xyz_file)
        structure.charge = int(charge)
        structure.mult = int(mult)
        calc.structure = structure

        calc.input.ncores = int(ncpu)
        calc.input.memory = int(ram)
        return calc

    def _print_progress(self, pct):
        bar = int(pct / 4)
        sys.stdout.write(f"\r[{'#' * bar}{'.' * (25 - bar)}] {pct:3d}%")
        sys.stdout.flush()

    def _format_elapsed(self, seconds):
        seconds = int(seconds)

        hours, remainder = divmod(seconds, 3600)
        minutes, seconds = divmod(remainder, 60)

        if hours:
            return f"{hours}h {minutes:02d}m {seconds:02d}s"

        if minutes:
            return f"{minutes}m {seconds:02d}s"

        return f"{seconds}s"


    def _monitor_logfile(
        self,
        logfile,
        stop_event,
        heartbeat_interval=120,
    ):
        """
        Monitor a running ORCA geometry optimisation.

        Reports:
        - new optimisation cycles
        - current electronic energy when available
        - energy change between cycles
        - periodic heartbeat when a cycle takes a long time

        Does not attempt to estimate percentage completion.
        """
        start_time = time.monotonic()
        last_heartbeat = start_time

        last_cycle = None
        last_energy = None

        while not stop_event.is_set():

            now = time.monotonic()

            if logfile.is_file():
                text = logfile.read_text(
                    errors="ignore"
                )

                # -----------------------------------------------------
                # Geometry optimization cycle
                # -----------------------------------------------------

                cycle_matches = re.findall(
                    r"GEOMETRY OPTIMIZATION CYCLE\s+(\d+)",
                    text,
                )

                if cycle_matches:
                    current_cycle = int(
                        cycle_matches[-1]
                    )

                    if current_cycle != last_cycle:

                        elapsed = self._format_elapsed(
                            now - start_time
                        )

                        # Find energies in the output accumulated so far.
                        #
                        # ORCA commonly writes:
                        #
                        # FINAL SINGLE POINT ENERGY   -xxx.xxxxx
                        #
                        energy_matches = re.findall(
                            r"FINAL SINGLE POINT ENERGY\s+"
                            r"(-?\d+\.\d+)",
                            text,
                        )

                        current_energy = None

                        if energy_matches:
                            current_energy = float(
                                energy_matches[-1]
                            )

                        message = (
                            f"[{elapsed}] "
                            f"OPT cycle {current_cycle}"
                        )

                        if current_energy is not None:
                            message += (
                                f" | E = "
                                f"{current_energy:.8f} Eh"
                            )

                            if last_energy is not None:
                                delta_e = (
                                    current_energy
                                    - last_energy
                                )

                                message += (
                                    f" | dE = "
                                    f"{delta_e:+.6f} Eh"
                                )

                            last_energy = current_energy

                        logger.info(message)

                        last_cycle = current_cycle
                        last_heartbeat = now

                # -----------------------------------------------------
                # Convergence
                # -----------------------------------------------------

                if (
                    "THE OPTIMIZATION HAS CONVERGED"
                    in text
                ):
                    elapsed = self._format_elapsed(
                        now - start_time
                    )

                    logger.info(
                        "ORCA geometry optimisation converged "
                        f"after {last_cycle or '?'} cycles "
                        f"| elapsed {elapsed}"
                    )

                    return

            # ---------------------------------------------------------
            # Heartbeat
            # ---------------------------------------------------------

            if (
                now - last_heartbeat
                >= heartbeat_interval
            ):
                elapsed = self._format_elapsed(
                    now - start_time
                )

                if last_cycle is None:
                    logger.info(
                        "ORCA still running "
                        f"| elapsed {elapsed} "
                        "| waiting for first optimisation cycle"
                    )
                else:
                    logger.info(
                        "ORCA still running "
                        f"| OPT cycle {last_cycle} "
                        f"| elapsed {elapsed}"
                    )

                last_heartbeat = now

            stop_event.wait(2.0)

    def _norm(self, kw):
        return None if kw is None else str(kw).strip()

    def _apply_keywords(self, calc, step):
        method = step.get("method", "").upper()
        if hasattr(Dft, method):
            func_keyword = getattr(Dft, method)
        else:
            raise ValueError(f"Unknown DFT functional '{method}'")

        basis = self._norm(step.get("basis"))
        disp_kw = self._norm(step.get("dispersion"))
        grid_kw = self._norm(step.get("grid"))
        ri_kw = self._norm(step.get("ri"))

        task_name = step.get("task", "optimise")
        task = Task.OPT if task_name == "optimise" else Task.SP

        keyword_pieces = [func_keyword.keyword]
        for raw in (basis, disp_kw, grid_kw, ri_kw):
            if raw:
                keyword_pieces.append(raw)
        keyword_pieces.append(task.keyword)

        if step.get("freq", False) and task_name == "optimise":
            keyword_pieces.append("FREQ")

        calc.input.add_simple_keywords(" ".join(keyword_pieces))

        if "ram" in step:
            calc.input.maxcore = int(step["ram"])
        if "ncpu" in step:
            calc.input.nprocs = int(step["ncpu"])

        scf_kwargs = {}
        ref = step.get("reference")
        if ref:
            scf_kwargs["reference"] = self._norm(ref)

        for k, v in step.get("scf", {}).items():
            key = k.lower()
            if key == "diis":
                scf_kwargs["diis"] = DIIS(enabled=v) if isinstance(v, bool) else DIIS(**v)
            elif key == "shift":
                scf_kwargs["shift"] = Shift(scf=v) if isinstance(v, (float, int)) else Shift(**v)
            elif key == "scfmode":
                scf_kwargs["scfmode"] = v
            elif key == "maxiter":
                scf_kwargs["maxiter"] = int(v)
            else:
                scf_kwargs[key] = v
        if scf_kwargs:
            calc.input.add_blocks(BlockScf(**scf_kwargs))

        solv = step.get("solvent")
        if isinstance(solv, dict):
            model = solv.get("model", "").lower()
            eps = float(solv.get("epsilon", 80.0))
            solv_name = solv.get("name", "").upper() if solv.get("name") else None
            use_draco = bool(solv.get("draco", False))

            if model == "cpcm":
                kwargs = {"epsilon": eps}
                if solv_name:
                    kwargs["solvent"] = solv_name
                if use_draco:
                    kwargs["draco"] = True
                calc.input.add_blocks(BlockCpcm(**kwargs))
            elif model == "smd":
                calc.input.add_simple_keywords("SMD")

        logger.debug(f"BACKEND RECEIVED SOLVENT BLOCK: {step.get('solvent')}")

    def optimise(self, xyz_file, step, log_path=None):
        job_name = Path(xyz_file).stem

        # staged_workflow has already created/assigned the
        # molecule-specific working directory
        job_dir = Path(self.working_dir).resolve()
        job_dir.mkdir(parents=True, exist_ok=True)

        prop_json = job_dir / f"{job_name}.property.json"
        if prop_json.is_file():
            logger.info(
                f"Using existing optimisation for {job_name}"
            )

            existing_calc = type(
                "ExistingCalculation",
                (),
                {
                    "working_dir": job_dir,
                    "basename": job_name,
                },
            )()

            result = self._wrap_result(
                existing_calc,
                None,
            )

            molden_path = (
                job_dir / f"{job_name}.molden.input"
            )

            if not molden_path.is_file():
                logger.info(
                    "Existing optimisation has no Molden "
                    "wavefunction; exporting it from GBW."
                )

                molden_path = self._export_molden(
                    existing_calc
                )

            result["wfn_file"] = str(
                molden_path.resolve()
            )

            return result

        calc = self._make_calculator(
            xyz_file,
            basename=job_name,
            ncpu=step.get("ncpu", 4),
            ram=step.get("ram", 4000),
            charge=step.get("charge", 0),
            mult=step.get("multiplicity", 1),
            working_dir=job_dir
        )
        
        self._apply_keywords(calc, step)
        
        calc.write_input()

        logfile = Path(calc.working_dir) / f"{calc.basename}.out"
        stop_event = threading.Event()
        t = threading.Thread(target=self._monitor_logfile, args=(logfile, stop_event))
        t.start()

        try:
            calc.run()

        finally:
            stop_event.set()
            t.join()

        orca_output = Path(calc.working_dir) / f"{calc.basename}.out"

        if not orca_output.is_file():
            raise RuntimeError(
                f"ORCA did not produce an output file: {orca_output}"
            )

        output_text = orca_output.read_text(
            errors="replace"
        )

        if "ORCA TERMINATED NORMALLY" not in output_text:
            raise RuntimeError(
                "ORCA did not terminate normally. "
                f"See output file: {orca_output}"
            )

        calc.create_jsons()

        output = calc.get_output()
        output.parse()

        result = self._wrap_result(calc, output)

        molden_path = self._export_molden(calc)
        result["wfn_file"] = str(molden_path)

        return result
    
    #TODO add progress tracking to SPE.

    def single_point(self, xyz_file, step, log_path=None):
        job_name = Path(xyz_file).stem

        # staged_workflow has already created/assigned the
        # molecule-specific working directory
        job_dir = Path(self.working_dir).resolve()
        job_dir.mkdir(parents=True, exist_ok=True)

        prop_json = job_dir / f"{job_name}.property.json"
        if prop_json.exists():
            logger.debug(
                f"Using existing single-point calculation for {job_name}"
            )

            existing_calc = type(
                "ExistingCalculation",
                (),
                {
                    "working_dir": job_dir,
                    "basename": job_name
                }
            )()

            result = self._wrap_result(
                existing_calc,
                None
            )

            molden_path = (
                job_dir / f"{job_name}.molden.input"
            )

            if not molden_path.is_file():
                logger.info(
                    "Existing optimisation has no Molden wavefunction. "
                    "Exporting from GBW."
                )

                molden_path = self._export_molden(
                    existing_calc
                )

            result["wfn_file"] = str(molden_path)

            return result

        calc = self._make_calculator(
            xyz_file,
            basename=job_name,
            ncpu=step.get("ncpu", 4),
            ram=step.get("ram", 4000),
            charge=step.get("charge", 0),
            mult=step.get("multiplicity", 1),
            working_dir=job_dir
        )
        self._apply_keywords(calc, step)
        
        calc.write_input()
        calc.run()
        
        calc.create_jsons()

        output = calc.get_output()
        output.parse()

        result = self._wrap_result(
            calc,
            output,
        )

        molden_path = self._export_molden(calc)

        result["wfn_file"] = str(
            molden_path.resolve()
        )

        return result
