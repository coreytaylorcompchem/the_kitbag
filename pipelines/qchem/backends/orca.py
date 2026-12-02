import threading
import time
import re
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

        # -------------------------------------------------------------
        # Default progress-reporting configuration
        # -------------------------------------------------------------
        self.default_progress_config = {
            "heartbeat_seconds": 120,
            "poll_seconds": 2.0,
            "show_energy": True,
            "show_convergence": True,
            "show_scf_iterations": True,
            "scf_warning_iterations": 40,
        }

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

    def _format_elapsed(self, seconds):
        seconds = int(seconds)

        hours, remainder = divmod(seconds, 3600)
        minutes, seconds = divmod(remainder, 60)

        if hours:
            return f"{hours}h {minutes:02d}m {seconds:02d}s"

        if minutes:
            return f"{minutes}m {seconds:02d}s"

        return f"{seconds}s"

    @staticmethod
    def _parse_orca_float(value):
        """
        Parse a floating-point value from ORCA output.

        Supports ordinary decimal notation and Fortran D exponents.
        """
        if value is None:
            return None

        try:
            return float(
                str(value).replace("D", "E").replace("d", "e")
            )
        except (TypeError, ValueError):
            return None


    def _extract_optimisation_cycles(self, text):
        """
        Return all geometry-optimization cycle numbers printed by ORCA.
        """
        return [
            int(value)
            for value in re.findall(
                r"GEOMETRY OPTIMIZATION CYCLE\s+(\d+)",
                text,
                flags=re.IGNORECASE,
            )
        ]


    def _extract_single_point_energies(self, text):
        """
        Return all final single-point energies currently present in
        the ORCA output.
        """
        matches = re.findall(
            r"FINAL SINGLE POINT ENERGY\s+"
            r"([-+]?\d+(?:\.\d+)?(?:[EeDd][-+]?\d+)?)",
            text,
            flags=re.IGNORECASE,
        )

        energies = []

        for match in matches:
            energy = self._parse_orca_float(match)

            if energy is not None:
                energies.append(energy)

        return energies


    def _extract_latest_cycle_block(self, text, cycle):
        """
        Extract output associated with the latest occurrence of a
        geometry-optimization cycle.

        The block extends to the next optimization-cycle header, or to
        the current end of the output file.
        """
        pattern = re.compile(
            rf"GEOMETRY OPTIMIZATION CYCLE\s+{int(cycle)}\b"
            rf"(.*?)(?="
            rf"GEOMETRY OPTIMIZATION CYCLE\s+\d+\b"
            rf"|\Z)",
            flags=re.IGNORECASE | re.DOTALL,
        )

        matches = list(pattern.finditer(text))

        if not matches:
            return ""

        return matches[-1].group(0)


    def _extract_scf_iterations(self, cycle_block):
        """
        Estimate the number of SCF iterations in one optimization cycle.

        ORCA normally prints rows beginning with an integer iteration
        index in its SCF iteration table. We preferentially restrict the
        search to the region between the SCF header and the final-energy
        line.
        """
        if not cycle_block:
            return None

        scf_region_match = re.search(
            r"SCF ITERATIONS(.*?)FINAL SINGLE POINT ENERGY",
            cycle_block,
            flags=re.IGNORECASE | re.DOTALL,
        )

        if scf_region_match:
            scf_region = scf_region_match.group(1)
        else:
            scf_region = cycle_block

        iteration_numbers = []

        for line in scf_region.splitlines():
            # Typical ORCA SCF rows start with an integer followed by
            # several numeric columns. Requiring at least two subsequent
            # numeric values avoids counting unrelated numbered output.
            match = re.match(
                r"^\s*(\d+)\s+"
                r"[-+]?\d+(?:\.\d+)?(?:[EeDd][-+]?\d+)?\s+"
                r"[-+]?\d+(?:\.\d+)?(?:[EeDd][-+]?\d+)?",
                line,
            )

            if match:
                iteration_numbers.append(
                    int(match.group(1))
                )

        if not iteration_numbers:
            return None

        # ORCA commonly numbers SCF iterations from zero, so count
        # distinct printed iterations rather than returning max + 1.
        return len(set(iteration_numbers))

    def _extract_latest_convergence(self, text):
        """
        Extract the most recent ORCA geometry convergence table.

        Returns a dictionary keyed by:
        - energy_change
        - rms_gradient
        - max_gradient
        - rms_step
        - max_step

        Each entry contains:
        value, threshold, converged
        """
        metric_patterns = {
            "energy_change": (
                r"Energy\s+change"
            ),
            "rms_gradient": (
                r"RMS\s+gradient"
            ),
            "max_gradient": (
                r"MAX\s+gradient"
            ),
            "rms_step": (
                r"RMS\s+step"
            ),
            "max_step": (
                r"MAX\s+step"
            ),
        }

        matches_by_metric = {}

        number_pattern = (
            r"([-+]?\d+(?:\.\d+)?"
            r"(?:[EeDd][-+]?\d+)?)"
        )

        for metric_name, label_pattern in metric_patterns.items():
            pattern = re.compile(
                rf"^\s*{label_pattern}\s+"
                rf"{number_pattern}\s+"
                rf"{number_pattern}"
                rf"(?:\s+(YES|NO))?",
                flags=re.IGNORECASE | re.MULTILINE,
            )

            matches = list(pattern.finditer(text))

            if not matches:
                continue

            match = matches[-1]

            value = self._parse_orca_float(
                match.group(1)
            )

            threshold = self._parse_orca_float(
                match.group(2)
            )

            explicit_status = match.group(3)

            if value is None or threshold is None:
                continue

            if explicit_status is not None:
                converged = (
                    explicit_status.upper() == "YES"
                )
            else:
                converged = abs(value) <= abs(threshold)

            matches_by_metric[metric_name] = {
                "value": value,
                "threshold": threshold,
                "converged": converged,
            }

        return matches_by_metric
    
    @staticmethod
    def _format_convergence_metric(metric):
        """
        Format one parsed convergence criterion.
        """
        if not metric:
            return None

        status = "OK" if metric["converged"] else "not met"

        return (
            f"{metric['value']:.3e}/"
            f"{metric['threshold']:.3e} "
            f"{status}"
        )


    def _log_convergence_summary(self, convergence):
        """
        Log compact gradient, step, and criterion summaries.
        """
        if not convergence:
            return

        rms_gradient = self._format_convergence_metric(
            convergence.get("rms_gradient")
        )

        max_gradient = self._format_convergence_metric(
            convergence.get("max_gradient")
        )

        rms_step = self._format_convergence_metric(
            convergence.get("rms_step")
        )

        max_step = self._format_convergence_metric(
            convergence.get("max_step")
        )

        energy_change = self._format_convergence_metric(
            convergence.get("energy_change")
        )

        if energy_change:
            logger.info(
                f"    energy change: {energy_change}"
            )

        gradient_parts = []

        if rms_gradient:
            gradient_parts.append(
                f"RMS {rms_gradient}"
            )

        if max_gradient:
            gradient_parts.append(
                f"max {max_gradient}"
            )

        if gradient_parts:
            logger.info(
                "    gradient: "
                + " | ".join(gradient_parts)
            )

        step_parts = []

        if rms_step:
            step_parts.append(
                f"RMS {rms_step}"
            )

        if max_step:
            step_parts.append(
                f"max {max_step}"
            )

        if step_parts:
            logger.info(
                "    step:     "
                + " | ".join(step_parts)
            )

        criteria = [
            metric
            for metric in convergence.values()
            if isinstance(metric, dict)
            and "converged" in metric
        ]

        if criteria:
            n_converged = sum(
                metric["converged"]
                for metric in criteria
            )

            logger.info(
                f"    convergence: "
                f"{n_converged}/{len(criteria)} criteria met"
            )

    def _monitor_logfile(
        self,
        logfile,
        stop_event,
        progress_config=None,
    ):
        """
        Monitor a running ORCA geometry optimization.

        Reports:
        - new optimization cycles
        - latest available electronic energy
        - change in electronic energy
        - SCF iteration count
        - geometry convergence criteria
        - periodic heartbeat during long cycles

        No percentage completion or ETA is estimated.
        """
        config = dict(
            self.default_progress_config
        )

        if progress_config:
            config.update(progress_config)

        heartbeat_interval = max(
            10,
            int(config.get(
                "heartbeat_seconds",
                120,
            )),
        )

        poll_interval = max(
            0.5,
            float(config.get(
                "poll_seconds",
                2.0,
            )),
        )

        show_energy = bool(
            config.get("show_energy", True)
        )

        show_convergence = bool(
            config.get("show_convergence", True)
        )

        show_scf_iterations = bool(
            config.get(
                "show_scf_iterations",
                True,
            )
        )

        scf_warning_iterations = max(
            1,
            int(config.get(
                "scf_warning_iterations",
                40,
            )),
        )

        start_time = time.monotonic()
        last_heartbeat = start_time

        last_cycle = None
        last_energy = None
        convergence_reported = False

        while not stop_event.is_set():
            now = time.monotonic()

            if logfile.is_file():
                text = logfile.read_text(
                    errors="ignore"
                )

                cycles = self._extract_optimisation_cycles(
                    text
                )

                if cycles:
                    current_cycle = cycles[-1]

                    if current_cycle != last_cycle:
                        elapsed = self._format_elapsed(
                            now - start_time
                        )

                        cycle_block = (
                            self._extract_latest_cycle_block(
                                text,
                                current_cycle,
                            )
                        )

                        energies = (
                            self._extract_single_point_energies(
                                text
                            )
                        )

                        current_energy = (
                            energies[-1]
                            if energies
                            else None
                        )

                        scf_iterations = None

                        if show_scf_iterations:
                            scf_iterations = (
                                self._extract_scf_iterations(
                                    cycle_block
                                )
                            )

                        message = (
                            f"[{elapsed}] "
                            f"OPT cycle {current_cycle}"
                        )

                        if (
                            show_energy
                            and current_energy is not None
                        ):
                            message += (
                                f" | E = "
                                f"{current_energy:.8f} Eh"
                            )

                            if last_energy is not None:
                                delta_energy = (
                                    current_energy
                                    - last_energy
                                )

                                message += (
                                    f" | dE = "
                                    f"{delta_energy:+.6f} Eh"
                                )

                        if scf_iterations is not None:
                            message += (
                                f" | SCF {scf_iterations}"
                            )

                        logger.info(message)

                        if (
                            scf_iterations is not None
                            and scf_iterations
                            >= scf_warning_iterations
                        ):
                            logger.warning(
                                f"OPT cycle {current_cycle} "
                                f"required {scf_iterations} "
                                "SCF iterations"
                            )

                        if show_convergence:
                            convergence = (
                                self._extract_latest_convergence(
                                    cycle_block
                                )
                            )

                            self._log_convergence_summary(
                                convergence
                            )

                        if current_energy is not None:
                            last_energy = current_energy

                        last_cycle = current_cycle
                        last_heartbeat = now

                if (
                    not convergence_reported
                    and "THE OPTIMIZATION HAS CONVERGED"
                    in text
                ):
                    elapsed = self._format_elapsed(
                        now - start_time
                    )

                    logger.info(
                        "ORCA geometry optimisation "
                        f"converged after "
                        f"{last_cycle or '?'} cycles "
                        f"| elapsed {elapsed}"
                    )

                    convergence_reported = True
                    return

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
                        "| waiting for first "
                        "optimisation cycle"
                    )
                else:
                    logger.info(
                        "ORCA still running "
                        f"| OPT cycle {last_cycle} "
                        f"| elapsed {elapsed}"
                    )

                last_heartbeat = now

            stop_event.wait(poll_interval)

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
        progress_config = step.get(
            "progress",
            {}
        )

        stop_event = threading.Event()

        monitor_thread = threading.Thread(
            target=self._monitor_logfile,
            args=(
                logfile,
                stop_event,
                progress_config,
            ),
            daemon=True,
        )

        monitor_thread.start()

        try:
            method = step.get("method", "unknown")
            basis = step.get("basis", "unknown")
            ncpu = int(step.get("ncpu", 4))
            ram = int(step.get("ram", 4000))

            logger.info(
                "ORCA geometry optimisation started "
                f"| method {method} "
                f"| basis {basis} "
                f"| cores {ncpu} "
                f"| maxcore {ram} MB"
            )
            
            calc.run()

        finally:
            stop_event.set()
            monitor_thread.join()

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
