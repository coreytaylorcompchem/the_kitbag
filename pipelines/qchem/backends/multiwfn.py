import os
import subprocess
import shutil

from pathlib import Path

from backends.base import BaseBackend
from pipeline.logger import setup_logger

# For accessing package data
import pkg_resources

logger = setup_logger(__name__, debug_mode=False, simple_format=True)

class MultiwfnBackend(BaseBackend):
    def __init__(self, config=None):
        self.config = config or {}

        multiwfn_config = self.config.get("multiwfn", {})
        self.executable_path = multiwfn_config.get("executable")

        if not self.executable_path:
            raise ValueError(
                "Multiwfn executable is not configured. "
                "Add the following to the global YAML configuration:\n\n"
                "multiwfn:\n"
                "  executable: /path/to/Multiwfn"
            )

        self.executable_path = os.path.abspath(
            os.path.expanduser(self.executable_path)
        )

        if not os.path.isfile(self.executable_path):
            raise FileNotFoundError(
                f"Multiwfn executable not found at: {self.executable_path}"
            )

        if not os.access(self.executable_path, os.X_OK):
            raise PermissionError(
                f"Multiwfn exists but is not executable: "
                f"{self.executable_path}"
            )

        logger.debug(
            f"Using Multiwfn executable: {self.executable_path}"
        )

    def run_multiwfn(
        self,
        input_file,
        output_dir,
        ncpu=4,
        log_path=None,
        script_input=None
    ):
        ncpu = int(ncpu)

        input_path = Path(input_file).expanduser().resolve()
        output_path = Path(output_dir).expanduser().resolve()

        output_path.mkdir(
            parents=True,
            exist_ok=True,
        )

        if not input_path.is_file():
            raise FileNotFoundError(
                f"Multiwfn input file not found: {input_path}"
            )

        input_name = input_path.name
        input_path_in_output = output_path / input_name

        if input_path != input_path_in_output:
            shutil.copy2(
                input_path,
                input_path_in_output,
            )

        self._generate_settings_ini(
            ncpu,
            str(output_path),
        )

        command = [
            self.executable_path,
            input_name,
        ]

        logger.debug(
            f"Executing Multiwfn: {' '.join(command)} "
            f"in {output_path} with {ncpu} threads"
        )

        process = subprocess.Popen(
            command,
            cwd=str(output_path),
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        stdout, stderr = process.communicate(
            script_input
        )

        if log_path:
            log_path = Path(log_path).expanduser().resolve()

            with open(log_path, "w") as log_file:
                log_file.write(stdout)
                log_file.write("\n[stderr]\n")
                log_file.write(stderr)

        if process.returncode != 0:
            raise RuntimeError(
                f"Multiwfn failed with exit code "
                f"{process.returncode}. See: {log_path}"
            )

    def _generate_settings_ini(self, ncpu: int, output_dir: str):
        """
        Copy the template settings.ini file and replace the nthreads line
        with the user-specified number of threads (ncpu).
        """
        try:
            template_path = pkg_resources.resource_filename(
                'backends.data', 'settings.ini'
            )
        except ModuleNotFoundError:
            raise FileNotFoundError("settings.ini template not found in backends.data")

        with open(template_path, 'r') as f:
            lines = f.readlines()

        for i, line in enumerate(lines):
            if line.strip().startswith("nthreads="):
                if "//" in line:
                    comment = line.split("//", 1)[1]
                    lines[i] = f"  nthreads=  {ncpu} //{comment}\n"
                else:
                    lines[i] = f"  nthreads=  {ncpu}\n"
                break
        
        dest_path = os.path.join(output_dir, "settings.ini")
        with open(dest_path, 'w') as f:
            f.writelines(lines)

        logger.debug(f"Generated settings.ini with nthreads={ncpu} at {dest_path}")
