"""Remote input mirroring (DSSR cache first, mmCIFs only for candidates)."""

import os
import shlex
import subprocess


class RsyncTransport:
    def __init__(self, host, remote_root, dssr_dir="dssr-full", cif_dir="cif"):
        self.host = host
        self.remote_root = remote_root.rstrip("/")
        self.dssr_dir = dssr_dir.strip("/")
        self.cif_dir = cif_dir.strip("/")

    def _remote_path(self, relative):
        return f"{self.remote_root}/{relative}/"

    def _run(self, command, input_text=None):
        process = subprocess.run(
            command, check=False, input=input_text, text=True, capture_output=True
        )
        if process.returncode:
            detail = (process.stderr or process.stdout or "").strip()
            raise RuntimeError(
                f"command failed ({process.returncode}): {' '.join(command)}\n{detail}"
            )
        return process.stdout

    def sync_dssr(self, local_dir):
        os.makedirs(local_dir, exist_ok=True)
        self._run(
            [
                "rsync",
                "-a",
                "--delete",
                "--include=*/",
                "--include=*.json",
                "--exclude=*",
                f"{self.host}:{self._remote_path(self.dssr_dir)}",
                local_dir.rstrip("/") + "/",
            ]
        )

    def _remote_names(self, relative, suffix):
        directory = shlex.quote(self._remote_path(relative))
        command = (
            f"find {directory} -maxdepth 1 -type f -name {shlex.quote('*' + suffix)} "
            "-printf '%f\\n'"
        )
        output = self._run(["ssh", self.host, command])
        return {line.strip() for line in output.splitlines() if line.strip()}

    def sync_cifs(self, stems, local_dir):
        os.makedirs(local_dir, exist_ok=True)
        available = self._remote_names(self.cif_dir, ".cif")
        wanted = [f"{stem}.cif" for stem in stems if f"{stem}.cif" in available]
        missing = [stem for stem in stems if f"{stem}.cif" not in available]
        if wanted:
            file_list = "\n".join(wanted) + "\n"
            self._run(
                [
                    "rsync",
                    "-a",
                    "--files-from=-",
                    f"{self.host}:{self._remote_path(self.cif_dir)}",
                    local_dir.rstrip("/") + "/",
                ],
                input_text=file_list,
            )
        return missing
