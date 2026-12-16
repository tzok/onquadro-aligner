"""Input acquisition: DSSR cache from the server, mmCIFs from the local mirror."""

import os
import shutil
import subprocess
import tempfile

from tqdm import tqdm

DEFAULT_PDB_MIRROR = (
    "/mnt/data-ssd/tzok/rsync-pdb-nucleic/data/assemblies/mmCIF/divided"
)


class RsyncTransport:
    def __init__(self, host, remote_root, dssr_dir="dssr-full"):
        self.host = host
        self.remote_root = remote_root.rstrip("/")
        self.dssr_dir = dssr_dir.strip("/")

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

    def sync_dssr(self, local_dir, show_progress=True):
        os.makedirs(local_dir, exist_ok=True)
        command = [
            "rsync",
            "-a",
            "--delete",
            "--include=*/",
            "--include=*.json",
            "--exclude=*",
        ]
        if show_progress:
            command.append("--info=progress2")
        command.extend(
            [
                f"{self.host}:{self._remote_path(self.dssr_dir)}",
                local_dir.rstrip("/") + "/",
            ]
        )
        if show_progress:
            process = subprocess.run(command, check=False)
            if process.returncode:
                raise RuntimeError(f"rsync failed with exit code {process.returncode}")
        else:
            self._run(command)


class LocalPdbMirror:
    """Snapshot mmCIF assemblies from the local PDB mirror.

    PDB files are stored as ``<middle-two-id-chars>/<pdb>-assemblyN.cif.gz``.
    Only files for the requested structures are copied into the run's input
    cache; the mirror itself is never modified.
    """

    def __init__(self, root=DEFAULT_PDB_MIRROR):
        self.root = root

    def locate(self, stem):
        pdb_id = stem.split("-")[0]
        if len(pdb_id) < 3:
            return None
        directory = os.path.join(self.root, pdb_id[1:3])
        for suffix in (".cif.gz", ".cif"):
            candidate = os.path.join(directory, stem + suffix)
            if os.path.isfile(candidate):
                return candidate
        return None

    def sync_cifs(self, stems, local_dir, show_progress=True):
        os.makedirs(local_dir, exist_ok=True)
        paths = {}
        missing = []
        for stem in tqdm(
            stems,
            desc="Copying mmCIFs",
            unit="file",
            disable=not show_progress,
        ):
            source = self.locate(stem)
            if source is None:
                missing.append(stem)
                continue
            destination = os.path.join(local_dir, os.path.basename(source))
            source_stat = os.stat(source)
            unchanged = False
            if os.path.isfile(destination):
                destination_stat = os.stat(destination)
                unchanged = (
                    source_stat.st_size == destination_stat.st_size
                    and source_stat.st_mtime_ns == destination_stat.st_mtime_ns
                )
            if not unchanged:
                fd, temporary = tempfile.mkstemp(prefix=".cif-", dir=local_dir)
                os.close(fd)
                try:
                    shutil.copy2(source, temporary)
                    os.replace(temporary, destination)
                finally:
                    if os.path.exists(temporary):
                        os.unlink(temporary)
            paths[stem] = destination
        return paths, missing
