"""Isolated ElTetrado environments and the analysis adapter."""

import glob
import json
import os
import shutil
import subprocess
import tempfile
import urllib.request
from dataclasses import dataclass

from .cache import atomic_write_json, sha256_value

GIT_URL = "https://github.com/tzok/eltetrado.git"
ADAPTER_VERSION = 2


@dataclass(frozen=True)
class EngineIdentity:
    source: str
    version: str  # commit for git, release version for PyPI
    dependency_lock: str
    adapter: int = ADAPTER_VERSION

    def as_dict(self):
        return {
            "source": self.source,
            "version": self.version,
            "dependency_lock": self.dependency_lock,
            "adapter": self.adapter,
        }


@dataclass
class Engine:
    identity: EngineIdentity
    executable: str
    python: str
    environment: str


def _run(command, cwd=None):
    process = subprocess.run(
        command, check=False, cwd=cwd, text=True, capture_output=True
    )
    if process.returncode:
        detail = (process.stderr or process.stdout or "").strip()
        raise RuntimeError(
            f"command failed ({process.returncode}): {' '.join(command)}\n{detail}"
        )
    return process.stdout.strip()


def resolve_git_commit(ref="master", url=GIT_URL):
    output = _run(["git", "ls-remote", url, ref])
    for line in output.splitlines():
        commit, name = line.split()
        if name in (ref, f"refs/heads/{ref}") or name.endswith(f"/{ref}"):
            return commit
    raise RuntimeError(f"could not resolve {ref!r} in {url}")


def resolve_latest_pypi_version(package="eltetrado"):
    with urllib.request.urlopen(f"https://pypi.org/pypi/{package}/json") as response:
        data = json.load(response)
    return data["info"]["version"]


def _environment_identity(environment, source, version):
    lock = _run(
        ["uv", "pip", "freeze", "--python", os.path.join(environment, "bin", "python")]
    )
    lock_digest = sha256_value(lock)
    return EngineIdentity(source, version, lock_digest), lock


def ensure_engine(cache_root, source="git", ref="master"):
    """Return a reusable environment for this exact source version.

    The dependency freeze is part of the identity recorded by the caller.  The
    environment is reused while it exists, which keeps its frozen dependencies
    stable across runs; deleting it and resolving again can legitimately yield
    a new identity.
    """
    if source == "git":
        version = resolve_git_commit(ref)
        package = f"eltetrado @ git+{GIT_URL}@{version}"
    elif source == "pypi":
        version = resolve_latest_pypi_version()
        package = f"eltetrado=={version}"
    else:
        raise ValueError(f"unsupported ElTetrado source: {source}")

    slot = sha256_value({"source": source, "version": version})
    environment = os.path.join(cache_root, "envs", slot)
    marker = os.path.join(environment, "onquadro-engine.json")
    python = os.path.join(environment, "bin", "python")
    executable = os.path.join(environment, "bin", "eltetrado")

    if os.path.isfile(marker) and os.path.isfile(executable):
        with open(marker) as handle:
            stored = json.load(handle)
        stored_identity = dict(stored["identity"])
        # The adapter belongs to this checkout, not to the installed engine
        # environment; an adapter upgrade must invalidate cached analyses even
        # when the environment marker predates it.
        stored_identity["adapter"] = ADAPTER_VERSION
        identity = EngineIdentity(**stored_identity)
        return Engine(identity, executable, python, environment)

    if os.path.exists(environment):
        shutil.rmtree(environment)
    os.makedirs(os.path.dirname(environment), exist_ok=True)
    _run(["uv", "venv", "--python", "python3", environment])
    _run(["uv", "pip", "install", "--python", python, package])
    identity, lock = _environment_identity(environment, source, version)
    atomic_write_json(
        marker,
        {"identity": identity.as_dict(), "dependency_lock": lock, "package": package},
    )
    return Engine(identity, executable, python, environment)


def analysis_key(engine_identity, structure, dssr_hash, cif_hash):
    # The input basename becomes the g4composer entry name, so include it in
    # the key even when two files have identical molecular contents.
    return sha256_value(
        {
            "kind": "onquadro-analysis",
            "engine": engine_identity.as_dict(),
            "structure": structure,
            "dssr": dssr_hash,
            "cif": cif_hash,
        }
    )


def run_analysis(engine, cif_path, dssr_path, json_output, inp_output):
    """Run ElTetrado on one structure using its cached DSSR interactions.

    The newer exporter writes one .inp per chain; they are concatenated into
    one .inp named like the structure, which is what 01-preprocess.py pairs
    with the ElTetrado JSON.
    """
    with tempfile.TemporaryDirectory(prefix="onquadro-eltetrado-") as temporary:
        prefix = os.path.join(temporary, "export.inp")
        command = [
            engine.executable,
            "--input",
            cif_path,
            "--external-files",
            dssr_path,
            "--tool",
            "dssr",
            "--output",
            json_output,
            "--g4composer-output",
            prefix,
            "--g4composer-consistent",
            "--g4composer-max-sequence-length",
            "0",
        ]
        process = subprocess.run(command, check=False, text=True, capture_output=True)
        if process.returncode:
            detail = (process.stderr or process.stdout or "").strip()
            raise RuntimeError(
                f"ElTetrado failed ({process.returncode}) for {os.path.basename(cif_path)}\n{detail}"
            )
        with open(json_output, "rb") as handle:
            json.load(handle)
        parts = sorted(glob.glob(os.path.join(temporary, "*.inp")))
        with open(inp_output, "wb") as destination:
            for part in parts:
                with open(part, "rb") as source:
                    shutil.copyfileobj(source, destination)
        return {"command": command}
