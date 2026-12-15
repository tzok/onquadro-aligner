"""Content-addressed storage helpers for the updater."""

import hashlib
import json
import os
import shutil
import tempfile


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def stable_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def sha256_value(value):
    return hashlib.sha256(stable_json(value)).hexdigest()


def atomic_write_bytes(path, content):
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=".tmp-", dir=directory)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def atomic_write_json(path, value):
    atomic_write_bytes(
        path, json.dumps(value, indent=2, sort_keys=True).encode() + b"\n"
    )


class AnalysisCache:
    """Immutable successful analyses, one directory per cache key.

    An entry only becomes visible after a complete directory containing both
    outputs and a commit marker has been renamed into place, so an interrupted
    run can never leave a half-written "successful" analysis.
    """

    def __init__(self, root):
        self.root = root

    def path_for(self, key):
        return os.path.join(self.root, "analyses", key[:2], key)

    def has(self, key):
        path = self.path_for(key)
        return os.path.isfile(os.path.join(path, "complete"))

    def get(self, key):
        path = self.path_for(key)
        if not self.has(key):
            raise KeyError(key)
        return {
            "json": os.path.join(path, "result.json"),
            "inp": os.path.join(path, "g4composer.inp"),
            "metadata": os.path.join(path, "metadata.json"),
        }

    def put(self, key, json_source, inp_source, metadata):
        destination = self.path_for(key)
        if self.has(key):
            return self.get(key)
        os.makedirs(os.path.dirname(destination), exist_ok=True)
        staging = tempfile.mkdtemp(
            prefix=".analysis-", dir=os.path.dirname(destination)
        )
        try:
            shutil.copyfile(json_source, os.path.join(staging, "result.json"))
            if inp_source and os.path.exists(inp_source):
                shutil.copyfile(inp_source, os.path.join(staging, "g4composer.inp"))
            else:
                open(os.path.join(staging, "g4composer.inp"), "wb").close()
            atomic_write_json(os.path.join(staging, "metadata.json"), metadata)
            with open(os.path.join(staging, "complete"), "w") as handle:
                handle.write(key + "\n")
            try:
                os.replace(staging, destination)
            except OSError:
                # A concurrent worker completed the same immutable key.
                if not self.has(key):
                    raise
                shutil.rmtree(staging, ignore_errors=True)
            return self.get(key)
        except Exception:
            shutil.rmtree(staging, ignore_errors=True)
            raise
