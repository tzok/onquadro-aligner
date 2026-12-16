"""Incremental refresh workflow: filter, reuse, analyse, derive, compare."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass

from tqdm import tqdm

from . import FILTER_VERSION
from .cache import (
    AnalysisCache,
    atomic_write_bytes,
    atomic_write_json,
    sha256_file,
    sha256_value,
)
from .dssr_filter import classify_dssr
from .engine import analysis_key, run_analysis

GENERATION_SCHEMA = 1


class UpdateIncomplete(RuntimeError):
    def __init__(self, errors):
        self.errors = errors
        super().__init__(f"{len(errors)} structure(s) failed:\n" + "\n".join(errors))


@dataclass
class UpdateResult:
    generation: str
    database: str
    report: dict
    report_path: str


def _load_json(path):
    with open(path) as handle:
        return json.load(handle)


def _decide(data_dir, dssr_path, digest, classifier, classifier_id):
    cache_path = os.path.join(
        data_dir,
        "cache",
        "filters",
        classifier_id,
        str(FILTER_VERSION),
        digest[:2],
        digest + ".json",
    )
    if os.path.isfile(cache_path):
        cached = _load_json(cache_path)
        return cached["decision"], cached["reason"]
    result = classifier(_load_json(dssr_path))
    atomic_write_json(
        cache_path, {"decision": result.decision, "reason": result.reason}
    )
    return result.decision, result.reason


def _validate_database(entries):
    if not isinstance(entries, list):
        raise TypeError("database is not a JSON list")
    required = {
        "molecule",
        "qrs",
        "qrs_chars",
        "description",
        "filenames",
        "g4c",
        "bulges",
        "loops",
    }
    for index, entry in enumerate(entries):
        missing = required - set(entry)
        if missing:
            raise ValueError(f"database entry {index} missing {sorted(missing)}")
        if not isinstance(entry["bulges"], list) or len(entry["bulges"]) != 4:
            raise ValueError(f"database entry {index} has invalid bulges")
        if not isinstance(entry["qrs"], list) or len(entry["qrs"]) % 4:
            raise ValueError(f"database entry {index} has invalid qrs")


def _write_analysis_inputs(directory, stems, cache):
    os.makedirs(directory)
    for stem in stems:
        entry = cache.get(stems[stem])
        os.symlink(entry["json"], os.path.join(directory, stem + ".json"))
        os.symlink(entry["inp"], os.path.join(directory, stem + ".inp"))


def _database_summary(database):
    entries = _load_json(database)
    sources = set()
    for entry in entries:
        sources.update(entry.get("filenames", []))
    return {"entries": len(entries), "source_files": sources}


def _make_report(
    old_database,
    new_database,
    computed,
    reused,
    skipped,
    missing_cifs,
    known_only=False,
    known_not_on_server=None,
):
    old = (
        _database_summary(old_database)
        if old_database and os.path.exists(old_database)
        else None
    )
    new = _database_summary(new_database)
    report = {
        "structures": {
            "candidates": computed + reused,
            "skipped_by_prefilter": skipped,
            "missing_from_cif_source": missing_cifs,
            "known_only": known_only,
        },
        "analyses": {"computed": computed, "reused": reused},
        "database": {"entries": new["entries"]},
    }
    if known_only:
        report["structures"]["known_not_on_server"] = known_not_on_server or []
    if old is not None:
        report["database"]["previous_entries"] = old["entries"]
        report["database"]["new_source_files"] = sorted(
            new["source_files"] - old["source_files"]
        )
        report["database"]["removed_source_files"] = sorted(
            old["source_files"] - new["source_files"]
        )
    return report


def run_update(
    data_dir,
    transport,
    engine,
    preprocess_script,
    output_path=None,
    jobs=1,
    classifier=classify_dssr,
    analyzer=run_analysis,
    classifier_id="dssr-filter",
    cif_source=None,
    show_progress=True,
    strict_cifs=False,
    known_stems=None,
):
    def status(message):
        if show_progress:
            print(message, file=sys.stderr, flush=True)

    # Symlinks in generation staging directories must not depend on the
    # caller's working directory (a relative --data-dir would become dangling).
    data_dir = os.path.abspath(data_dir)
    dssr_dir = os.path.join(data_dir, "inputs", "dssr")
    cif_dir = os.path.join(data_dir, "inputs", "cif")
    status("Mirroring DSSR JSON files from the server...")
    transport.sync_dssr(dssr_dir, show_progress=show_progress)
    status("DSSR files up to date.")

    dssr_files = sorted(name for name in os.listdir(dssr_dir) if name.endswith(".json"))
    if not dssr_files:
        raise RuntimeError("no DSSR JSON files were synchronised")

    candidates = []
    skipped = 0
    classification_errors = []
    known_only = known_stems is not None
    known_not_on_server = []
    if known_only:
        known = set(known_stems)
        available = {name[:-5] for name in dssr_files}
        known_not_on_server = sorted(known - available)
        dssr_files = [name for name in dssr_files if name[:-5] in known]
        status(
            f"Fast track: processing {len(dssr_files)} structures referenced by "
            "the known database."
        )
    else:
        status(f"Classifying {len(dssr_files)} DSSR files...")
    for name in tqdm(
        dssr_files,
        desc="Selecting known structures" if known_only else "Filtering DSSR",
        unit="file",
        disable=not show_progress,
    ):
        stem = name[:-5]
        path = os.path.join(dssr_dir, name)
        digest = sha256_file(path)
        if known_only:
            # A structure already represented in the database is known to
            # contain a quadruplex; do not let a classifier change drop it.
            candidates.append((stem, path, digest, "candidate", "known structure"))
            continue
        try:
            decision, reason = _decide(
                data_dir, path, digest, classifier, classifier_id
            )
        except Exception as error:  # noqa: BLE001 - malformed input must not disappear
            classification_errors.append(f"{stem}: {error}")
            continue
        if decision == "none":
            skipped += 1
        else:
            candidates.append((stem, path, digest, decision, reason))
    if classification_errors:
        raise UpdateIncomplete(classification_errors)
    if known_only and not candidates:
        raise UpdateIncomplete(["no known structures found on the server"])

    stems = [item[0] for item in candidates]
    cif_source = cif_source or transport
    status(
        f"Keeping {len(candidates)} candidate structures; "
        f"skipped {skipped} without G-quadruplex evidence."
    )
    status(f"Preparing mmCIF inputs for {len(candidates)} candidate structures...")
    cif_paths, missing = cif_source.sync_cifs(
        stems, cif_dir, show_progress=show_progress
    )
    if missing and strict_cifs:
        raise UpdateIncomplete([f"{stem}: no matching mmCIF" for stem in missing])
    if missing:
        status(
            f"Warning: {len(missing)} structures are not in the local mmCIF mirror "
            "and will be excluded from this generation:"
        )
        for stem in missing:
            status(f"  {stem}")
    candidates = [item for item in candidates if item[0] in cif_paths]
    if not candidates:
        raise UpdateIncomplete(["no candidate structure has an mmCIF input"])
    status("mmCIF inputs ready.")

    cache = AnalysisCache(os.path.join(data_dir, "cache"))
    pending = {}
    reused = 0
    selected = {}
    for stem, dssr_path, dssr_digest, _decision, _reason in candidates:
        cif_path = cif_paths[stem]
        cif_digest = sha256_file(cif_path)
        key = analysis_key(engine.identity, stem, dssr_digest, cif_digest)
        selected[stem] = key
        if cache.has(key):
            reused += 1
        else:
            pending[stem] = (key, cif_path, dssr_path, dssr_digest, cif_digest)

    errors = []
    status(
        f"ElTetrado analyses: {len(pending)} to compute, {reused} reused from cache."
    )

    def analyse(item):
        stem, (key, cif_path, dssr_path, dssr_digest, cif_digest) = item
        with tempfile.TemporaryDirectory(prefix="onquadro-analysis-") as temporary:
            result_json = os.path.join(temporary, "result.json")
            result_inp = os.path.join(temporary, "g4composer.inp")
            details = analyzer(engine, cif_path, dssr_path, result_json, result_inp)
            cache.put(
                key,
                result_json,
                result_inp,
                {
                    "structure": stem,
                    "dssr_sha256": dssr_digest,
                    "cif_sha256": cif_digest,
                    "engine": engine.identity.as_dict(),
                    "details": details,
                },
            )

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        futures = {pool.submit(analyse, item): item[0] for item in pending.items()}
        for future in tqdm(
            as_completed(futures),
            total=len(pending),
            desc="Running ElTetrado",
            unit="structure",
            disable=not show_progress or not pending,
        ):
            stem = futures[future]
            try:
                future.result()
            except Exception as error:  # noqa: BLE001 - collect per-structure failures
                errors.append(f"{stem}: {error}")
    if errors:
        raise UpdateIncomplete(sorted(errors))

    computed = len(pending)
    with open(preprocess_script, "rb") as handle:
        preprocess_hash = sha256_value(handle.read().hex())
    generation_key = sha256_value(
        {
            "schema": GENERATION_SCHEMA,
            "preprocess_sha256": preprocess_hash,
            "analyses": sorted(selected.items()),
        }
    )[:24]
    generations_dir = os.path.join(data_dir, "generations")
    generation_dir = os.path.join(generations_dir, generation_key)
    database_path = os.path.join(generation_dir, "database.json")
    manifest_path = os.path.join(generation_dir, "manifest.json")

    if not (os.path.isfile(database_path) and os.path.isfile(manifest_path)):
        os.makedirs(generations_dir, exist_ok=True)
        staging = tempfile.mkdtemp(prefix=".generation-", dir=generations_dir)
        try:
            inputs = os.path.join(staging, "inputs")
            _write_analysis_inputs(inputs, selected, cache)
            candidate_db = os.path.join(staging, "database.json")
            status(f"Building database from {len(selected)} analyses...")
            process = subprocess.run(
                [
                    sys.executable,
                    preprocess_script,
                    inputs,
                    "--g4composer-dir",
                    inputs,
                    "--output",
                    candidate_db,
                ],
                check=False,
                text=True,
                capture_output=True,
            )
            if process.returncode:
                detail = (process.stderr or process.stdout or "").strip()
                raise RuntimeError(f"preprocessing failed:\n{detail}")
            entries = _load_json(candidate_db)
            _validate_database(entries)
            if not entries:
                raise RuntimeError("generated database is empty")
            atomic_write_json(
                os.path.join(staging, "manifest.json"),
                {
                    "schema": GENERATION_SCHEMA,
                    "generation": generation_key,
                    "preprocess_sha256": preprocess_hash,
                    "engine": engine.identity.as_dict(),
                    "analyses": selected,
                    "skipped_by_prefilter": skipped,
                    "missing_from_cif_source": missing,
                },
            )
            shutil.rmtree(inputs)
            try:
                os.replace(staging, generation_dir)
            except OSError:
                if not os.path.isfile(database_path):
                    raise
                shutil.rmtree(staging, ignore_errors=True)
        except Exception:
            shutil.rmtree(staging, ignore_errors=True)
            raise

    state_path = os.path.join(data_dir, "state.json")
    previous = (
        output_path
        if output_path and os.path.isfile(output_path)
        else (
            _load_json(state_path).get("database")
            if os.path.isfile(state_path)
            else None
        )
    )
    report = _make_report(
        previous,
        database_path,
        computed,
        reused,
        skipped,
        missing,
        known_only=known_only,
        known_not_on_server=known_not_on_server,
    )
    report["generation"] = generation_key
    report["applied"] = bool(output_path)
    report_path = os.path.join(generation_dir, "report.json")
    atomic_write_json(report_path, report)

    if output_path:
        status(f"Writing aligner database to {output_path}...")
        with open(database_path, "rb") as handle:
            atomic_write_bytes(output_path, handle.read())
        atomic_write_json(
            state_path, {"generation": generation_key, "database": database_path}
        )
    return UpdateResult(generation_key, database_path, report, report_path)
