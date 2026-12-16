#! /usr/bin/env python
"""Refresh the onquadro-aligner database from the server DSSR cache."""

import argparse
import json
import os
import sys

from onquadro_update.dssr_filter import FilterResult
from onquadro_update.engine import ensure_engine
from onquadro_update.transport import DEFAULT_PDB_MIRROR, LocalPdbMirror, RsyncTransport
from onquadro_update.workflow import UpdateIncomplete, run_update


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=(
            "Reuse the server's DSSR JSON cache, run a current ElTetrado only "
            "on likely quadruplex structures, and build a versioned aligner database."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--host", required=True, help="SSH host for onquadro.cs.put.poznan.pl"
    )
    parser.add_argument(
        "--remote-root",
        default="/mnt/onquadro-main",
        help="Root directory on the server",
    )
    parser.add_argument(
        "--dssr-dir", default="dssr-full", help="Directory with DSSR JSON files"
    )
    parser.add_argument(
        "--pdb-mirror",
        default=DEFAULT_PDB_MIRROR,
        help="Local divided mmCIF assembly mirror",
    )
    parser.add_argument(
        "--data-dir", required=True, help="Persistent local cache and generations"
    )
    parser.add_argument(
        "--eltetrado-source",
        choices=("git", "pypi"),
        default="git",
        help="Where to obtain ElTetrado",
    )
    parser.add_argument(
        "--eltetrado-ref",
        default="master",
        help="Git ref when --eltetrado-source=git",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=os.cpu_count() or 1,
        help="Number of parallel ElTetrado analyses",
    )
    parser.add_argument(
        "--preprocess",
        default=os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "01-preprocess.py"
        ),
        help="Preprocessing script that builds the aligner database",
    )
    parser.add_argument(
        "--output",
        default=os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "onquadro-aligner.json"
        ),
        help="Database to replace when --apply is given",
    )
    parser.add_argument(
        "--apply",
        action="store_true",
        help="Atomically replace --output with the completed generation",
    )
    parser.add_argument(
        "--no-prefilter",
        action="store_true",
        help="Process every DSSR input (audit mode)",
    )
    parser.add_argument(
        "--strict-cifs",
        action="store_true",
        help="Fail instead of excluding structures missing from the local mmCIF mirror",
    )
    parser.add_argument(
        "--known-only",
        action="store_true",
        help="Fast track: analyse only structures referenced by the known database",
    )
    parser.add_argument(
        "--known-database",
        default=None,
        help="Database whose source filenames define --known-only (default: --output)",
    )
    args = parser.parse_args(argv)

    transport = RsyncTransport(args.host, args.remote_root, args.dssr_dir)
    cif_source = LocalPdbMirror(args.pdb_mirror)
    known_stems = None
    if args.known_only:
        known_database = args.known_database or args.output
        try:
            with open(known_database) as handle:
                entries = json.load(handle)
        except OSError as error:
            parser.error(f"cannot read --known-database {known_database}: {error}")
        known_stems = {
            os.path.splitext(os.path.basename(filename))[0]
            for entry in entries
            for filename in entry.get("filenames", [])
        }
    engine = ensure_engine(
        os.path.join(args.data_dir, "cache"), args.eltetrado_source, args.eltetrado_ref
    )

    def classifier(data):
        if args.no_prefilter:
            return FilterResult("candidate", "prefilter disabled")
        from onquadro_update.dssr_filter import classify_dssr

        return classify_dssr(data)

    try:
        result = run_update(
            args.data_dir,
            transport,
            engine,
            args.preprocess,
            output_path=args.output if args.apply else None,
            jobs=args.jobs,
            classifier=classifier,
            classifier_id="no-prefilter" if args.no_prefilter else "dssr-filter",
            cif_source=cif_source,
            strict_cifs=args.strict_cifs,
            known_stems=known_stems,
        )
    except UpdateIncomplete as error:
        print(error, file=sys.stderr)
        return 1
    print(json.dumps(result.report, indent=2, sort_keys=True))
    if not args.apply:
        print(f"Candidate database: {result.database}")
        print("Run again with --apply to replace the aligner database.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
