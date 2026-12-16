import json
import os
import textwrap
from types import SimpleNamespace

import pytest

from onquadro_update.engine import EngineIdentity
from onquadro_update.workflow import UpdateIncomplete, run_update


def test_local_pdb_mirror_resolves_divided_gzip_assemblies(tmp_path):
    from onquadro_update.transport import LocalPdbMirror

    mirror = tmp_path / "mirror"
    (mirror / "ps").mkdir(parents=True)
    (mirror / "ps" / "8psi-assembly1.cif.gz").write_bytes(b"compressed cif")
    destination = tmp_path / "inputs"
    source = LocalPdbMirror(str(mirror))

    paths, missing = source.sync_cifs(["8psi-assembly1", "9zzz-assembly1"], destination)

    assert missing == ["9zzz-assembly1"]
    assert paths["8psi-assembly1"] == str(destination / "8psi-assembly1.cif.gz")
    assert (destination / "8psi-assembly1.cif.gz").read_bytes() == b"compressed cif"


def dssr_candidate(marker="v1"):
    return {
        "models": [
            {
                "model": 1,
                "parameters": {
                    "Gtetrads": [{"index": 1, "nts_short": "GGGG"}],
                    "nts": [{"nt_code": "G"}] * 4,
                    "marker": marker,
                },
            }
        ]
    }


def dssr_skip():
    return {
        "models": [
            {
                "model": 1,
                "parameters": {
                    "pairs": [],
                    "nts": [{"nt_code": "G"}],
                },
            }
        ]
    }


class FakeTransport:
    def __init__(self, dssr, cifs):
        self.dssr = dssr
        self.cifs = cifs
        self.requested_cifs = []

    def sync_dssr(self, directory, show_progress=True):
        os.makedirs(directory, exist_ok=True)
        wanted = {name + ".json" for name in self.dssr}
        for name in os.listdir(directory):
            if name not in wanted:
                os.unlink(os.path.join(directory, name))
        for name, data in self.dssr.items():
            with open(os.path.join(directory, name + ".json"), "w") as handle:
                json.dump(data, handle)

    def sync_cifs(self, stems, directory, show_progress=True):
        self.requested_cifs.extend(stems)
        os.makedirs(directory, exist_ok=True)
        missing = []
        paths = {}
        for stem in stems:
            if stem not in self.cifs:
                missing.append(stem)
                continue
            path = os.path.join(directory, stem + ".cif")
            with open(path, "w") as handle:
                handle.write(self.cifs[stem])
            paths[stem] = path
        return paths, missing


def make_preprocessor(path, marker="v1"):
    with open(path, "w") as handle:
        handle.write(
            textwrap.dedent(
                f"""
                # {marker}
                import argparse, glob, json, os
                p = argparse.ArgumentParser()
                p.add_argument("directory")
                p.add_argument("--g4composer-dir", required=True)
                p.add_argument("--output")
                a = p.parse_args()
                rows = []
                for path in sorted(glob.glob(os.path.join(a.directory, "*.json"))):
                    entries = json.load(open(path))
                    stem = os.path.basename(path)
                    rows.append({{
                        "molecule": "DNA",
                        "qrs": [1, 1, 1, 1],
                        "qrs_chars": ["A", "A", "A", "A"],
                        "description": ["", "", "", "", ""],
                        "filenames": [stem],
                        "g4c": entries,
                        "bulges": [0, 0, 0, 0],
                        "loops": None,
                    }})
                json.dump(rows, open(a.output, "w"))
                """
            )
        )


def make_analyzer(calls, fail=()):
    def analyze(engine, cif, dssr, json_output, inp_output):
        stem = os.path.basename(cif)[:-4]
        calls.append(stem)
        if stem in fail:
            raise RuntimeError("synthetic failure")
        with open(json_output, "w") as handle:
            json.dump({"engine": engine.identity.version}, handle)
        with open(inp_output, "w") as handle:
            handle.write("name test\n")
        return {"ok": True}

    return analyze


@pytest.fixture
def setup(tmp_path):
    data = tmp_path / "data"
    preprocess = tmp_path / "preprocess.py"
    make_preprocessor(preprocess)
    identity = EngineIdentity("git", "a" * 40, "lock1")
    engine = SimpleNamespace(identity=identity)
    output = tmp_path / "onquadro-aligner.json"
    return data, preprocess, engine, output


def run(setup, transport, engine, analyzer, output=None):
    data, preprocess, _default_engine, default_output = setup
    return run_update(
        str(data),
        transport,
        engine,
        str(preprocess),
        output_path=str(output or default_output) if output else None,
        jobs=1,
        analyzer=analyzer,
        show_progress=False,
    )


def test_first_run_skips_non_candidates_before_requesting_cifs(setup):
    transport = FakeTransport(
        {"yes": dssr_candidate(), "no": dssr_skip()},
        {"yes": "CIF", "no": "CIF"},
    )
    calls = []
    result = run(setup, transport, setup[2], make_analyzer(calls))
    assert calls == ["yes"]
    assert transport.requested_cifs == ["yes"]
    assert result.report["structures"]["skipped_by_prefilter"] == 1
    assert result.report["analyses"] == {"computed": 1, "reused": 0}
    assert not setup[3].exists()  # not applied merely by running


def test_relative_data_dir_does_not_break_generation_symlinks(
    setup, tmp_path, monkeypatch
):
    data, preprocess, engine, _output = setup
    monkeypatch.chdir(tmp_path)
    transport = FakeTransport({"yes": dssr_candidate()}, {"yes": "CIF"})
    calls = []
    result = run_update(
        data.name,
        transport,
        engine,
        str(preprocess),
        jobs=1,
        analyzer=make_analyzer(calls),
        show_progress=False,
    )
    assert result.report["database"]["entries"] == 1


def test_known_only_processes_only_database_referenced_structures(setup):
    data, preprocess, engine, _output = setup
    transport = FakeTransport(
        {"a": dssr_candidate(), "b": dssr_candidate()},
        {"a": "A", "b": "B"},
    )
    calls = []
    result = run_update(
        str(data),
        transport,
        engine,
        str(preprocess),
        jobs=1,
        analyzer=make_analyzer(calls),
        show_progress=False,
        known_stems={"a"},
    )
    assert calls == ["a"]
    assert transport.requested_cifs == ["a"]
    assert result.report["database"]["entries"] == 1
    assert result.report["structures"]["known_only"] is True


def test_second_unchanged_run_does_no_analysis_or_preprocessing(setup):
    transport = FakeTransport({"yes": dssr_candidate()}, {"yes": "CIF"})
    calls = []
    first = run(setup, transport, setup[2], make_analyzer(calls))
    second = run(setup, transport, setup[2], make_analyzer(calls))
    assert calls == ["yes"]
    assert first.generation == second.generation
    assert second.report["analyses"] == {"computed": 0, "reused": 1}


def test_changed_dssr_recomputes_only_that_structure(setup):
    transport = FakeTransport(
        {"a": dssr_candidate(), "b": dssr_candidate()}, {"a": "A", "b": "B"}
    )
    calls = []
    run(setup, transport, setup[2], make_analyzer(calls))
    transport.dssr["b"] = dssr_candidate("v2")
    result = run(setup, transport, setup[2], make_analyzer(calls))
    assert calls == ["a", "b", "b"]
    assert result.report["analyses"] == {"computed": 1, "reused": 1}


def test_engine_change_invalidates_all_analyses(setup):
    transport = FakeTransport(
        {"a": dssr_candidate(), "b": dssr_candidate()}, {"a": "A", "b": "B"}
    )
    calls = []
    run(setup, transport, setup[2], make_analyzer(calls))
    new_engine = SimpleNamespace(identity=EngineIdentity("git", "b" * 40, "lock1"))
    result = run(setup, transport, new_engine, make_analyzer(calls))
    assert sorted(calls) == ["a", "a", "b", "b"]
    assert result.report["analyses"] == {"computed": 2, "reused": 0}


def test_preprocessing_change_reuses_all_analyses(setup):
    transport = FakeTransport({"yes": dssr_candidate()}, {"yes": "CIF"})
    calls = []
    first = run(setup, transport, setup[2], make_analyzer(calls))
    make_preprocessor(setup[1], "v2")
    second = run(setup, transport, setup[2], make_analyzer(calls))
    assert calls == ["yes"]
    assert first.generation != second.generation
    assert second.report["analyses"] == {"computed": 0, "reused": 1}


def test_failure_creates_no_generation_and_resume_skips_successes(setup):
    transport = FakeTransport(
        {"a": dssr_candidate(), "b": dssr_candidate()}, {"a": "A", "b": "B"}
    )
    calls = []
    with pytest.raises(UpdateIncomplete):
        run(
            setup,
            transport,
            setup[2],
            make_analyzer(calls, fail={"b"}),
            output=setup[3],
        )
    assert not setup[3].exists()
    calls.clear()
    with pytest.raises(UpdateIncomplete):
        run(
            setup,
            transport,
            setup[2],
            make_analyzer(calls, fail={"b"}),
            output=setup[3],
        )
    # b is retried and fails again; a is reused and never rerun.
    assert calls == ["b"]
    assert not setup[3].exists()
    calls.clear()
    result = run(setup, transport, setup[2], make_analyzer(calls), output=setup[3])
    assert calls == ["b"]
    assert setup[3].exists()
    assert result.report["analyses"] == {"computed": 1, "reused": 1}


def test_missing_cif_is_an_incomplete_run(setup):
    transport = FakeTransport({"a": dssr_candidate()}, {})
    calls = []
    with pytest.raises(UpdateIncomplete):
        run(setup, transport, setup[2], make_analyzer(calls))
    assert calls == []


def test_audit_prefilter_decision_does_not_poison_normal_cache(setup):
    from onquadro_update.dssr_filter import FilterResult

    transport = FakeTransport(
        {"yes": dssr_candidate(), "no": dssr_skip()},
        {"yes": "CIF", "no": "CIF"},
    )
    calls = []
    run_update(
        str(setup[0]),
        transport,
        setup[2],
        str(setup[1]),
        jobs=1,
        classifier=lambda data: FilterResult("candidate", "audit"),
        analyzer=make_analyzer(calls),
        classifier_id="no-prefilter",
        show_progress=False,
    )
    assert sorted(calls) == ["no", "yes"]
    transport.requested_cifs.clear()
    run_update(
        str(setup[0]),
        transport,
        setup[2],
        str(setup[1]),
        jobs=1,
        analyzer=make_analyzer(calls),
        classifier_id="dssr-filter",
        show_progress=False,
    )
    assert transport.requested_cifs == ["yes"]
    assert sorted(calls) == ["no", "yes"]


def test_structure_missing_from_mirror_is_reported_and_excluded(setup):
    transport = FakeTransport(
        {"a": dssr_candidate(), "b": dssr_candidate()}, {"a": "A"}
    )
    calls = []
    result = run(setup, transport, setup[2], make_analyzer(calls))
    assert calls == ["a"]
    assert result.report["structures"]["missing_from_cif_source"] == ["b"]
    assert result.report["database"]["entries"] == 1


def test_removing_input_reuses_survivors_and_rebuilds_database(setup):
    transport = FakeTransport(
        {"a": dssr_candidate(), "b": dssr_candidate()}, {"a": "A", "b": "B"}
    )
    calls = []
    run(setup, transport, setup[2], make_analyzer(calls))
    del transport.dssr["b"]
    result = run(setup, transport, setup[2], make_analyzer(calls))
    assert calls == ["a", "b"]
    assert result.report["analyses"] == {"computed": 0, "reused": 1}
