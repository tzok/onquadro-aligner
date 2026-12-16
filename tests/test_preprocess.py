import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def load_preprocess():
    spec = importlib.util.spec_from_file_location(
        "onquadro_preprocess", ROOT / "01-preprocess.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


preprocess = load_preprocess()


def test_qrs_characters_are_normalised_by_first_appearance_preserving_case():
    qrs = (2, 1, 1, 2, 3)
    original = ("x", "Q", "r", "X", "s")
    assert preprocess.normalize_qrs_chars(qrs, original) == (
        "q",
        "R",
        "r",
        "Q",
        "s",
    )
    other = ("u", "W", "v", "U", "t")
    assert preprocess.normalize_qrs_chars(qrs, other) == (
        "q",
        "R",
        "r",
        "Q",
        "s",
    )


def test_dot_bracket_mapping_skips_gap_placeholders():
    data = {
        "nucleotides": [
            {"chain": "A", "fullName": "A.G1"},
            {"chain": "A", "fullName": "A.G3"},
        ],
        "quadruplexDotBracket": {
            "sequence": "G?G",
            "structure": "Q?r",
        },
    }
    assert preprocess.map_qrs_characters(data) == {
        "A.G1": "Q",
        "A.G3": "r",
    }


def test_dot_bracket_mapping_handles_repeated_old_chain_segments():
    data = {
        "nucleotides": [{"chain": "A", "fullName": f"A.G{i}"} for i in range(1, 5)],
        "quadruplexDotBracket": {
            "sequence": "GG-GG",
            "structure": "QR-ST",
        },
    }
    assert preprocess.map_qrs_characters(data) == {
        "A.G1": "Q",
        "A.G2": "R",
        "A.G3": "S",
        "A.G4": "T",
    }
