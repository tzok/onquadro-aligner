import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load_find():
    spec = importlib.util.spec_from_file_location("onquadro_find", ROOT / "02-find.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


find = load_find()


def test_parse_loop_types():
    assert find.parse_loop_types("-ld+l") == ["-l", "d", "+l"]


def test_parse_loop_types_rejects_unknown_notation():
    with pytest.raises(ValueError):
        find.parse_loop_types("+x")


def test_gaps_from_path_sees_twice_visited_tract_in_8psi():
    entry = {
        "qrs": [2, 1, 1, 2, 3, 3, 1, 2, 3, 3, 2, 1],
        "g4c": {"path": "A1;B1;B2;A2;C2;C1;B4;A4;C4;C3;A3;B3"},
    }
    assert find.gaps_from_path(entry) == [1, 4, 5, 8]


def test_inconsistent_g4composer_path_is_rejected():
    entry = {
        "qrs": [1, 1, 1, 1, 2, 2, 2, 2],
        "g4c": {"path": "A1;B1;C2;D3;A1;B1;C2;D3"},
    }
    assert find.gaps_from_path(entry) is None


def test_template_chi_sugar_copied_for_aligned_positions_only():
    template_sequence = "ACGTTGAAGCCGGG"
    obj = {
        "qrs": [1, 1, 1, 1],
        "description": ["AC", "TT", "AA", "CC", "GG"],
        "g4c": {
            "sequence": template_sequence.lower(),
            "chi": "0123456789abcd",
            "sugar": "ABCDEFGHIJKLMN",
        },
    }
    query = "ATGTTGAGCCCGGG"
    combination = (2, 5, 7, 11)
    chi, sugar = find.template_annotations(query, combination, obj)

    # Prefix substitution, tetrad Gs, and the deletion in "A" vs "AA".
    assert chi[:8] == "01234568"
    assert sugar[:8] == "ABCDEFGI"
    # One of the three inserted Cs must remain unannotated.
    assert chi[8:11].count(".") == 1
    assert set(chi[8:11]) - {"."} == {"9", "a"}
    # Suffix and final tetrad G.
    assert chi[11:] == "bcd"
    assert sugar[11:] == "LMN"


def test_exact_template_sequence_is_viable_despite_loop_heuristic():
    obj = {
        "qrs": [1, 2, 3] * 4,
        "description": ["A", "", "", "TTA", "", "", "TTA", "", "", "TTA", "", "", ""],
        "g4c": {
            "path": "A1;B1;C1;A4;B4;C4;A3;B3;C3;A2;B2;C2",
        },
        "loops": {"topology": "-p-p-p", "gaps": [2, 5, 8]},
    }
    sequence = "AGGGTTAGGGTTAGGGTTAGGG"
    combination = (1, 2, 3, 7, 8, 9, 13, 14, 15, 19, 20, 21)
    assert find.viability(3, 3, 3, "-p-p-p", 3) == "not_viable"
    label, lengths, topology, _ = find.assess_viability(obj, combination, 3, sequence)
    assert (label, lengths, topology) == ("viable", "3-3-3", "-p-p-p")


def test_non_exact_short_diagonal_loop_remains_not_viable():
    obj = {
        "qrs": [1, 2, 3] * 4,
        "description": ["A", "", "", "TTA", "", "", "TTA", "", "", "TTA", "", "", ""],
        "g4c": {
            "path": "A1;B1;C1;A2;B2;C2;C3;B3;A3;A4;B4;C4",
        },
        "loops": {"topology": "-ld+l", "gaps": [2, 5, 8]},
    }
    sequence = "AGGGTTAGGGTTAGGGTTAGGA"
    combination = (1, 2, 3, 7, 8, 9, 13, 14, 15, 19, 20, 21)
    label, _lengths, _topology, _ = find.assess_viability(obj, combination, 3, sequence)
    assert label == "not_viable"


def test_viability_assessment_explains_kind_of_rejection():
    assessment = find.viability_assessment(3, 3, 3, "-ld+l", 3)
    assert assessment.label == "not_viable"
    assert assessment.code == "hard_constraint"
    assert "diagonal" in assessment.explanation
    assert "at least 4 nt" in assessment.explanation


def test_viability_assessment_explains_marginal_table_rule():
    assessment = find.viability_assessment(3, 3, 3, "-l-l-p", 3)
    assert assessment.label == "marginal"
    assert "equilibrium/mix" in assessment.explanation
    assert "3-3-3" in assessment.explanation


def test_cli_explain_prints_assessment(capsys):
    row = {
        "Input sequence": "GGG",
        "QRS": "abc",
        "Viability": "not_viable",
        "Viability explanation": "A concrete reason.",
        "template": "example",
    }
    find.print_results([row], explain=True)
    output = capsys.readouterr().out
    assert "not_viable: A concrete reason. [example]" in output


def test_path_orientation_rank_prefers_internal_ascending_representation():
    ascending = {"g4c": {"path": "A1;B1;C1;A4;B4;C4;A3;B3;C3;A2;B2;C2"}}
    descending = {"g4c": {"path": "A1;B1;C1;A2;B2;C2;A3;B3;C3;A4;B4;C4"}}
    assert find.path_orientation_rank(ascending) < find.path_orientation_rank(
        descending
    )


def test_missing_template_annotations_fall_back_to_dots():
    obj = {"qrs": [1, 1, 1, 1], "description": ["A", "", "", "", ""], "g4c": {}}
    assert find.template_annotations("AGGGA", (1, 2, 3, 4), obj) == (
        ".....",
        ".....",
    )


def test_derive_topology_uses_exported_column_direction():
    entry = {
        "qrs": [1, 2, 3, 4] * 4,
        "description": [
            "",
            "",
            "",
            "",
            "A",
            "",
            "",
            "",
            "A",
            "",
            "",
            "",
            "A",
            "",
            "",
            "",
        ],
        "g4c": {"path": ("A1;B1;C1;D1;A2;B2;C2;D2;A3;B3;C3;D3;A4;B4;C4;D4")},
    }
    gaps = find.gaps_from_path(entry)
    assert gaps == [3, 7, 11]
    assert find.derive_topology(entry, gaps) == "+p+p+p"
