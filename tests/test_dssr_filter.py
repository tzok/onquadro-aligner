import pytest

from onquadro_update.dssr_filter import classify_dssr


def g_nts(count=4):
    return [{"index": i, "nt_code": "G", "nt_name": "DG"} for i in range(1, count + 1)]


def document(parameters):
    return {"models": [{"model": 1, "parameters": parameters}]}


def test_dssr_gtetrad_is_a_candidate():
    data = document({"Gtetrads": [{"index": 1, "nts_short": "GGGG"}], "nts": g_nts()})
    assert classify_dssr(data).decision == "candidate"


def test_g_only_multiplet_is_a_candidate():
    data = document({"multiplets": [{"index": 1, "nts_short": "GGGG"}], "nts": g_nts()})
    assert classify_dssr(data).decision == "candidate"


def test_mixed_g_tetrad_multiplet_is_a_candidate():
    data = document(
        {
            "multiplets": [{"index": 1, "nts_short": "GCGC"}],
            "nts": g_nts(),
        }
    )
    assert classify_dssr(data).decision == "candidate"


def test_four_g_cycle_in_pair_annotations_is_a_candidate():
    pairs = [{"nt1": f"G{i}", "nt2": f"G{i % 4 + 1}", "bp": "G+G"} for i in range(1, 5)]
    data = document({"pairs": pairs, "nts": g_nts()})
    assert classify_dssr(data).decision == "candidate"


def test_fewer_than_four_g_is_safely_skipped():
    data = document({"pairs": [], "nts": g_nts(3)})
    assert classify_dssr(data).decision == "none"


def test_g_rich_without_pair_evidence_is_skipped():
    data = document(
        {"pairs": [{"nt1": "A1", "nt2": "U2", "bp": "A-U"}], "nts": g_nts()}
    )
    assert classify_dssr(data).decision == "none"


def test_g_rich_with_pairs_but_no_cycle_is_skipped():
    pairs = [
        {"nt1": "G1", "nt2": "G2", "bp": "G+G"},
    ]
    data = document({"pairs": pairs, "nts": g_nts()})
    assert classify_dssr(data).decision == "none"


def test_unrecognised_model_is_unknown_not_skipped():
    data = {"models": [{"model": 1}]}
    assert classify_dssr(data).decision == "unknown"


def test_malformed_json_is_an_error():
    with pytest.raises(TypeError):
        classify_dssr({"not": "dssr"})


def test_one_candidate_model_retains_the_document():
    none_model = {
        "model": 1,
        "parameters": {"pairs": [], "nts": g_nts(2)},
    }
    candidate_model = {
        "model": 2,
        "parameters": {"Gtetrads": [{"nts_short": "GGGG"}], "nts": g_nts()},
    }
    assert (
        classify_dssr({"models": [none_model, candidate_model]}).decision == "candidate"
    )
