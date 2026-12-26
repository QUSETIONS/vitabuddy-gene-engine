from decimal import Decimal
import copy
import pytest

from experimental_weight_grade_v1 import band_exact_score
from score_band_policy_v2 import DEFAULT_POLICY, LEGACY_POLICY, band_index
from regrade_score_policy_v2 import regrade_tree
from bounded_full_model_band_v1 import full_model_envelope


@pytest.mark.parametrize("value,expected", [
    ("0", "low"), ("49.999999999999999999999999999999", "low"),
    ("50", "medium"), ("69.999999999999999999999999999999", "medium"),
    ("70", "high"), ("100", "high"),
])
def test_exact_index_boundaries(value, expected):
    assert band_index(value) == expected
    assert band_exact_score(value, Decimal(0), Decimal(100))[0] == expected


@pytest.mark.parametrize("value", [None, True, False, -1, 101, "NaN", "Infinity", "text", [], {}])
def test_invalid_indices_not_clamped_or_filled(value):
    with pytest.raises(ValueError):
        band_index(value)


def test_unrounded_not_display_value():
    assert f"{49.999:.2f}" == "50.00"
    assert band_index(49.999) == "low"
    assert band_index(69.999) == "medium"


def test_legacy_is_explicit_only():
    assert band_index(40) == "low"
    assert band_index(40, LEGACY_POLICY) == "medium"
    with pytest.raises(ValueError):
        band_index(50, "unknown")


def test_candidate_counts_and_null_parent_not_graded():
    candidate = {"assessment_kind": "candidate_SNV_signal_count", "score": 0,
                 "genetic_score_index": None, "risk_level": None}
    assert regrade_tree(candidate) == candidate
    parent = {"score_index": None, "score_band": None, "clinical_risk": None}
    assert regrade_tree(parent) == parent


def test_nested_children_and_full_precision_preserved():
    original = {"score_index": None, "children": [
        {"estimated_engineering_index": 49.999, "estimated_engineering_band": "medium", "clinical_risk": None},
        {"algebraic_interval_index": 70., "experimental_weight_grade": "high", "risk_level": None}]}
    snapshot = copy.deepcopy(original)
    result = regrade_tree(original)
    assert original == snapshot
    assert result["score_index"] is None
    assert result["children"][0]["estimated_engineering_index"] == 49.999
    assert result["children"][0]["configured_risk_label"] == "低风险"
    assert result["children"][1]["configured_risk_label"] == "高风险"
    assert result["children"][1]["risk_level"] is None


def test_envelope_crossing_fifty_does_not_claim_constant_band():
    result = regrade_tree({"score_interval_index_lower": 49, "score_interval_index_upper": 51,
                           "interval_proven_experimental_band": "medium",
                           "status": "full_model_band_constant_over_unknown_genotypes"})
    assert result["interval_proven_experimental_band"] is None
    assert result["status"] == "unknown_genotypes_can_change_engineering_band"


def test_small_missing_effect_still_can_prove_high_band():
    result = full_model_envelope(
        [{"key": "a", "weight_text": "1", "effect_allele": "G"},
         {"key": "b", "weight_text": ".01", "effect_allele": "G"}],
        [{"key": "a", "genotype_alleles": ["G", "G"], "depth": 30, "gq": 60, "qc_pass": True}])
    assert result["interval_proven_experimental_band"] == "high"
    assert result["band_policy"] == DEFAULT_POLICY
    assert result["exact_score_computed"] is False


def test_reference_only_index_does_not_get_personal_risk_label():
    result = regrade_tree({"estimated_engineering_index": 50,
                           "reference_only_not_personalized": True})
    assert result["estimated_engineering_band"] == "medium"
    assert "configured_risk_label" not in result


def test_generic_adapter_regrades_old_bands_and_prior_children():
    from test_disease_gap_assessment_v1 import fixtures
    from disease_gap_assessment_v1 import bind_gap_results
    screens, weighted = fixtures()
    for row in weighted:
        row['estimated_engineering_index'] = 40
        row['estimated_engineering_band'] = 'medium'
    prior = {'lymphoma': [{'algebraic_interval_index': 40,
                           'experimental_weight_grade': 'medium', 'risk_level': None}]}
    result = bind_gap_results(screens, weighted, prior)
    for row in result['results']:
        if row.get('engineering_band'):
            assert row['engineering_band'] == 'low'
            assert row['configured_risk_label'] == '低风险'
    parent = next(row for row in result['results'] if row['condition_id'] == 'lymphoma')
    assert parent['score'] is None
    assert parent['subtype_scores'][0]['configured_risk_label'] == '低风险'
    assert parent['previous_subtype_scores'][0]['configured_risk_label'] == '低风险'
    assert parent['risk_level'] is None


def test_unmeasured_minimax_estimate_has_no_personal_label():
    from missing_aware_score_v1 import estimate_score
    result = estimate_score([{'key':'a', 'weight_text':'1', 'effect_allele':'G'}], {})
    assert result['estimated_engineering_index'] == 50
    assert result['reference_only_not_personalized'] is True
    assert 'configured_risk_label' not in result
