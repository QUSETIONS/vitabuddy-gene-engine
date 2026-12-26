import copy
from decimal import Decimal
import sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from pgs_exact_arithmetic_v1 import EXACT_METHOD, exact_additive_score, parse_exact_score
from pgs_reference_distribution_v1 import ReferenceDistributionError, canonical_digest, compare_raw_score, validate_reference_distribution
from disease_algorithm_kernel_v1 import admit_result
from disease_research_tiering_v1 import evaluate_research_disease
from build_public_panel_reference_v1 import inspect_panel_targets, make_public_reference, score_panel_records
from public_igsr_range_relay_v1 import allowed_path, bounded_range, CAP
from test_public_panel_reference_v1 import panels, metadata, reference
from test_disease_research_tiering_v1 import fixture_model, fixture_sample, fixture_policy, fixture_profile


def exact_fixture():
    model = fixture_model()
    model["loci"][0]["weight"] = 1.0
    model["loci"][1]["weight"] = 1e-18
    data = panels()
    data[0]["records"][0][9:11] = ["0|1", "0|1"]
    aggregate = score_panel_records(model, data, metadata(), exact_decimal=True)
    previous = reference()
    asset = make_public_reference(model, aggregate, population_label="synthetic_population",
        source=previous["source"], provenance=previous["public_panel_qc"])
    return model, asset


def compare_exact(model, asset, decimal):
    return compare_raw_score(model, float(Decimal(decimal)), asset,
        expected_sha256=asset["asset_sha256"], population_label="synthetic_population",
        raw_score_exact_decimal=decimal)


def test_tiny_weight_retained_next_to_large_weight():
    model, _ = exact_fixture()
    assert exact_additive_score(model, {"1:10:A:G": 1, "2:20:C:T": 1}) == "1.000000000000000001"


def test_negative_reference_allele_weight_and_zero_are_exact():
    model = fixture_model()
    assert exact_additive_score(model, {"1:10:A:G": 1, "2:20:C:T": 2}) == "0.75"
    assert exact_additive_score(model, {"1:10:A:G": 0, "2:20:C:T": 0}) == "0"


def test_incomplete_extra_fractional_and_boolean_dosages_rejected():
    model = fixture_model()
    for values in ({"1:10:A:G": 1}, {"1:10:A:G": 1, "2:20:C:T": 1, "extra": 0},
                   {"1:10:A:G": True, "2:20:C:T": 1}, {"1:10:A:G": .5, "2:20:C:T": 1},
                   {"1:10:A:G": 3, "2:20:C:T": 1}):
        with pytest.raises(ValueError):
            exact_additive_score(model, values)


def test_exact_strings_canonical_finite_and_bounded():
    for text in ("NaN", "Infinity", "1e-18", "1.00", "-0", " 1", ".1", "9"*701, 1):
        with pytest.raises(ValueError):
            parse_exact_score(text)
    assert parse_exact_score("0.000000000000000001") == Decimal("1e-18")


def test_float_collapsed_scores_have_distinct_exact_ranks():
    model, asset = exact_fixture()
    assert asset["scores_sorted"] == [1.0, 1.0, 2.0]
    assert asset["scores_exact_decimal_sorted"] == ["1.000000000000000001", "1.000000000000000002", "2"]
    first = compare_exact(model, asset, "1.000000000000000001")
    second = compare_exact(model, asset, "1.000000000000000002")
    assert first["equal_count"] == second["equal_count"] == 1
    assert first["percentile"] < second["percentile"]
    assert first["ranking_method"] == EXACT_METHOD
    assert first["tier"] is first["absolute_risk"] is first["current_diagnosis"] is None


def test_exact_reference_requires_exact_target_no_inference_from_float():
    model, asset = exact_fixture()
    with pytest.raises(ReferenceDistributionError, match="exact_target_score_required"):
        compare_raw_score(model, 1.0, asset, expected_sha256=asset["asset_sha256"], population_label="synthetic_population")


def test_exact_float_disagreement_rejected():
    model, asset = exact_fixture()
    with pytest.raises(ReferenceDistributionError, match="scores_disagree"):
        compare_raw_score(model, 2.0, asset, expected_sha256=asset["asset_sha256"], population_label="synthetic_population",
                          raw_score_exact_decimal="1.000000000000000001")


def test_exact_rank_cannot_invent_precision_finer_than_coefficients():
    model, asset = exact_fixture()
    with pytest.raises(ReferenceDistributionError, match="not_on_fixed_weight_grid"):
        compare_raw_score(model, 1.0, asset, expected_sha256=asset["asset_sha256"], population_label="synthetic_population",
                          raw_score_exact_decimal="1.0000000000000000001")


def test_exact_reference_tampering_rejected_even_after_rehash():
    model, asset = exact_fixture()
    for mutation in ({"scores_exact_decimal_sorted": ["1", "2"]},
                     {"scores_exact_decimal_sorted": ["2", "1", "1"]},
                     {"scores_exact_decimal_sorted": ["1", "1", "999"]},
                     {"scores_exact_decimal_sorted": ["NaN", "1", "2"]},
                     {"ranking_score_method": "approximate"}):
        modified = {**copy.deepcopy(asset), **mutation}
        modified["asset_sha256"] = canonical_digest({k: v for k, v in modified.items() if k != "asset_sha256"})
        with pytest.raises(ReferenceDistributionError):
            validate_reference_distribution(model, modified, expected_sha256=modified["asset_sha256"], population_label="synthetic_population")


def test_kernel_exact_output_is_opt_in_and_qc_still_required():
    model, _ = exact_fixture()
    sample = fixture_sample()
    old = admit_result(model, sample)
    new = admit_result(model, sample, include_exact_decimal=True)
    assert "raw_score_exact_decimal" not in old
    assert new["raw_score"] == old["raw_score"]
    assert new["raw_score_exact_decimal"] == "1.000000000000000001"
    sample["calls"][0]["depth"] = 1
    rejected = admit_result(model, sample, include_exact_decimal=True)
    assert rejected["status"] == "not_rated"
    assert "raw_score_exact_decimal" not in rejected


def test_tiering_derives_exact_score_from_admitted_calls_without_enabling_tiers():
    model, asset = exact_fixture()
    policy = fixture_policy(model, asset)
    policy["minimum_reference_count"] = 3
    result = evaluate_research_disease(model, fixture_sample(), fixture_profile(), policy, asset)
    assert result["ranking_score_exact_decimal"] == "1.000000000000000001"
    assert result["status"] == "compared_research_only"
    assert result["research_tier"] is None


def test_full_target_audit_retains_other_missing_targets():
    data = panels()
    data[0]["records"][0][4] = "G,T"
    data[1]["records"] = []
    result = inspect_panel_targets(fixture_model(), data, metadata())
    assert result["model_target_count"] == 2
    assert result["status_counts"] == {"ambiguous_multiallelic_representation": 1, "exact_target_absent": 1}
    assert result["partial_score_generated"] is False


def test_public_relay_rejects_arbitrary_files_urls_and_upload_paths():
    valid = "1kGP_high_coverage_Illumina.chr2.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    assert allowed_path("/"+valid) == valid
    for path in ("/../private", "/%2E%2E/password", "/home/ubuntu/secret", "https://other.test/file", "/private.bam", "/"+valid+"?url=private"):
        with pytest.raises(ValueError):
            allowed_path(path)


def test_relay_ranges_are_capped_and_multi_ranges_rejected():
    assert bounded_range(None) == (0, CAP-1)
    assert bounded_range("bytes=100-") == (100, 100+CAP-1)
    assert bounded_range("bytes=100-120") == (100, 120)
    for value in ("bytes=-100", "bytes=100-20", "bytes=0-1,5-6", "not-range"):
        with pytest.raises(ValueError):
            bounded_range(value)
