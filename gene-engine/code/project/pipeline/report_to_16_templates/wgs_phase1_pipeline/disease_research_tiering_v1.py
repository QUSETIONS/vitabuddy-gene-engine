"""Configuration-driven research grading of genetic score ranks only.

The displayed experiment labels are not calibrated disease risks. No coefficients
for age/lifestyle, clinical thresholds, or probabilities are invented here.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from disease_algorithm_kernel_v1 import admit_result
from pgs_exact_arithmetic_v1 import EXACT_METHOD
from pgs_reference_distribution_v1 import (
    ReferenceDistributionError, SCOPE, canonical_digest, compare_raw_score, finite_number, model_binding, text,
)

SCHEMA = "disease-research-tier-policy-v1"


def classify_percentile(percentile: float, low: float, high: float) -> str:
    percentile = finite_number(percentile, "percentile")
    low, high = finite_number(low, "low_threshold"), finite_number(high, "high_threshold")
    if not 0 <= percentile <= 100 or not 0 < low < high < 100:
        raise ReferenceDistributionError("invalid_percentile_or_thresholds")
    return "low" if percentile < low else "high" if percentile >= high else "medium"


def validate_tier_policy(spec: Mapping[str, Any], policy: Mapping[str, Any]) -> dict[str, Any]:
    if not isinstance(policy, Mapping) or policy.get("schema_version") != SCHEMA:
        raise ReferenceDistributionError("tier_policy_schema_mismatch")
    if policy.get("scope") != SCOPE or policy.get("allow_user_delivery") is not False:
        raise ReferenceDistributionError("personal_tiering_not_enabled")
    if policy.get("binding") != model_binding(spec):
        raise ReferenceDistributionError("tier_policy_model_binding_mismatch")
    if policy.get("basis") != "genetic_score_percentile" or policy.get("endpoint") != "genetic_score_rank":
        raise ReferenceDistributionError("unsupported_tier_endpoint")
    text(policy.get("policy_id"), "policy_id")
    text(policy.get("policy_version"), "policy_version")
    text(policy.get("threshold_rationale"), "threshold_rationale")
    text(policy.get("reference_sha256"), "reference_sha256")
    text(policy.get("population_label"), "population_label")
    low = finite_number(policy.get("low_upper_exclusive"), "low_threshold")
    high = finite_number(policy.get("high_lower_inclusive"), "high_threshold")
    if not 0 < low < high < 100:
        raise ReferenceDistributionError("invalid_tier_threshold_order")
    minimum = policy.get("minimum_reference_count")
    if type(minimum) is not int or minimum < 2:
        raise ReferenceDistributionError("invalid_minimum_reference_count")
    applicability = policy.get("applicability")
    if not isinstance(applicability, Mapping):
        raise ReferenceDistributionError("applicability_rules_missing")
    anatomy = applicability.get("required_anatomy", [])
    if not isinstance(anatomy, list) or any(not isinstance(a, str) or not a.strip() for a in anatomy) or len(set(anatomy)) != len(anatomy):
        raise ReferenceDistributionError("invalid_anatomy_rules")
    age_range = applicability.get("age_range")
    if age_range is not None:
        if not isinstance(age_range, list) or len(age_range) != 2:
            raise ReferenceDistributionError("invalid_age_range")
        ages = [finite_number(value, "age_range") for value in age_range]
        if not 0 <= ages[0] <= ages[1] <= 130:
            raise ReferenceDistributionError("invalid_age_range")
    return dict(policy)


def _empty(policy: Mapping[str, Any], status: str, reason: str) -> dict[str, Any]:
    return {
        "status": status, "reason": reason, "scope": SCOPE,
        "condition_id": policy["binding"]["condition_id"],
        "model_id": policy["binding"]["model_id"],
        "model_version": policy["binding"]["model_version"],
        "model_spec_sha256": policy["binding"]["model_spec_sha256"],
        "policy_id": policy["policy_id"], "policy_version": policy["policy_version"],
        "policy_sha256": canonical_digest(policy),
        "tier": None, "research_tier": None, "percentile": None, "raw_score": None,
        "absolute_risk": None, "current_diagnosis": None,
        "personal_tiering_enabled": False, "clinical_performance_evaluated": False,
    }


def check_applicability(policy: Mapping[str, Any], profile: Mapping[str, Any]) -> tuple[str, str] | None:
    if not isinstance(profile, Mapping):
        return "needs_data", "personal_profile_missing"
    rules = policy["applicability"]
    anatomy = profile.get("anatomy", {})
    if not isinstance(anatomy, Mapping):
        return "needs_data", "anatomy_information_missing"
    # Explicit absence takes precedence over unknown fields; never infer anatomy
    # from a name, title, sex label, or the genetic score.
    if any(anatomy.get(organ) is False for organ in rules.get("required_anatomy", [])):
        return "not_applicable", "required_anatomy_absent"
    if any(anatomy.get(organ) is not True for organ in rules.get("required_anatomy", [])):
        return "needs_data", "required_anatomy_unknown"
    if rules.get("age_range") is not None:
        try:
            age = finite_number(profile.get("age"), "age")
        except ReferenceDistributionError:
            return "needs_data", "age_missing_or_invalid"
        if age < 0 or age > 130:
            return "needs_data", "age_missing_or_invalid"
        if not rules["age_range"][0] <= age <= rules["age_range"][1]:
            return "out_of_scope", "age_outside_model_scope"
    if not profile.get("population_assignment_reference"):
        return "needs_data", "population_assignment_reference_missing"
    if profile.get("reference_population_label") != policy["population_label"]:
        return "out_of_scope", "reference_population_mismatch"
    return None


def evaluate_research_disease(
    spec: Mapping[str, Any], sample: Mapping[str, Any], profile: Mapping[str, Any],
    policy: Mapping[str, Any], reference: Mapping[str, Any] | None,
) -> dict[str, Any]:
    """Run applicability, existing QC/scoring, reference comparison, then grading.

    There is intentionally no production escape hatch. `tier` remains null;
    experimental labels live in `research_tier` only.
    """
    policy = validate_tier_policy(spec, policy)
    failed = check_applicability(policy, profile)
    if failed:
        return _empty(policy, *failed)
    exact_needed = isinstance(reference, Mapping) and reference.get("ranking_score_method") == EXACT_METHOD
    scored = admit_result(spec, sample, include_exact_decimal=exact_needed)
    if scored["status"] != "scored_research_only":
        result = _empty(policy, "not_rated", "score_input_or_model_not_admitted")
        return {**result, "not_rated_reasons": scored.get("not_rated_reasons", [])}
    if reference is None:
        return {**_empty(policy, "not_rated", "reference_distribution_missing"),
                "raw_score": scored["raw_score"]}
    if isinstance(reference, Mapping) and reference.get("synthetic") is True and sample.get("input_kind") != "synthetic_test":
        return {**_empty(policy, "not_rated", "synthetic_reference_requires_synthetic_target"),
                "raw_score": scored["raw_score"]}
    try:
        comparison = compare_raw_score(spec, scored["raw_score"], reference,
            expected_sha256=policy["reference_sha256"], population_label=policy["population_label"],
            raw_score_exact_decimal=scored.get("raw_score_exact_decimal"))
    except ReferenceDistributionError as error:
        return {**_empty(policy, "not_rated", str(error)), "raw_score": scored["raw_score"]}
    result = {**_empty(policy, "compared_research_only", "reference_comparison_only"), **comparison}
    if comparison.get("source_method_equivalence_verified") is False:
        return {**result, "status": "compared_research_only",
                "reason": "public_panel_input_method_not_validated_for_target_tiering"}
    if comparison["reference_count"] < policy["minimum_reference_count"]:
        return {**result, "status": "not_rated", "reason": "reference_count_below_policy_minimum"}
    percentile = comparison["percentile"]
    low, high = policy["low_upper_exclusive"], policy["high_lower_inclusive"]
    grade = classify_percentile(percentile, low, high)
    # Midrank is explicit. Do not pretend a tied block crossing a cut has a
    # medically validated rank-based category.
    tie_low, tie_high = comparison["percentile_tie_range"]
    if any(tie_low < cut < tie_high for cut in (low, high)):
        return {**result, "status": "not_rated", "reason": "tied_reference_block_crosses_threshold"}
    return {
        **result, "status": "tiered_research_only", "reason": "experimental_rank_thresholds",
        "research_tier": grade, "tier_basis": "genetic_score_rank_not_disease_probability",
        "threshold_rationale": policy["threshold_rationale"],
        "explanation": f"遗传评分在指定参照组中的百分位为 {percentile:.2f}；按研究配置归为{dict(low='低', medium='中', high='高')[grade]}档。这不是患病概率或当前诊断。",
        "lifestyle_factors_used": False, "age_used_as_risk_coefficient": False,
    }
