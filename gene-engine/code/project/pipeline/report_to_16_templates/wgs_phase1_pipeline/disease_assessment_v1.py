"""Unified full-call PGS + context assessment, with research-only grades.

The point cutoffs are product hypotheses, NOT medically validated thresholds.
Missing information is handled by enumerating possible grades, not inventing
exposures or assigning everyone to medium. Production delivery is disabled.
"""
from __future__ import annotations

from collections.abc import Mapping
from itertools import product
from typing import Any

from disease_algorithm_kernel_v1 import admit_result
from disease_research_tiering_v1 import check_applicability, validate_tier_policy
from pgs_reference_distribution_v1 import (
    ReferenceDistributionError, SCOPE, canonical_digest, compare_raw_score,
    finite_number, model_binding, text,
)

SCHEMA = "disease-context-knowledge-v1"
ALGORITHM = "pgs-context-signal-assessment-v1"


def _number(value, name, lower, upper):
    value = finite_number(value, name)
    if not lower <= value <= upper:
        raise ReferenceDistributionError(f"invalid_{name}")
    return value


def genetic_points(percentile):
    p = _number(percentile, "percentile", 0, 100)
    return 0 if p < 50 else 1 if p < 95 else 2 if p < 99 else 3


def background_points(ratio):
    return 0 if ratio < .8 else 1 if ratio <= 1.5 else 2


def signal_grade(genetic, background, lifestyle):
    """Transparent research rule; never a calibrated disease probability."""
    total = genetic + background + lifestyle
    strong = sum(value >= 2 for value in (genetic, background, lifestyle))
    return "high" if total >= 5 and strong >= 2 else "low" if total <= 1 else "medium"


def _effect_points(ratio):
    return 2 if ratio >= 2 else 1 if ratio >= 1.3 else 0


def _exposure_points(groups):
    return 2 if any(value >= 2 for value in groups) or sum(value == 1 for value in groups) >= 2 else int(any(groups))


def validate_knowledge(spec, knowledge, expected_sha256):
    if not isinstance(knowledge, Mapping) or knowledge.get("schema_version") != SCHEMA:
        raise ReferenceDistributionError("context_knowledge_schema_mismatch")
    if canonical_digest(knowledge) != expected_sha256:
        raise ReferenceDistributionError("context_knowledge_hash_mismatch")
    if knowledge.get("binding") != model_binding(spec):
        raise ReferenceDistributionError("context_knowledge_model_mismatch")
    if knowledge.get("scope") != SCOPE or knowledge.get("allow_user_delivery") is not False:
        raise ReferenceDistributionError("context_personal_delivery_not_enabled")
    if knowledge.get("endpoint") != "current_disease_signal_hint":
        raise ReferenceDistributionError("context_endpoint_mismatch")
    for name in ("knowledge_id", "version", "case_definition_id", "population_label", "region", "threshold_rationale"):
        text(knowledge.get(name), name)
    if knowledge.get("input_kind") not in {"synthetic_test", "public_evidence"}:
        raise ReferenceDistributionError("context_input_kind_invalid")
    baseline = knowledge.get("baseline")
    if not isinstance(baseline, Mapping) or baseline.get("measure") != "point_prevalence":
        raise ReferenceDistributionError("context_needs_point_prevalence_not_incidence")
    if baseline.get("case_definition_id") != knowledge["case_definition_id"]:
        raise ReferenceDistributionError("baseline_case_definition_mismatch")
    for name in ("source_id", "reference_population_id"):
        text(baseline.get(name), name)
    _number(baseline.get("reference_prevalence"), "reference_prevalence", 1e-12, 1)
    adjusted = baseline.get("stratified_factors")
    if not isinstance(adjusted, list) or set(adjusted) != {"age", "sex"} or len(adjusted) != 2:
        raise ReferenceDistributionError("baseline_requires_joint_age_sex_strata")
    strata = baseline.get("strata")
    if not isinstance(strata, list) or not strata:
        raise ReferenceDistributionError("baseline_strata_missing")
    ids = set()
    for row in strata:
        if not isinstance(row, Mapping):
            raise ReferenceDistributionError("invalid_baseline_stratum")
        identifier = text(row.get("stratum_id"), "stratum_id")
        if identifier in ids:
            raise ReferenceDistributionError("duplicate_stratum_id")
        ids.add(identifier)
        if row.get("sex") not in {"female", "male"}:
            raise ReferenceDistributionError("invalid_stratum_sex")
        ages = row.get("age_range")
        if not isinstance(ages, list) or len(ages) != 2:
            raise ReferenceDistributionError("invalid_stratum_age_range")
        low = _number(ages[0], "stratum_age_min", 0, 130)
        high = _number(ages[1], "stratum_age_max", 0, 131)
        if low >= high:
            raise ReferenceDistributionError("invalid_stratum_age_range")
        _number(row.get("prevalence"), "stratum_prevalence", 1e-12, 1)
    # No priority-based fallback: overlapping marginal/joint rows are ambiguous.
    for index, first in enumerate(strata):
        for second in strata[index + 1:]:
            same_sex = first["sex"] == second["sex"] or "any" in {first["sex"], second["sex"]}
            overlaps = max(first["age_range"][0], second["age_range"][0]) < min(first["age_range"][1], second["age_range"][1])
            if same_sex and overlaps:
                raise ReferenceDistributionError("overlapping_baseline_strata")
    factors = knowledge.get("lifestyle_factors")
    if not isinstance(factors, list) or len(factors) > 16:
        raise ReferenceDistributionError("invalid_lifestyle_factor_catalog")
    ids = set()
    for factor in factors:
        if not isinstance(factor, Mapping):
            raise ReferenceDistributionError("invalid_lifestyle_factor")
        identifier = text(factor.get("factor_id"), "factor_id")
        if identifier in ids or identifier in adjusted:
            raise ReferenceDistributionError("duplicate_or_baseline_counted_factor")
        ids.add(identifier)
        for name in ("correlation_group", "source_id"):
            text(factor.get(name), name)
        if factor.get("measure") != "adjusted_current_prevalence_ratio" or factor.get("case_definition_id") != knowledge["case_definition_id"]:
            raise ReferenceDistributionError("lifestyle_endpoint_or_case_mismatch")
        _number(factor.get("ratio"), "lifestyle_ratio", 0, 1000)
    return knowledge


def select_background(knowledge, profile):
    age = _number(profile.get("age"), "age", 0, 130)
    sex = profile.get("sex")
    strata = knowledge["baseline"]["strata"]
    candidates = [row for row in strata if row["age_range"][0] <= age < row["age_range"][1]
                  and (row["sex"] == "any" or row["sex"] == sex)]
    if len(candidates) != 1:
        return None
    row = candidates[0]
    ratio = row["prevalence"] / knowledge["baseline"]["reference_prevalence"]
    return {"points": background_points(ratio), "stratum_id": row["stratum_id"],
            "prevalence_ratio": ratio, "population_prevalence": row["prevalence"],
            "source_id": knowledge["baseline"]["source_id"],
            "explanation": "按年龄、性别选择同一调查的人群现患率；不是个人患病概率。"}


def evaluate_lifestyle(knowledge, profile):
    values = profile.get("lifestyle", {})
    if not isinstance(values, Mapping):
        raise ReferenceDistributionError("invalid_lifestyle_answers")
    factors = knowledge["lifestyle_factors"]
    groups_low, groups_high, missing, confirmed = {}, {}, [], []
    for factor in factors:
        identifier, group = factor["factor_id"], factor["correlation_group"]
        answer = values.get(identifier)
        if answer is not None and type(answer) is not bool:
            raise ReferenceDistributionError("lifestyle_answer_must_be_boolean_or_null")
        points = _effect_points(factor["ratio"])
        lower = points if answer is True else 0
        upper = points if answer is not False else 0
        groups_low[group] = max(groups_low.get(group, 0), lower)
        groups_high[group] = max(groups_high.get(group, 0), upper)
        if answer is None:
            missing.append(identifier)
        if answer is True:
            confirmed.append({"factor_id": identifier, "points": points,
                              "source_id": factor["source_id"], "correlation_group": group})
    low, high = _exposure_points(groups_low.values()), _exposure_points(groups_high.values())
    return {"points_range": [low, high], "missing_fields": missing,
            "confirmed_factors": confirmed, "group_points": groups_low,
            "explanation": "同一相关组取最强一项，不重复累计；未填写不视为没有暴露。"}


def evaluate_disease_assessment(spec, sample, profile, policy, reference, knowledge, *, knowledge_sha256):
    """Shared entry: anatomy/age -> full signed PGS -> rank -> KB -> grade.

    No input or fixture can enable user delivery in this implementation.
    """
    policy = validate_tier_policy(spec, policy)
    knowledge = validate_knowledge(spec, knowledge, knowledge_sha256)
    if knowledge["population_label"] != policy["population_label"]:
        raise ReferenceDistributionError("context_population_binding_mismatch")
    result: dict[str, Any] = {
        "algorithm_version": ALGORITHM, "condition_id": spec["condition_id"],
        "scope": SCOPE, "status": "not_rated", "tier": None, "research_tier": None,
        "absolute_risk": None, "current_diagnosis": None, "allow_user_delivery": False,
        "clinical_performance_evaluated": False, "thresholds_medically_validated": False,
        "model_binding": model_binding(spec), "policy_sha256": canonical_digest(policy),
        "knowledge_sha256": knowledge_sha256, "missing_fields": [],
    }
    failed = check_applicability(policy, profile)
    if failed:
        return {**result, "status": failed[0], "reason": failed[1]}
    if not isinstance(sample, Mapping):
        return {**result, "reason": "score_input_missing_or_invalid"}
    if knowledge["input_kind"] == "synthetic_test" and sample.get("input_kind") != "synthetic_test":
        return {**result, "reason": "synthetic_knowledge_requires_synthetic_target"}
    if profile.get("region") != knowledge["region"]:
        return {**result, "status": "needs_data" if not profile.get("region") else "out_of_scope",
                "reason": "context_region_missing_or_unmatched", "missing_fields": ["region"] if not profile.get("region") else []}
    scored = admit_result(spec, sample, include_exact_decimal=True)
    if scored["status"] != "scored_research_only":
        return {**result, "reason": "score_input_or_model_not_admitted",
                "not_rated_reasons": scored.get("not_rated_reasons", [])}
    result["raw_score"] = scored["raw_score"]
    if reference is None:
        return {**result, "reason": "reference_distribution_missing"}
    if not isinstance(reference, Mapping):
        return {**result, "reason": "reference_distribution_invalid"}
    if reference.get("synthetic") is True and sample.get("input_kind") != "synthetic_test":
        return {**result, "reason": "synthetic_reference_requires_synthetic_target"}
    try:
        comparison = compare_raw_score(spec, scored["raw_score"], reference,
            expected_sha256=policy["reference_sha256"], population_label=policy["population_label"],
            raw_score_exact_decimal=scored["raw_score_exact_decimal"])
    except ReferenceDistributionError as error:
        return {**result, "reason": str(error)}
    result["genetic_comparison"] = comparison
    if comparison.get("source_method_equivalence_verified") is False:
        return {**result, "status": "compared_research_only", "reason": "public_panel_input_method_not_validated_for_target_tiering"}
    if comparison["reference_count"] < policy["minimum_reference_count"]:
        return {**result, "reason": "reference_count_below_policy_minimum"}
    if comparison["outside_observed_range"]:
        return {**result, "reason": "score_outside_observed_reference_range"}
    try:
        background = select_background(knowledge, profile)
    except ReferenceDistributionError:
        return {**result, "status": "needs_data", "reason": "age_missing_or_invalid", "missing_fields": ["age"]}
    if background is None:
        missing = ["sex"] if profile.get("sex") not in {"female", "male"} else []
        return {**result, "status": "needs_data" if missing else "out_of_scope",
                "reason": "matched_joint_baseline_missing", "missing_fields": missing}
    lifestyle = evaluate_lifestyle(knowledge, profile)
    p = comparison["percentile"]
    left, right = comparison["percentile_tie_range"]
    genetic_options = {genetic_points(p)}
    # A tied block spans a range of ranks. Include both sides of any crossed cut.
    for cut in (50, 95, 99):
        if left < cut < right:
            genetic_options.update({genetic_points(cut), genetic_points(cut - 1e-8)})
    possibilities = {signal_grade(g, background["points"], l)
                     for g, l in product(genetic_options, range(lifestyle["points_range"][0], lifestyle["points_range"][1] + 1))}
    result.update({"components": {"genetic": {"points": genetic_points(p), "possible_points": sorted(genetic_options)},
                                    "background": background, "lifestyle": lifestyle},
                   "missing_fields": [f"lifestyle.{name}" for name in lifestyle["missing_fields"]],
                   "possible_research_tiers": sorted(possibilities, key=("low", "medium", "high").index),
                   "threshold_rationale": knowledge["threshold_rationale"]})
    if len(possibilities) != 1:
        return {**result, "status": "needs_data" if lifestyle["missing_fields"] else "not_rated",
                "reason": "missing_lifestyle_changes_grade" if lifestyle["missing_fields"] else "tied_ranks_change_grade"}
    grade = next(iter(possibilities))
    points = result["components"]
    explanation = (f"遗传评分位于参考组第 {p:.2f} 百分位；遗传提示 {points['genetic']['points']} 分，"
                   f"年龄和性别人群背景 {background['points']} 分，已知生活因素 {lifestyle['points_range'][0]} 分。"
                   f"按研发规则为{dict(low='低', medium='中', high='高')[grade]}档；不是当前患病概率或诊断。")
    return {**result, "status": "assessed_research_only", "reason": "context_signal_rules_not_clinical_risk",
            "research_tier": grade, "explanation": explanation,
            "report_preview": {"label": f"{dict(low='低', medium='中', high='高')[grade]}档（研发验证）",
                               "explanation": explanation, "deliverable_to_user": False}}
