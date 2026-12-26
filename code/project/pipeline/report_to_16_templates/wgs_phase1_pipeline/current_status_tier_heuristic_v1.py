"""Research-only low/medium/high tiers for current-disease risk signals.

This module executes the rules in CURRENT_STATUS_RISK_TIER_HEURISTIC_V1.md.
It does not estimate an absolute probability, diagnose disease, read a VCF, or
override current_status_pgs_v1.py's approved-model gate. The caller must supply
already-harmonized PGS percentiles and evidence-backed prevalence inputs.

The procedure is versioned and explicit for auditability. See Kassis et al.,
Scientific Agent Skills (arXiv:2609.00065); that paper supports procedural
documentation, not the medical validity of this heuristic or its cut points.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any


class TierInputError(ValueError):
    """Raised when supplied evidence is malformed or incompatible."""


def _text(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise TierInputError(f"{name} must be a non-empty string")
    return value.strip()


def _number(value: Any, name: str, minimum: float, maximum: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TierInputError(f"{name} must be numeric")
    result = float(value)
    if not math.isfinite(result) or not minimum <= result <= maximum:
        raise TierInputError(f"{name} must be between {minimum} and {maximum}")
    return result


def _no_tier(status: str, reason: str) -> dict[str, Any]:
    return {
        "semantic": "current_disease_risk_hint",
        "status": status,
        "tier": None,
        "tier_label": None,
        "score": None,
        "components": None,
        "reason": reason,
        "scope": "research_only_not_for_user_delivery",
        "absolute_probability": None,
    }


def score_current_prevalence_background(
    target_prevalence: float, reference_prevalence: float,
) -> dict[str, Any]:
    """Score the target/reference point-prevalence ratio as B=0, 1, or 2."""
    target = _number(target_prevalence, "target point prevalence", 1e-12, 1)
    reference = _number(reference_prevalence, "reference point prevalence", 1e-12, 1)
    ratio = target / reference
    points = 0 if ratio < 0.8 else 1 if ratio <= 1.5 else 2
    return {"points": points, "prevalence_ratio": ratio}


def _check_pgs(
    pgs: Any, *, condition_id: str, case_id: str, population_id: str,
) -> tuple[int, str, dict[str, Any]]:
    if not isinstance(pgs, Mapping):
        raise TierInputError("pgs must be an object")
    if pgs.get("condition_id") != condition_id:
        raise TierInputError("PGS condition does not match the requested disease")
    if pgs.get("case_definition_id") != case_id:
        raise TierInputError("PGS uses a different disease case definition")
    if pgs.get("target_population_id") != population_id:
        raise TierInputError("PGS does not target the requested population")
    if pgs.get("target_outcome") != "current_diagnosis":
        raise TierInputError("PGS must target current diagnosis, not future incidence or a trait")
    if pgs.get("population_match") is not True:
        raise TierInputError("PGS percentile must use a matched reference population")
    reference_id = _text(pgs.get("reference_distribution_id"), "PGS reference_distribution_id")
    raw_score: float | None = None
    reference_n: int | None = None
    if pgs.get("percentile") is not None:
        percentile = _number(pgs.get("percentile"), "PGS percentile", 0, 100)
        percentile_method = "supplied_matched_percentile"
    else:
        raw_score = _number(pgs.get("raw_weighted_score"), "raw weighted PGS", -1e12, 1e12)
        distribution = pgs.get("reference_distribution")
        if not isinstance(distribution, Mapping):
            raise TierInputError("raw PGS score needs a matching empirical reference distribution")
        for field, expected in (
            ("condition_id", condition_id),
            ("case_definition_id", case_id),
            ("target_population_id", population_id),
            ("reference_id", reference_id),
        ):
            if distribution.get(field) != expected:
                raise TierInputError(f"PGS reference distribution has mismatched {field}")
        if distribution.get("target_outcome") != "current_diagnosis":
            raise TierInputError("PGS reference distribution is not for current diagnosis")
        if distribution.get("population_match") is not True:
            raise TierInputError("PGS reference distribution is not population-matched")
        if distribution.get("independent_of_assessed_sample") is not True:
            raise TierInputError("PGS reference distribution must be independent of the assessed sample")
        _text(distribution.get("source_id"), "PGS reference source_id")
        _text(distribution.get("reference_group_id"), "PGS reference_group_id")
        if distribution.get("percentile_method") != "empirical_midrank":
            raise TierInputError("unsupported PGS reference percentile method")
        reference_scores = distribution.get("reference_scores")
        reference_n = distribution.get("reference_sample_count")
        if (not isinstance(reference_scores, list) or len(reference_scores) < 2
                or isinstance(reference_n, bool) or not isinstance(reference_n, int)
                or reference_n != len(reference_scores)):
            raise TierInputError("PGS reference scores and sample count are missing or inconsistent")
        parsed_scores = [
            _number(score, f"PGS reference score {index}", -1e12, 1e12)
            for index, score in enumerate(reference_scores)
        ]
        if min(parsed_scores) > raw_score or max(parsed_scores) < raw_score:
            raise TierInputError("raw PGS score is outside the reference distribution; do not extrapolate")
        below = sum(score < raw_score for score in parsed_scores)
        tied = sum(score == raw_score for score in parsed_scores)
        percentile = 100.0 * (below + tied / 2.0) / reference_n
        percentile_method = "empirical_midrank"
    if percentile < 50:
        points, label = 0, "低于参考人群中位数"
    elif percentile < 95:
        points, label = 1, "参考人群第50至95百分位"
    elif percentile < 99:
        points, label = 2, "参考人群第95至99百分位"
    else:
        points, label = 3, "参考人群第99百分位及以上"
    return points, f"{label}（{percentile:g}百分位；参考集 {reference_id}）", {
        "raw_weighted_score": raw_score,
        "percentile": percentile,
        "reference_distribution_id": reference_id,
        "reference_sample_count": reference_n,
        "percentile_method": percentile_method,
    }


def _check_baseline(baseline: Any, *, condition_id: str) -> tuple[int, float, str, str, str]:
    if not isinstance(baseline, Mapping):
        raise TierInputError("baseline must be an object")
    if baseline.get("condition_id") != condition_id:
        raise TierInputError("baseline condition does not match the requested disease")
    if baseline.get("measure") != "point_prevalence":
        raise TierInputError("baseline must be current point prevalence, not future incidence")
    if baseline.get("target_outcome") != "current_diagnosis":
        raise TierInputError("baseline target_outcome must be current_diagnosis")
    if baseline.get("population_match") is not True:
        raise TierInputError("baseline must be applicable to the assessed population")
    source_id = _text(baseline.get("source_id"), "baseline source_id")
    case_id = _text(baseline.get("case_definition_id"), "baseline case_definition_id")
    reference_population_id = _text(
        baseline.get("reference_population_id"), "baseline reference_population_id"
    )
    background = score_current_prevalence_background(
        baseline.get("target_prevalence"), baseline.get("reference_prevalence")
    )
    target_population_id = _text(baseline.get("target_population_id"), "baseline target_population_id")
    return (
        background["points"], background["prevalence_ratio"], source_id,
        f"{case_id}; 对照人群 {reference_population_id}", target_population_id,
    )


def _check_lifestyle(lifestyle: Any, *, condition_id: str, case_id: str) -> tuple[int | None, list[str], str]:
    if not isinstance(lifestyle, Mapping):
        raise TierInputError("lifestyle must be an object with status and factors")
    status = lifestyle.get("status")
    if status not in {"complete", "partial", "not_applicable", "missing"}:
        raise TierInputError("lifestyle.status must be complete, partial, not_applicable, or missing")
    factors = lifestyle.get("factors", [])
    if not isinstance(factors, list):
        raise TierInputError("lifestyle.factors must be a list")
    if status in {"not_applicable", "missing"} and factors:
        raise TierInputError("not_applicable/missing lifestyle data cannot contain scored factors")
    if status == "not_applicable":
        return 0, [], "不适用"
    if status == "missing":
        return None, [], "未填写"

    ids: set[str] = set()
    moderate_count = 0
    strong_ids: list[str] = []
    for factor in factors:
        if not isinstance(factor, Mapping):
            raise TierInputError("each lifestyle factor must be an object")
        factor_id = _text(factor.get("factor_id"), "lifestyle factor_id")
        if factor.get("condition_id") != condition_id:
            raise TierInputError(f"{factor_id} is not linked to the requested disease")
        if factor_id in ids:
            raise TierInputError(f"duplicate lifestyle factor: {factor_id}")
        ids.add(factor_id)
        if factor.get("measure") != "adjusted_current_prevalence_ratio":
            raise TierInputError(f"{factor_id} must use an adjusted current-disease prevalence ratio")
        if factor.get("target_outcome") != "current_diagnosis":
            raise TierInputError(f"{factor_id} is not evidence about current disease")
        if factor.get("case_definition_id") != case_id:
            raise TierInputError(f"{factor_id} uses a different disease case definition")
        if factor.get("population_match") is not True:
            raise TierInputError(f"{factor_id} evidence population is not matched")
        _text(factor.get("source_id"), f"{factor_id} source_id")
        ratio = _number(factor.get("ratio"), f"{factor_id} prevalence ratio", 0, 1000)
        if ratio >= 2:
            strong_ids.append(factor_id)
        elif ratio >= 1.3:
            moderate_count += 1

    points = 2 if strong_ids or moderate_count >= 2 else int(moderate_count == 1)
    if status == "partial":
        return points, strong_ids, "部分已知，其余未填写"
    return points, strong_ids, "已填写完整" if factors else "已填写完整，未发现纳入评分的暴露"


def grade_current_status_heuristic_v1(evidence: Mapping[str, Any]) -> dict[str, Any]:
    """Return a transparent research tier from validated, precomputed evidence.

    Required top-level fields: ``condition_id``, ``target_type``, ``eligibility_status``,
    ``pgs``, ``baseline``, and ``lifestyle``. Missing PGS or baseline evidence
    produces no tier; missing lifestyle evidence prevents a low tier but does
    not erase independently supported high signals. This function is never a
    substitute for an approved, calibrated current-disease probability model.
    """
    if not isinstance(evidence, Mapping):
        raise TierInputError("evidence must be an object")
    condition_id = _text(evidence.get("condition_id"), "condition_id")
    if evidence.get("target_type") != "current_disease":
        raise TierInputError("this tierer only accepts current-disease targets")
    eligibility = evidence.get("eligibility_status")
    if eligibility != "eligible":
        if eligibility not in {"not_applicable", "out_of_scope"}:
            raise TierInputError("eligibility_status must be eligible, not_applicable, or out_of_scope")
        return _no_tier("not_tiered_out_of_scope", "疾病或人群不适用，不打低/中/高等级。")
    if evidence.get("pgs") is None:
        return _no_tier("not_tiered_missing_pgs", "缺少可匹配的当前患病 PGS 百分位，暂不打等级。")
    if evidence.get("baseline") is None:
        return _no_tier("not_tiered_missing_baseline", "缺少适用的当前患病率基线，暂不打等级。")

    baseline_points, baseline_ratio, baseline_source, baseline_case, population_id = _check_baseline(
        evidence["baseline"], condition_id=condition_id
    )
    case_id = _text(evidence["baseline"].get("case_definition_id"), "baseline case_definition_id")
    genetic_points, genetic_reason, genetic_detail = _check_pgs(
        evidence["pgs"], condition_id=condition_id, case_id=case_id, population_id=population_id
    )
    lifestyle_points, lifestyle_strong_ids, lifestyle_status = _check_lifestyle(
        evidence.get("lifestyle"), condition_id=condition_id, case_id=case_id
    )
    known_lifestyle_points = lifestyle_points or 0
    known_total = genetic_points + baseline_points + known_lifestyle_points
    lifestyle_incomplete = evidence["lifestyle"]["status"] in {"partial", "missing"}
    strong_dimensions = [
        name for name, points in (
            ("genetic", genetic_points),
            ("population_background", baseline_points),
            ("lifestyle", lifestyle_points),
        ) if points is not None and points >= 2
    ]
    high_signal_count = len(strong_dimensions)

    if known_total >= 5 and high_signal_count >= 2:
        tier = "high"
        tier_label = "高"
        reason = "遗传、人群背景或已确认生活因素中，至少两个方面同时出现强信号。"
    elif known_total <= 1 and not lifestyle_incomplete:
        tier = "low"
        tier_label = "低"
        reason = "已评估的遗传、人群背景和生活因素信号均较低。低风险不等于不会患病。"
    else:
        tier = "medium"
        tier_label = "中"
        if lifestyle_incomplete:
            reason = "目前按中档提示：生活因素信息不完整，不能据此判低；这不代表已观察到中等生活风险。"
        elif high_signal_count < 2 and known_total >= 5:
            reason = "总分虽高，但强信号只来自一个方面，因此不单凭一个信号判高。"
        else:
            reason = "存在一定风险提示，但未达到低档条件或多个强信号同时出现的高档条件。"

    max_total = genetic_points + baseline_points + (
        2 if lifestyle_incomplete else known_lifestyle_points
    )
    if lifestyle_points is None:
        lifestyle_display: dict[str, Any] = {
            "points": None,
            "status": lifestyle_status,
            "known_strong_factors": [],
        }
    else:
        lifestyle_display = {
            "points": lifestyle_points,
            "status": lifestyle_status,
            "known_strong_factors": lifestyle_strong_ids,
        }

    return {
        "semantic": "current_disease_risk_hint",
        "status": "research_only_tiered",
        "tier": tier,
        "tier_label": tier_label,
        "score": {"known": known_total, "minimum": known_total, "maximum": max_total},
        "components": {
            "genetic": {"points": genetic_points, "reason": genetic_reason, **genetic_detail},
            "population_background": {
                "points": baseline_points,
                "target_to_reference_prevalence_ratio": round(baseline_ratio, 6),
                "reason": f"现患率对照比；来源 {baseline_source}；{baseline_case}",
            },
            "lifestyle": lifestyle_display,
        },
        "strong_dimensions": strong_dimensions,
        "reason": reason,
        "scope": "research_only_not_for_user_delivery",
        "absolute_probability": None,
    }
