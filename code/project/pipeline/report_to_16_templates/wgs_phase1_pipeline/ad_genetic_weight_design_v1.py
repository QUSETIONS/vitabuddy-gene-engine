"""Research-only AD weighting prototype centered on APOE diplotype.

The APOE log-odds inputs are taken from a Taiwan Chinese case-control study.
This module translates them to a small internal-point scale; it is not a
calibrated probability model, diagnostic test, or production-ready PGS.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from current_status_tier_heuristic_v1 import score_current_prevalence_background


PIPELINE_ROOT = Path(__file__).resolve().parents[1]
BASELINE_PATH = (
    PIPELINE_ROOT / "knowledge_base" / "derived" / "current_status_baselines"
    / "china_ad_point_prevalence_2015.json"
)

# Taiwan Chinese study: ε3/ε3 is the reference; ε3/ε4 OR=2.24,
# ε4/ε4 OR=7.21, and all ε4 carriers OR=2.52. The e2/e2 and e2/e3
# estimates were not statistically significant, so they are not treated as
# protective. For e2/e4, use the pooled one-or-more-copy carrier estimate.
APOE_GENOTYPE_ODDS_RATIOS = {
    "e2/e2": 1.0,
    "e2/e3": 1.0,
    "e2/e4": 2.52,
    "e3/e3": 1.0,
    "e3/e4": 2.24,
    "e4/e4": 7.21,
}
LOG_OR_TO_INTERNAL_POINTS = 1.5

LIFESTYLE_STATUSES = {"complete", "partial", "missing", "not_applicable"}


def _normalize_diplotype(value: Any) -> str:
    if not isinstance(value, str):
        raise ValueError("APOE diplotype must be a string such as e3/e4")
    alleles = value.strip().lower().replace("ε", "e").replace("-", "/").split("/")
    if len(alleles) != 2 or any(allele not in {"e2", "e3", "e4"} for allele in alleles):
        raise ValueError("APOE diplotype must contain two of e2, e3, and e4")
    return "/".join(sorted(alleles, key=lambda allele: int(allele[1:])))


def score_ad_apoe_weight_v1(diplotype: str) -> dict[str, Any]:
    """Translate a known APOE diplotype into a log-OR and G points.

    The points are an internal scale: round(1.5 * ln(OR)), clamped to 0..3.
    They are not probability units or calibrated percentiles.
    """
    normalized = _normalize_diplotype(diplotype)
    odds_ratio = APOE_GENOTYPE_ODDS_RATIOS[normalized]
    log_or = math.log(odds_ratio)
    genetic_points = max(0, min(3, int(math.floor(log_or * LOG_OR_TO_INTERNAL_POINTS + 0.5))))
    return {
        "diplotype": normalized,
        "odds_ratio_source_value": odds_ratio,
        "log_odds_weight": log_or,
        "internal_weight_scale": LOG_OR_TO_INTERNAL_POINTS,
        "genetic_points_G": genetic_points,
        "weight_source": "taiwan_chinese_case_control_apoe_genotype_or",
        "scope": "research_only_not_for_user_delivery",
    }


def _age_background_points(age_band: str) -> tuple[int, float, str]:
    baseline = json.loads(BASELINE_PATH.read_text(encoding="utf-8"))
    reference = float(baseline["overall"]["prevalence_percent"]) / 100.0
    for row in baseline["age_marginal_strata"]:
        if row["label"] == age_band:
            target = float(row["prevalence_percent"]) / 100.0
            result = score_current_prevalence_background(target, reference)
            return result["points"], result["prevalence_ratio"], baseline["record_id"]
    raise ValueError("age_band is outside the available 2015 China AD reference strata")


def grade_ad_weight_design_v1(
    *,
    apoe_diplotype: str | None,
    age_band: str,
    lifestyle_status: str,
    lifestyle_points: int | None,
) -> dict[str, Any]:
    """Return an illustrative tier from the AD pilot rules.

    lifestyle_points must already be determined by the disease-specific
    lifestyle evidence layer. This function never treats missing answers as 0.
    """
    if apoe_diplotype is None:
        return {
            "tier": None,
            "status": "not_tiered_missing_apoe",
            "reason": "缺少可判读的 APOE 双倍型，不把缺失基因型当作低风险。",
            "absolute_probability": None,
            "scope": "research_only_not_for_user_delivery",
        }
    if lifestyle_status not in LIFESTYLE_STATUSES:
        raise ValueError("lifestyle_status must be complete, partial, missing, or not_applicable")
    if lifestyle_status == "not_applicable":
        if lifestyle_points not in {None, 0}:
            raise ValueError("not_applicable lifestyle data must not carry risk points")
        lifestyle_points = 0
    elif lifestyle_status in {"missing", "partial"}:
        if lifestyle_points is not None and (
            isinstance(lifestyle_points, bool)
            or not isinstance(lifestyle_points, int)
            or not 0 <= lifestyle_points <= 2
        ):
            raise ValueError("known lifestyle_points must be an integer from 0 to 2")
    elif (
        lifestyle_points is None
        or isinstance(lifestyle_points, bool)
        or not isinstance(lifestyle_points, int)
        or not 0 <= lifestyle_points <= 2
    ):
        raise ValueError("complete/not_applicable lifestyle data needs integer points from 0 to 2")

    apoe = score_ad_apoe_weight_v1(apoe_diplotype)
    background_points, prevalence_ratio, baseline_source = _age_background_points(age_band)
    known_lifestyle_points = lifestyle_points or 0
    known_total = apoe["genetic_points_G"] + background_points + known_lifestyle_points
    lifestyle_incomplete = lifestyle_status in {"partial", "missing"}
    strong_dimensions = sum(
        points is not None and points >= 2
        for points in (apoe["genetic_points_G"], background_points, lifestyle_points)
    )

    if known_total >= 5 and strong_dimensions >= 2:
        tier, label = "high", "高"
        reason = "遗传信号与年龄背景/生活因素中至少两个方面同时偏强。"
    elif known_total <= 1 and not lifestyle_incomplete:
        tier, label = "low", "低"
        reason = "目前纳入的遗传、年龄背景和生活因素信号较低；低档不等于没有患病。"
    else:
        tier, label = "medium", "中"
        if lifestyle_incomplete and known_total <= 1:
            reason = "生活信息不完整，不能据此判低；这不表示已经观察到中等生活风险。"
        elif known_total >= 5 and strong_dimensions < 2:
            reason = "分数较高但强信号只来自一个方面，不单凭一个方面判高。"
        else:
            reason = "存在一定提示，但未达到低档或多方面强信号同时出现的高档条件。"

    return {
        "semantic": "current_disease_risk_hint",
        "status": "research_only_tiered",
        "tier": tier,
        "tier_label": label,
        "components": {
            "genetic": apoe,
            "age_background": {
                "points_B": background_points,
                "prevalence_ratio_to_2015_reference": prevalence_ratio,
                "source_id": baseline_source,
                "age_band": age_band,
            },
            "lifestyle": {"points_L": lifestyle_points, "status": lifestyle_status},
            "known_total": known_total,
            "strong_dimensions": strong_dimensions,
        },
        "reason": reason,
        "absolute_probability": None,
        "scope": "research_only_not_for_user_delivery",
    }
