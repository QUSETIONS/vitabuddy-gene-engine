"""Inspect the available AD baseline and fail closed when model inputs are absent.

This pilot uses only the checked-in 2015 AD prevalence summary. It does not
read or infer any person's genotype or demographic profile. Run it from any
working directory with:

    python3 run_ad_current_status_tier_pilot_v1.py
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from current_status_tier_heuristic_v1 import (
    grade_current_status_heuristic_v1,
    score_current_prevalence_background,
)


PIPELINE_ROOT = Path(__file__).resolve().parents[1]
BASELINE_PATH = (
    PIPELINE_ROOT / "knowledge_base" / "derived" / "current_status_baselines"
    / "china_ad_point_prevalence_2015.json"
)
SCORE_DIR = PIPELINE_ROOT / "wgs_phase1_pipeline" / "config" / "scores"
REFERENCE_PATH = (
    PIPELINE_ROOT / "knowledge_base" / "derived" / "current_status_baselines"
    / "china_ad_pgs_reference_scores.json"
)


def run_ad_tier_pilot() -> dict[str, Any]:
    baseline_data = json.loads(BASELINE_PATH.read_text(encoding="utf-8"))
    overall_prevalence = float(baseline_data["overall"]["prevalence_percent"]) / 100
    source_id = baseline_data["record_id"]
    condition_id = baseline_data["condition_id"]
    age_rows: list[dict[str, Any]] = []

    for stratum in baseline_data["age_marginal_strata"]:
        target_prevalence = float(stratum["prevalence_percent"]) / 100
        background = score_current_prevalence_background(target_prevalence, overall_prevalence)
        target_population_id = f"china_community_{stratum['label'].replace('-', '_').replace('+', 'plus')}"
        tier_result = grade_current_status_heuristic_v1({
            "condition_id": condition_id,
            "target_type": "current_disease",
            "eligibility_status": "eligible",
            "pgs": None,
            "baseline": {
                "condition_id": condition_id,
                "measure": "point_prevalence",
                "target_outcome": "current_diagnosis",
                "target_prevalence": target_prevalence,
                "reference_prevalence": overall_prevalence,
                "source_id": source_id,
                "case_definition_id": "china_ad_2015_nincds_adrda_v1",
                "target_population_id": target_population_id,
                "reference_population_id": "china_community_age_60_plus_2015",
                "population_match": True,
            },
            "lifestyle": {"status": "missing", "factors": []},
        })
        age_rows.append({
            "age_band": stratum["label"],
            "prevalence_percent_2015": stratum["prevalence_percent"],
            "ratio_to_overall_2015": round(background["prevalence_ratio"], 4),
            "background_points_B": background["points"],
            "tier": tier_result["tier"],
            "tier_status": tier_result["status"],
        })

    score_files = sorted(path.name for path in SCORE_DIR.glob("*AD*")) if SCORE_DIR.exists() else []
    return {
        "pilot_id": "AD_CURRENT_STATUS_TIER_V1",
        "scope": "research_readiness_check_only_no_personal_genotypes_read",
        "condition_id": condition_id,
        "baseline": {
            "source_id": source_id,
            "measure": baseline_data["measure"],
            "reference_year": baseline_data["reference_date"],
            "overall_prevalence_percent": baseline_data["overall"]["prevalence_percent"],
            "sample_size": baseline_data["population"]["sample_size"],
            "joint_age_sex_strata_available": baseline_data.get("joint_age_sex_strata") is not None,
        },
        "age_background_results": age_rows,
        "required_input_readiness": {
            "AD_score_file_in_project": {
                "ready": bool(score_files),
                "files": score_files,
                "status": "present" if score_files else "not_present",
            },
            "matched_PGS_reference_distribution": {
                "ready": REFERENCE_PATH.is_file(),
                "path": str(REFERENCE_PATH),
                "status": "present" if REFERENCE_PATH.is_file() else "not_present",
            },
            "weight_license_and_beta_dosage_definition": "unresolved_per_AD_candidate_admission",
            "current_AD_lifestyle_effects": "no_compatible_curated_current_prevalence_ratios_found",
            "sample_genotype": "not_supplied_or_read_by_this_pilot",
        },
        "overall_result": {
            "tier": None,
            "status": "not_tiered_missing_pgs",
            "reason": "有年龄边际现患率，只能计算 B；缺少获准且人群匹配的 AD PGS 及参考分布，不能组合成个人等级。",
        },
        "interpretation_limits": [
            "这些 B 分仅为把 2015 年同一调查年龄边际率与 60 岁以上总体率代入产品切点的演算。",
            "年龄组与总体样本有重叠，未把两组置信区间相除当作独立比值区间。",
            "数据没有年龄×性别联合率；不把年龄率和性别率拼接。",
            "B 分不是个人患病概率；没有 PGS 时不输出低、中、高。",
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run_ad_tier_pilot(), ensure_ascii=False, indent=2))
