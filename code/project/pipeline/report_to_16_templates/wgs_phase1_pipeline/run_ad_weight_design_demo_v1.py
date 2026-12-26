"""Run clearly synthetic AD profiles through the V1 APOE weighting prototype."""

from __future__ import annotations

import json

try:
    from .ad_genetic_weight_design_v1 import grade_ad_weight_design_v1
except ImportError:
    from ad_genetic_weight_design_v1 import grade_ad_weight_design_v1


PROFILES = [
    {
        "demo_id": "synthetic_low_signal",
        "apoe_diplotype": "e3/e3",
        "age_band": "60-64",
        "lifestyle_status": "complete",
        "lifestyle_points": 0,
    },
    {
        "demo_id": "synthetic_medium_signal",
        "apoe_diplotype": "e3/e4",
        "age_band": "70-74",
        "lifestyle_status": "complete",
        "lifestyle_points": 0,
    },
    {
        "demo_id": "synthetic_single_strong_genetic_signal",
        "apoe_diplotype": "e4/e4",
        "age_band": "60-64",
        "lifestyle_status": "complete",
        "lifestyle_points": 0,
    },
    {
        "demo_id": "synthetic_multiple_strong_signals",
        "apoe_diplotype": "e4/e4",
        "age_band": "75-79",
        "lifestyle_status": "complete",
        "lifestyle_points": 0,
    },
]


def run_demo() -> dict[str, object]:
    return {
        "demo_id": "AD_WEIGHT_DESIGN_V1_SYNTHETIC_ONLY",
        "scope": "synthetic_rule_demonstration_no_personal_genotype_read",
        "profiles": [
            {
                "demo_id": profile["demo_id"],
                "inputs": profile,
                "result": grade_ad_weight_design_v1(
                    apoe_diplotype=profile["apoe_diplotype"],
                    age_band=profile["age_band"],
                    lifestyle_status=profile["lifestyle_status"],
                    lifestyle_points=profile["lifestyle_points"],
                ),
            }
            for profile in PROFILES
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run_demo(), ensure_ascii=False, indent=2))
