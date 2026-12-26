from __future__ import annotations

import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))

from run_ad_current_status_tier_pilot_v1 import run_ad_tier_pilot  # noqa: E402


class AdCurrentStatusTierPilotV1Tests(unittest.TestCase):
    def test_real_age_baseline_is_scored_but_ad_stays_unrated_without_pgs(self):
        result = run_ad_tier_pilot()
        self.assertEqual(result["condition_id"], "alzheimers_disease")
        self.assertEqual(
            [row["background_points_B"] for row in result["age_background_results"]],
            [0, 0, 1, 2, 2],
        )
        self.assertTrue(all(row["tier"] is None for row in result["age_background_results"]))
        self.assertEqual(result["overall_result"]["status"], "not_tiered_missing_pgs")
        self.assertFalse(result["baseline"]["joint_age_sex_strata_available"])


if __name__ == "__main__":
    unittest.main()
