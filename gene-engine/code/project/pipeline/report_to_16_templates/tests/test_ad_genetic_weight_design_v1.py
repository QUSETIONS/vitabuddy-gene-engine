from __future__ import annotations

import sys
import unittest
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))

from ad_genetic_weight_design_v1 import (  # noqa: E402
    grade_ad_weight_design_v1,
    score_ad_apoe_weight_v1,
)


class AdGeneticWeightDesignV1Tests(unittest.TestCase):
    AGE_BANDS = ("60-64", "65-69", "70-74", "75-79", "80+")
    DIPLOTYPES = ("e2/e2", "e2/e3", "e3/e3", "e2/e4", "e3/e4", "e4/e4")
    LIFESTYLE_CASES = (
        ("complete", 0),
        ("complete", 1),
        ("complete", 2),
        ("partial", None),
        ("partial", 0),
        ("partial", 1),
        ("partial", 2),
        ("missing", None),
        ("not_applicable", None),
    )

    def test_all_270_genotype_age_and_lifestyle_combinations_return_valid_results(self):
        tested = 0
        for diplotype, age_band, lifestyle in product(
            self.DIPLOTYPES, self.AGE_BANDS, self.LIFESTYLE_CASES
        ):
            status, points = lifestyle
            result = grade_ad_weight_design_v1(
                apoe_diplotype=diplotype,
                age_band=age_band,
                lifestyle_status=status,
                lifestyle_points=points,
            )
            self.assertIn(result["tier"], {"low", "medium", "high"})
            self.assertIsNone(result["absolute_probability"])
            self.assertEqual(result["scope"], "research_only_not_for_user_delivery")
            tested += 1
        self.assertEqual(tested, 270)

    def test_increasing_apoe_age_or_lifestyle_signal_never_lowers_tier(self):
        tier_order = {"low": 0, "medium": 1, "high": 2}

        # More APOE signal, keeping age and complete lifestyle answers fixed.
        for age_band in self.AGE_BANDS:
            scores = [
                grade_ad_weight_design_v1(
                    apoe_diplotype=diplotype,
                    age_band=age_band,
                    lifestyle_status="complete",
                    lifestyle_points=0,
                )
                for diplotype in self.DIPLOTYPES
            ]
            for left, right in zip(scores, scores[1:]):
                self.assertLessEqual(tier_order[left["tier"]], tier_order[right["tier"]])

        # Older available age bands have non-decreasing B points and tier.
        for diplotype in self.DIPLOTYPES:
            scores = [
                grade_ad_weight_design_v1(
                    apoe_diplotype=diplotype,
                    age_band=age_band,
                    lifestyle_status="complete",
                    lifestyle_points=0,
                )
                for age_band in self.AGE_BANDS
            ]
            for left, right in zip(scores, scores[1:]):
                self.assertLessEqual(
                    left["components"]["age_background"]["points_B"],
                    right["components"]["age_background"]["points_B"],
                )
                self.assertLessEqual(tier_order[left["tier"]], tier_order[right["tier"]])

        # Adding confirmed lifestyle points cannot lower a tier.
        for diplotype, age_band in product(self.DIPLOTYPES, self.AGE_BANDS):
            scores = [
                grade_ad_weight_design_v1(
                    apoe_diplotype=diplotype,
                    age_band=age_band,
                    lifestyle_status="complete",
                    lifestyle_points=points,
                )
                for points in (0, 1, 2)
            ]
            for left, right in zip(scores, scores[1:]):
                self.assertLessEqual(tier_order[left["tier"]], tier_order[right["tier"]])

    def test_apoe_e4_dose_and_homozygous_effect_are_ordered(self):
        e3e3 = score_ad_apoe_weight_v1("ε3/ε3")
        e3e4 = score_ad_apoe_weight_v1("e3/e4")
        e4e4 = score_ad_apoe_weight_v1("e4/e4")
        self.assertEqual(
            [e3e3["genetic_points_G"], e3e4["genetic_points_G"], e4e4["genetic_points_G"]],
            [0, 1, 3],
        )
        self.assertGreater(e4e4["log_odds_weight"], e3e4["log_odds_weight"])

    def test_epsilon_two_is_not_assumed_protective(self):
        self.assertEqual(score_ad_apoe_weight_v1("e2/e3")["genetic_points_G"], 0)
        self.assertEqual(score_ad_apoe_weight_v1("e2/e2")["genetic_points_G"], 0)

    def test_low_medium_and_high_cases_are_distinguishable(self):
        common = {"lifestyle_status": "complete", "lifestyle_points": 0}
        low = grade_ad_weight_design_v1(apoe_diplotype="e3/e3", age_band="60-64", **common)
        medium = grade_ad_weight_design_v1(apoe_diplotype="e3/e4", age_band="70-74", **common)
        high = grade_ad_weight_design_v1(apoe_diplotype="e4/e4", age_band="75-79", **common)
        self.assertEqual([low["tier"], medium["tier"], high["tier"]], ["low", "medium", "high"])

    def test_one_strong_genetic_signal_alone_does_not_make_high(self):
        result = grade_ad_weight_design_v1(
            apoe_diplotype="e4/e4",
            age_band="60-64",
            lifestyle_status="complete",
            lifestyle_points=0,
        )
        self.assertEqual(result["tier"], "medium")
        self.assertEqual(result["components"]["strong_dimensions"], 1)

    def test_missing_genotype_is_not_low(self):
        result = grade_ad_weight_design_v1(
            apoe_diplotype=None,
            age_band="60-64",
            lifestyle_status="complete",
            lifestyle_points=0,
        )
        self.assertIsNone(result["tier"])
        self.assertEqual(result["status"], "not_tiered_missing_apoe")

    def test_unknown_lifestyle_does_not_become_low(self):
        result = grade_ad_weight_design_v1(
            apoe_diplotype="e3/e3",
            age_band="60-64",
            lifestyle_status="missing",
            lifestyle_points=None,
        )
        self.assertEqual(result["tier"], "medium")
        self.assertIsNone(result["components"]["lifestyle"]["points_L"])

    def test_no_absolute_probability_is_emitted(self):
        result = grade_ad_weight_design_v1(
            apoe_diplotype="e3/e4",
            age_band="70-74",
            lifestyle_status="complete",
            lifestyle_points=0,
        )
        self.assertIsNone(result["absolute_probability"])

    def test_not_applicable_lifestyle_is_explicit_zero(self):
        result = grade_ad_weight_design_v1(
            apoe_diplotype="e3/e3",
            age_band="60-64",
            lifestyle_status="not_applicable",
            lifestyle_points=None,
        )
        self.assertEqual(result["tier"], "low")
        self.assertEqual(result["components"]["lifestyle"]["points_L"], 0)

    def test_age_outside_reference_range_is_not_extrapolated(self):
        with self.assertRaises(ValueError):
            grade_ad_weight_design_v1(
                apoe_diplotype="e3/e3",
                age_band="55-59",
                lifestyle_status="complete",
                lifestyle_points=0,
            )

    def test_invalid_diplotype_is_rejected(self):
        with self.assertRaises(ValueError):
            score_ad_apoe_weight_v1("e1/e4")


if __name__ == "__main__":
    unittest.main()
