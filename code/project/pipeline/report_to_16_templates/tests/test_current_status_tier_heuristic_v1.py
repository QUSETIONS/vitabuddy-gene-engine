from __future__ import annotations

import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))

from current_status_tier_heuristic_v1 import (  # noqa: E402
    TierInputError,
    grade_current_status_heuristic_v1,
    score_current_prevalence_background,
)


class CurrentStatusTierHeuristicV1Tests(unittest.TestCase):
    @staticmethod
    def evidence(*, percentile=68, prevalence_ratio=1.1, lifestyle_status="complete", factors=None):
        return {
            "condition_id": "synthetic_condition",
            "target_type": "current_disease",
            "eligibility_status": "eligible",
            "pgs": {
                "percentile": percentile,
                "condition_id": "synthetic_condition",
                "case_definition_id": "synthetic-current-diagnosis-v1",
                "target_population_id": "synthetic-eligible-group",
                "reference_distribution_id": "synthetic-east-asian-reference-v1",
                "target_outcome": "current_diagnosis",
                "population_match": True,
            },
            "baseline": {
                "condition_id": "synthetic_condition",
                "measure": "point_prevalence",
                "target_outcome": "current_diagnosis",
                "target_prevalence": 0.01 * prevalence_ratio,
                "reference_prevalence": 0.01,
                "source_id": "synthetic-current-prevalence-source",
                "case_definition_id": "synthetic-current-diagnosis-v1",
                "target_population_id": "synthetic-eligible-group",
                "reference_population_id": "synthetic-reference-group",
                "population_match": True,
            },
            "lifestyle": {
                "status": lifestyle_status,
                "factors": factors or [],
            },
        }

    @staticmethod
    def factor(factor_id="smoking", ratio=1.5):
        return {
            "factor_id": factor_id,
            "condition_id": "synthetic_condition",
            "ratio": ratio,
            "measure": "adjusted_current_prevalence_ratio",
            "target_outcome": "current_diagnosis",
            "case_definition_id": "synthetic-current-diagnosis-v1",
            "population_match": True,
            "source_id": f"synthetic-{factor_id}-source",
        }

    def test_returns_low_medium_and_high_for_synthetic_cases(self):
        low = grade_current_status_heuristic_v1(
            self.evidence(percentile=30, prevalence_ratio=0.6)
        )
        medium = grade_current_status_heuristic_v1(self.evidence())
        high = grade_current_status_heuristic_v1(
            self.evidence(percentile=99, prevalence_ratio=1.6)
        )
        self.assertEqual((low["tier"], low["score"]["known"]), ("low", 0))
        self.assertEqual((medium["tier"], medium["score"]["known"]), ("medium", 2))
        self.assertEqual((high["tier"], high["score"]["known"]), ("high", 5))
        self.assertEqual((low["tier_label"], medium["tier_label"], high["tier_label"]), ("低", "中", "高"))
        self.assertTrue(all(result["absolute_probability"] is None for result in (low, medium, high)))
        self.assertTrue(all(result["scope"] == "research_only_not_for_user_delivery" for result in (low, medium, high)))

    def test_raw_weighted_score_is_ranked_against_independent_reference_then_tiered(self):
        evidence = self.evidence(prevalence_ratio=1.6, lifestyle_status="missing")
        evidence["pgs"].pop("percentile")
        # Synthetic diploid dosages and signed weights; the negative term remains negative.
        raw_score = 2 * 50.0 + 1 * -0.5
        evidence["pgs"]["raw_weighted_score"] = raw_score
        evidence["pgs"]["reference_distribution"] = {
            "condition_id": "synthetic_condition",
            "case_definition_id": "synthetic-current-diagnosis-v1",
            "target_population_id": "synthetic-eligible-group",
            "reference_id": "synthetic-east-asian-reference-v1",
            "target_outcome": "current_diagnosis",
            "population_match": True,
            "independent_of_assessed_sample": True,
            "source_id": "synthetic-reference-scores",
            "reference_group_id": "synthetic-eligible-reference",
            "percentile_method": "empirical_midrank",
            "reference_sample_count": 101,
            "reference_scores": [float(value) for value in range(101)],
        }
        result = grade_current_status_heuristic_v1(evidence)
        self.assertEqual(result["components"]["genetic"]["raw_weighted_score"], 99.5)
        self.assertAlmostEqual(result["components"]["genetic"]["percentile"], 100 * 100 / 101)
        self.assertEqual(result["components"]["genetic"]["points"], 3)
        self.assertEqual(result["tier"], "high")

    def test_raw_pgs_does_not_extrapolate_beyond_reference_scores(self):
        evidence = self.evidence()
        evidence["pgs"].pop("percentile")
        evidence["pgs"]["raw_weighted_score"] = 101
        evidence["pgs"]["reference_distribution"] = {
            "condition_id": "synthetic_condition",
            "case_definition_id": "synthetic-current-diagnosis-v1",
            "target_population_id": "synthetic-eligible-group",
            "reference_id": "synthetic-east-asian-reference-v1",
            "target_outcome": "current_diagnosis",
            "population_match": True,
            "independent_of_assessed_sample": True,
            "source_id": "synthetic-reference-scores",
            "reference_group_id": "synthetic-eligible-reference",
            "percentile_method": "empirical_midrank",
            "reference_sample_count": 3,
            "reference_scores": [0.0, 50.0, 100.0],
        }
        with self.assertRaises(TierInputError):
            grade_current_status_heuristic_v1(evidence)

    def test_one_strong_dimension_alone_does_not_trigger_high(self):
        result = grade_current_status_heuristic_v1(
            self.evidence(percentile=99, prevalence_ratio=1.1, factors=[self.factor(ratio=1.5)])
        )
        self.assertEqual(result["score"]["known"], 5)
        self.assertEqual(result["strong_dimensions"], ["genetic"])
        self.assertEqual(result["tier"], "medium")

    def test_two_moderate_lifestyle_factors_combine_but_single_moderate_does_not(self):
        single = grade_current_status_heuristic_v1(
            self.evidence(prevalence_ratio=1.6, factors=[self.factor("smoking", 1.5)])
        )
        double = grade_current_status_heuristic_v1(
            self.evidence(prevalence_ratio=1.6, factors=[
                self.factor("smoking", 1.5), self.factor("inactivity", 1.8),
            ])
        )
        self.assertEqual(single["components"]["lifestyle"]["points"], 1)
        self.assertEqual(single["tier"], "medium")
        self.assertEqual(double["components"]["lifestyle"]["points"], 2)
        self.assertEqual(double["tier"], "high")

    def test_missing_lifestyle_blocks_low_without_becoming_a_risk_point(self):
        result = grade_current_status_heuristic_v1(
            self.evidence(percentile=30, prevalence_ratio=0.6, lifestyle_status="missing")
        )
        self.assertEqual(result["tier"], "medium")
        self.assertEqual(result["score"], {"known": 0, "minimum": 0, "maximum": 2})
        self.assertIsNone(result["components"]["lifestyle"]["points"])
        self.assertIn("不代表已观察到中等", result["reason"])

    def test_partial_lifestyle_data_also_blocks_low(self):
        result = grade_current_status_heuristic_v1(
            self.evidence(percentile=30, prevalence_ratio=0.6, lifestyle_status="partial")
        )
        self.assertEqual(result["tier"], "medium")
        self.assertEqual(result["score"], {"known": 0, "minimum": 0, "maximum": 2})
        self.assertEqual(result["components"]["lifestyle"]["status"], "部分已知，其余未填写")

    def test_missing_lifestyle_does_not_erase_two_independent_high_signals(self):
        result = grade_current_status_heuristic_v1(
            self.evidence(percentile=99, prevalence_ratio=1.6, lifestyle_status="missing")
        )
        self.assertEqual(result["tier"], "high")
        self.assertEqual(result["strong_dimensions"], ["genetic", "population_background"])

    def test_missing_pgs_baseline_and_inapplicability_return_no_tier(self):
        no_pgs = self.evidence()
        no_pgs["pgs"] = None
        no_baseline = self.evidence()
        no_baseline["baseline"] = None
        out_of_scope = self.evidence()
        out_of_scope["eligibility_status"] = "not_applicable"
        self.assertEqual(grade_current_status_heuristic_v1(no_pgs)["status"], "not_tiered_missing_pgs")
        self.assertEqual(grade_current_status_heuristic_v1(no_baseline)["status"], "not_tiered_missing_baseline")
        self.assertIsNone(grade_current_status_heuristic_v1(out_of_scope)["tier"])

    def test_future_incidence_unmatched_pgs_or_incompatible_lifestyle_evidence_is_rejected(self):
        future = self.evidence()
        future["pgs"]["target_outcome"] = "future_incidence"
        unmatched = self.evidence()
        unmatched["pgs"]["population_match"] = False
        wrong_disease = self.evidence()
        wrong_disease["pgs"]["condition_id"] = "another_condition"
        wrong_case = self.evidence(factors=[self.factor()])
        wrong_case["lifestyle"]["factors"][0]["case_definition_id"] = "different-case-definition"
        for invalid in (future, unmatched, wrong_disease, wrong_case):
            with self.subTest(invalid=invalid):
                with self.assertRaises(TierInputError):
                    grade_current_status_heuristic_v1(invalid)

    def test_threshold_boundaries_are_deterministic(self):
        expected_genetic = {49.9: 0, 50: 1, 94.9: 1, 95: 2, 98.9: 2, 99: 3}
        for percentile, points in expected_genetic.items():
            with self.subTest(percentile=percentile):
                result = grade_current_status_heuristic_v1(self.evidence(percentile=percentile))
                self.assertEqual(result["components"]["genetic"]["points"], points)

        expected_background = {0.79: 0, 0.8: 1, 1.5: 1, 1.51: 2}
        for ratio, points in expected_background.items():
            with self.subTest(prevalence_ratio=ratio):
                result = score_current_prevalence_background(0.01 * ratio, 0.01)
                self.assertEqual(result["points"], points)

        expected_lifestyle = {1.29: 0, 1.3: 1, 1.99: 1, 2.0: 2}
        for ratio, points in expected_lifestyle.items():
            with self.subTest(lifestyle_ratio=ratio):
                result = grade_current_status_heuristic_v1(
                    self.evidence(factors=[self.factor(ratio=ratio)])
                )
                self.assertEqual(result["components"]["lifestyle"]["points"], points)


if __name__ == "__main__":
    unittest.main()
