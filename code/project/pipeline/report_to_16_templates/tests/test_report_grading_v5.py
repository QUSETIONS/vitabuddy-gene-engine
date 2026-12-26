from __future__ import annotations

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "a100_runtime"))
from report_grading_v5 import GradeInputError, grade_disease_risk, grade_genetic_tendency
from generate_evidence_bounded_16 import apply_v5_result


def release_fields() -> dict:
    return {
        "status": "approved", "model_id": "synthetic-model", "model_version": "1",
        "model_kind": "validated-synthetic", "population_label": "synthetic cohort",
        "validation_reference": "synthetic external validation",
        "calibration_reference": "synthetic calibration",
        "threshold_reference": "synthetic preregistered thresholds",
        "approval_reference": "synthetic approval", "reviewer_id": "reviewer",
        "reviewed_at": "2026-09-26",
    }


def prediction_fields() -> dict:
    return {
        "sample_id": "SYNTHETIC", "callset_sha256": "synthetic-callset",
        "report_sha256": "synthetic-report", "qc_review_reference": "synthetic-qc",
        "input_qc_pass": True, "identity_binding_verified": True,
        "external_validation_pass": True, "calibration_pass": True,
        "population_applicability_confirmed": True,
    }


class ReportGradingV5Tests(unittest.TestCase):
    def disease_model(self) -> dict:
        return {
            **release_fields(), "semantic": "disease_risk", "measure": "absolute_probability",
            "condition_id": "synthetic_condition", "outcome": "synthetic disease",
            "horizon": "10 years",
            "threshold_policy": {
                "basis": "disease_specific_absolute_risk",
                "condition_id": "synthetic_condition", "outcome": "synthetic disease",
                "horizon": "10 years", "population_label": "synthetic cohort",
                "clinical_basis_reference": "synthetic clinical policy",
                "low_upper_bound": 0.05, "high_lower_bound": 0.20,
            },
        }

    def disease_prediction(self, estimate: float, lower: float, upper: float) -> dict:
        return {
            **prediction_fields(), "condition_id": "synthetic_condition",
            "outcome": "synthetic disease", "horizon": "10 years",
            "population_label": "synthetic cohort", "estimate": estimate,
            "interval_lower": lower, "interval_upper": upper,
        }

    def test_same_model_produces_three_grades_from_three_absolute_risk_ranges(self) -> None:
        cases = (
            (0.02, 0.01, 0.04, "low"),
            (0.12, 0.08, 0.18, "medium"),
            (0.30, 0.24, 0.35, "high"),
        )
        for estimate, lower, upper, expected in cases:
            with self.subTest(expected=expected):
                result = grade_disease_risk(
                    self.disease_model(), self.disease_prediction(estimate, lower, upper),
                )
                self.assertEqual(result["grade"], expected)
                self.assertEqual(result["semantic"], "disease_risk")

    def test_uncertainty_crossing_either_risk_boundary_is_not_forced_into_a_grade(self) -> None:
        for interval in ((0.03, 0.02, 0.07), (0.18, 0.15, 0.24)):
            with self.subTest(interval=interval), self.assertRaisesRegex(GradeInputError, "crosses"):
                grade_disease_risk(self.disease_model(), self.disease_prediction(*interval))

    def test_exact_absolute_risk_cutoffs_have_explicit_boundary_behavior(self) -> None:
        low = grade_disease_risk(self.disease_model(), self.disease_prediction(0.05, 0.05, 0.05))
        high = grade_disease_risk(self.disease_model(), self.disease_prediction(0.20, 0.20, 0.20))
        self.assertEqual(low["grade"], "low")
        self.assertEqual(high["grade"], "high")

    def test_disease_risk_rejects_unverified_sample_binding_or_wrong_endpoint(self) -> None:
        prediction = self.disease_prediction(0.12, 0.10, 0.14)
        with self.assertRaisesRegex(GradeInputError, "sample is not verified"):
            grade_disease_risk(self.disease_model(), {**prediction, "identity_binding_verified": False})
        with self.assertRaisesRegex(GradeInputError, "condition does not match"):
            grade_disease_risk(self.disease_model(), {**prediction, "condition_id": "other"})

    def tendency_model(self) -> dict:
        return {
            **release_fields(), "semantic": "genetic_tendency", "measure": "reference_percentile",
            "trait_id": "synthetic_trait", "ancestry_label": "synthetic ancestry",
            "reference_distribution_id": "synthetic-reference-v1",
            "threshold_policy": {
                "basis": "registered_reference_percentiles",
                "reference_distribution_id": "synthetic-reference-v1",
                "low_upper_percentile": 25, "high_lower_percentile": 75,
            },
        }

    def tendency_prediction(self, percentile: float, lower: float, upper: float) -> dict:
        return {
            **prediction_fields(), "trait_id": "synthetic_trait",
            "ancestry_label": "synthetic ancestry",
            "reference_distribution_id": "synthetic-reference-v1",
            "percentile": percentile, "percentile_interval_lower": lower,
            "percentile_interval_upper": upper,
        }

    def test_tendency_uses_reference_quartiles_and_is_not_disease_risk(self) -> None:
        cases = ((10, 5, 20, "low"), (50, 40, 60, "medium"), (90, 80, 95, "high"))
        for percentile, lower, upper, expected in cases:
            with self.subTest(expected=expected):
                result = grade_genetic_tendency(
                    self.tendency_model(), self.tendency_prediction(percentile, lower, upper),
                )
                self.assertEqual(result["grade"], expected)
                self.assertEqual(result["semantic"], "genetic_tendency")
                self.assertIn("遗传倾向", result["reason"])

    def test_tendency_boundary_crossing_and_unmatched_reference_are_rejected(self) -> None:
        with self.assertRaisesRegex(GradeInputError, "crosses"):
            grade_genetic_tendency(self.tendency_model(), self.tendency_prediction(25, 20, 30))
        with self.assertRaisesRegex(GradeInputError, "reference distribution mismatch"):
            grade_genetic_tendency(
                self.tendency_model(),
                {**self.tendency_prediction(50, 45, 55), "reference_distribution_id": "other"},
            )

    def test_reference_quartile_edges_are_inclusive(self) -> None:
        low = grade_genetic_tendency(self.tendency_model(), self.tendency_prediction(25, 25, 25))
        high = grade_genetic_tendency(self.tendency_model(), self.tendency_prediction(75, 75, 75))
        self.assertEqual(low["grade"], "low")
        self.assertEqual(high["grade"], "high")

    def test_generator_adapter_emits_v5_grade_when_contract_is_complete(self) -> None:
        item = {"trait_id": "synthetic_condition", "name_cn": "测试疾病"}
        trace = apply_v5_result(
            item, [], 0, self.disease_model(), self.disease_prediction(0.12, 0.08, 0.18),
        )
        self.assertEqual(item["level"], "中风险")
        self.assertEqual(trace["grading_algorithm"], "report_grading_v5")
        self.assertEqual(trace["risk_assessment"]["tier"], "medium")

    def test_generator_adapter_keeps_neutral_display_when_v5_contract_fails(self) -> None:
        item = {"trait_id": "synthetic_condition", "name_cn": "测试疾病"}
        prediction = {**self.disease_prediction(0.30, 0.24, 0.35), "identity_binding_verified": False}
        trace = apply_v5_result(item, [], 0, self.disease_model(), prediction)
        self.assertEqual(item["level"], "个人风险未计算")
        self.assertFalse(trace["personal_risk_estimated"])
        self.assertIn("sample is not verified", trace["grading_rejected"])


if __name__ == "__main__":
    unittest.main()
