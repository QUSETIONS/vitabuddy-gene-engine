"""Prepared-runner engineering checks; no real genotypes in these fixtures."""
import copy
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from pgs_reference_distribution_v1 import ReferenceDistributionError
from run_prepared_disease_assessment_v1 import evaluate_available_evidence
from test_disease_research_tiering_v1 import fixture_model, fixture_reference, fixture_sample


class PreparedAssessmentTests(unittest.TestCase):
    def setUp(self):
        self.model, self.sample = fixture_model(), fixture_sample()
        self.reference = fixture_reference(self.model)

    def run_case(self, sample=None, reference=None):
        return evaluate_available_evidence(self.model, sample or self.sample, reference or self.reference,
                                          reference_sha256=self.reference["asset_sha256"])

    def test_missing_context_still_computes_genetic_component_without_grade(self):
        private, summary = self.run_case()
        self.assertTrue(summary["score_computed"])
        self.assertTrue(summary["independent_exact_sum_passed"])
        self.assertTrue(summary["reference_comparison_completed"])
        self.assertFalse(summary["comprehensive_research_grade_generated"])
        self.assertIn("age", summary["missing_profile_fields"])
        self.assertIsNone(private["tier"])

    def test_negative_reference_effect_allele_contribution_is_retained(self):
        private, _ = self.run_case()
        self.assertEqual(private["score"]["raw_score"], .875)
        self.assertEqual(private["score"]["raw_score_exact_decimal"], "0.875")

    def test_missing_calls_and_quality_failures_never_create_partial_score(self):
        for mutate in (lambda s: s["calls"].pop(), lambda s: s["calls"][0].update(gq=19)):
            sample = copy.deepcopy(self.sample)
            mutate(sample)
            _, summary = self.run_case(sample)
            self.assertFalse(summary["score_computed"])
            self.assertFalse(summary["reference_comparison_completed"])

    def test_reference_tampering_fails_instead_of_using_new_distribution(self):
        reference = copy.deepcopy(self.reference)
        reference["scores_sorted"][0] += .1
        with self.assertRaises(ReferenceDistributionError):
            self.run_case(reference=reference)

    def test_summary_does_not_export_individual_score_percentile_or_identifier(self):
        _, summary = self.run_case()
        for key in ("raw_score", "percentile", "sample_id", "calls", "research_tier"):
            self.assertNotIn(key, summary)
        self.assertFalse(summary["individual_scores_or_percentiles_included"])

    def test_real_target_cannot_use_synthetic_reference(self):
        sample = copy.deepcopy(self.sample)
        sample["input_kind"] = "deidentified_research"
        _, summary = self.run_case(sample)
        self.assertTrue(summary["score_computed"])
        self.assertFalse(summary["reference_comparison_completed"])
        self.assertIn("synthetic_reference_requires_synthetic_target", summary["blocking_reasons"])


if __name__ == "__main__":
    unittest.main()
