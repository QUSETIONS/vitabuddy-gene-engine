"""Synthetic tests for deferred context; never a disease accuracy evaluation."""
import copy
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from pgs_reference_distribution_v1 import ReferenceDistributionError
from run_genetic_only_round_v1 import evaluate_genetic_only
from test_disease_research_tiering_v1 import fixture_model, fixture_sample, fixture_reference, fixture_policy


class GeneticOnlyRoundTest(unittest.TestCase):
    def setUp(self):
        self.model = fixture_model()
        self.sample = fixture_sample()
        self.reference = fixture_reference(self.model)
        self.policy = fixture_policy(self.model, self.reference)
        self.policy.update(interpretation="exploratory_reference_position_only",
                           applicability={"required_anatomy": [], "age_range": None})

    def evaluate(self, sample=None, reference=None, policy=None):
        return evaluate_genetic_only(self.model, sample or self.sample, reference or self.reference,
            reference_sha256=self.reference["asset_sha256"], policy=policy or self.policy)

    def test_missing_background_does_not_block_complete_genetic_score(self):
        result, summary = self.evaluate()
        self.assertEqual(result["exploratory_reference_band"], "medium")
        self.assertEqual(result["background"]["status"], "deferred_by_request")
        self.assertIsNone(result["background"]["age"])
        self.assertFalse(result["background"]["used_in_score"])
        self.assertTrue(summary["score_computed"])
        self.assertTrue(summary["independent_exact_sum_passed"])
        self.assertIsNone(result["tier"])
        self.assertIsNone(result["comprehensive_research_tier"])
        self.assertIsNone(result["absolute_risk"])

    def test_unverified_method_is_preserved_not_upgraded(self):
        from unittest.mock import patch
        from run_prepared_disease_assessment_v1 import evaluate_available_evidence
        result, summary = evaluate_available_evidence(self.model, self.sample, self.reference,
            reference_sha256=self.reference["asset_sha256"])
        result["comparison"]["source_method_equivalence_verified"] = False
        summary["blocking_reasons"].append("target_reference_method_equivalence_unverified")
        with patch("run_genetic_only_round_v1.evaluate_available_evidence", return_value=(result, summary)):
            result, summary = self.evaluate()
        self.assertEqual(result["exploratory_reference_band"], "medium")
        self.assertFalse(result["comparison"]["source_method_equivalence_verified"])
        self.assertIn("target_reference_method_equivalence_unverified", summary["blocking_reasons"])
        self.assertIsNone(result["tier"])

    def test_missing_locus_does_not_become_low_score(self):
        sample = copy.deepcopy(self.sample)
        sample["calls"].pop()
        result, summary = self.evaluate(sample=sample)
        self.assertFalse(summary["score_computed"])
        self.assertIsNone(result["exploratory_reference_band"])
        self.assertEqual(summary["round_reason"], "full_genetic_score_unavailable")

    def test_quality_failure_not_bypassed(self):
        sample = copy.deepcopy(self.sample)
        sample["calls"][0]["gq"] = 19
        result, summary = self.evaluate(sample=sample)
        self.assertFalse(summary["score_computed"])
        self.assertIsNone(result["exploratory_reference_band"])

    def test_missing_reference_preserves_score_without_band(self):
        result, summary = evaluate_genetic_only(self.model, self.sample)
        self.assertTrue(summary["score_computed"])
        self.assertIsNone(result["exploratory_reference_band"])

    def test_synthetic_reference_rejected_for_real_input(self):
        sample = copy.deepcopy(self.sample)
        sample["input_kind"] = "deidentified_research"
        result, summary = self.evaluate(sample=sample)
        self.assertTrue(summary["score_computed"])
        self.assertFalse(summary["reference_comparison_completed"])
        self.assertIsNone(result["exploratory_reference_band"])

    def test_reference_hash_mutation_is_hard_failure(self):
        reference = copy.deepcopy(self.reference)
        reference["scores_sorted"][0] += 0.1
        with self.assertRaises(ReferenceDistributionError):
            self.evaluate(reference=reference)

    def test_tied_reference_crossing_cutpoint_stays_ambiguous(self):
        policy = copy.deepcopy(self.policy)
        policy["low_upper_exclusive"] = 49
        result, summary = self.evaluate(policy=policy)
        self.assertIsNone(result["exploratory_reference_band"])
        self.assertEqual(summary["round_reason"], "reference_tie_block_crosses_band_cutpoint")

    def test_policy_cannot_silently_infer_age(self):
        policy = copy.deepcopy(self.policy)
        policy["applicability"]["age_range"] = [18, 85]
        with self.assertRaises(ValueError):
            self.evaluate(policy=policy)

    def test_summary_exports_no_individual_labels(self):
        _, summary = self.evaluate()
        for field in ["raw_score", "percentile", "sample_id", "exploratory_reference_band", "calls"]:
            self.assertNotIn(field, summary)


class GeneticOnlyBatchTest(unittest.TestCase):
    def prepare(self, directory):
        import hashlib
        import json
        model = fixture_model()
        sample = fixture_sample()
        raw = json.dumps(model).encode()
        model_path = Path(directory) / "model.json"
        model_path.write_bytes(raw)
        manifest = Path(directory) / "manifest.json"
        manifest.write_text("{}")
        return {"manifest": str(manifest), "input_key": "test_input", "model": str(model_path),
            "model_file_sha256": hashlib.sha256(raw).hexdigest()}, {
                "sample_id": sample["sample_id"], "input_kind": "synthetic_test", "test_input": sample}, {"model": raw}

    def bundle(self, jobs):
        from run_genetic_only_round_v1 import SCHEMA, SCOPE
        return {"schema_version": SCHEMA, "scope": SCOPE, "jobs": jobs}

    def test_batch_source_identity_and_no_reference(self):
        import tempfile
        from unittest.mock import patch
        from run_genetic_only_round_v1 import run_round
        with tempfile.TemporaryDirectory() as directory:
            job, sample, assets = self.prepare(directory)
            with patch("run_genetic_only_round_v1.load_research_input_manifest", return_value=(sample, assets, [])):
                private, summary = run_round(self.bundle([job]))
        self.assertEqual(summary["full_genetic_scores"], 1)
        self.assertEqual(summary["sample_count"], 1)
        self.assertEqual(summary["exploratory_reference_bands"], 0)
        self.assertNotIn("results", summary)
        self.assertNotIn("private_sample_alias", summary)
        self.assertIsNone(summary["conditions"]["synthetic_condition"]["exploratory_reference_band_counts"])
        self.assertIsNone(private["results"][0]["result"]["tier"])

    def test_batch_duplicate_jobs_rejected(self):
        import tempfile
        from unittest.mock import patch
        from run_genetic_only_round_v1 import run_round
        with tempfile.TemporaryDirectory() as directory:
            job, sample, assets = self.prepare(directory)
            with patch("run_genetic_only_round_v1.load_research_input_manifest", return_value=(sample, assets, [])):
                with self.assertRaisesRegex(ValueError, "duplicate_job"):
                    run_round(self.bundle([job, job]))

    def test_batch_model_file_hash_mismatch_rejected(self):
        import tempfile
        from run_genetic_only_round_v1 import run_round
        with tempfile.TemporaryDirectory() as directory:
            job, _, _ = self.prepare(directory)
            job["model_file_sha256"] = "0" * 64
            with self.assertRaisesRegex(ValueError, "model_file_hash_mismatch"):
                run_round(self.bundle([job]))

    def test_batch_model_not_bound_to_manifest_rejected(self):
        import tempfile
        from unittest.mock import patch
        from run_genetic_only_round_v1 import run_round
        with tempfile.TemporaryDirectory() as directory:
            job, sample, _ = self.prepare(directory)
            with patch("run_genetic_only_round_v1.load_research_input_manifest", return_value=(sample, {}, [])):
                with self.assertRaisesRegex(ValueError, "model_not_bound_to_manifest"):
                    run_round(self.bundle([job]))

    def test_batch_mismatched_section_identity_rejected(self):
        import tempfile
        from unittest.mock import patch
        from run_genetic_only_round_v1 import run_round
        with tempfile.TemporaryDirectory() as directory:
            job, sample, assets = self.prepare(directory)
            sample["sample_id"] = "DIFFERENT_SYNTHETIC_ALIAS"
            with patch("run_genetic_only_round_v1.load_research_input_manifest", return_value=(sample, assets, [])):
                with self.assertRaisesRegex(ValueError, "prepared_section_identity_mismatch"):
                    run_round(self.bundle([job]))


if __name__ == "__main__":
    unittest.main()
