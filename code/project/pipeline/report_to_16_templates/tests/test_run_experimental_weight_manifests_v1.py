"""Controlled-input runner guards; fixtures are synthetic, never real DNA."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from test_disease_research_tiering_v1 import fixture_model, fixture_sample
from run_experimental_weight_manifests_v1 import run


class ManifestWeightRunnerTests(unittest.TestCase):
    def bundle(self, root, condition="synthetic_condition", identity="SYNTHETIC_ONLY"):
        model = fixture_model(condition)
        raw = json.dumps(model).encode()
        section = fixture_sample(identity); section["input_kind"] = "deidentified_research"
        sample = {"sample_id": identity, "input_kind": "deidentified_research", "test_key": section}
        manifest = root / (condition + ".json"); manifest.write_text("{}")
        job = {"manifest_path": str(manifest), "input_key": "test_key", "asset_id": "asset", "condition_id": condition,
               "expected_model_sha256": hashlib.sha256(raw).hexdigest()}
        return job, (sample, {"asset": raw}, [manifest])

    def test_score_and_privacy_contract(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job, loaded = self.bundle(root)
            with patch("run_experimental_weight_manifests_v1.load_research_input_manifest", return_value=loaded) as loader:
                summary = run([job], root / "output")
            loader.assert_called_once_with(Path(job["manifest_path"]))
            self.assertEqual(summary["experimental_grade_counts"], {"medium": 1})
            self.assertTrue(summary["results"][0]["independent_exact_sum_checked"])
            self.assertTrue(summary["results"][0]["clinical_risk_fields_null"])
            for forbidden in ("sample_id", "genotype_alleles", "raw_score_exact_decimal"):
                self.assertNotIn('"' + forbidden + '":', json.dumps(summary))
            self.assertEqual((root / "output/results.private.json").stat().st_mode & 0o777, 0o600)
            private = json.loads((root / "output/results.private.json").read_text())
            self.assertEqual(private["details"][0]["result"]["raw_score_exact_decimal"], "0.875")

    def test_source_hash_failure_does_not_generate_result(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job, _ = self.bundle(root)
            with patch("run_experimental_weight_manifests_v1.load_research_input_manifest", side_effect=ValueError("manifest_file_hash_mismatch")):
                with self.assertRaises(ValueError): run([job], root / "output")
            self.assertFalse((root / "output").exists())

    def test_independently_pinned_model_required(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job, loaded = self.bundle(root); job["expected_model_sha256"] = "0" * 64
            with patch("run_experimental_weight_manifests_v1.load_research_input_manifest", return_value=loaded):
                with self.assertRaises(ValueError): run([job], root / "output")

    def test_same_person_required(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job1, loaded1 = self.bundle(root, "first", "A"); job2, loaded2 = self.bundle(root, "second", "B")
            with patch("run_experimental_weight_manifests_v1.load_research_input_manifest", side_effect=[loaded1, loaded2]):
                with self.assertRaises(ValueError): run([job1, job2], root / "output")

    def test_section_identity_required(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job, loaded = self.bundle(root); loaded[0]["test_key"]["sample_id"] = "OTHER"
            with patch("run_experimental_weight_manifests_v1.load_research_input_manifest", return_value=loaded):
                with self.assertRaises(ValueError): run([job], root / "output")

    def test_kind_inherited_from_verified_top_level(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job, loaded = self.bundle(root)
            loaded[0]["test_key"].pop("input_kind")
            with patch("run_experimental_weight_manifests_v1.load_research_input_manifest", return_value=loaded):
                summary = run([job], root / "output")
            self.assertEqual(summary["experimental_grade_counts"], {"medium": 1})
            self.assertNotIn("input_kind", loaded[0]["test_key"])

    def test_conflicting_section_kind_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job, loaded = self.bundle(root)
            loaded[0]["test_key"]["input_kind"] = "synthetic"
            with patch("run_experimental_weight_manifests_v1.load_research_input_manifest", return_value=loaded):
                with self.assertRaises(ValueError): run([job], root / "output")

    def test_missing_calls_stay_ungraded(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job, loaded = self.bundle(root); loaded[0]["test_key"]["calls"].pop()
            with patch("run_experimental_weight_manifests_v1.load_research_input_manifest", return_value=loaded):
                summary = run([job], root / "output")
            self.assertEqual(summary["not_computed_count"], 1)
            self.assertIsNone(summary["results"][0]["experimental_weight_grade"])

    def test_output_overwrite_and_empty_jobs_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); job, _ = self.bundle(root)
            with self.assertRaises(ValueError): run([job], root)
            with self.assertRaises(ValueError): run([], root / "new")


if __name__ == "__main__": unittest.main()
