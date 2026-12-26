"""Research template contract using synthetic data only."""
import copy
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from build_genetic_template_preview_v1 import build_case_preview, make_assessment, run_preview
from run_genetic_only_round_v1 import evaluate_genetic_only, SCHEMA, SCOPE
from test_disease_research_tiering_v1 import fixture_model, fixture_sample, fixture_reference, fixture_policy


class GeneticTemplatePreviewTest(unittest.TestCase):
    def setUp(self):
        self.model = fixture_model()
        self.sample = fixture_sample()
        self.reference = fixture_reference(self.model)
        self.policy = fixture_policy(self.model, self.reference)
        self.policy.update(interpretation="exploratory_reference_position_only",
                           applicability={"required_anatomy": [], "age_range": None})
        private, _ = evaluate_genetic_only(self.model, self.sample, self.reference,
            reference_sha256=self.reference["asset_sha256"], policy=self.policy)
        self.row = {"private_sample_alias": "RESEARCH_01", "result": private,
                    "provenance": {"manifest_sha256": "a"*64, "model_file_sha256": "b"*64, "input_key": "test"}}
        self.templates = {f"other_{i}.json": b'{"food_preference":{"level":"high"}}' for i in range(15)}
        self.templates["health.json"] = json.dumps({"health_risk": {"categories": [{"traits": [
            {"trait_id": self.model["condition_id"], "level": "high", "analysis": "old high risk"},
            {"trait_id": "not_scored_disease", "level": "low", "analysis": "old low risk"}]}]}}).encode()

    def test_score_and_band_are_not_disease_risk(self):
        assessment = make_assessment(self.row)
        self.assertEqual(assessment["status"], "genetic_reference_band")
        self.assertEqual(assessment["reference_band"], "medium")
        self.assertIsNone(assessment["tier"])
        self.assertIsNone(assessment["absolute_risk"])
        self.assertFalse(assessment["allow_user_delivery"])

    def test_old_levels_and_conclusions_removed(self):
        output, summary = build_case_preview(self.templates, [self.row])
        traits = json.loads(output["health.json"])["health_risk"]["categories"][0]["traits"]
        self.assertTrue(all(t["level"] is None for t in traits))
        self.assertNotIn("old high risk", str(traits))
        self.assertNotIn("old low risk", str(traits))
        self.assertEqual(traits[1]["genetic_assessment"]["status"], "not_computed")
        self.assertEqual(summary["legacy_health_levels_remaining"], 0)

    def test_non_health_templates_byte_identical(self):
        output, _ = build_case_preview(self.templates, [self.row])
        for name in self.templates:
            if name != "health.json":
                self.assertEqual(output[name], self.templates[name])
        self.assertEqual(json.loads(output["other_0.json"])["food_preference"]["level"], "high")

    def test_missing_loci_never_zero_or_low(self):
        sample = copy.deepcopy(self.sample)
        sample["calls"].pop()
        result, _ = evaluate_genetic_only(self.model, sample)
        row = copy.deepcopy(self.row)
        row["result"] = result
        assessment = make_assessment(row)
        self.assertIsNone(assessment["genetic_score"])
        self.assertIsNone(assessment["reference_band"])
        self.assertEqual(assessment["status"], "not_scored")

    def test_complete_score_without_reference(self):
        result, _ = evaluate_genetic_only(self.model, self.sample)
        row = copy.deepcopy(self.row)
        row["result"] = result
        assessment = make_assessment(row)
        self.assertEqual(assessment["status"], "genetic_score_only")
        self.assertIsNone(assessment["reference_band"])

    def test_background_guess_rejected(self):
        row = copy.deepcopy(self.row)
        row["result"]["background"]["age"] = 40
        with self.assertRaisesRegex(ValueError, "background_not_deferred"):
            make_assessment(row)

    def test_clinical_grade_rejected(self):
        row = copy.deepcopy(self.row)
        row["result"]["tier"] = "high"
        with self.assertRaisesRegex(ValueError, "clinical_or_comprehensive_fields"):
            make_assessment(row)

    def test_delivery_permission_rejected(self):
        row = copy.deepcopy(self.row)
        row["result"]["allow_user_delivery"] = True
        with self.assertRaisesRegex(ValueError, "not_a_private_genetic_only_result"):
            make_assessment(row)

    def test_missing_provenance_rejected(self):
        row = copy.deepcopy(self.row)
        row["provenance"]["model_file_sha256"] = "unknown"
        with self.assertRaisesRegex(ValueError, "missing_score_provenance_binding"):
            make_assessment(row)

    def test_duplicate_result_rejected(self):
        with self.assertRaisesRegex(ValueError, "duplicate_condition_result"):
            build_case_preview(self.templates, [self.row, self.row])

    def test_missing_target_condition_rejected(self):
        row = copy.deepcopy(self.row)
        row["result"]["condition_id"] = "wrong_condition"
        with self.assertRaisesRegex(ValueError, "scored_condition_missing"):
            build_case_preview(self.templates, [row])

    def test_16_required(self):
        templates = dict(self.templates)
        templates.pop("other_0.json")
        with self.assertRaisesRegex(ValueError, "exactly_16"):
            build_case_preview(templates, [self.row])

    def test_duplicate_health_condition_rejected(self):
        health = json.loads(self.templates["health.json"])
        traits = health["health_risk"]["categories"][0]["traits"]
        traits.append(copy.deepcopy(traits[0]))
        self.templates["health.json"] = json.dumps(health).encode()
        with self.assertRaisesRegex(ValueError, "missing_or_duplicate_health_condition"):
            build_case_preview(self.templates, [self.row])

    def test_private_contract_has_no_genotypes_or_percentile(self):
        assessment = make_assessment(self.row)
        for field in ("calls", "genotype_alleles", "sample_id", "percentile"):
            self.assertNotIn(field, assessment)

    def prepare_run(self, root):
        root = Path(root)
        directory = root / "run" / "final_v2" / "filled_templates"
        directory.mkdir(parents=True)
        for name, raw in self.templates.items():
            (directory / name).write_bytes(raw)
        bam = root / "run" / "report_work" / "SYNTHETIC" / "sample.bam"
        bam.parent.mkdir(parents=True)
        bam.write_bytes(b"synthetic-not-real-bam")
        trace = root / "RESEARCH_01" / "alignment.provenance.private.json"
        trace.parent.mkdir()
        trace.write_text(json.dumps({"source_bam": str(bam), "source_bam_size": bam.stat().st_size,
                                    "source_bam_mtime_ns": bam.stat().st_mtime_ns}))
        sample = root / "sample.json"
        sample.write_text(json.dumps({"sample_id": "RESEARCH_01"}))
        manifest = root / "manifest.json"
        manifest.write_text(json.dumps({"sample": {"path": str(sample), "sha256": hashlib.sha256(sample.read_bytes()).hexdigest()}}))
        row = copy.deepcopy(self.row)
        row["provenance"].update(manifest=str(manifest), manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest())
        round_path = root / "round.private.json"
        round_path.write_text(json.dumps({"schema_version": SCHEMA, "scope": SCOPE, "results": [row]}))
        binding = root / "bindings.json"
        registry = root / "registry.json"
        registry.write_text(json.dumps({"schema_version": "health-risk-model-registry-v2",
            "inventory": {self.model["condition_id"]: {}, "not_scored_disease": {}}}))
        binding.write_text(json.dumps({"round_private_sha256": hashlib.sha256(round_path.read_bytes()).hexdigest(),
            "health_condition_registry": {"path": str(registry), "sha256": hashlib.sha256(registry.read_bytes()).hexdigest()},
            "cases": [{"private_sample_alias": "RESEARCH_01", "template_directory": str(directory),
                       "alignment_provenance": str(trace), "alignment_provenance_sha256": hashlib.sha256(trace.read_bytes()).hexdigest()}]}))
        return round_path, binding

    def test_file_run_16_templates_private_and_summary_no_results(self):
        with tempfile.TemporaryDirectory() as root:
            round_path, bindings = self.prepare_run(root)
            out = Path(root) / "preview"
            summary = run_preview(round_path, bindings, out)
            self.assertEqual(summary["template_count"], 16)
            self.assertEqual(summary["unchanged_non_health_templates"], 15)
            self.assertEqual(len(list((out / "case_01").glob("*.json"))), 17)
            self.assertNotIn("genetic_score", summary)
            self.assertEqual((out / "case_01" / "health.json").stat().st_mode & 0o777, 0o600)

    def test_tampered_round_rejected_before_output(self):
        with tempfile.TemporaryDirectory() as root:
            round_path, bindings = self.prepare_run(root)
            round_path.write_text(round_path.read_text()+" ")
            out = Path(root) / "preview"
            with self.assertRaisesRegex(ValueError, "round_private_hash_mismatch"):
                run_preview(round_path, bindings, out)
            self.assertFalse(out.exists())

    def test_wrong_template_source_run_rejected(self):
        with tempfile.TemporaryDirectory() as root:
            round_path, bindings = self.prepare_run(root)
            data = json.loads(bindings.read_text())
            data["cases"][0]["template_directory"] = root
            bindings.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "template_directory_not_bound_to_source_run"):
                run_preview(round_path, bindings, Path(root)/"preview")

    def test_legacy_drug_and_food_items_excluded_from_health(self):
        health = json.loads(self.templates["health.json"])
        health["health_risk"]["categories"].append({"count": 2, "traits": [
            {"trait_id": "warfarin", "level": "high", "analysis": "old"},
            {"trait_id": "coriander_aversion", "level": "high", "analysis": "old"}]})
        self.templates["health.json"] = json.dumps(health).encode()
        output, summary = build_case_preview(self.templates, [self.row],
            health_condition_ids={self.model["condition_id"], "not_scored_disease"})
        self.assertEqual(summary["excluded_legacy_non_disease_health_items"], 2)
        self.assertNotIn("warfarin", output["health.json"].decode())
        self.assertEqual(len(json.loads(output["health.json"])["health_risk"]["categories"]), 1)

    def test_result_outside_disease_registry_rejected(self):
        with self.assertRaisesRegex(ValueError, "result_outside_current_disease_registry"):
            build_case_preview(self.templates, [self.row], health_condition_ids={"not_scored_disease"})

    def test_missing_current_registry_condition_rejected(self):
        with self.assertRaisesRegex(ValueError, "source_health_template_missing"):
            build_case_preview(self.templates, [self.row],
                health_condition_ids={self.model["condition_id"], "missing_disease"})

    def test_registry_hash_mutation_rejected(self):
        with tempfile.TemporaryDirectory() as root:
            round_path, bindings = self.prepare_run(root)
            registry = Path(root)/"registry.json"
            registry.write_text(registry.read_text()+" ")
            with self.assertRaisesRegex(ValueError, "health_condition_registry_hash_mismatch"):
                run_preview(round_path, bindings, Path(root)/"preview")


if __name__ == "__main__":
    unittest.main()
