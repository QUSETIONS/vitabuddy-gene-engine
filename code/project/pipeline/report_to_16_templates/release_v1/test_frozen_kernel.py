from __future__ import annotations

import json
import importlib.util
import unittest
import sys
sys.path.insert(0,str(__import__("pathlib").Path(__file__).resolve().parent/"vendor"))
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MODULE_PATH = ROOT / "vendor" / "disease_algorithm_kernel_v1.py"
SPEC = importlib.util.spec_from_file_location("disease_kernel_test", MODULE_PATH)
KERNEL = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(KERNEL)


class DiseaseAlgorithmKernelTests(unittest.TestCase):
    def spec(self, **overrides):
        value = {
            "schema_version": KERNEL.MODEL_SCHEMA_VERSION,
            "condition_id": "synthetic_condition",
            "model_id": "synthetic-prs",
            "model_version": "1.0.0",
            "result_type": "research_raw_score",
            "model_kind": "research_pgs",
            "model_status": "research_only",
            "outcome": "synthetic_outcome",
            "population_label": "synthetic_population",
            "genome_build": "GRCh38",
            "use_status": "research_only_not_for_personal_tiering",
            "weight_semantics": "additive_diploid",
            "missing_policy": "require_all",
            "score_asset_sha256": "a" * 64,
            "input_qc_policy": {"min_gq": 20, "min_depth": 10, "filter": "PASS"},
            "evidence": {
                "external_validation": False,
                "calibration": False,
                "population_applicability": False,
                "threshold_review": False,
                "license_cleared": True,
            },
            "loci": [
                {"variant_id": "1:100:A:G", "reference_allele": "A", "alternate_allele": "G", "effect_allele": "G", "weight": 0.5},
                {"variant_id": "1:200:C:T", "reference_allele": "C", "alternate_allele": "T", "effect_allele": "C", "weight": -0.25},
            ],
        }
        value.update(overrides)
        return value

    def sample(self, **overrides):
        value = {
            "sample_id": "SYNTHETIC_SAMPLE",
            "callset_sha256": "b" * 64,
            "genome_build": "GRCh38",
            "calls": [
                {"variant_id": "1:100:A:G", "reference_allele": "A", "alternate_allele": "G", "genotype_alleles": ["A", "G"], "filter": "PASS", "gq": 60, "depth": 30, "qc_pass": True},
                {"variant_id": "1:200:C:T", "reference_allele": "C", "alternate_allele": "T", "genotype_alleles": ["C", "C"], "filter": "PASS", "gq": 60, "depth": 30, "qc_pass": True},
            ],
        }
        value.update(overrides)
        return value

    def test_research_additive_score_and_result_boundary(self):
        spec = self.spec()
        result = KERNEL.admit_result(spec, self.sample())
        self.assertEqual(result["status"], "scored_research_only")
        self.assertAlmostEqual(result["raw_score"], 0.0)
        self.assertIsNone(result["tier"])
        self.assertIsNone(result["percentile"])
        self.assertIsNone(result["absolute_risk"])
        self.assertNotIn("SYNTHETIC_SAMPLE", json.dumps(result))

    def test_revoked_source_coordinates_rejected_even_after_model_rename(self):
        provenance = {"source_pgs_id": "PGS005163", "source_score_sha256": "95683dea1a6e751c383d4474b149afb297a7420bc17a0f54cf7d84b483214fe9"}
        for variant_id, ref, alt in (("9:33422490:CT:C", "CT", "C"), ("6:117463494:T:TTG", "T", "TTG")):
            spec = self.spec(model_id="renamed-but-still-wrong", source_provenance=provenance,
                loci=[{"variant_id": variant_id, "reference_allele": ref, "alternate_allele": alt, "effect_allele": ref, "weight": 0.095}])
            with self.assertRaisesRegex(KERNEL.ModelSpecError, "revoked_source_coordinate"):
                KERNEL.validate_model_spec(spec)

    def test_reviewed_new_coordinates_not_revoked_and_unrelated_models_unchanged(self):
        provenance = {"source_pgs_id": "PGS005163", "source_score_sha256": "95683dea1a6e751c383d4474b149afb297a7420bc17a0f54cf7d84b483214fe9"}
        spec = self.spec(source_provenance=provenance, loci=[
            {"variant_id": "9:33422490:C:CT", "reference_allele": "C", "alternate_allele": "CT", "effect_allele": "C", "weight": 0.095},
            {"variant_id": "6:117463495:T:TTG", "reference_allele": "T", "alternate_allele": "TTG", "effect_allele": "T", "weight": 0.086}])
        self.assertEqual(len(KERNEL.validate_model_spec(spec)["loci"]), 2)
        self.assertEqual(len(KERNEL.validate_model_spec(self.spec())["loci"]), 2)

    def test_negative_weight_and_dosage_are_recomputed(self):
        spec = self.spec()
        sample = self.sample()
        sample["calls"][0]["genotype_alleles"] = ["G", "G"]
        sample["calls"][1]["genotype_alleles"] = ["C", "T"]
        self.assertAlmostEqual(KERNEL.compute_research_score(spec, sample)["raw_score"], 0.75)

    def test_missing_duplicate_bad_build_and_bad_filter_fail_closed(self):
        spec = self.spec()
        missing = self.sample(calls=self.sample()["calls"][:1])
        with self.assertRaises(KERNEL.SampleInputError):
            KERNEL.compute_research_score(spec, missing)
        duplicate = self.sample(calls=self.sample()["calls"] + [self.sample()["calls"][0]])
        with self.assertRaises(KERNEL.SampleInputError):
            KERNEL.compute_research_score(spec, duplicate)
        bad_build = self.sample(genome_build="GRCh37")
        with self.assertRaises(KERNEL.SampleInputError):
            KERNEL.compute_research_score(spec, bad_build)
        bad_filter = self.sample()
        bad_filter["calls"][0]["filter"] = "."
        result = KERNEL.admit_result(spec, bad_filter)
        self.assertEqual(result["status"], "not_rated")
        self.assertIn("not_rated_missing_qc", result["not_rated_reasons"])

    def test_absolute_risk_without_all_gates_is_not_rated(self):
        spec = self.spec(result_type="absolute_disease_risk", model_kind="calibrated_logistic_absolute_risk")
        result = KERNEL.admit_result(spec, self.sample())
        self.assertEqual(result["status"], "not_rated")
        self.assertIn("not_rated_missing_calibration", result["not_rated_reasons"])
        self.assertIn("not_rated_population_mismatch", result["not_rated_reasons"])
        self.assertIsNone(result["absolute_risk"])

    def test_unapproved_model_is_not_rated(self):
        result = KERNEL.admit_result(self.spec(model_status="unreviewed"), self.sample())
        self.assertEqual(result["status"], "not_rated")
        self.assertIn("not_rated_model_unapproved", result["not_rated_reasons"])

    def test_research_permission_does_not_claim_commercial_license_or_personal_risk(self):
        spec = self.spec()
        spec["evidence"].update(license_cleared=False, research_use_authorized=True)
        result = KERNEL.admit_result(spec, self.sample())
        self.assertEqual(result["status"], "scored_research_only")
        self.assertFalse(KERNEL.validate_model_spec(spec)["evidence"]["license_cleared"])
        for result_type in ("absolute_disease_risk", "current_diagnosis", "relative_genetic_risk"):
            unsafe = {**spec, "result_type": result_type}
            result = KERNEL.admit_result(unsafe, self.sample())
            self.assertEqual(result["status"], "not_rated")
            self.assertIn("not_rated_license_or_evidence", result["not_rated_reasons"])
        with self.assertRaises(KERNEL.ModelSpecError):
            KERNEL.validate_model_spec({**spec, "model_status": "approved"})
        spec["evidence"]["research_use_authorized"] = False
        self.assertEqual(KERNEL.admit_result(spec, self.sample())["status"], "not_rated")

    def test_model_spec_requires_complete_evidence_and_loci_contract(self):
        with self.assertRaises(KERNEL.ModelSpecError):
            KERNEL.validate_model_spec(self.spec(loci=[{"variant_id": "x", "reference_allele": "A", "alternate_allele": "G", "effect_allele": "T", "weight": 1}]))
        with self.assertRaises(KERNEL.ModelSpecError):
            KERNEL.validate_model_spec(self.spec(missing_policy="impute_reference"))

    def test_registry_catalog_maps_conditions_without_creating_models(self):
        registry = {
            "schema_version": "health-risk-model-registry-v2",
            "inventory": {
                "breast_cancer": {"relative_genetic_risk": {"status": "research_candidate_only"}, "absolute_risk": {"status": "no_approved_model_found_in_repository"}},
                "lung_cancer": {"relative_genetic_risk": {"status": "catalog_associations_unreviewed"}, "absolute_risk": {"status": "no_approved_model_found_in_repository"}},
            },
        }
        policy = {"schema_version": KERNEL.CATALOG_SCHEMA_VERSION}
        catalog = KERNEL.build_catalog_from_registry(registry, policy)
        self.assertEqual(catalog["approved_model_count"], 0)
        self.assertEqual({row["plugin_state"] for row in catalog["conditions"]}, {"research_only", "not_rated_model_unreviewed"})


if __name__ == "__main__":
    unittest.main()
