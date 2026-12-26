from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNNER_PATH = ROOT / "wgs_phase1_pipeline" / "run_research_scores_v1.py"
KERNEL_PATH = ROOT / "wgs_phase1_pipeline" / "disease_algorithm_kernel_v1.py"

kernel_spec = importlib.util.spec_from_file_location("kernel_for_runner_test", KERNEL_PATH)
KERNEL = importlib.util.module_from_spec(kernel_spec)
assert kernel_spec and kernel_spec.loader
kernel_spec.loader.exec_module(KERNEL)
runner_spec = importlib.util.spec_from_file_location("runner_for_test", RUNNER_PATH)
RUNNER = importlib.util.module_from_spec(runner_spec)
assert runner_spec and runner_spec.loader
runner_spec.loader.exec_module(RUNNER)


class ResearchScoreRunnerTests(unittest.TestCase):
    def model_spec(self):
        return {
            "schema_version": KERNEL.MODEL_SCHEMA_VERSION,
            "condition_id": "synthetic_condition",
            "model_id": "synthetic-model",
            "model_version": "1",
            "result_type": "research_raw_score",
            "model_kind": "research_pgs",
            "model_status": "research_only",
            "outcome": "synthetic_outcome",
            "population_label": "synthetic_population",
            "genome_build": "GRCh38",
            "use_status": "research_only_not_for_personal_tiering",
            "weight_semantics": "additive_diploid",
            "missing_policy": "require_all",
            "input_qc_policy": {"min_gq": 20, "min_depth": 10, "filter": "PASS"},
            "evidence": {"external_validation": False, "calibration": False, "population_applicability": False, "threshold_review": False, "license_cleared": True},
            "loci": [{"variant_id": "1:1:A:G", "reference_allele": "A", "alternate_allele": "G", "effect_allele": "G", "weight": 0.5}],
        }

    def sample(self):
        return {"sample_id": "SYNTHETIC", "input_kind": "synthetic", "generic": {"sample_id": "SYNTHETIC", "callset_sha256": "c" * 64, "reference_sha256": "d" * 64, "qc_policy_reference": "synthetic-QC", "allele_coordination_reference": "synthetic-coordination", "genome_build": "GRCh38", "calls": [{"variant_id": "1:1:A:G", "reference_allele": "A", "alternate_allele": "G", "genotype_alleles": ["A", "G"], "filter": "PASS", "gq": 60, "depth": 30, "qc_pass": True}]}}

    def asset(self):
        return json.dumps(self.model_spec(), sort_keys=True).encode()

    def catalog(self):
        asset_hash = hashlib.sha256(self.asset()).hexdigest()
        return {"schema_version": "disease-algorithm-catalog-v1", "plugins": [{"condition_id": "synthetic_condition", "model_id": "synthetic-model", "model_version": "1", "plugin_state": "research_only", "adapter_id": "generic_additive", "asset_id": "generic_asset", "input_key": "generic", "score_asset_sha256": asset_hash, "model_spec": self.model_spec()}, {"condition_id": "missing_condition", "plugin_state": "not_rated", "adapter_id": "none", "not_rated_reason": "no_reviewed_score_asset"}]}

    def test_mixed_scored_and_not_rated_results_are_explicit(self):
        summary = RUNNER.run_research_scores(self.catalog(), self.sample(), {"generic_asset": self.asset()}, detail=False)
        self.assertEqual(summary["status_counts"], {"not_rated": 1, "scored_research_only": 1})
        self.assertFalse(summary["sample_id_included"])
        self.assertIsNone(summary["results"])

    def test_detail_is_opt_in_and_still_has_no_tier_or_probability(self):
        summary = RUNNER.run_research_scores(self.catalog(), self.sample(), {"generic_asset": self.asset()}, detail=True)
        scored = next(row for row in summary["results"] if row["status"] == "scored_research_only")
        self.assertEqual(scored["raw_score"], 0.5)
        self.assertIsNone(scored["tier"])
        self.assertIsNone(scored["percentile"])
        self.assertIsNone(scored["absolute_risk"])
        self.assertNotIn("SYNTHETIC", json.dumps(scored))

    def test_hash_mismatch_is_hard_failure(self):
        catalog = copy.deepcopy(self.catalog())
        catalog["plugins"][0]["score_asset_sha256"] = "d" * 64
        with self.assertRaises(RUNNER.ResearchRunnerError):
            RUNNER.run_research_scores(catalog, self.sample(), {"generic_asset": self.asset()})

    def test_missing_asset_becomes_not_rated(self):
        summary = RUNNER.run_research_scores(self.catalog(), self.sample(), {}, detail=False)
        self.assertEqual(summary["status_counts"]["not_rated"], 2)
        self.assertEqual(summary["scored_research_only_count"], 0)

    def test_provenance_and_section_linkage_are_required(self):
        for field in ("reference_sha256", "callset_sha256", "qc_policy_reference", "allele_coordination_reference"):
            sample = self.sample()
            del sample["generic"][field]
            result = RUNNER.run_research_scores(self.catalog(), sample, {"generic_asset": self.asset()}, detail=True)
            self.assertEqual(result["scored_research_only_count"], 0)
        sample = self.sample()
        sample["generic"]["sample_id"] = "OTHER"
        result = RUNNER.run_research_scores(self.catalog(), sample, {"generic_asset": self.asset()}, detail=True)
        self.assertEqual(result["scored_research_only_count"], 0)

    def test_generic_weight_must_come_from_pinned_asset(self):
        catalog = self.catalog()
        catalog["plugins"][0]["model_spec"]["loci"][0]["weight"] = 99
        with self.assertRaises(RUNNER.ResearchRunnerError):
            RUNNER.run_research_scores(catalog, self.sample(), {"generic_asset": self.asset()})

    def test_duplicate_plugin_and_clinical_policy_are_hard_failures(self):
        catalog = self.catalog()
        catalog["plugins"].append(catalog["plugins"][0])
        with self.assertRaises(RUNNER.ResearchRunnerError):
            RUNNER.run_research_scores(catalog, self.sample(), {})
        catalog = self.catalog()
        catalog["policy"] = {"allow_user_tiering": True}
        with self.assertRaises(RUNNER.ResearchRunnerError):
            RUNNER.run_research_scores(catalog, self.sample(), {})


if __name__ == "__main__":
    unittest.main()
