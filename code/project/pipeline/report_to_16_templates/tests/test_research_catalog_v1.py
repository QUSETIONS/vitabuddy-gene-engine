from __future__ import annotations

import copy
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))
from disease_algorithm_kernel_v1 import ModelSpecError
from research_catalog_v1 import build_research_catalog_from_registry


class ResearchCatalogTests(unittest.TestCase):
    def setUp(self):
        config = ROOT / "wgs_phase1_pipeline" / "config"
        self.registry = json.loads((config / "health_risk_model_registry.json").read_text())
        self.policy = json.loads((config / "disease_algorithm_catalog_v1.json").read_text())

    def test_all_35_conditions_and_comparator_are_present_without_registry_mutation(self):
        before = copy.deepcopy(self.registry)
        catalog = build_research_catalog_from_registry(self.registry, self.policy)
        self.assertEqual(catalog["condition_count"], 35)
        self.assertEqual(len(catalog["plugins"]), 36)
        self.assertEqual({p["registry_condition_id"] for p in catalog["plugins"]}, set(self.registry["inventory"]))
        self.assertEqual(sum(p["plugin_state"] == "research_only" for p in catalog["plugins"]), 2)
        self.assertEqual(catalog["approved_model_count"], 0)
        self.assertEqual(self.registry, before)

    def test_catalog_hits_cannot_be_promoted_to_scoring(self):
        self.policy["plugins"][0]["condition_id"] = "lung_cancer"
        with self.assertRaisesRegex(ModelSpecError, "metadata_cannot"):
            build_research_catalog_from_registry(self.registry, self.policy)

    def test_candidate_hash_and_model_identity_must_match_registry(self):
        for field, value in (("score_asset_sha256", "0" * 64), ("model_id", "PGS_UNREVIEWED")):
            policy = copy.deepcopy(self.policy)
            policy["plugins"][0][field] = value
            with self.assertRaises(ModelSpecError):
                build_research_catalog_from_registry(self.registry, policy)

    def test_unbound_candidate_and_missing_models_remain_explicit(self):
        self.policy["plugins"] = []
        catalog = build_research_catalog_from_registry(self.registry, self.policy)
        rows = {p["condition_id"]: p for p in catalog["plugins"]}
        self.assertEqual(rows["breast_cancer"]["not_rated_reason"], "not_rated_research_adapter_unavailable")
        self.assertEqual(rows["lung_cancer"]["not_rated_reason"], "not_rated_model_unreviewed")
        self.assertEqual(rows["pancreatic_cancer"]["not_rated_reason"], "not_rated_no_model")

    def test_duplicate_unknown_condition_and_wrong_schema_fail(self):
        variants = []
        duplicate = copy.deepcopy(self.policy)
        duplicate["plugins"].append(duplicate["plugins"][0])
        variants.append(duplicate)
        unknown = copy.deepcopy(self.policy)
        unknown["plugins"][0]["condition_id"] = "UNKNOWN"
        variants.append(unknown)
        for policy in variants:
            with self.assertRaises(ModelSpecError):
                build_research_catalog_from_registry(self.registry, policy)
        self.registry["schema_version"] = "wrong"
        with self.assertRaises(ModelSpecError):
            build_research_catalog_from_registry(self.registry, self.policy)
