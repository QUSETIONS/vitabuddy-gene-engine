from __future__ import annotations

import copy
import hashlib
import json
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))
import pgs002294_research as pgs
import ckb_prs4_breast_research as ckb
from disease_research_adapters_v1 import AdapterAssetError, score_research_adapter
import test_pgs002294_research as pgs_fixture


class DiseaseResearchAdapterTests(unittest.TestCase):
    def sample(self, calls, build):
        return {"sample_id": "SYNTHETIC", "genome_build": build, "calls": calls,
                "callset_sha256": "a" * 64, "reference_sha256": "b" * 64,
                "qc_policy_reference": "synthetic-QC", "allele_coordination_reference": "synthetic-exact-alleles"}

    def plugin(self, adapter, asset):
        return {"condition_id": "breast_cancer", "registry_condition_id": "breast_cancer",
                "adapter_id": adapter, "model_id": "PGS002294" if adapter == "pgs002294" else ckb.SCORE_ID,
                "model_version": "research-asset-pinned", "research_use_authorized": True,
                "score_asset_sha256": hashlib.sha256(asset).hexdigest()}

    def ckb_inputs(self):
        asset = (ROOT / "wgs_phase1_pipeline/config/scores/CKB_2025_BREAST_PRS4_GRCh37.tsv").read_bytes()
        loci = ckb._read_score(asset)
        calls = [{"chrom": chrom, "position": pos, "reference_allele": locus["other"],
                  "alternate_allele": locus["effect"], "genotype_alleles": [locus["other"], locus["effect"]],
                  "qc_pass": True, "filter": "PASS", "depth": 30, "gq": 60} for (chrom, pos), locus in loci.items()]
        return asset, self.sample(calls, "GRCh37")

    def test_ckb_all_66_loci_match_legacy_scorer(self):
        asset, sample = self.ckb_inputs()
        legacy = ckb.score_ckb_prs4_research(asset, sample, min_gq=20, min_depth=10, qc_policy_reference="synthetic-QC")
        result = score_research_adapter(self.plugin("ckb_prs4", asset), sample, asset)
        self.assertAlmostEqual(result["raw_score"], legacy["raw_weighted_score"])
        self.assertEqual(result["locus_count"], 66)
        self.assertEqual(result["provenance"]["callset_sha256"], "a" * 64)
        self.assertNotIn("SYNTHETIC", json.dumps(result))
        self.assertIsNone(result["tier"])

    def test_pgs111_signed_weights_match_legacy_scorer(self):
        asset, calls = pgs_fixture.PGS002294ResearchTests.synthetic_score_and_calls()
        sample = self.sample(calls, "GRCh38")
        with patch.object(pgs, "SCORE_SHA256", hashlib.sha256(asset).hexdigest()):
            legacy = pgs.score_pgs002294_research(asset, sample, min_gq=20, min_depth=10, qc_policy_reference="synthetic-QC")
            result = score_research_adapter(self.plugin("pgs002294", asset), sample, asset)
        self.assertAlmostEqual(result["raw_score"], legacy["raw_weighted_score"])
        self.assertEqual(result["locus_count"], 111)

    def test_ckb_missing_low_quality_and_bad_dosage_never_return_partial_scores(self):
        asset, sample = self.ckb_inputs()
        for change in ({"filter": "."}, {"gq": 1}, {"depth": 1}, {"dosage": 2}, {"dosage": True}):
            altered = copy.deepcopy(sample)
            altered["calls"][0].update(change)
            result = score_research_adapter(self.plugin("ckb_prs4", asset), altered, asset)
            self.assertEqual(result["status"], "not_rated")
            self.assertIsNone(result["raw_score"])

    def test_corrupt_asset_is_hard_failure(self):
        asset, sample = self.ckb_inputs()
        plugin = self.plugin("ckb_prs4", asset)
        with self.assertRaises(AdapterAssetError):
            score_research_adapter(plugin, sample, asset + b"corrupt")

    def test_breast_asset_cannot_be_relabelled_as_another_disease(self):
        asset, sample = self.ckb_inputs()
        plugin = self.plugin("ckb_prs4", asset)
        plugin["registry_condition_id"] = "lung_cancer"
        with self.assertRaisesRegex(AdapterAssetError, "condition_mismatch"):
            score_research_adapter(plugin, sample, asset)
