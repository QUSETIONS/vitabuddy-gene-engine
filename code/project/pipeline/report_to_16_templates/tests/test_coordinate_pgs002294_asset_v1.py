import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from coordinate_pgs002294_asset_v1 import select_exact_candidate, verify_merge_receipts
from coordinate_pgs002294_asset_v1 import research_experiment_config, MODEL_ID
from pgs002294_research import SCORE_SHA256


class CoordinateResearchAssetTests(unittest.TestCase):
    def row(self):
        return {"rsID": "rs1", "hm_rsID": "", "effect_allele": "AT", "other_allele": "A", "hm_chr": "1", "hm_pos": "101"}

    def record(self):
        return {"id": "rs1", "position": 100, "reference": "AT", "alternates": ["A", "ATT"]}

    def test_exact_pair_unique_reference_and_one_base_correction(self):
        found = select_exact_candidate(self.row(), [self.record()], lambda *args: "AT")
        self.assertEqual(found, {"position": 100, "reference": "AT", "alternate": "A"})

    def test_wrong_reference_wrong_ID_and_large_delta_fail(self):
        with self.assertRaises(ValueError):
            select_exact_candidate(self.row(), [self.record()], lambda *args: "GG")
        for altered in ({"id": "rs2"}, {"position": 90}, {"alternates": ["G"]}):
            with self.assertRaises(ValueError):
                select_exact_candidate(self.row(), [{**self.record(), **altered}], lambda *args: "AT")

    def test_ambiguous_candidates_fail(self):
        with self.assertRaises(ValueError):
            select_exact_candidate(self.row(), [self.record(), {**self.record(), "position": 101}], lambda *args: "AT")

    def test_rsID_alias_requires_correct_forward_merge_receipts(self):
        old = {"refsnp_id": "141580207", "merged_snapshot_data": {"merged_into": ["112007516"]}}
        current = {"refsnp_id": "112007516", "primary_snapshot_data": {"placements_with_allele": [
            {"seq_id": "NC_000022.11", "placement_annot": {"is_aln_opposite_orientation": False, "is_mismatch": False}}]}}
        self.assertEqual(verify_merge_receipts(old, current), {"rs141580207": ["rs112007516"]})
        current["primary_snapshot_data"]["placements_with_allele"][0]["placement_annot"]["is_aln_opposite_orientation"] = True
        with self.assertRaises(ValueError):
            verify_merge_receipts(old, current)
        current["primary_snapshot_data"]["placements_with_allele"][0]["placement_annot"].pop("is_aln_opposite_orientation")
        with self.assertRaises(ValueError):
            verify_merge_receipts(old, current)

    def test_research_derivative_binding_does_not_mutate_registry_or_approve_models(self):
        registry = {"absolute_risk_models": {}, "relative_genetic_models": {}, "inventory": {
            "breast_cancer": {"relative_genetic_risk": {"status": "research_candidate_only",
                "candidate": {"pgs_id": "PGS002294", "scoring_file_sha256": SCORE_SHA256}}}}}
        policy = {"plugins": [{"condition_id": "breast_cancer", "model_id": "PGS002294",
                              "score_asset_sha256": SCORE_SHA256, "research_use_authorized": True}]}
        result, generated = research_experiment_config(registry, policy, "a"*64)
        self.assertEqual(result["absolute_risk_models"], {})
        self.assertEqual(result["relative_genetic_models"], {})
        self.assertNotIn("research_comparators", registry["inventory"]["breast_cancer"]["relative_genetic_risk"])
        self.assertEqual(policy["plugins"][0]["model_id"], "PGS002294")
        self.assertEqual(generated["plugins"][0]["model_id"], MODEL_ID)
        policy["plugins"][0]["score_asset_sha256"] = "b"*64
        with self.assertRaises(ValueError):
            research_experiment_config(registry, policy, "a"*64)
