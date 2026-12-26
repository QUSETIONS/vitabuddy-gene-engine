import copy
import sys
from pathlib import Path
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from finalize_disease_gap_batch_v1 import integrate, display_state
from audit_als_author_variant_v1 import source_candidates


class GapResolutionTests(unittest.TestCase):
    def test_rejected_candidates_are_not_displayed_as_completed_subtypes(self):
        row = {"alternative_model_results": [{"admitted": False, "experimental_weight_grade": None}]}
        self.assertEqual(display_state(row), "候选模型准入未通过，未计算")
        row["alternative_model_results"].append({"experimental_weight_grade": "low"})
        self.assertIn("部分亚型已有结果", display_state(row))
        self.assertEqual(display_state({"real_calling_attempted": True}), "已运行，未取得完整合格输入")

    def base(self):
        return {"results": [{"trait_id": "health_"+str(i), "template": "健康风险", "experimental_weight_grade": None,
                            "real_calling_attempted": False} for i in range(35)]+[{"trait_id": "mono_"+str(i), "template": "遗传病"} for i in range(31)],
                "resolved_models": 18}

    def score(self, condition, pgs="PGS000001"):
        return {"condition_id": condition, "pgs_id": pgs, "admitted": True, "real_calling_attempted": True,
                "status": "experimental_weight_band_computed", "model_locus_count": 2, "qc_pass_call_count": 2,
                "experimental_weight_grade": "medium", "independent_exact_sum_checked": True, "clinical_risk_fields_null": True}

    def test_subtype_scores_are_not_parent_risk_grades(self):
        base = self.base(); original = copy.deepcopy(base)
        result = integrate(base, [self.score("health_0"), self.score("health_0", "PGS000002")], [], [])
        self.assertIsNone(result["results"][0]["experimental_weight_grade"])
        self.assertEqual(result["computed_score_band_count"], 0)
        self.assertEqual(result["complete_model_scores_count"], 2)
        self.assertEqual(result["health_entries_with_any_score_count"], 1)
        self.assertEqual(result["subtype_only_health_entry_count"], 1)
        self.assertEqual(base, original)

    def test_incomplete_or_private_or_duplicate_models_not_counted_as_success(self):
        row = self.score("health_0"); row["qc_pass_call_count"] = 1
        with self.assertRaises(ValueError): integrate(self.base(), [row], [], [])
        row = self.score("health_0"); row["sample_id"] = "SYNTHETIC"
        with self.assertRaises(ValueError): integrate(self.base(), [row], [], [])
        row = self.score("health_0")
        with self.assertRaises(ValueError): integrate(self.base(), [row, row], [], [])
        with self.assertRaises(ValueError): integrate(self.base(), [self.score("mono_0")], [], [])

    def test_direct_count_and_source_record_scope(self):
        base = self.base(); base["results"][0]["reason"] = "full_published_asset_not_yet_admitted_or_fixed_model_missing"
        result = integrate(base, [], [self.score("health_0")], [])
        self.assertEqual(result["computed_score_band_count"], 1)
        self.assertEqual(result["complete_model_scores_count"], 1)
        self.assertEqual(result["results"][0]["reason"], "engineering_convention_not_validated_risk")
        self.assertEqual(result["results"][0]["previous_reason"], base["results"][0]["reason"])
        self.assertTrue(result["results"][0]["fixed_model_bound_before_run"])

    def test_official_ALS_original_build_and_identity_are_explicit(self):
        placement = {"seq_id": "NC_000009.11", "placement_annot": {"is_aln_opposite_orientation": False,
                     "is_mismatch": False, "seq_id_traits_by_assembly": [{"assembly_name": "GRCh37.p13", "is_chromosome": True}]},
                     "alleles": [{"allele": {"spdi": {"seq_id": "NC_000009.11", "position": 99,
                       "deleted_sequence": "CA", "inserted_sequence": "C"}}}]}
        data = {"refsnp_id": "1", "primary_snapshot_data": {"placements_with_allele": [placement]}}
        self.assertEqual(source_candidates({"ID": "rs1"}, data)[0]["position_1based"], 100)
        placement["placement_annot"]["is_aln_opposite_orientation"] = True
        self.assertEqual(source_candidates({"ID": "rs1"}, data), [])
        with self.assertRaises(ValueError): source_candidates({"ID": "rs2"}, data)


if __name__ == "__main__": unittest.main()
