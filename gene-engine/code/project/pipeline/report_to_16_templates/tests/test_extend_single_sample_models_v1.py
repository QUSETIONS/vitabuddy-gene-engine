"""Synthetic expansion guards; not medical validation."""
import copy
import gzip
import hashlib
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from extend_single_sample_models_v1 import extension_plan, verify_preserved_results
from run_genetic_only_round_v1 import SCHEMA


class ExtensionTests(unittest.TestCase):
    def setUp(self):
        raw = gzip.compress(b"#format_version=2.0\n#pgs_id=PGS999999\n#trait_reported=Test\n#trait_efo=TEST\n#weight_type=beta\n#citation=doi:10.test/test\n#variants_number=1\n#HmPOS_build=GRCh38\nrsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\nrs1\t1\t100\tG\tA\t-0.1\n")
        self.assets = {"PGS999999":raw}
        self.review = {"schema_version":"reviewed-pgs-research-assets-v1","models":[{
            "condition_id":"new_disease","pgs_id":"PGS999999","source_sha256":hashlib.sha256(raw).hexdigest(),
            "trait_reported":"Test","trait_efo":"TEST","weight_type":"beta","doi":"10.test/test",
            "variants_number":1,"research_use_authorized":True,"commercial_license_cleared":False}]}
        self.registry = {"items":[{"template_name":"健康风险","trait_id":"new_disease"},
            {"template_name":"健康风险","trait_id":"old_disease","binding":{"condition_id":"old_disease"}}]}
        self.bundle = {"schema_version":SCHEMA,"jobs":[{"manifest":"synthetic"}]}
        row = {"private_sample_alias":"SYNTHETIC_01","provenance":{"model_file_sha256":"a"*64},
            "result":{"condition_id":"old_disease","score":{"status":"scored_research_only","raw_score_exact_decimal":"0.123456789123456789"},
                "comparison":None,"exploratory_reference_band":None}}
        self.previous = {"results":[row]}
        new = copy.deepcopy(row); new["result"]["condition_id"]="new_disease"
        self.fresh = {"results":[copy.deepcopy(row),new]}

    def plan(self):
        return extension_plan(self.registry,self.review,self.assets,"SYNTHETIC_01",self.bundle)

    def test_full_signed_source_preserved(self):
        self.assertEqual(self.plan()[0]["variants_number"],1)
        self.assertEqual(self.plan()[0]["source_sha256"],self.review["models"][0]["source_sha256"])

    def test_plan_does_not_mutate_review(self):
        plan=self.plan(); plan[0]["variants_number"]=2
        self.assertEqual(self.review["models"][0]["variants_number"],1)

    def test_unmapped_target_rejected(self):
        self.review["models"][0]["condition_id"]="another"
        with self.assertRaisesRegex(ValueError,"exact_health_target"):self.plan()

    def test_existing_disease_not_replaced(self):
        self.review["models"][0]["condition_id"]="old_disease"
        with self.assertRaisesRegex(ValueError,"exact_health_target"):self.plan()

    def test_subtype_not_relabelled_to_general_target(self):
        self.review["models"][0]["condition_id"]="new_disease_subtype"
        with self.assertRaisesRegex(ValueError,"exact_health_target"):self.plan()

    def test_duplicate_condition_rejected(self):
        self.review["models"].append(copy.deepcopy(self.review["models"][0]))
        with self.assertRaisesRegex(ValueError,"duplicate_extension"):self.plan()

    def test_unauthorized_or_commercial_claim_rejected(self):
        for field in ("research_use_authorized","commercial_license_cleared"):
            review=copy.deepcopy(self.review);review["models"][0][field]=not review["models"][0][field]
            with self.assertRaisesRegex(ValueError,"research_only"):
                extension_plan(self.registry,review,self.assets,"SYNTHETIC_01",self.bundle)

    def test_hash_pin_rejected(self):
        self.review["models"][0]["source_sha256"]="b"*64
        with self.assertRaisesRegex(ValueError,"source_asset_hash"):self.plan()

    def test_unsafe_alias_rejected(self):
        with self.assertRaisesRegex(ValueError,"sample_alias"):
            extension_plan(self.registry,self.review,self.assets,"../bad",self.bundle)

    def test_empty_review_or_wrong_base_schema_rejected(self):
        for review,bundle in (({"models":[]},self.bundle),(self.review,{"schema_version":"wrong","jobs":[1]})):
            with self.assertRaises(ValueError):extension_plan(self.registry,review,self.assets,"SYNTHETIC_01",bundle)

    def test_previous_scores_preserved_exactly(self):
        self.assertEqual(verify_preserved_results(self.previous,self.fresh,"SYNTHETIC_01"),1)

    def test_sub_float_precision_change_rejected(self):
        self.fresh["results"][0]["result"]["score"]["raw_score_exact_decimal"]="0.123456789123456788"
        with self.assertRaisesRegex(ValueError,"exact_score_changed"):
            verify_preserved_results(self.previous,self.fresh,"SYNTHETIC_01")

    def test_changed_model_or_manifest_rejected(self):
        self.fresh["results"][0]["provenance"]["model_file_sha256"]="b"*64
        with self.assertRaisesRegex(ValueError,"input_or_model_changed"):
            verify_preserved_results(self.previous,self.fresh,"SYNTHETIC_01")

    def test_changed_band_or_reference_rejected(self):
        self.fresh["results"][0]["result"]["exploratory_reference_band"]="low"
        with self.assertRaisesRegex(ValueError,"reference_result_changed"):
            verify_preserved_results(self.previous,self.fresh,"SYNTHETIC_01")

    def test_other_person_rejected(self):
        self.fresh["results"][1]["private_sample_alias"]="OTHER"
        with self.assertRaisesRegex(ValueError,"one_selected_sample"):
            verify_preserved_results(self.previous,self.fresh,"SYNTHETIC_01")

    def test_duplicate_result_rejected(self):
        self.fresh["results"].append(copy.deepcopy(self.fresh["results"][0]))
        with self.assertRaisesRegex(ValueError,"duplicate_sample_condition"):
            verify_preserved_results(self.previous,self.fresh,"SYNTHETIC_01")

    def test_not_an_extension_rejected(self):
        with self.assertRaisesRegex(ValueError,"preserve_and_add"):
            verify_preserved_results(self.previous,self.previous,"SYNTHETIC_01")


if __name__=="__main__":unittest.main()
