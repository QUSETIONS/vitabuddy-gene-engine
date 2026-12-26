import copy
import json
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from run_non_pgs_item_rules_v1 import evaluate_library
from non_pgs_rule_engine_v1 import interpret_genotype_rule


class ItemRuleRunnerTests(unittest.TestCase):
    def setUp(self):
        self.library={"allow_user_delivery":False,"rules":[{"rule_id":"T","kind":"genotype_table","semantic":"trait",
            "coordinate_verified":True,"variant_id":"1:100:A:G","alleles":["A","G"],"genotype_labels":{"A/G":"synthetic trait"}}],
            "item_bindings":{"ITEM":{"rule_ids":["T"]}}}
        self.call={"variant_id":"1:100:A:G","genome_build":"GRCh38","alleles":["A","G"],"depth":20,"gq":40,"qc_pass":True,"filter":"PASS"}
        self.payload={"schema_version":"controlled-non-pgs-input-v1","private_sample_alias":"SYNTHETIC_01","inputs":{"T":{"calls":[self.call]}}}
        self.catalog={"items":[{"item_id":"ITEM","semantic":"trait"}]}

    def run_library(self):return evaluate_library(self.library,"a"*64,self.payload,"b"*64,self.catalog)

    def test_bound_result_and_input_hash(self):
        rows,bindings=self.run_library();self.assertEqual(rows[0]["result"]["display_label"],"synthetic trait")
        self.assertEqual(rows[0]["provenance"]["controlled_input_sha256"],"b"*64)
        self.assertEqual(bindings["ITEM"]["rule_file_sha256"],"a"*64)

    def test_missing_input_is_not_interpreted(self):
        self.payload["inputs"]={};self.assertEqual(self.run_library()[0][0]["result"]["status"],"input_unavailable")

    def test_semantic_and_duplicate_rules_and_extra_input_fail(self):
        for field in ("semantic","duplicate","extra"):
            library=copy.deepcopy(self.library);payload=copy.deepcopy(self.payload)
            if field=="semantic":library["rules"][0]["semantic"]="disease_risk"
            if field=="duplicate":library["rules"].append(copy.deepcopy(library["rules"][0]))
            if field=="extra":payload["inputs"]["EXTRA"]={}
            with self.assertRaises(ValueError):evaluate_library(library,"a"*64,payload,"b"*64,self.catalog)

    def test_actual_earwax_asset_forward_strand_and_no_risk(self):
        path=Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline/config/earwax_genotype_rules_20261005.json"
        rule=json.loads(path.read_text())["rules"][0]
        call={**self.call,"variant_id":rule["variant_id"],"alleles":["T","T"]}
        r=interpret_genotype_rule(rule,[call]);self.assertIn("干型",r["display_label"]);self.assertIsNone(r["risk"])
        call["alleles"]=["A","A"]
        self.assertEqual(interpret_genotype_rule(rule,[call])["status"],"input_unavailable")


if __name__=="__main__":unittest.main()
