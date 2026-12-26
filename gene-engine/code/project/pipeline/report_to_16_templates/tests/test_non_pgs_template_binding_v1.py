import copy
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from single_sample_all_templates_v1 import build_item_registry,build_single_sample_report,assess_item
import test_single_sample_all_templates_v1 as fixtures


class NonPGSTemplateBindingTests(unittest.TestCase):
    def setUp(self):
        fixture=fixtures.SingleSampleAllTemplatesTest();fixture.setUp();self.fixture=fixture
        self.target=next(i for i in fixture.catalog["items"] if i["template_name"]=="药物指南")
        self.binding={"rule_id":"synthetic-CPIC","input_key":"synthetic-pgx","rule_kind":"cpic_gene_result","rule_file_sha256":"c"*64}
        self.registry=build_item_registry(fixture.catalog,{fixture.model["condition_id"]:{"model_file_sha256":"a"*64,"input_key":"test"}},
            {self.target["item_id"]:self.binding})
        self.item=next(i for i in self.registry["items"] if i["item_id"]==self.target["item_id"])
        self.row={"item_id":self.item["item_id"],"semantic":"drug_response","private_sample_alias":"SYNTHETIC_01",
            "provenance":self.binding,"result":{"status":"interpreted_research_only","reason":"synthetic_exact_rule",
            "display_label":"合成药物表型","score":None,"level":None,"risk":None,"absolute_risk":None,"allow_user_delivery":False}}

    def build(self,rows=None):
        data=copy.deepcopy(self.fixture.round);data["item_results"]=[self.row] if rows is None else rows
        return build_single_sample_report(self.fixture.templates,self.registry,data,"SYNTHETIC_01")

    def test_real_adapter_path_preserves_semantics_and_not_disease_grade(self):
        docs,_,summary=self.build()
        item=docs["药物指南.json"]["medication_categories"]["categories"][0]["traits"][0]
        self.assertEqual(item["assessment"]["display_label"],"合成药物表型")
        self.assertIsNone(item["assessment"]["risk"]);self.assertIsNone(item["level"])
        self.assertEqual(summary["scored_item_count"],1)

    def test_missing_prepared_result_is_input_unavailable(self):
        self.assertEqual(assess_item(self.item)["reason"],"registered_rule_has_no_bound_input")

    def test_wrong_binding_or_item_is_rejected(self):
        for field,value in (("item_id","other"),("semantic","disease_risk")):
            row=copy.deepcopy(self.row);row[field]=value
            with self.assertRaises(ValueError):assess_item(self.item,row)
        for field in ("rule_id","input_key","rule_kind","rule_file_sha256"):
            row=copy.deepcopy(self.row);row["provenance"][field]="other"
            with self.assertRaises(ValueError):assess_item(self.item,row)

    def test_pgx_cannot_import_numeric_or_clinical_risk(self):
        for key in ("score","level","risk","absolute_risk"):
            row=copy.deepcopy(self.row);row["result"][key]=1
            with self.assertRaises(ValueError):assess_item(self.item,row)

    def test_duplicate_or_unregistered_item_result_fails(self):
        for rows in ([self.row,self.row],[{**self.row,"item_id":"unknown"}]):
            with self.assertRaises(ValueError):self.build(rows)

    def test_rule_family_cannot_leak_between_domains(self):
        for kind in ("genotype_table","monogenic_variant_panel"):
            with self.assertRaises(ValueError):build_item_registry(self.fixture.catalog,{},
                {self.target["item_id"]:{**self.binding,"rule_kind":kind}})

    def test_unknown_target_or_bad_source_hash_fails(self):
        with self.assertRaises(ValueError):build_item_registry(self.fixture.catalog,{}, {"unknown":self.binding})
        with self.assertRaises(ValueError):build_item_registry(self.fixture.catalog,{},
            {self.target["item_id"]:{**self.binding,"rule_file_sha256":"not-a-hash"}})

    def test_other_person_not_used(self):
        docs,_,_=self.build([{**self.row,"private_sample_alias":"OTHER"}])
        item=docs["药物指南.json"]["medication_categories"]["categories"][0]["traits"][0]
        self.assertEqual(item["assessment"]["status"],"input_unavailable")


if __name__=="__main__":unittest.main()
