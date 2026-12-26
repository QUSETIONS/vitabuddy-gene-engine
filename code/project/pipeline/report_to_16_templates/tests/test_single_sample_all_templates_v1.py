"""Synthetic all-item report tests; not a clinical accuracy evaluation."""
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from single_sample_all_templates_v1 import (DOMAINS, SCOPE, ROUND_SCHEMA, assess_item,
    build_item_catalog, build_item_registry, build_single_sample_report, leaf_items, main, sha)
from run_genetic_only_round_v1 import evaluate_genetic_only
from test_disease_research_tiering_v1 import fixture_model, fixture_sample, fixture_reference, fixture_policy


class SingleSampleAllTemplatesTest(unittest.TestCase):
    def setUp(self):
        self.model = fixture_model()
        self.sample = fixture_sample()
        reference = fixture_reference(self.model)
        policy = fixture_policy(self.model, reference)
        policy.update(interpretation="exploratory_reference_position_only",
                      applicability={"required_anatomy": [], "age_range": None})
        result, _ = evaluate_genetic_only(self.model, self.sample, reference,
            reference_sha256=reference["asset_sha256"], policy=policy)
        self.row = {"private_sample_alias": "SYNTHETIC_01", "result": result,
            "provenance": {"model_file_sha256": "a"*64, "manifest_sha256": "b"*64, "input_key": "test"}}
        self.templates = {name+".json": json.dumps({root:{"categories":[{"traits":[{
            "trait_id": self.model["condition_id"] if name=="健康风险" else "ordinary_trait",
            "name_cn":"合成测试项目", "level":"high", "analysis":"old risk explanation"}]}]}}).encode()
            for name,(root,_) in DOMAINS.items()}
        self.catalog = build_item_catalog(self.templates)
        self.registry = build_item_registry(self.catalog, {self.model["condition_id"]:{
            "model_file_sha256":"a"*64, "input_key":"test"}})
        self.round = {"schema_version":ROUND_SCHEMA, "scope":SCOPE, "results":[self.row]}

    def build(self):
        return build_single_sample_report(self.templates,self.registry,self.round,"SYNTHETIC_01")

    def registered(self):
        return next(i for i in self.registry["items"] if i["adapter_id"]=="prepared_genetic_only_result")

    def test_all_16_each_item_has_contract(self):
        documents, summaries, technical = self.build()
        self.assertEqual(technical["items_with_assessment_contract"],16)
        self.assertEqual(technical["scored_item_count"],1)
        self.assertEqual(technical["graded_item_count"],1)
        self.assertFalse(technical["all_items_really_scored"])
        for document in documents.values():
            root = next(k for k in document if k!="report_summary")
            item = document[root]["categories"][0]["traits"][0]
            self.assertIsNone(item["level"])
            self.assertIn("score",item["assessment"])
            self.assertIn("level",item["assessment"])
            self.assertNotIn("old risk explanation",item["analysis"])
        self.assertEqual(set(summaries),set(DOMAINS))

    def test_no_raw_sum_or_max_risk_template_aggregate(self):
        _, summaries, technical = self.build()
        self.assertEqual(technical["templates_with_admitted_aggregate_score"],0)
        self.assertTrue(all(s["score"] is None and s["level"] is None and s["risk"] is None for s in summaries.values()))

    def test_percentile_score_is_not_probability(self):
        item=assess_item(self.registered(),self.row)
        self.assertEqual(item["score_measure"],"exploratory_reference_percentile")
        self.assertEqual(item["level"],"medium")
        self.assertIsNone(item["risk"])
        self.assertIsNone(item["absolute_risk"])

    def test_raw_score_unit_preserved_without_reference(self):
        row=copy.deepcopy(self.row)
        row["result"],_=evaluate_genetic_only(self.model,self.sample)
        item=assess_item(self.registered(),row)
        self.assertEqual(item["score_measure"],"raw_weighted_genetic_sum")
        self.assertIsInstance(item["score"],str)
        self.assertIsNone(item["level"])

    def test_missing_calls_not_zero_or_low(self):
        row=copy.deepcopy(self.row);sample=copy.deepcopy(self.sample);sample["calls"].pop()
        row["result"],_=evaluate_genetic_only(self.model,sample)
        item=assess_item(self.registered(),row)
        self.assertIsNone(item["score"]);self.assertIsNone(item["level"])
        self.assertEqual(item["status"],"not_scored")

    def test_unknown_item_cannot_borrow_score(self):
        item=next(i for i in self.registry["items"] if i["template_name"]=="饮食偏好")
        with self.assertRaisesRegex(ValueError,"unregistered_item_cannot_borrow"):
            assess_item(item,self.row)

    def test_disease_score_cannot_enter_food_template(self):
        item=copy.deepcopy(self.registered());item["template_name"]="饮食偏好";item["semantic"]="preference"
        with self.assertRaisesRegex(ValueError,"unsupported_item_adapter_or_semantic"):
            assess_item(item,self.row)

    def test_wrong_model_version_rejected(self):
        row=copy.deepcopy(self.row);row["provenance"]["model_file_sha256"]="c"*64
        with self.assertRaisesRegex(ValueError,"item_result_model_binding_mismatch"):
            assess_item(self.registered(),row)

    def test_wrong_input_key_rejected(self):
        row=copy.deepcopy(self.row);row["provenance"]["input_key"]="wrong"
        with self.assertRaisesRegex(ValueError,"item_result_model_binding_mismatch"):
            assess_item(self.registered(),row)

    def test_different_disease_item_cannot_share_grade(self):
        item=copy.deepcopy(self.registered());item["trait_id"]="different_disease"
        with self.assertRaisesRegex(ValueError,"item_result_model_binding_mismatch"):
            assess_item(item,self.row)

    def test_registered_model_hash_must_be_sha256(self):
        with self.assertRaisesRegex(ValueError,"invalid_registered_model_hash"):
            build_item_registry(self.catalog,{self.model["condition_id"]:{"model_file_sha256":"unknown","input_key":"test"}})

    def test_other_sample_not_silently_used(self):
        with self.assertRaisesRegex(ValueError,"selected_sample_not_in_bound_round"):
            build_single_sample_report(self.templates,self.registry,self.round,"OTHER")

    def test_extra_sample_not_counted(self):
        row=copy.deepcopy(self.row);row["private_sample_alias"]="OTHER"
        self.round["results"].append(row)
        self.assertEqual(self.build()[2]["sample_count"],1)

    def test_duplicate_sample_condition_rejected(self):
        self.round["results"].append(copy.deepcopy(self.row))
        with self.assertRaisesRegex(ValueError,"duplicate_sample_condition"):
            self.build()

    def test_changed_template_fails_hash(self):
        self.templates["健康风险.json"]+=b" "
        with self.assertRaisesRegex(ValueError,"template_source_hash_mismatch"):
            self.build()

    def test_missing_registry_item_fails(self):
        self.registry["items"].pop()
        with self.assertRaisesRegex(ValueError,"registry_does_not_cover_every_leaf_item"):
            self.build()

    def test_duplicate_registry_item_fails(self):
        self.registry["items"].append(copy.deepcopy(self.registry["items"][0]))
        with self.assertRaisesRegex(ValueError,"extra_or_duplicate_registry_item"):
            self.build()

    def test_semantics_changed_fails(self):
        self.registry["items"][0]["semantic"]="disease_risk"
        with self.assertRaisesRegex(ValueError,"item_identity_or_semantic_mismatch"):
            self.build()

    def test_total_count_lie_fails(self):
        self.registry["item_count"]=999
        with self.assertRaisesRegex(ValueError,"registry_catalog_counts_mismatch"):
            self.build()

    def test_unreviewed_aggregate_policy_fails(self):
        self.registry["template_aggregation"]["健康风险"]["method"]="max_risk"
        with self.assertRaisesRegex(ValueError,"unvalidated_template_aggregation_policy"):
            self.build()

    def test_leaf_ids_without_trait_id_are_not_lost(self):
        self.templates["祖源分析.json"]=json.dumps({"ancestry_analysis":{"categories":[
            {"traits":[{"id":"paternal","name_cn":"父系单倍群","level":"old"},
                       {"id":"maternal","name_cn":"母系单倍群","level":"old"}]}]}}).encode()
        catalog=build_item_catalog(self.templates)
        self.assertEqual(catalog["template_item_counts"]["祖源分析"],2)
        items=[i for i in catalog["items"] if i["template_name"]=="祖源分析"]
        self.assertNotEqual(items[0]["item_id"],items[1]["item_id"])

    def test_nested_items_not_scored_parent(self):
        node={"trait_id":"parent","items":[{"index_id":"same","level":"old"},{"index_id":"same","level":"old"}]}
        items=list(leaf_items(node));self.assertEqual(len(items),2)
        self.assertNotEqual(items[0][0],items[1][0])

    def test_scored_container_with_scored_child_rejected(self):
        with self.assertRaisesRegex(ValueError,"assessment_node_has_nested_assessment_children"):
            list(leaf_items({"level":"old","items":[{"level":"old"}]}))

    def test_unknown_template_set_fails(self):
        self.templates["全基因组WGS.json"]=self.templates.pop("祖源分析.json")
        with self.assertRaisesRegex(ValueError,"current_16_template_names_required"):
            build_item_catalog(self.templates)

    def test_pharmacogenetics_not_disease_risk(self):
        item=next(i for i in self.registry["items"] if i["template_name"]=="药物指南")
        result=assess_item(item)
        self.assertEqual(result["semantic"],"drug_response");self.assertIsNone(result["risk"])

    def test_lab_indicator_not_measured_value(self):
        item=next(i for i in self.registry["items"] if i["template_name"]=="体检分析助手")
        self.assertEqual(assess_item(item)["reason"],"no_genetic_indicator_model_not_a_lab_measurement")

    def test_background_not_normal(self):
        item=next(i for i in self.registry["items"] if i["template_name"]=="生活指导")
        result=assess_item(item)
        self.assertEqual(result["background_status"],"deferred_by_request")
        self.assertFalse(result["background_used_in_score"])

    def test_technical_summary_no_personal_values(self):
        technical=self.build()[2]
        for k in ("results","sample_id","private_sample_alias","percentile","score","level","raw_score","calls"):
            self.assertNotIn(k,technical)
        self.assertFalse(technical["individual_band_labels_included"])

    def test_cli_private_output_and_no_overwrite(self):
        from contextlib import redirect_stdout
        import io
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);templates=root/"templates";templates.mkdir()
            for name,raw in self.templates.items():(templates/name).write_bytes(raw)
            registry=root/"registry.json";registry.write_text(json.dumps(self.registry))
            round_path=root/"round.private.json";round_path.write_text(json.dumps(self.round))
            out=root/"out"
            args=["--templates-directory",str(templates),"--registry",str(registry),"--round-private",str(round_path),
                  "--round-private-sha256",sha(round_path.read_bytes()),"--sample-alias","SYNTHETIC_01","--output-directory",str(out)]
            capture=io.StringIO()
            with redirect_stdout(capture):main(args)
            self.assertNotIn("SYNTHETIC_01",capture.getvalue())
            self.assertEqual((out/"report.private.json").stat().st_mode & 0o777,0o600)
            self.assertEqual(out.stat().st_mode & 0o777,0o700)
            with self.assertRaises(FileExistsError):main(args)

    def test_cli_hash_mismatch_before_output(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);round_path=root/"round.json";round_path.write_text(json.dumps(self.round))
            with self.assertRaisesRegex(ValueError,"private_round_hash_mismatch"):
                main(["--templates-directory",folder,"--registry",str(root/"absent.json"),"--round-private",str(round_path),
                      "--round-private-sha256","0"*64,"--sample-alias","SYNTHETIC_01","--output-directory",str(root/"out")])
            self.assertFalse((root/"out").exists())


if __name__=="__main__":
    unittest.main()
