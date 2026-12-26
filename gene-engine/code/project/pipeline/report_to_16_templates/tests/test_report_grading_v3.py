from __future__ import annotations

import argparse
import asyncio
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))
sys.path.insert(0, str(ROOT / "a100_runtime"))

from report_grading_v3 import RESULT_TYPES, grade_report_item  # noqa: E402
from regrade_frontend_bundle_v3 import regrade_template  # noqa: E402

SPEC = importlib.util.spec_from_file_location("a100_generator_v3_test", ROOT / "a100_runtime" / "generate_evidence_bounded_16.py")
GENERATOR = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(GENERATOR)


class ReportGradingV3Tests(unittest.TestCase):
    @staticmethod
    def calibrated_assessment(**changes: object) -> dict[str, object]:
        assessment: dict[str, object] = {
            "condition_id": "synthetic_disease", "model_id": "synthetic-model",
            "model_version": "1.0", "model_kind": "integrated_absolute_risk",
            "outcome": "synthetic disease", "horizon": "10 years",
            "population_label": "synthetic validated cohort",
            "validation_reference": "synthetic-validation-1",
            "calibration_reference": "synthetic-calibration-1",
            "baseline_reference": "synthetic-baseline-1",
            "threshold_reference": "synthetic-clinical-policy-1",
            "uncertainty_method": "synthetic-95-percent-interval",
            "reviewer_id": "synthetic-reviewer", "reviewed_at": "2026-09-25",
            "input_qc_pass": True, "external_validation_pass": True,
            "population_applicability_confirmed": True, "calibration_pass": True,
            "independent_review_complete": True,
            "absolute_risk": 0.12, "baseline_risk": 0.10,
            "risk_ci_lower": 0.11, "risk_ci_upper": 0.13,
            "threshold_policy": {
                "condition_id": "synthetic_disease", "outcome": "synthetic disease",
                "horizon": "10 years", "population_label": "synthetic validated cohort",
                "low_upper_bound": 0.05, "high_lower_bound": 0.20,
            },
        }
        assessment.update(changes)
        return assessment

    def test_calibrated_absolute_risk_can_produce_three_tiers(self) -> None:
        for point, lower, upper, expected in (
            (0.02, 0.01, 0.03, "低风险"),
            (0.12, 0.11, 0.13, "中风险"),
            (0.28, 0.25, 0.31, "高风险"),
        ):
            result = grade_report_item(
                "健康风险", condition_id="synthetic_disease",
                risk_assessment=self.calibrated_assessment(
                    absolute_risk=point, risk_ci_lower=lower, risk_ci_upper=upper,
                ),
            )
            self.assertEqual(result["display_level"], expected)
            self.assertTrue(result["personal_risk_estimated"])
            self.assertIn("该疾病的分级标准", result["reason"])
            self.assertEqual(result["risk_assessment"]["condition_id"], "synthetic_disease")

    def test_only_one_tier_is_shown_even_when_interval_crosses_cutoff(self) -> None:
        cases = (
            (0.04, 0.03, 0.06, "低风险"),
            (0.05, 0.04, 0.06, "中风险"),
            (0.19, 0.18, 0.21, "中风险"),
            (0.20, 0.19, 0.21, "高风险"),
        )
        for point, lower, upper, expected in cases:
            result = grade_report_item(
                "健康风险", condition_id="synthetic_disease",
                risk_assessment=self.calibrated_assessment(
                    absolute_risk=point, risk_ci_lower=lower, risk_ci_upper=upper),
            )
            self.assertEqual(result["display_level"], expected)
            self.assertNotIn("classification_stability", result["risk_assessment"])
            self.assertNotIn("边界敏感", result["reason"] + result["boundary"])

    def test_generated_template_contains_one_level_and_simple_reason(self) -> None:
        item = {"trait_id": "synthetic_disease", "level": "", "analysis": ""}
        trace = GENERATOR.apply_v3_result(
            item, [], 0, "健康风险",
            self.calibrated_assessment(absolute_risk=0.19, risk_ci_lower=0.18, risk_ci_upper=0.21),
        )
        self.assertEqual(item["level"], "中风险")
        self.assertIn("属于中风险", item["analysis"])
        self.assertNotIn("边界敏感", item["analysis"])
        self.assertNotIn("classification_stability", trace["risk_assessment"])

    def test_optional_interval_does_not_change_the_tier(self) -> None:
        assessment = self.calibrated_assessment(absolute_risk=0.12, risk_ci_lower=0.01, risk_ci_upper=0.30)
        self.assertEqual(grade_report_item(
            "健康风险", condition_id="synthetic_disease", risk_assessment=assessment,
        )["display_level"], "中风险")
        assessment.pop("risk_ci_lower")
        assessment.pop("risk_ci_upper")
        assessment.pop("uncertainty_method")
        self.assertEqual(grade_report_item(
            "健康风险", condition_id="synthetic_disease", risk_assessment=assessment,
        )["display_level"], "中风险")

    def test_invalid_model_is_not_low_risk(self) -> None:
        cases = (
            self.calibrated_assessment(calibration_pass=False),
            self.calibrated_assessment(model_kind="odds_ratio"),
            self.calibrated_assessment(risk_ci_upper=float("nan")),
            self.calibrated_assessment(risk_ci_lower=None),
            self.calibrated_assessment(condition_id="other"),
            self.calibrated_assessment(threshold_policy={
                "condition_id": "synthetic_disease", "outcome": "synthetic disease",
                "horizon": "lifetime", "population_label": "synthetic validated cohort",
                "low_upper_bound": 0.05, "high_lower_bound": 0.20,
            }),
        )
        for assessment in cases:
            result = grade_report_item(
                "健康风险", condition_id="synthetic_disease", risk_assessment=assessment,
            )
            self.assertEqual(result["display_level"], "个人风险暂不能分级")
            self.assertFalse(result["personal_risk_estimated"])
        self.assertFalse(grade_report_item(
            "饮食偏好", condition_id="synthetic_disease",
            risk_assessment=self.calibrated_assessment(),
        )["personal_risk_estimated"])

    def test_generator_audit_accepts_only_recomputable_risk_tier(self) -> None:
        item = {"trait_id": "synthetic_disease", "name_en": "Synthetic", "level": "", "analysis": ""}
        trace = GENERATOR.apply_v3_result(item, [], 0, "健康风险", self.calibrated_assessment())
        entry = GENERATOR.collect_items({"items": [item]})[0]
        template = {"items": [item]}
        expected_contract = GENERATOR.contract_snapshot(template)
        self.assertEqual(GENERATOR.audit_output(
            template, set(), {entry["key"]: trace}, expected_contract, "evidence_bounded_v3"
        ), [])
        item["level"] = "高风险"
        self.assertIn("v3_invalid_calibrated_risk_tier", " ".join(GENERATOR.audit_output(
            template, set(), {entry["key"]: trace}, expected_contract, "evidence_bounded_v3"
        )))

    def test_generator_rejects_self_attested_tier_and_computes_registered_model(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = root / "report.json"
            report.write_text(json.dumps({"metadata": {"user_id": "SYNTHETIC"}, "variants": []}), encoding="utf-8")
            callset = root / "synthetic.vcf"
            callset.write_text("##synthetic-only\n", encoding="utf-8")
            config = root / "config.toml"
            config.write_text('[llm]\napi_key = ""\nmodel = "unused"\n', encoding="utf-8")
            templates = root / "templates"
            templates.mkdir()
            (templates / "健康风险.json").write_text(json.dumps({"items": [
                {"trait_id": "synthetic_disease", "name_en": "Synthetic", "level": "", "analysis": ""}
            ]}), encoding="utf-8")
            input_path = root / "risk-input.json"
            payload = {
                "sample_id": "SYNTHETIC", "report_sha256": GENERATOR.sha256(report),
                "callset_sha256": GENERATOR.sha256(callset), "qc_review_reference": "synthetic-QC",
                "genome_build": "GRCh38",
                "profile": {"population_label": "synthetic cohort", "age_years": 45,
                            "sex": "female", "covariates": {}},
                "calls": [{"variant_id": "1:100:A:G", "reference_allele": "A", "alternate_allele": "G",
                           "genotype_alleles": ["A", "G"], "filter": "PASS", "gq": 40,
                           "depth": 30, "qc_pass": True}],
            }
            input_path.write_text(json.dumps(payload), encoding="utf-8")
            model = {
                **self.calibrated_assessment(), "status": "approved",
                "model_kind": "calibrated_logistic_absolute_risk", "approval_reference": "synthetic-approval",
                "weight_semantics": "calibrated_log_odds_coefficient",
                "weight_scale_reference": "synthetic-coefficient-study",
                "genome_build": "GRCh38", "input_qc_reference": "synthetic-QC-policy",
                "input_qc_policy": {"min_gq": 20, "min_depth": 10},
                "eligibility": {"age_min": 20, "age_max": 70, "sexes": ["female"]},
                "intercept": -3.0, "age_coefficient": 0.0, "age_center": 45,
                "covariates": [],
                "loci": [{"variant_id": "1:100:A:G", "reference_allele": "A", "alternate_allele": "G",
                          "effect_allele": "G", "log_odds_weight": 1.0}],
            }
            model["population_label"] = "synthetic cohort"
            model["threshold_policy"] = {
                **model["threshold_policy"], "population_label": "synthetic cohort",
                "low_upper_bound": 0.08, "high_lower_bound": 0.20,
            }
            registry_path = root / "registry.json"
            registry_path.write_text(json.dumps({
                "schema_version": "health-risk-model-registry-v2",
                "inventory": {"synthetic_disease": {
                    "absolute_risk": {"status": "approved"},
                    "relative_genetic_risk": {
                        "status": "no_exact_label_hit_in_limited_screen",
                        "discovery": {"exact_label_associated_score_count": 0, "model_selected": False},
                    },
                }},
                "absolute_risk_models": {"synthetic_disease": model},
                "relative_genetic_models": {},
            }), encoding="utf-8")
            args = argparse.Namespace(
                report=str(report), templates=str(templates), output=str(root / "review" / "filled_templates"),
                config=str(config), credentials_json=None, reference_genotype_panel=None,
                risk_input_json=str(input_path), source_callset=str(callset), model=None, concurrency=1,
                only_template="健康风险.json", level_policy="evidence_bounded_v3",
                allow_legacy_region_policy=False,
            )
            from contextlib import redirect_stdout
            from io import StringIO
            with patch.object(GENERATOR, "RISK_MODEL_REGISTRY_PATH", registry_path), redirect_stdout(StringIO()):
                asyncio.run(GENERATOR.run(args))
            generated = json.loads((Path(args.output) / "健康风险.json").read_text())
            self.assertEqual(generated["items"][0]["level"], "中风险")
            manifest = json.loads((root / "review" / "generation_manifest.json").read_text())
            self.assertFalse(manifest["quality_gate"]["publishable"])
            self.assertEqual(manifest["calibrated_risk_item_count"], 1)
            self.assertEqual(manifest["source_callset_sha256"], GENERATOR.sha256(callset))
            callset.write_text("##changed\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "does not match source callset"):
                with redirect_stdout(StringIO()):
                    asyncio.run(GENERATOR.run(args))
            callset.write_text("##synthetic-only\n", encoding="utf-8")
            payload["sample_id"] = "OTHER"
            input_path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "does not match sample/report"):
                with redirect_stdout(StringIO()):
                    asyncio.run(GENERATOR.run(args))
            args.risk_input_json = None
            args.calibrated_risk_json = str(input_path)
            with self.assertRaisesRegex(ValueError, "self-attested"):
                with redirect_stdout(StringIO()):
                    asyncio.run(GENERATOR.run(args))

    def test_condition_matched_clinvar_annotation_is_review_priority_not_risk(self) -> None:
        card = {
            "variant_id": "synthetic-1", "clinvar": {"significance": "Pathogenic"},
            "evaluation": {
                "mapping_method": "deterministic_lexical", "alt_dosage": 1,
                "condition_concordance_score": 1.0, "clinvar_condition_concordance_score": 1.0,
                "quality_flags": [], "decision": "carrier_evidence", "evidence_score": 40,
            },
        }
        graded = grade_report_item("遗传性疾病", evidence_cards=[card])
        self.assertEqual(graded["finding_status"], "monogenic_not_interpreted")
        self.assertEqual(graded["evidence_signal"], "condition_matched_clinvar_annotation")
        self.assertEqual(graded["evidence_status"], "database_signal_requires_validation")
        self.assertNotIn("风险", graded["display_level"])
        item = {"trait_id": "synthetic", "level": "", "analysis": ""}
        trace = GENERATOR.apply_v3_result(item, [card], 1, "遗传性疾病")
        self.assertEqual(trace["variants"][0]["evaluation"]["decision"], "database_annotation_only")
        self.assertEqual(card["evaluation"]["decision"], "carrier_evidence")
        self.assertEqual(trace["qualified_variant_count"], 0)

    def test_conflict_semantic_mapping_and_region_overlap_do_not_promote(self) -> None:
        base = {
            "variant_id": "synthetic-2", "clinvar": {"significance": "Conflicting_classifications_of_pathogenicity"},
            "evaluation": {"mapping_method": "deterministic_lexical", "alt_dosage": 1,
                           "condition_concordance_score": 1.0, "clinvar_condition_concordance_score": 1.0},
        }
        semantic = {**base, "clinvar": {"significance": "Pathogenic"},
                    "evaluation": {**base["evaluation"], "mapping_method": "llm_semantic"}}
        mismatch = {**base, "clinvar": {"significance": "Pathogenic"},
                    "evaluation": {**base["evaluation"], "quality_flags": ["numbered_gene_or_component_mismatch"]}}
        graded = grade_report_item("遗传性疾病", evidence_cards=[base, semantic, mismatch])
        self.assertEqual(graded["evidence_signal"], "item_linked_background")
        self.assertEqual(graded["display_level"], "遗传病未完成临床判读")

    def test_association_and_drug_signals_do_not_cross_report_types(self) -> None:
        association = {
            "variant_id": "synthetic-3", "evaluation": {
                "mapping_method": "deterministic_lexical", "alt_dosage": 1,
                "condition_concordance_score": 0.9, "qualified_gwas_associations": [{"p_value": 1e-10}],
            },
        }
        self.assertEqual(grade_report_item("健康风险", evidence_cards=[association])["display_level"],
                         "有研究关联，个人风险未计算")
        self.assertEqual(grade_report_item("饮食偏好", evidence_cards=[association])["display_level"],
                         "有偏好研究关联，偏好未判定")
        self.assertEqual(grade_report_item("暴露风险", evidence_cards=[association])["display_level"],
                         "暴露影响未评估")
        drug = {"variant_id": "synthetic-4", "evaluation": {
            "mapping_method": "deterministic_lexical", "condition_concordance_score": 0.9,
            "pharmgkb_condition_concordance_score": 0.9,
            "decision": "pharmacogenomic_context_only",
        }}
        self.assertEqual(grade_report_item("药物指南", evidence_cards=[drug])["display_level"],
                         "有用药数据库线索，反应未判读")
        self.assertEqual(grade_report_item("健康风险", evidence_cards=[drug])["display_level"],
                         "个人风险未计算")
        unrelated_drug = {**drug, "evaluation": {
            **drug["evaluation"], "pharmgkb_condition_concordance_score": 0.1,
        }}
        self.assertEqual(grade_report_item("药物指南", evidence_cards=[unrelated_drug])["display_level"],
                         "用药反应未判读")

    def test_v3_structural_success_remains_review_only(self) -> None:
        gate = GENERATOR.publication_gate("evidence_bounded_v3", [])
        self.assertTrue(gate["structural_valid"])
        self.assertFalse(gate["publishable"])
        self.assertEqual(gate["error_count"], 0)
        self.assertIn("independent_clinical_review", gate["release_blockers"][0])
        self.assertFalse(GENERATOR.publication_gate("clinical_strict", [])["publishable"])
        self.assertFalse(GENERATOR.publication_gate("clinical_strict", ["bad_template"])["publishable"])
        self.assertFalse(GENERATOR.publication_gate("omim_region_burden", [])["publishable"])

    def test_deterministic_v3_run_writes_review_manifest_but_no_archive(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = root / "report.json"
            report.write_text(json.dumps({"metadata": {"user_id": "TESTCASE"}, "variants": [{
                "ID": "synthetic-rs", "CHROM": "chr13", "POS": 123, "REF": "C", "ALT": "T",
                "Genotype": "0/1", "Filter": ".", "ClinVar_Disease": "Wilson disease",
                "ClinVar_Significance": "Pathogenic",
                "ClinVar_ReviewStatus": "criteria_provided,_single_submitter",
            }]}), encoding="utf-8")
            config = root / "config.toml"
            config.write_text('[llm]\napi_key = ""\nmodel = "unused"\n', encoding="utf-8")
            templates = root / "templates"
            templates.mkdir()
            for name in list(RESULT_TYPES)[:16]:
                is_disease = name == "遗传性疾病"
                (templates / f"{name}.json").write_text(json.dumps({"items": [
                    {"trait_id": "wilson_disease" if is_disease else "example",
                     "name_en": "Wilson disease" if is_disease else "Example",
                     "name_cn": "Wilson病" if is_disease else "示例", "level": "", "analysis": ""}
                ]}, ensure_ascii=False), encoding="utf-8")
            output = root / "review" / "filled_templates"
            args = argparse.Namespace(
                report=str(report), templates=str(templates), output=str(output), config=str(config),
                credentials_json=None, reference_genotype_panel=None, model=None, concurrency=1,
                only_template=None, level_policy="evidence_bounded_v3", allow_legacy_region_policy=False,
            )
            from contextlib import redirect_stdout
            from io import StringIO
            with redirect_stdout(StringIO()):
                asyncio.run(GENERATOR.run(args))
            manifest = json.loads((output.parent / "generation_manifest.json").read_text(encoding="utf-8"))
            self.assertTrue(manifest["quality_gate"]["structural_valid"])
            self.assertFalse(manifest["quality_gate"]["publishable"])
            disease = json.loads((output / "遗传性疾病.json").read_text(encoding="utf-8"))
            self.assertEqual(disease["items"][0]["level"], "有疾病数据库注释，待技术与临床复核")
            disease_trace = json.loads((output.parent / "evidence_trace" / "遗传性疾病.evidence.json").read_text(encoding="utf-8"))
            self.assertEqual(disease_trace["items"][0]["variants"][0]["evaluation"]["decision"],
                             "database_annotation_only")
            self.assertFalse((output.parent / "TESTCASE_16_gene_reports.zip").exists())
            (output.parent / "TESTCASE_16_gene_reports.zip").write_bytes(b"old archive")
            with self.assertRaisesRegex(ValueError, "existing archive"):
                with redirect_stdout(StringIO()):
                    asyncio.run(GENERATOR.run(args))

    def test_large_region_count_never_becomes_personal_risk(self) -> None:
        for category in ("遗传性疾病", "健康风险", "感染抗性", "药物指南"):
            result = grade_report_item(category, observed_record_count=3715)
            self.assertFalse(result["personal_risk_estimated"])
            self.assertNotIn("高风险", result["display_level"])
            self.assertNotIn("低风险", result["display_level"])
            self.assertEqual(result["reviewed_finding_count"], 0)

    def test_every_category_has_a_result_type(self) -> None:
        self.assertEqual(len(RESULT_TYPES), 17)  # sixteen upload categories plus optional ancestry
        for category in RESULT_TYPES:
            self.assertTrue(grade_report_item(category)["finding_status"])

    def test_clinical_finding_requires_independent_confirmation(self) -> None:
        finding = {
            "variant_id": "1-123-A-G",
            "gene": "GENE1",
            "condition_id": "MONDO:0000001",
            "curation_source": "independent_lab_review",
            "source_version": "2026-09",
            "reviewer_id": "reviewer-1",
            "reviewed_at": "2026-09-25",
            "finding_type": "disease_related",
            "classification": "pathogenic",
            "disease_match_confirmed": True,
            "gene_disease_validity_confirmed": True,
            "call_quality_pass": True,
            "inheritance_consistent": True,
            "clinical_review_complete": True,
            "confirmation_status": "confirmed",
        }
        for missing in finding:
            incomplete = {key: value for key, value in finding.items() if key != missing}
            self.assertEqual(
                grade_report_item("遗传性疾病", reviewed_findings=[incomplete])["finding_status"],
                "monogenic_not_interpreted",
            )
        result = grade_report_item("遗传性疾病", reviewed_findings=[finding])
        self.assertEqual(result["finding_status"], "reviewed_monogenic_finding")
        self.assertFalse(result["personal_risk_estimated"])
        carrier = {**finding, "finding_type": "carrier"}
        self.assertEqual(
            grade_report_item("遗传性疾病", reviewed_findings=[carrier])["finding_status"],
            "reviewed_carrier_finding",
        )
        self.assertEqual(
            grade_report_item("健康风险", reviewed_findings=[finding])["finding_status"],
            "risk_not_estimated",
        )

    def test_migration_removes_risk_language_from_display_fields(self) -> None:
        legacy = {
            "case_id": "CASE1", "template_name": "遗传性疾病", "item_count": 1,
            "source_packets": {"template_fill_packet": "old-sidecar"},
            "items": [{
                "trait_id": "dmd", "trait_name_cn": "杜氏肌营养不良", "level": "高风险",
                "current_label": "elevated_genetic_evidence",
                "template_item_conclusion": "1605 个区域变异，因此高风险",
                "why_level": "高风险", "customer_summary": "高风险",
                "detected_variants_for_user": [{"rsid": "rs1", "why_it_matters": "致病"}],
                "evidence_traceability": {"key_evidence_variant_count": 1605, "source_dbs": ["OMIM"]},
                "user_interpretation": {"level_display": "高风险", "why_this_level": "高风险"},
            }],
        }
        result = regrade_template(legacy, "CASE1")
        item = result["items"][0]
        for field in ("level", "customer_summary", "why_level", "template_item_conclusion", "template_item_explanation"):
            self.assertNotIn("高风险", item[field])
        self.assertEqual(item["current_label"], "monogenic_not_interpreted")
        self.assertEqual(item["evidence_traceability"]["legacy_observed_record_count"], 1605)
        self.assertEqual(item["evidence_traceability"]["key_evidence_variant_count"], 0)
        self.assertEqual(item["detected_variants_for_user"], [])
        self.assertEqual(result["frontend_contract"]["clinical_status"], "not_for_upload")

    def test_generator_uses_v3_semantics_without_region_threshold(self) -> None:
        item = {"trait_id": "dmd", "level": "", "analysis": ""}
        cards = [{"variant_id": f"rs{n}", "evaluation": {"decision": "omim_region_variant"}} for n in range(30)]
        trace = GENERATOR.apply_v3_result(item, cards, 1000, "遗传性疾病")
        self.assertEqual(item["level"], "遗传病未完成临床判读")
        self.assertEqual(trace["matched_variant_count"], 30)
        self.assertEqual(trace["qualified_variant_count"], 0)
        self.assertFalse(trace["personal_risk_estimated"])


if __name__ == "__main__":
    unittest.main()
