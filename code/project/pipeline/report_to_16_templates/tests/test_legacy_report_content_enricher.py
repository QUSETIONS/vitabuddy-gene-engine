from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path


MODULE_PATH = Path(__file__).resolve().parents[1] / "a100_runtime" / "enrich_legacy_report_content.py"
SPEC = importlib.util.spec_from_file_location("legacy_report_content_enricher", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


class LegacyReportContentEnricherTests(unittest.TestCase):
    def fixture(self, label: str = "moderate_genetic_evidence") -> dict:
        return {
            "trait_id": "example_trait",
            "trait_name_cn": "示例性状",
            "trait_name_en": "Example trait",
            "current_label": label,
            "template_item_conclusion": "示例性状当前输出中等遗传证据",
            "template_item_definition": "example_trait",
            "template_item_explanation": "示例性状当前输出中等遗传证据",
            "reporting_boundary": "只表达遗传关联，不作为临床诊断",
            "evidence_traceability": {
                "source_dbs": ["gwas_top_records"],
                "key_evidence_variant_count": 1,
                "key_variants_preview": [{
                    "variant_id": "rs1",
                    "rsid": "rs1",
                    "gene": "GENE1",
                    "variant": "1:10 A>G",
                    "source_chain": [{"source_db": "GWAS Catalog"}],
                }],
            },
        }

    def test_enrichment_preserves_identity_label_and_evidence(self) -> None:
        item = self.fixture()
        enriched = MODULE.enrich_item(item, "SYNTHETIC_SAMPLE_004")
        self.assertEqual(enriched["trait_id"], item["trait_id"])
        self.assertEqual(enriched["current_label"], item["current_label"])
        self.assertEqual(enriched["evidence_traceability"], item["evidence_traceability"])
        self.assertGreater(
            len(enriched["template_item_conclusion"]),
            len(item["template_item_conclusion"]) + 150,
        )
        self.assertEqual(
            enriched["template_item_conclusion"], enriched["template_item_explanation"]
        )
        self.assertIn("rs1", enriched["template_item_conclusion"])
        self.assertIn("SYNTHETIC_SAMPLE_004", enriched["template_item_conclusion"])

    def test_each_published_label_is_explained_without_regrading(self) -> None:
        labels = {
            "elevated_genetic_evidence": "高风险",
            "moderate_genetic_evidence": "中风险",
            "supportive_gene_level_evidence_only": "低风险",
        }
        for label, display in labels.items():
            with self.subTest(label=label):
                item = self.fixture(label)
                enriched = MODULE.enrich_item(item, "SYNTHETIC_SAMPLE_004")
                self.assertEqual(enriched["current_label"], label)
                self.assertIn("等级说明", enriched["template_item_conclusion"])
                self.assertIn(f"中文展示等级：{display}", enriched["template_item_conclusion"])

    def test_no_preview_path_still_has_a_detailed_scientific_boundary(self) -> None:
        item = self.fixture("supportive_gene_level_evidence_only")
        item["evidence_traceability"]["key_evidence_variant_count"] = 0
        item["evidence_traceability"]["key_variants_preview"] = []
        enriched = MODULE.enrich_item(item, "SYNTHETIC_SAMPLE_004")
        self.assertIn("没有被提升为项目专属关键位点", enriched["template_item_conclusion"])
        self.assertGreater(
            len(enriched["template_item_conclusion"]),
            len(item["template_item_conclusion"]) + 150,
        )

    def test_old_display_layer_maps_machine_labels_to_chinese_risk_levels(self) -> None:
        expected = {
            "elevated_genetic_evidence": ("高风险提示", "high", 4),
            "moderate_genetic_evidence": ("中等遗传信号", "medium", 3),
            "supportive_gene_level_evidence_only": ("低证据支持", "low", 2),
        }
        for label, values in expected.items():
            with self.subTest(label=label):
                item = self.fixture(label)
                item["knowledge_base_inputs"] = {
                    "generation_input": "kb.json",
                    "validation_input": "kb.json",
                    "same_bundle_reused": True,
                }
                item["knowledge_base_validation"] = {"verdict": "pass"}
                merged = MODULE.merged_display_item(item)
                self.assertEqual(
                    (merged["display_level"], merged["level_code"], merged["level_rank"]),
                    values,
                )
                self.assertEqual(merged["level_axis"], "risk")
                self.assertTrue(merged["knowledge_base_reuse_check"]["pass"])

    def test_evidence_preview_count_and_duplicate_source_rows_are_normalized(self) -> None:
        item = self.fixture()
        card = item["evidence_traceability"]["key_variants_preview"][0]
        card["source_chain"] = [
            {"source_db": "GWAS Catalog", "pubmed_id": "123"},
            {"source_db": "GWAS Catalog", "pubmed_id": "123"},
        ]
        item["evidence_traceability"]["key_evidence_variant_count"] = 0
        enriched = MODULE.enrich_item(item, "SYNTHETIC_SAMPLE_004")
        evidence = enriched["evidence_traceability"]
        self.assertEqual(evidence["key_evidence_variant_count"], 1)
        self.assertEqual(len(evidence["key_variants_preview"][0]["source_chain"]), 1)
        self.assertEqual(item["evidence_traceability"]["key_evidence_variant_count"], 0)


if __name__ == "__main__":
    unittest.main()
