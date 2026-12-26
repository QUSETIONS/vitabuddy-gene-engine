from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


MODULE_PATH = Path(__file__).resolve().parents[1] / "a100_runtime" / "upgrade_full_scale_legacy_output.py"
SPEC = importlib.util.spec_from_file_location("full_scale_upgrade", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


def item(label: str = MODULE.LOW) -> dict:
    return {
        "trait_id": "example_trait",
        "trait_name_cn": "示例性状",
        "current_label": label,
        "template_item_conclusion": "old",
        "template_item_explanation": "old",
        "reporting_boundary": None,
        "knowledge_base_validation": {"verdict": "pass", "manual_review_flags": []},
        "evidence_traceability": {
            "source_dbs": [],
            "key_evidence_variant_count": 0,
            "key_variants_preview": [],
        },
    }


class FullScaleLegacyUpgradeTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        kb_dir = self.root / "example_trait"
        kb_dir.mkdir()
        (kb_dir / "knowledge_base.json").write_text(json.dumps({
            "knowledge_base_bundle": {
                "gene_support_rows": [{"gene": "GENE1"}],
            }
        }), encoding="utf-8")

    def tearDown(self) -> None:
        self.temp.cleanup()

    def test_two_region_variants_raise_monogenic_item_to_high(self) -> None:
        target = item()
        gene_index = {"GENE1": [
            {"variant_id": "rs1", "rsid": "rs1", "gene": "GENE1", "source_chain": []},
            {"variant_id": "rs2", "rsid": "rs2", "gene": "GENE1", "source_chain": []},
        ]}
        changed, count = MODULE.bridge_gene_region_item(
            target, "遗传性疾病", gene_index, self.root
        )
        self.assertTrue(changed)
        self.assertEqual(count, 2)
        self.assertEqual(target["current_label"], MODULE.HIGH)
        self.assertEqual(target["evidence_traceability"]["key_evidence_variant_count"], 2)
        self.assertIn("区域负担", target["template_item_conclusion"])

    def test_one_region_variant_is_medium_for_monogenic_item(self) -> None:
        target = item()
        changed, _ = MODULE.bridge_gene_region_item(
            target,
            "遗传性疾病",
            {"GENE1": [{"variant_id": "rs1", "gene": "GENE1", "source_chain": []}]},
            self.root,
        )
        self.assertTrue(changed)
        self.assertEqual(target["current_label"], MODULE.MEDIUM)

    def test_no_sample_gene_match_uses_canonical_legacy_low_bucket(self) -> None:
        target = item()
        changed, count = MODULE.bridge_gene_region_item(target, "健康风险", {}, self.root)
        self.assertFalse(changed)
        self.assertEqual(count, 0)
        self.assertEqual(target["current_label"], MODULE.LOW)

    def test_bridge_uses_current_sample_card_and_not_reference_variant(self) -> None:
        target = item()
        MODULE.bridge_gene_region_item(
            target,
            "健康风险",
            {"GENE1": [{"variant_id": "EAC_REAL", "gene": "GENE1", "source_chain": []}]},
            self.root,
        )
        card = target["evidence_traceability"]["key_variants_preview"][0]
        self.assertEqual(card["variant_id"], "EAC_REAL")
        self.assertEqual(card["source_chain"][-1]["sample_id"], "SYNTHETIC_SAMPLE_004")
        self.assertEqual(target["current_label"], MODULE.LOW)


if __name__ == "__main__":
    unittest.main()
