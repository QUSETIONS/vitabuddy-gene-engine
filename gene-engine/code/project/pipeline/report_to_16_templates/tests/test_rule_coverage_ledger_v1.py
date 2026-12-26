import contextlib
import csv
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from build_rule_coverage_ledger_v1 import build, validate_rule_bindings


class CoverageLedgerTests(unittest.TestCase):
    def setUp(self):
        self.items = {"I": {"item_id": "I", "semantic": "trait"}}
        self.library = {"rules": [{"rule_id": "R", "kind": "genotype_table", "semantic": "trait"}],
                        "item_bindings": {"I": {"rule_ids": ["R"]}}}

    def test_registered_rule_must_exist_and_match_semantics(self):
        for field, value in (("kind", "cpic_gene_result"), ("semantic", "disease_risk")):
            library = json.loads(json.dumps(self.library))
            library["rules"][0][field] = value
            with self.assertRaises(ValueError):
                validate_rule_bindings(library, self.items, "genotype_table")
        self.library["item_bindings"]["I"]["rule_ids"] = ["MISSING"]
        with self.assertRaises(ValueError):
            validate_rule_bindings(self.library, self.items, "genotype_table")

    def test_unknown_item_and_duplicate_rule_rejected(self):
        self.library["rules"].append(self.library["rules"][0])
        with self.assertRaises(ValueError):
            validate_rule_bindings(self.library, self.items, "genotype_table")
        self.library["rules"].pop()
        self.library["item_bindings"]["UNKNOWN"] = {"rule_ids": ["R"]}
        with self.assertRaises(ValueError):
            validate_rule_bindings(self.library, self.items, "genotype_table")

    def test_ledger_does_not_equate_rule_readiness_with_real_scoring(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            item = {**self.items["I"], "template_name": "SYNTHETIC", "name_cn": "合成项目"}
            sources = {
                "all_item_expansion.json": {"items": [item], "item_count": 1, "template_hashes": {"S.json": "a"}},
                "健康风险模型注册表.json": {"items": [], "template_hashes": {"S.json": "a"}},
                "药物规则/rules.json": {"rules": [], "item_bindings": {}},
                "遗传病来源清单.json": {"items": []},
                "traits.json": self.library,
            }
            for name, content in sources.items():
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(json.dumps(content), encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()):
                build(root, root / "traits.json")
            output = json.loads((root / "分阶段覆盖状态.json").read_text())
            self.assertEqual(output["summary"]["template_count"], 1)
            self.assertEqual(output["summary"]["items_with_registered_executable_asset_or_rule"], 1)
            self.assertFalse(output["summary"]["all_items_computed"])
            self.assertFalse(output["summary"]["allow_user_delivery"])
            self.assertNotIn("score", output["items"][0])
            with (root / "全部项目分阶段覆盖.csv").open(encoding="utf-8-sig") as stream:
                rows = list(csv.reader(stream))
            self.assertIn("尚未接入个人调用", rows[1][4])


if __name__ == "__main__":
    unittest.main()
