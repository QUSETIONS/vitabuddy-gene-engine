from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


MODULE_PATH = Path(__file__).with_name("ingest_wgs_to_bio_report.py")
SPEC = importlib.util.spec_from_file_location("wgs_ingest", MODULE_PATH)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class ReleaseManifestGateTests(unittest.TestCase):
    def setUp(self) -> None:
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.filled = self.root / "filled_templates"
        self.filled.mkdir()

    def write_manifest(self, **overrides: object) -> None:
        manifest = {
            "sample_id": "S10010",
            "level_policy": "evidence_bounded_v3",
            "quality_gate": {"publishable": True, "error_count": 0, "release_blockers": []},
        }
        manifest.update(overrides)
        (self.root / "generation_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

    def test_missing_manifest_is_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "generation_manifest"):
            MODULE.validate_release_manifest(self.filled, "S10010")

    def test_old_region_policy_is_rejected_even_when_manifest_says_publishable(self) -> None:
        self.write_manifest(level_policy="omim_region_burden")
        with self.assertRaisesRegex(ValueError, "region-burden"):
            MODULE.validate_release_manifest(self.filled, "S10010")

    def test_review_only_and_mismatched_sample_are_rejected(self) -> None:
        self.write_manifest(quality_gate={"publishable": False, "error_count": 0})
        with self.assertRaisesRegex(ValueError, "unpublishable"):
            MODULE.validate_release_manifest(self.filled, "S10010")
        self.write_manifest()
        with self.assertRaisesRegex(ValueError, "sample"):
            MODULE.validate_release_manifest(self.filled, "OTHER")

    def test_release_manifest_with_matching_sample_and_clear_gate_passes(self) -> None:
        self.write_manifest()
        MODULE.validate_release_manifest(self.filled, "S10010")

    def test_item_level_gate_rejects_legacy_grade_even_with_a_clear_manifest(self) -> None:
        self.write_manifest()
        MODULE.validate_release_manifest(self.filled, "S10010")
        template = {"template_name_cn": "健康风险", "template_id": "health_risk"}
        with self.assertRaisesRegex(ValueError, "region-burden"):
            MODULE.build_row(1, 2, "S10010", template, {
                "trait_id": "breast_cancer", "trait_name_cn": "乳腺癌", "level": "高风险提示",
            })


if __name__ == "__main__":
    unittest.main()
