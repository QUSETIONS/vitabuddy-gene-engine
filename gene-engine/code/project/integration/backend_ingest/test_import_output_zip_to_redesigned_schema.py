from __future__ import annotations

import importlib.util
import io
import json
import tempfile
import unittest
import zipfile
from pathlib import Path
from typing import Optional


MODULE_PATH = Path(__file__).with_name("import_output_zip_to_redesigned_schema.py")
SPEC = importlib.util.spec_from_file_location("canonical_importer", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


def template(index: int, item_count: int = 1) -> dict:
    items = [
        {
            "trait_id": f"trait_{index}_{item_index}",
            "trait_name_cn": "示例",
            "current_label": "moderate_genetic_evidence",
        }
        for item_index in range(item_count)
    ]
    return {
        "case_id": "SYNTHETIC_SAMPLE_004",
        "template_id": f"template_{index:02d}",
        "template_name": f"模板{index}",
        "template_name_cn": f"模板{index}",
        "item_count": len(items),
        "items": items,
    }


class CanonicalImporterTests(unittest.TestCase):
    def make_archive(self, manifest_count: Optional[int]) -> Path:
        handle = tempfile.NamedTemporaryFile(suffix=".zip", delete=False)
        handle.close()
        path = Path(handle.name)
        with zipfile.ZipFile(path, "w") as bundle:
            for index in range(1, 17):
                bundle.writestr(
                    f"backend_demo_SYNTHETIC_SAMPLE_004/filled_templates/template_{index:02d}_模板.json",
                    json.dumps(template(index), ensure_ascii=False),
                )
            if manifest_count is not None:
                bundle.writestr(
                    "backend_demo_SYNTHETIC_SAMPLE_004/generation_manifest.json",
                    json.dumps({
                        "exporter_version": "legacy-output-compat-v1.0.0",
                        "published_item_count": manifest_count,
                        "quality_gate": {"publishable": True, "error_count": 0, "errors": []},
                    }),
                )
        self.addCleanup(path.unlink, missing_ok=True)
        return path

    def test_legacy_compatibility_manifest_cannot_override_release_gate(self) -> None:
        archive = self.make_archive(manifest_count=16)
        with self.assertRaisesRegex(ValueError, "review-only or unpublishable"):
            MODULE.load_templates(archive)

    def test_archive_without_manifest_cannot_bypass_evidence_grade_gate(self) -> None:
        archive = self.make_archive(manifest_count=None)
        with self.assertRaisesRegex(ValueError, "legacy evidence-strength"):
            MODULE.load_templates(archive)

    def test_repacked_v3_review_archive_is_rejected_even_with_legacy_manifest(self) -> None:
        archive = self.make_archive(manifest_count=16)
        with zipfile.ZipFile(archive, "a") as bundle:
            bundle.writestr("generation_manifest.json", json.dumps({
                "level_policy": "evidence_bounded_v3",
                "quality_gate": {"publishable": False, "structural_valid": True},
            }))
        with self.assertRaisesRegex(ValueError, "review-only or unpublishable"):
            MODULE.load_templates(archive)

    def test_empty_template_is_not_labeled_low_risk(self) -> None:
        templates = [template(1, item_count=0)]
        stream = io.StringIO()
        MODULE.write_sql(stream, templates, report_id=1, user_id=2, relation_id=3)
        self.assertIn("未计算", stream.getvalue())

    def test_direct_sql_writer_rejects_evidence_strength_in_any_template(self) -> None:
        health = template(2)
        health["template_name"] = health["template_name_cn"] = "健康风险"
        stream = io.StringIO()
        for item in (health, template(11)):
            with self.assertRaisesRegex(ValueError, "legacy evidence-strength"):
                MODULE.write_sql(stream, [item], report_id=1, user_id=2, relation_id=3)
        self.assertEqual(stream.getvalue(), "")


if __name__ == "__main__":
    unittest.main()
