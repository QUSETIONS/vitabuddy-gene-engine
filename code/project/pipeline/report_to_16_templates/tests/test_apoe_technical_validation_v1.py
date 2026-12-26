from __future__ import annotations

import copy
import importlib.util
import json
import os
import stat
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = ROOT / "wgs_phase1_pipeline" / "apoe_technical_validation_v1.py"
SPEC = importlib.util.spec_from_file_location("apoe_technical_validation_v1_test", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)

FIXTURE = json.loads((Path(__file__).parent / "fixtures" / "apoe_technical_validation_v1.json").read_text(encoding="utf-8"))
CONFIG = json.loads((ROOT / "wgs_phase1_pipeline" / "config" / "apoe_technical_validation_v1.json").read_text(encoding="utf-8"))


class ApoeTechnicalValidationTests(unittest.TestCase):
    def test_synthetic_matrix_passes_and_covers_all_diplotypes(self) -> None:
        report = MODULE.audit_manifest(FIXTURE, CONFIG)
        self.assertEqual(report["quality_gate"]["status"], "pass")
        self.assertEqual(report["total_case_count"], 27)
        self.assertEqual(report["known_reference_count"], 24)
        self.assertEqual(report["interpretable_case_count"], 24)
        self.assertEqual(report["not_interpretable_case_count"], 3)
        self.assertEqual(set(report["missing_required_diplotypes"]), set())
        self.assertEqual(set(report["below_engineering_target_diplotypes"]), set())
        self.assertEqual(report["known_reference_diplotype_concordance"]["rate"], 1.0)
        self.assertEqual(report["known_reference_g_concordance"]["rate"], 1.0)
        self.assertEqual(report["repeatability"]["repeatability"], 1.0)
        self.assertEqual(report["failure_code_counts"], {
            "ambiguous_phase": 1,
            "depth_below_screening_threshold": 1,
            "missing_target_locus": 1,
        })

    def test_missing_diplotype_fails_the_quality_gate(self) -> None:
        manifest = copy.deepcopy(FIXTURE)
        manifest["cases"] = [case for case in manifest["cases"] if case["expected_diplotype"] != "e4/e4"]
        report = MODULE.audit_manifest(manifest, CONFIG)
        self.assertEqual(report["quality_gate"]["status"], "fail")
        self.assertIn("required_diplotype_coverage_missing", report["quality_gate"]["errors"])

    def test_observed_g_mismatch_fails_without_exposing_case_id(self) -> None:
        manifest = copy.deepcopy(FIXTURE)
        manifest["cases"][0]["observed_G"] = 3
        report = MODULE.audit_manifest(manifest, CONFIG)
        self.assertEqual(report["quality_gate"]["status"], "fail")
        self.assertIn("observed_g_mapping_inconsistent", report["quality_gate"]["errors"])
        serialized = json.dumps(report, ensure_ascii=False)
        self.assertNotIn("syn-e2e2-a", serialized)
        self.assertNotIn("observed_diplotype", report)

    def test_interpretable_boundary_control_fails(self) -> None:
        manifest = copy.deepcopy(FIXTURE)
        boundary = next(case for case in manifest["cases"] if case["control_class"] == "boundary_ambiguous")
        boundary.update({"observed_status": "interpretable", "observed_diplotype": "e3/e3", "observed_G": 0})
        boundary.pop("failure_code")
        report = MODULE.audit_manifest(manifest, CONFIG)
        self.assertEqual(report["quality_gate"]["status"], "fail")
        self.assertIn("boundary_control_interpretable", report["quality_gate"]["errors"])

    def test_repeat_conflict_fails_repeatability(self) -> None:
        manifest = copy.deepcopy(FIXTURE)
        repeat = next(case for case in manifest["cases"] if case["case_id"] == "syn-e2e2-r")
        repeat.update({"observed_diplotype": "e3/e3", "observed_G": 0})
        report = MODULE.audit_manifest(manifest, CONFIG)
        self.assertEqual(report["quality_gate"]["status"], "fail")
        self.assertIn("repeatability_below_threshold", report["quality_gate"]["errors"])

    def test_not_interpretable_requires_failure_code(self) -> None:
        manifest = copy.deepcopy(FIXTURE)
        boundary = next(case for case in manifest["cases"] if case["case_id"] == "syn-low-depth")
        boundary.pop("failure_code")
        with self.assertRaisesRegex(MODULE.ValidationInputError, "not_interpretable_case_missing_failure"):
            MODULE.audit_manifest(manifest, CONFIG)

    def test_cli_writes_aggregate_outputs_with_restricted_permissions(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            manifest_path = folder / "manifest.json"
            output_path = folder / "nested" / "report.json"
            summary_path = folder / "nested" / "summary.tsv"
            manifest_path.write_text(json.dumps(FIXTURE, ensure_ascii=False), encoding="utf-8")
            return_code = MODULE.main([
                "--manifest", str(manifest_path),
                "--config", str(ROOT / "wgs_phase1_pipeline" / "config" / "apoe_technical_validation_v1.json"),
                "--output", str(output_path),
                "--summary-tsv", str(summary_path),
            ])
            self.assertEqual(return_code, 0)
            self.assertEqual(json.loads(output_path.read_text(encoding="utf-8"))["quality_gate"]["status"], "pass")
            self.assertNotIn("syn-e2e2-a", output_path.read_text(encoding="utf-8"))
            self.assertEqual(stat.S_IMODE(output_path.stat().st_mode), 0o600)
            self.assertEqual(stat.S_IMODE(summary_path.stat().st_mode), 0o600)

    def test_invalid_build_is_rejected(self) -> None:
        manifest = copy.deepcopy(FIXTURE)
        manifest["reference_build"] = "GRCh37"
        with self.assertRaisesRegex(MODULE.ValidationInputError, "reference_build_mismatch"):
            MODULE.audit_manifest(manifest, CONFIG)


if __name__ == "__main__":
    unittest.main()
