from __future__ import annotations

import copy
import gzip
import hashlib
import importlib.util
import json
import stat
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from wgs_phase1_pipeline.ckb_prs4_breast_research import _read_score
import wgs_phase1_pipeline.pgs002294_research as pgs

ROOT = Path(__file__).resolve().parents[1]
MODULE_PATH = ROOT / "wgs_phase1_pipeline" / "breast_cancer_research_validation_v1.py"
SPEC = importlib.util.spec_from_file_location("breast_validation_test", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)
FIXTURE = json.loads((Path(__file__).parent / "fixtures" / "breast_cancer_research_validation_v1.json").read_text(encoding="utf-8"))
CKB_ASSET = ROOT / "wgs_phase1_pipeline" / "config" / "scores" / "CKB_2025_BREAST_PRS4_GRCh37.tsv"


def synthetic_prs111() -> tuple[bytes, list[dict]]:
    rows = ["hm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect"]
    calls = []
    for index in range(111):
        position = index + 1001
        rows.append(f"1\t{position}\tG\tA\t{0.2 if index == 0 else -0.1 if index == 1 else 0.01}\t0.5")
        calls.append({
            "chrom": "1", "position": position, "reference_allele": "A",
            "alternate_allele": "G", "genotype_alleles": ["A", "G"] if index == 0 else ["A", "A"],
            "filter": "PASS", "gq": 60, "depth": 30, "qc_pass": True,
        })
    return gzip.compress(("#pgs_id=PGS002294\n#variants_number=111\n#HmPOS_build=GRCh38\n" + "\n".join(rows) + "\n").encode()), calls


def ckb_calls() -> list[dict]:
    loci = _read_score(CKB_ASSET.read_bytes())
    return [{
        "chrom": chrom, "position": position, "filter": "PASS", "qc_pass": True,
        "gq": 60, "depth": 30, "reference_allele": locus["effect"],
        "alternate_allele": locus["other"], "genotype_alleles": [locus["effect"], locus["other"]], "dosage": 1,
    } for (chrom, position), locus in loci.items()]


class BreastCancerResearchValidationTests(unittest.TestCase):
    def complete_manifest(self, *, prs_bytes: bytes | None = None) -> dict:
        manifest = copy.deepcopy(FIXTURE)
        manifest["samples"][0]["ckb_prs4"] = {"sample_id": "SYNTHETIC_BREAST_001", "genome_build": "GRCh37", "calls": ckb_calls()}
        if prs_bytes is not None:
            manifest["samples"][0]["prs111"] = {"sample_id": "SYNTHETIC_BREAST_001", "genome_build": "GRCh38", "calls": synthetic_prs111()[1]}
        return manifest

    def test_ckb_research_audit_passes_without_enabling_tier(self) -> None:
        report = MODULE.audit_manifest(self.complete_manifest(), assets={"ckb_prs4": CKB_ASSET.read_bytes()}, selected_assets=("ckb_prs4",))
        self.assertEqual(report["quality_gate"]["status"], "pass")
        self.assertEqual(report["assets"]["ckb_prs4"]["scored_count"], 1)
        self.assertEqual(report["assets"]["ckb_prs4"]["provenance"]["pending_harmonization_count"], 6)
        self.assertIsNone(report["tier"])
        self.assertIsNone(report["absolute_risk"])
        self.assertEqual(report["scope"], MODULE.SCOPE)

    def test_both_assets_pass_with_synthetic_prs111_digest(self) -> None:
        score_bytes, _ = synthetic_prs111()
        manifest = self.complete_manifest(prs_bytes=score_bytes)
        with patch.object(pgs, "SCORE_SHA256", hashlib.sha256(score_bytes).hexdigest()):
            report = MODULE.audit_manifest(
                manifest, assets={"prs111": score_bytes, "ckb_prs4": CKB_ASSET.read_bytes()}, selected_assets=("prs111", "ckb_prs4"),
            )
        self.assertEqual(report["quality_gate"]["status"], "pass")
        self.assertEqual(report["assets"]["prs111"]["provenance"]["locus_count"], 111)
        self.assertEqual(report["assets"]["prs111"]["scored_count"], 1)
        self.assertTrue(report["comparison"]["ranking_or_correlation_not_calculated"])

    def test_missing_calls_fail_without_partial_score(self) -> None:
        manifest = self.complete_manifest()
        manifest["samples"][0]["ckb_prs4"]["calls"] = manifest["samples"][0]["ckb_prs4"]["calls"][:-1]
        report = MODULE.audit_manifest(manifest, assets={"ckb_prs4": CKB_ASSET.read_bytes()}, selected_assets=("ckb_prs4",))
        self.assertEqual(report["quality_gate"]["status"], "fail")
        self.assertEqual(report["assets"]["ckb_prs4"]["scored_count"], 0)
        self.assertEqual(report["assets"]["ckb_prs4"]["failed_count"], 1)

    def test_filter_dot_and_build_mismatch_fail_closed(self) -> None:
        manifest = self.complete_manifest()
        manifest["samples"][0]["ckb_prs4"]["calls"][0]["filter"] = "."
        report = MODULE.audit_manifest(manifest, assets={"ckb_prs4": CKB_ASSET.read_bytes()}, selected_assets=("ckb_prs4",))
        self.assertEqual(report["quality_gate"]["status"], "fail")
        self.assertIn("call_filter_or_qc_failure", report["assets"]["ckb_prs4"]["failure_code_counts"])

        manifest = self.complete_manifest()
        manifest["samples"][0]["ckb_prs4"]["genome_build"] = "GRCh38"
        report = MODULE.audit_manifest(manifest, assets={"ckb_prs4": CKB_ASSET.read_bytes()}, selected_assets=("ckb_prs4",))
        self.assertEqual(report["quality_gate"]["status"], "fail")
        self.assertIn("build_or_allele_mismatch", report["assets"]["ckb_prs4"]["failure_code_counts"])

    def test_invalid_asset_digest_is_reported(self) -> None:
        manifest = self.complete_manifest()
        report = MODULE.audit_manifest(manifest, assets={"ckb_prs4": b"not-the-pinned-asset"}, selected_assets=("ckb_prs4",))
        self.assertEqual(report["quality_gate"]["status"], "fail")
        self.assertIn("score_asset_contract_failure", report["assets"]["ckb_prs4"]["failure_code_counts"])

    def test_output_does_not_include_case_id_or_personal_score(self) -> None:
        report = MODULE.audit_manifest(self.complete_manifest(), assets={"ckb_prs4": CKB_ASSET.read_bytes()}, selected_assets=("ckb_prs4",))
        serialized = json.dumps(report, ensure_ascii=False)
        self.assertNotIn("SYNTHETIC_BREAST_001", serialized)
        self.assertNotIn("raw_weighted_score", serialized)
        self.assertNotIn("genotype", serialized)

    def test_cli_output_is_restricted_and_registry_stays_unapproved(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            manifest_path = folder / "manifest.json"
            output_path = folder / "report.json"
            manifest_path.write_text(json.dumps(self.complete_manifest()), encoding="utf-8")
            score_path = folder / "ckb.tsv"
            score_path.write_bytes(CKB_ASSET.read_bytes())
            result = MODULE.main(["--manifest", str(manifest_path), "--output", str(output_path), "--ckb-prs4-score", str(score_path)])
            self.assertEqual(result, 0)
            self.assertEqual(stat.S_IMODE(output_path.stat().st_mode), 0o600)
            payload = json.loads(output_path.read_text())
            self.assertEqual(payload["quality_gate"]["status"], "pass")
            registry = json.loads((ROOT / "wgs_phase1_pipeline" / "config" / "health_risk_model_registry.json").read_text())
            self.assertEqual(registry["absolute_risk_models"], {})
            self.assertEqual(registry["relative_genetic_models"], {})


if __name__ == "__main__":
    unittest.main()
