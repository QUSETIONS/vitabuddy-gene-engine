from __future__ import annotations

import sys
import unittest
from pathlib import Path


PIPELINE_DIR = Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"
sys.path.insert(0, str(PIPELINE_DIR))

from report_quality_gate import audit_filled_templates


def item(label: str = "insufficient_for_high_risk_call", *, fill_method: str = "deterministic_evidence_bounded") -> dict:
    return {
        "trait_id": "t1",
        "fill_method": fill_method,
        "level_algorithm_version": "evidence-level-v2.0.0",
        "current_label": label,
        "scientific_interpretation": {"result_axis": "evidence_strength_not_disease_probability"},
        "reporting_boundary": "evidence boundary",
        "knowledge_base_validation": {"verdict": "pass"},
        "evidence_traceability": {
            "decision_summary": {
                "high_confidence_direct_hit_count": 0,
                "moderate_direct_hit_count": 0,
                "valid_gwas_locus_count": 0,
            },
            "key_variants_preview": [],
        },
        "template_item_conclusion": "证据不足不代表低风险结论。",
    }


class ReportQualityGateTests(unittest.TestCase):
    def payload(self, one_item: dict) -> dict:
        return {"templates": [{"template_name": f"t{i}", "items": [dict(one_item)]} for i in range(16)]}

    def test_complete_insufficient_reports_pass(self) -> None:
        result = audit_filled_templates(self.payload(item()))
        self.assertTrue(result["publishable"])

    def test_bridge_cannot_promote_to_moderate(self) -> None:
        result = audit_filled_templates(self.payload(item("moderate_genetic_evidence", fill_method="bridge_overlap_bounded")))
        self.assertFalse(result["publishable"])
        self.assertIn("bridge_illegal_promotion", {row["code"] for row in result["errors"]})

    def test_high_requires_direct_evidence(self) -> None:
        result = audit_filled_templates(self.payload(item("elevated_genetic_evidence")))
        self.assertFalse(result["publishable"])
        self.assertIn("elevated_without_high_confidence_direct_evidence", {row["code"] for row in result["errors"]})

    def test_empty_template_fails(self) -> None:
        payload = self.payload(item())
        payload["templates"][3]["items"] = []
        result = audit_filled_templates(payload)
        self.assertFalse(result["publishable"])
        self.assertIn("empty_template", {row["code"] for row in result["errors"]})

    def test_displayed_variant_requires_identifier_and_source_chain(self) -> None:
        report_item = item()
        report_item["detected_variants_for_user"] = [
            {"gene": "", "rsid": "", "variant": "", "source_chain_preview": []}
        ]
        result = audit_filled_templates(self.payload(report_item))
        codes = {row["code"] for row in result["errors"]}
        self.assertIn("display_variant_missing_identifier", codes)
        self.assertIn("display_variant_missing_source_chain", codes)

    def test_missing_knowledge_validation_verdict_blocks_gate(self) -> None:
        report_item = item()
        report_item["knowledge_base_validation"] = {"verdict_reason": "no verdict returned"}
        result = audit_filled_templates(self.payload(report_item))
        self.assertFalse(result["publishable"])
        self.assertIn("knowledge_base_validation_verdict_missing", {row["code"] for row in result["errors"]})

    def test_unqualified_low_risk_claim_fails(self) -> None:
        report_item = item()
        report_item["template_item_conclusion"] = "当前证据不足，因此属于低风险。"
        result = audit_filled_templates(self.payload(report_item))
        self.assertFalse(result["publishable"])
        self.assertIn("insufficient_mislabeled_as_low_risk", {row["code"] for row in result["errors"]})

    def test_decisive_reference_genotype_blocks_publication(self) -> None:
        report_item = item("elevated_genetic_evidence")
        report_item["evidence_traceability"]["decision_summary"]["high_confidence_direct_hit_count"] = 1
        report_item["evidence_traceability"]["key_variants_preview"] = [{
            "variant_id": "1_100_A_G",
            "genotype": "0/0",
            "source_chain": ["ClinVar", "OMIM"],
            "evidence_evaluation": {"decision": "high_confidence_direct_evidence"},
        }]
        result = audit_filled_templates(self.payload(report_item))
        self.assertFalse(result["publishable"])
        self.assertIn("decisive_variant_alt_not_called", {row["code"] for row in result["errors"]})


if __name__ == "__main__":
    unittest.main()
