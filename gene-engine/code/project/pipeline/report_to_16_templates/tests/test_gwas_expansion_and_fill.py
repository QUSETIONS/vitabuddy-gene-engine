from __future__ import annotations

import sys
import tempfile
import types
import unittest
from unittest import mock
from pathlib import Path


PIPELINE_DIR = Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"
sys.path.insert(0, str(PIPELINE_DIR))
sys.modules.setdefault(
    "requests",
    types.SimpleNamespace(RequestException=Exception, post=None),
)

from build_gwas_trait_expansion import build_trait_payload  # noqa: E402
from build_template_fill_packets import (  # noqa: E402
    build_no_evidence_entry,
    resolve_reporting_boundary,
)
from report_quality_gate import audit_filled_templates  # noqa: E402
from llm_controlled_evidence import prefer_ipv4_for_llm_requests  # noqa: E402


class GwasExpansionAndFillTests(unittest.TestCase):
    def test_llm_ipv4_preference_is_opt_in_and_restored(self) -> None:
        import socket

        original = socket.getaddrinfo
        with mock.patch.dict("os.environ", {"LLM_FORCE_IPV4": "1"}):
            with prefer_ipv4_for_llm_requests():
                self.assertIsNot(socket.getaddrinfo, original)
            self.assertIs(socket.getaddrinfo, original)

    def test_gwas_only_result_is_supportive_and_uses_current_sample_id(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp) / "SYNTHETIC_SAMPLE_004_report.json"
            report.write_text("{}", encoding="utf-8")
            payload = build_trait_payload(
                "gwas_auto_example",
                "Example trait",
                [
                    {
                        "gwas_record": {"PUBMEDID": "123"},
                        "evidence_variant": {
                            "gene": "GENE1",
                            "rsid": "rs1",
                            "source_chain": [{"source_db": "GWAS Catalog"}],
                        },
                    }
                ],
                report,
                Path(tmp) / "gwas.tsv",
            )
        self.assertEqual(
            payload["assessment"]["assessment_label"],
            "supportive_gene_level_evidence_only",
        )
        self.assertIn("SYNTHETIC_SAMPLE_004", payload["evidence_chain"]["assessment_explanation"]["why_this_label"])

    def test_reporting_boundary_falls_back_to_evidence_chain(self) -> None:
        payload = {
            "knowledge_base_validation": {"verdict": "pass"},
            "evidence_chain": {
                "risk_definition": {"rule_boundary": "association only"}
            },
        }
        self.assertEqual(resolve_reporting_boundary(payload), "association only")

    def test_no_evidence_entry_is_explicit_and_passes_gate(self) -> None:
        entry = build_no_evidence_entry("暴露风险", Path("manifest.json"))
        payload = {
            "templates": [
                {"template_name": f"模板{i}", "items": [dict(entry)]}
                for i in range(16)
            ]
        }
        result = audit_filled_templates(payload)
        self.assertTrue(result["publishable"])
        self.assertIn("不等于低风险", entry["reporting_boundary"])


if __name__ == "__main__":
    unittest.main()
