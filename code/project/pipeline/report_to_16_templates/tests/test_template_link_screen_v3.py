from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import tempfile
import unittest


MODULE_PATH = Path(__file__).resolve().parents[1] / "a100_runtime" / "screen_template_links_v3.py"
SPEC = importlib.util.spec_from_file_location("screen_template_links_v3", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


class TemplateLinkScreenTests(unittest.TestCase):
    def test_direct_and_broad_links_remain_review_hints(self) -> None:
        status = "annotation_candidate_not_clinically_interpreted"
        with tempfile.TemporaryDirectory() as temp:
            queue = Path(temp) / "queue.json"
            queue.write_text(json.dumps({
                "purpose": "restricted clinical review queue; not a report and not for frontend upload",
                "candidates": [
                    {"variant": {"POS": 1}, "gene": "ATP7B", "clinvar": {"ClinVar_Disease": "Wilson_disease"}, "finding_status": status},
                    {"variant": {"POS": 2}, "gene": "GJB2", "clinvar": {"ClinVar_Disease": "Nonsyndromic_Deafness|Other"}, "finding_status": status},
                    {"variant": {"POS": 3}, "gene": "VPS13A", "clinvar": {"ClinVar_Disease": "Chorea_acanthocytosis"}, "finding_status": status},
                ],
            }), encoding="utf-8")
            result = MODULE.screen(queue)
            self.assertEqual(result["suggestion_count"], 2)
            self.assertEqual(result["unmatched_count"], 1)
            self.assertEqual({x["suggestion"]["trait_id"] for x in result["suggestions"]}, {"wilson_disease", "congenital_deafness"})
            self.assertTrue(all("risk_level" not in x for x in result["suggestions"]))


if __name__ == "__main__":
    unittest.main()
