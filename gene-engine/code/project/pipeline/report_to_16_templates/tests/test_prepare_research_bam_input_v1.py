import unittest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from prepare_research_bam_input_v1 import select_snv_targets, evaluate_record


class ResearchBamPreparationTests(unittest.TestCase):
    def fields(self, gt="0/0", gq="50", depth="30", filter_value="."):
        return ["chr1", "100", ".", "A", "G", ".", filter_value, ".", "GT:DP:GQ", f"{gt}:{depth}:{gq}"]

    def test_reference_verified_snv_only_and_effect_may_be_reference(self):
        loci = {("1", 100): {"effect": "A", "other": "G"},
                ("1", 200): {"effect": "A", "other": "AT"},
                ("1", 300): {"effect": "C", "other": "G"}}
        targets, blocked = select_snv_targets(loci, lambda *args: "A")
        self.assertEqual(targets, {("1", 100): {"reference": "A", "alternate": "G"}})
        self.assertEqual(blocked, {"indel_coordination_pending": 1, "reference_mismatch": 1})

    def test_reference_call_is_explicitly_called_not_imputed(self):
        call, reason = evaluate_record(self.fields(), {"reference": "A", "alternate": "G"})
        self.assertIsNone(reason)
        self.assertEqual(call["genotype_alleles"], ["A", "A"])
        self.assertEqual(call["raw_caller_filter"], ".")
        self.assertTrue(call["qc_pass"])
        self.assertIn("independent", call["qc_evaluation"])

    def test_dot_filter_alone_never_grants_pass(self):
        for gq, depth in ((".", "30"), ("50", "."), ("19", "30"), ("50", "9")):
            call, reason = evaluate_record(self.fields(gq=gq, depth=depth), {"reference": "A", "alternate": "G"})
            self.assertIsNotNone(reason)
            self.assertTrue(call is None or call["filter"] != "PASS")

    def test_missing_gt_other_allele_and_existing_filter_rejected(self):
        for fields in (self.fields(gt="./."), self.fields(gt="0/2"), self.fields(filter_value="FAIL"),
                       self.fields()[:-1], self.fields() + ["extra-sample"]):
            call, reason = evaluate_record(fields, {"reference": "A", "alternate": "G"})
            self.assertIsNone(call)
            self.assertIsNotNone(reason)
        fields = self.fields()
        fields[4] = "T"
        call, reason = evaluate_record(fields, {"reference": "A", "alternate": "G"})
        self.assertIsNone(call)
        self.assertEqual(reason, "allele_pair_mismatch")
