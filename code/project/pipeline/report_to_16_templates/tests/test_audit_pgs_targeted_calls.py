import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "a100_runtime"))
from audit_pgs_targeted_calls import inspect_calls


class TargetedCallAuditTest(unittest.TestCase):
    def test_reference_only_is_not_scored_as_model_match(self):
        loci = {("1", "10"): [("A", "G")]}
        line = "chr1\t10\t.\tG\t.\t42\t.\t.\tGT:DP:AD\t0/0:20:20\n"
        summary, rows = inspect_calls(line, loci)
        self.assertEqual(summary["reference_only_needs_model_review"], 1)
        self.assertEqual(rows[0]["records"][0]["gt"], "0/0")

    def test_missing_record_is_hard_failure(self):
        with self.assertRaisesRegex(ValueError, "1/2 positions"):
            inspect_calls("chr1\t10\t.\tG\tA\t42\t.\t.\tGT:DP:AD\t0/1:20:10,10\n",
                          {("1", "10"): [("A", "G")], ("1", "11"): [("C", "T")]})

    def test_model_alleles_do_not_make_a_failed_call_usable(self):
        summary, _ = inspect_calls("chr1\t10\t.\tG\tA\t.\t.\t.\tGT:DP:AD\t./.:0:.\n",
                                   {("1", "10"): [("A", "G")]})
        self.assertEqual(summary["no_usable_diploid_call"], 1)

    def test_distinct_same_position_records_are_ambiguous(self):
        text = ("chr1\t10\t.\tG\tA\t42\t.\t.\tGT:DP:AD\t0/1:20:10,10\n"
                "chr1\t10\t.\tGA\tG\t31\t.\t.\tGT:DP:AD\t0/1:18:9,9\n")
        summary, rows = inspect_calls(text, {("1", "10"): [("A", "G")]})
        self.assertEqual(summary["ambiguous_multiple_records"], 1)
        self.assertEqual(summary["additional_distinct_caller_rows"], 1)
        self.assertEqual(rows[0]["status"], "ambiguous_multiple_records")
        self.assertEqual(summary["ambiguity_kind:indel_or_complex+snv_or_reference"], 1)
        self.assertEqual(len(rows[0]["records"]), 2)

    def test_gq_is_descriptive_not_a_pass_label(self):
        summary, rows = inspect_calls(
            "chr1\t10\t.\tG\tA\t42\t.\t.\tGT:DP:AD:GQ\t0/1:20:10,10:8\n",
            {("1", "10"): [("A", "G")]})
        self.assertEqual(summary["unique_record_gq_median"], 8)
        self.assertEqual(rows[0]["status"], "diploid_call_needs_qc")


if __name__ == "__main__":
    unittest.main()
