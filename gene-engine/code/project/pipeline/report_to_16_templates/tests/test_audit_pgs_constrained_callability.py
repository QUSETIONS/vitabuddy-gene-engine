import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "a100_runtime"))
from audit_pgs_constrained_callability import summarize_vcf


class ConstrainedCallabilityTest(unittest.TestCase):
    def test_reference_without_gq_is_not_quality_pass(self):
        loci = {("1", 10): ("A", "G"), ("1", 11): ("C", "T"),
                ("1", 12): ("A", "AT"), ("1", 13): ("G", "C")}
        vcf = ("chr1\t10\t.\tG\t.\t.\t.\t.\tGT:DP:AD\t0/0:28:28\n"
               "chr1\t11\t.\tC\tT\t.\t.\t.\tGT:DP:AD:GQ\t0/1:26:12,14:45\n"
               "chr1\t13\t.\tG\tC\t.\t.\t.\tGT:DP:AD:GQ\t0/1:25:12,13:50\n")
        summary = summarize_vcf(vcf, loci, {("1", 12)}, {("1", 13)})
        self.assertEqual(summary["score_indel_positions_excluded"], 1)
        self.assertEqual(summary["overlapping_complex_excluded"], 1)
        self.assertEqual(summary["reference_calls"], 1)
        self.assertEqual(summary["reference_calls_alt_dot"], 1)
        self.assertEqual(summary["reference_calls_with_gq"], 0)
        self.assertEqual(summary["reference_calls_dp10_gq20"], 0)
        self.assertEqual(summary["nonreference_calls_dp10_gq20"], 1)
        self.assertEqual(summary["positions_missing"], 0)

    def test_invalid_allele_is_not_silently_counted(self):
        summary = summarize_vcf(
            "chr1\t10\t.\tA\tT\t.\t.\t.\tGT:DP:GQ\t0/1:30:40\n",
            {("1", 10): ("A", "G")}, set(), set(),
        )
        self.assertEqual(summary["allele_mismatches"], 1)
        self.assertEqual(summary["nonreference_calls"], 0)

    def test_off_panel_record_fails(self):
        with self.assertRaisesRegex(ValueError, "off-panel"):
            summarize_vcf("chr1\t11\t.\tC\tT\t.\t.\t.\tGT\t0/1\n",
                          {("1", 10): ("A", "G")}, set(), set())


if __name__ == "__main__":
    unittest.main()
