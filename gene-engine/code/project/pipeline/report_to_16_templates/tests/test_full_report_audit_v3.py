from __future__ import annotations

import gzip
import importlib.util
import json
from pathlib import Path
import stat
import tempfile
import unittest
from unittest.mock import patch


MODULE_PATH = Path(__file__).resolve().parents[1] / "a100_runtime" / "audit_full_report_v3.py"
SPEC = importlib.util.spec_from_file_location("audit_full_report_v3", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


class FullReportAuditTests(unittest.TestCase):
    def test_heterozygous_balance_is_review_only_and_requires_depth(self) -> None:
        self.assertTrue(MODULE.allele_balance_review_flag("0/1", 19, 2))
        self.assertTrue(MODULE.allele_balance_review_flag("1|0", 2, 19))
        self.assertFalse(MODULE.allele_balance_review_flag("0/1", 8, 1))
        self.assertFalse(MODULE.allele_balance_review_flag("0/1", 12, 8))
        self.assertFalse(MODULE.allele_balance_review_flag("1/1", 19, 2))

    def test_pileup_counts_snv_and_skips_read_markers_and_indels(self) -> None:
        observed = MODULE.pileup_base_counts("^F.,Aa+2tt$-1c", "G", "A")
        self.assertEqual(observed["ref_forward"], 1)
        self.assertEqual(observed["ref_reverse"], 1)
        self.assertEqual(observed["alt_forward"], 1)
        self.assertEqual(observed["alt_reverse"], 1)

    def test_conflict_is_not_pathogenic_and_unfiltered_is_not_pass(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            report = Path(temp) / "report.json"
            vcf = Path(temp) / "calls.vcf.gz"
            report.write_text(json.dumps({"metadata": {}, "variants": [
                {"CHROM": "chr1", "POS": 100, "REF": "A", "ALT": "G",
                 "ClinVar_Significance": "Pathogenic",
                 "ClinVar_ReviewStatus": "criteria_provided,_single_submitter",
                 "Filter": "PASS", "Genotype": "0/1", "AF_eas": None},
                {"CHROM": "chr1", "POS": 101, "REF": "C", "ALT": "T",
                 "ClinVar_Significance": "Conflicting_classifications_of_pathogenicity",
                 "Filter": "PASS", "AF_eas": None},
            ]}, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            with gzip.open(vcf, "wt") as handle:
                handle.write("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                handle.write("chr1\t100\t.\tA\tG\t10\t.\tDP=26;DP4=3,16,1,1\n")
                handle.write("chr1\t101\t.\tC\tT\t50\t.\tDP=30\n")
            result = MODULE.audit(report, vcf)
            self.assertEqual(result["counts"]["exact_p_lp_annotations"], 1)
            self.assertEqual(result["counts"]["other_pathogenic_text_annotations"], 1)
            self.assertEqual(result["vcf_quality_crosscheck"]["p_lp_filter"], {".": 1})
            self.assertEqual(result["vcf_quality_crosscheck"]["p_lp_qual_missing_or_below_20"], 1)
            self.assertEqual(result["vcf_quality_crosscheck"]["p_lp_depth_below_10"], 0)
            self.assertEqual(result["vcf_quality_crosscheck"]["p_lp_heterozygous_dp4_allele_balance_review_flags"], 1)
            queue_path = Path(temp) / "private" / "review_queue.json"
            with patch.object(MODULE, "probe_bam_candidates", return_value={"counts": {}}):
                restricted = MODULE.audit(
                    report, vcf, bam_path=Path("unused.bam"), reference_path=Path("unused.fa"),
                    samtools=Path("samtools"), review_output=queue_path,
                )
            self.assertEqual(restricted["restricted_review_queue"]["candidate_count"], 1)
            self.assertEqual(stat.S_IMODE(queue_path.stat().st_mode), 0o600)
            private = json.loads(queue_path.read_text(encoding="utf-8"))
            self.assertEqual(private["candidates"][0]["source_vcf_quality"]["filter"], ".")
            self.assertIn("vcf_heterozygous_dp4_allele_balance_outside_0.20_0.80_exploratory",
                          private["candidates"][0]["technical_flags"])
            self.assertEqual(private["candidates"][0]["finding_status"], "annotation_candidate_not_clinically_interpreted")


if __name__ == "__main__":
    unittest.main()
