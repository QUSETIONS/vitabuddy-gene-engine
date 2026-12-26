"""Synthetic VCF checks, not medical validation."""
import copy
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from audit_individual_vcf_v1 import audit_records, inspect_header
from test_disease_research_tiering_v1 import fixture_model


class PersonalVcfAuditTest(unittest.TestCase):
    def setUp(self):
        self.model = fixture_model()
        self.model["loci"] = [self.model["loci"][0]]

    def row(self, gt="0/1", fmt="GT:DP:GQ", data=None, filt="PASS", alt=None):
        chrom, pos, ref, model_alt = self.model["loci"][0]["variant_id"].split(":")
        return "\t".join(["chr"+chrom, pos, ".", ref, alt or model_alt, ".", filt,
                         "DP=100", fmt, data or gt+":30:50"])

    def test_absent_not_reference(self):
        report = audit_records(self.model, "")
        self.assertEqual(report["counts"]["position_absent_not_reference_genotype"], 1)
        self.assertFalse(report["all_loci_meet_format_qc"])

    def test_info_dp_not_personal_dp_and_pl_not_gq(self):
        report = audit_records(self.model, self.row(fmt="GT:PL", data="0/1:50,0,60"))
        self.assertEqual(report["counts"]["missing_personal_depth"], 1)
        self.assertEqual(report["counts"]["missing_personal_gq"], 1)

    def test_good_row_only_availability_not_admission(self):
        report = audit_records(self.model, self.row())
        self.assertTrue(report["all_loci_meet_format_qc"])
        self.assertFalse(report["score_computed"])
        self.assertFalse(report["provenance_build_and_identity_admitted"])

    def test_dot_filter_not_pass(self):
        self.assertIn("filter_not_pass", audit_records(self.model, self.row(filt="."))["counts"])

    def test_low_gq(self):
        self.assertIn("gq_below_threshold", audit_records(self.model, self.row(data="0/1:30:19"))["counts"])

    def test_low_depth(self):
        self.assertIn("depth_below_threshold", audit_records(self.model, self.row(data="0/1:9:50"))["counts"])

    def test_phased_genotype(self):
        self.assertTrue(audit_records(self.model, self.row(gt="1|0"))["all_loci_meet_format_qc"])

    def test_haploid_invalid(self):
        self.assertIn("missing_or_invalid_diploid_gt", audit_records(self.model, self.row(gt="1"))["counts"])

    def test_duplicate_even_identical_needs_review(self):
        self.assertIn("multiple_records_require_review", audit_records(self.model, self.row()+"\n"+self.row())["counts"])

    def test_multiallelic_not_exact_biallelic(self):
        self.assertIn("exact_alleles_unavailable", audit_records(self.model, self.row(alt="A,C"))["counts"])

    def test_format_malformed(self):
        self.assertIn("malformed_format", audit_records(self.model, self.row(data="0/1:30"))["counts"])

    def test_infinite_quality_rejected(self):
        self.assertIn("missing_personal_gq", audit_records(self.model, self.row(data="0/1:30:inf"))["counts"])

    def test_summary_has_no_genotypes(self):
        text = str(audit_records(self.model, self.row()))
        self.assertNotIn("0/1", text)
        self.assertNotIn("DP=100", text)

    def test_reference_vcf_no_personal_columns(self):
        header = inspect_header("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        self.assertEqual(header["samples"], [])

    def test_header_extracts_formats(self):
        header = inspect_header('##FORMAT=<ID=GT,Number=1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n')
        self.assertEqual(header["formats"], ["GT"])

    def test_malformed_header_fails(self):
        with self.assertRaisesRegex(ValueError, "invalid_vcf_header"):
            inspect_header("not a VCF")


if __name__ == "__main__":
    unittest.main()
