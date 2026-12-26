from __future__ import annotations

import gzip
import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "a100_runtime" / "audit_pgs_input_readiness.py"
SPEC = importlib.util.spec_from_file_location("audit_pgs_input_readiness_test", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


class AuditPGSInputReadinessTests(unittest.TestCase):
    def test_variant_only_vcf_does_not_impute_missing_sites(self) -> None:
        score = gzip.compress((
            "#pgs_id=PGS002294\n#HmPOS_build=GRCh38\n#variants_number=3\n"
            "hm_chr\thm_pos\teffect_allele\tother_allele\n"
            "1\t100\tA\tG\n1\t200\tC\tT\n1\t300\tA\tC\n"
        ).encode())
        loci, metadata = MODULE.load_score(score)
        self.assertEqual(metadata["score_loci"], 3)
        with tempfile.TemporaryDirectory() as tmp:
            vcf = Path(tmp) / "test.vcf.gz"
            with gzip.open(vcf, "wt") as handle:
                handle.write(
                    "##reference=GRCh38.fa\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTEST\n"
                    "chr1\t100\t.\tG\tA\t40\t.\t.\tGT\t0/1\n"
                    "chr1\t200\t.\tT\tG\t40\t.\t.\tGT\t0/1\n"
                )
            result = MODULE.audit_vcf(vcf, loci)
        self.assertEqual(result["score_loci_with_variant_record"], 2)
        self.assertEqual(result["score_loci_without_variant_record"], 1)
        self.assertEqual(result["alleles_match_score"], 1)
        self.assertEqual(result["alleles_mismatch_score"], 1)
        self.assertEqual(result["record_filter_not_applied"], 2)

    def test_score_build_and_metadata_are_checked(self) -> None:
        wrong_build = gzip.compress((
            "#pgs_id=PGS002294\n#HmPOS_build=GRCh37\n#variants_number=1\n"
            "hm_chr\thm_pos\teffect_allele\tother_allele\n1\t100\tA\tG\n"
        ).encode())
        with self.assertRaisesRegex(ValueError, "genome build mismatch"):
            MODULE.load_score(wrong_build)


if __name__ == "__main__":
    unittest.main()
