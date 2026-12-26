"""Synthetic contract checks for the research-only CKB PRS4 scorer."""

from __future__ import annotations

import csv
import hashlib
import io
import unittest
from pathlib import Path

from wgs_phase1_pipeline.ckb_prs4_breast_research import (
    EXPECTED_ROWS,
    REQUIRED_COLUMNS,
    ResearchScoreInputError,
    SCORE_FILE_SHA256,
    _read_score,
    _score_calls,
)


ASSET = (Path(__file__).parents[1] / "wgs_phase1_pipeline" / "config" / "scores"
         / "CKB_2025_BREAST_PRS4_GRCh37.tsv")


class CkbPrs4ResearchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.score_bytes = ASSET.read_bytes()
        cls.loci = _read_score(cls.score_bytes)

    def test_pinned_asset_has_only_66_unique_breast_prs4_rows(self) -> None:
        self.assertEqual(hashlib.sha256(self.score_bytes).hexdigest(), SCORE_FILE_SHA256)
        self.assertEqual(len(self.loci), EXPECTED_ROWS)
        with ASSET.open(newline="", encoding="utf-8") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            self.assertEqual(tuple(reader.fieldnames or ()), REQUIRED_COLUMNS)
            rows = list(reader)
        self.assertTrue(all(row["trait"] == "breast_cancer" and row["score_class"] == "PRS4"
                            for row in rows))
        self.assertEqual({row["source_pmid"] for row in rows}, {"32139696", "34594039"})

    def test_synthetic_complete_calls_reproduce_weighted_dosage_sum(self) -> None:
        calls = []
        expected = 0.0
        for (chrom, pos), locus in self.loci.items():
            calls.append({
                "chrom": chrom, "position": pos,
                "filter": "PASS", "qc_pass": True, "gq": 40, "depth": 25,
                "reference_allele": locus["effect"], "alternate_allele": locus["other"],
                "genotype_alleles": [locus["effect"], locus["other"]], "dosage": 1,
            })
            expected += locus["beta"]
        self.assertAlmostEqual(_score_calls(self.loci, calls, min_gq=20, min_depth=10), expected)

    def test_signed_weights_keep_direction_and_scale_by_allele_dosage(self) -> None:
        calls = []
        expected = 0.0
        for (chrom, pos), locus in self.loci.items():
            genotype = [locus["other"], locus["other"]]  # default: zero effect alleles
            if locus["rsid"] == "rs11977670":
                genotype = ["A", "G"]  # 1 × +0.049
            elif locus["rsid"] == "rs66823261":
                genotype = ["T", "T"]  # 2 × -0.051
            dosage = sum(allele == locus["effect"] for allele in genotype)
            expected += dosage * locus["beta"]
            calls.append({
                "chrom": chrom, "position": pos,
                "filter": "PASS", "qc_pass": True, "gq": 40, "depth": 25,
                "reference_allele": locus["effect"], "alternate_allele": locus["other"],
                "genotype_alleles": genotype, "dosage": dosage,
            })

        self.assertAlmostEqual(expected, -0.053)
        self.assertAlmostEqual(
            _score_calls(self.loci, calls, min_gq=20, min_depth=10), -0.053,
        )

    def test_missing_locus_is_not_imputed_as_reference(self) -> None:
        calls = []
        for (chrom, pos), locus in list(self.loci.items())[:-1]:
            calls.append({"chrom": chrom, "position": pos, "filter": "PASS", "qc_pass": True,
                          "gq": 40, "depth": 25, "reference_allele": locus["effect"],
                          "alternate_allele": locus["other"],
                          "genotype_alleles": [locus["effect"], locus["effect"]]})
        with self.assertRaisesRegex(ResearchScoreInputError, "missing or extra"):
            _score_calls(self.loci, calls, min_gq=20, min_depth=10)

    def test_filter_dot_or_unqualified_call_is_rejected(self) -> None:
        calls = []
        for (chrom, pos), locus in self.loci.items():
            calls.append({"chrom": chrom, "position": pos, "filter": "PASS", "qc_pass": True,
                          "gq": 40, "depth": 25, "reference_allele": locus["effect"],
                          "alternate_allele": locus["other"],
                          "genotype_alleles": [locus["effect"], locus["effect"]]})
        calls[0]["filter"] = "."
        with self.assertRaisesRegex(ResearchScoreInputError, "unqualified"):
            _score_calls(self.loci, calls, min_gq=20, min_depth=10)

    def test_nonmatching_build_is_rejected_before_scoring(self) -> None:
        from wgs_phase1_pipeline.ckb_prs4_breast_research import score_ckb_prs4_research
        with self.assertRaisesRegex(ResearchScoreInputError, "requires GRCh37"):
            score_ckb_prs4_research(
                self.score_bytes, {"sample_id": "synthetic", "genome_build": "GRCh38", "calls": []},
                min_gq=20, min_depth=10, qc_policy_reference="synthetic-test",
            )

    def test_public_calculator_returns_raw_score_only(self) -> None:
        from wgs_phase1_pipeline.ckb_prs4_breast_research import score_ckb_prs4_research
        calls = []
        for (chrom, pos), locus in self.loci.items():
            calls.append({"chrom": chrom, "position": pos, "filter": "PASS", "qc_pass": True,
                          "gq": 40, "depth": 25, "reference_allele": locus["effect"],
                          "alternate_allele": locus["other"],
                          "genotype_alleles": [locus["effect"], locus["effect"]]})
        result = score_ckb_prs4_research(
            self.score_bytes,
            {"sample_id": "synthetic", "genome_build": "GRCh37", "calls": calls},
            min_gq=20, min_depth=10, qc_policy_reference="synthetic-test",
        )
        self.assertAlmostEqual(result["raw_weighted_score"],
                               2 * sum(locus["beta"] for locus in self.loci.values()))
        self.assertEqual(result["locus_count"], 66)
        self.assertNotIn("tier", result)
        self.assertNotIn("absolute_risk", result)


if __name__ == "__main__":
    unittest.main()
