from __future__ import annotations

import gzip
import hashlib
import sys
import unittest
from pathlib import Path
from unittest.mock import patch


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))

import pgs002294_research as pgs  # noqa: E402


class PGS002294ResearchTests(unittest.TestCase):
    @staticmethod
    def synthetic_score_and_calls():
        header = "#pgs_id=PGS002294\n#variants_number=111\n#HmPOS_build=GRCh38\n"
        rows = ["hm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect"]
        calls = []
        for index in range(111):
            position = index + 1001
            weight = 0.2 if index == 0 else -0.1 if index == 1 else 0.01
            rows.append(f"1\t{position}\tG\tA\t{weight}\t0.5")
            calls.append({
                "chrom": "1", "position": position, "reference_allele": "A",
                "alternate_allele": "G", "genotype_alleles": ["A", "G"] if index == 0 else ["A", "A"],
                "filter": "PASS", "gq": 60, "depth": 30, "qc_pass": True,
            })
        return gzip.compress((header + "\n".join(rows) + "\n").encode()), calls

    def test_pinned_file_and_complete_calls_produce_raw_score_only(self):
        score, calls = self.synthetic_score_and_calls()
        sample = {"sample_id": "SYNTHETIC", "genome_build": "GRCh38", "calls": calls}
        with patch.object(pgs, "SCORE_SHA256", hashlib.sha256(score).hexdigest()):
            result = pgs.score_pgs002294_research(
                score, sample, min_gq=20, min_depth=10, qc_policy_reference="synthetic-QC",
            )
        self.assertAlmostEqual(result["raw_weighted_score"], 0.2)
        self.assertAlmostEqual(result["risk_allele_recoded_score"], 0.4)
        self.assertEqual(result["locus_count"], 111)
        self.assertNotIn("tier", result)
        self.assertNotIn("absolute_risk", result)
        with self.assertRaisesRegex(pgs.ResearchScoreInputError, "digest mismatch"):
            pgs.score_pgs002294_research(
                score, sample, min_gq=20, min_depth=10, qc_policy_reference="synthetic-QC",
            )

    def test_recoding_changes_origin_not_ranking_or_standard_deviation(self):
        score, calls = self.synthetic_score_and_calls()
        with patch.object(pgs, "SCORE_SHA256", hashlib.sha256(score).hexdigest()):
            moments = pgs.reference_moment_check(score)
            self.assertAlmostEqual(moments["recoding_offset"], 0.2)
            self.assertAlmostEqual(
                moments["risk_allele_recoded_mean"] - moments["signed_score_mean"], 0.2,
            )
            lower = pgs.score_pgs002294_research(
                score, {"sample_id": "SYNTHETIC-0", "genome_build": "GRCh38", "calls": calls},
                min_gq=20, min_depth=10, qc_policy_reference="synthetic-QC",
            )
            higher_calls = [{**calls[0], "genotype_alleles": ["G", "G"]}, *calls[1:]]
            higher = pgs.score_pgs002294_research(
                score, {"sample_id": "SYNTHETIC-1", "genome_build": "GRCh38", "calls": higher_calls},
                min_gq=20, min_depth=10, qc_policy_reference="synthetic-QC",
            )
        self.assertAlmostEqual(higher["raw_weighted_score"] - lower["raw_weighted_score"], 0.2)
        self.assertAlmostEqual(
            higher["risk_allele_recoded_score"] - lower["risk_allele_recoded_score"], 0.2,
        )

    def test_missing_ambiguous_and_low_quality_calls_fail_closed(self):
        score, calls = self.synthetic_score_and_calls()
        sample = {"sample_id": "SYNTHETIC", "genome_build": "GRCh38", "calls": calls}
        variants = [
            calls[:-1],
            [*calls, calls[0]],
            [{**calls[0], "filter": "."}, *calls[1:]],
            [{**calls[0], "gq": None}, *calls[1:]],
            [{**calls[0], "reference_allele": "T"}, *calls[1:]],
            [{**calls[0], "dosage": 2}, *calls[1:]],
        ]
        with patch.object(pgs, "SCORE_SHA256", hashlib.sha256(score).hexdigest()):
            for altered in variants:
                with self.subTest(altered=altered[:1]), self.assertRaises(pgs.ResearchScoreInputError):
                    pgs.score_pgs002294_research(
                        score, {**sample, "calls": altered}, min_gq=20, min_depth=10,
                        qc_policy_reference="synthetic-QC",
                    )
            with self.assertRaises(pgs.ResearchScoreInputError):
                pgs.score_pgs002294_research(
                    score, {**sample, "genome_build": "GRCh37"},
                    min_gq=20, min_depth=10, qc_policy_reference="synthetic-QC",
                )

    def test_effect_allele_can_be_reference_and_weight_can_be_protective(self):
        calls = [{
            "chrom": "1", "position": 1001, "reference_allele": "A",
            "alternate_allele": "G", "genotype_alleles": ["A", "G"],
            "filter": "PASS", "gq": 60, "depth": 30, "qc_pass": True,
        }]
        loci = {("1", 1001): {"effect": "A", "other": "G", "weight": -0.2}}
        self.assertAlmostEqual(pgs._score_complete_calls(
            loci, calls, min_gq=20, min_depth=10,
        ), -0.2)
        calls[0]["genotype_alleles"] = ["A", "A"]
        self.assertAlmostEqual(pgs._score_complete_calls(
            loci, calls, min_gq=20, min_depth=10,
        ), -0.4)


if __name__ == "__main__":
    unittest.main()
