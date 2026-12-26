from __future__ import annotations

import sys
import unittest
from pathlib import Path


PIPELINE_DIR = Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"
sys.path.insert(0, str(PIPELINE_DIR))

from evidence_level import (  # noqa: E402
    CONFLICTING,
    OTHER,
    VUS,
    called_alt_alleles,
    classify_clinvar_significance,
    evaluate_direct_hit,
    evaluate_gwas_hit,
    summarize_level,
)


class EvidenceLevelTests(unittest.TestCase):
    def test_conflicting_pathogenicity_is_not_pathogenic(self):
        self.assertEqual(
            classify_clinvar_significance("Conflicting_classifications_of_pathogenicity"),
            CONFLICTING,
        )

    def test_pathogenic_and_protective_mixed_label_is_conflicting(self):
        self.assertEqual(classify_clinvar_significance("Likely_pathogenic|protective"), CONFLICTING)

    def test_vus_is_not_actionable(self):
        self.assertEqual(classify_clinvar_significance("Uncertain significance"), VUS)

    def test_mixed_or_descriptive_pathogenic_text_is_not_exact_p_lp(self):
        self.assertEqual(classify_clinvar_significance("Benign|Likely_pathogenic"), CONFLICTING)
        self.assertEqual(classify_clinvar_significance("Pathogenic|risk_factor"), OTHER)
        self.assertEqual(classify_clinvar_significance("Likely_pathogenic/other"), OTHER)

    def test_recessive_heterozygous_call_is_carrier_evidence(self):
        result = evaluate_direct_hit(
            {
                "clinvar_significance": "Pathogenic",
                "clinvar_review_status": "criteria_provided,_multiple_submitters,_no_conflicts",
                "genotype": "0/1",
                "condition_concordant": True,
                "matched_sources": {"OMIM": ["Example disease (Autosomal recessive)"]},
            }
        )
        self.assertEqual(result["decision"], "carrier_evidence")

    def test_dominant_reviewed_pathogenic_call_can_be_tier_one(self):
        hit = {
            "clinvar_significance": "Pathogenic",
            "clinvar_review_status": "criteria_provided,_multiple_submitters,_no_conflicts",
            "genotype": "0/1",
            "condition_concordant": True,
            "matched_sources": {"OMIM": ["Example disease (Autosomal dominant)"]},
        }
        summary = summarize_level([hit], [], 0)
        self.assertEqual(summary["assessment_label"], "elevated_genetic_evidence")
        self.assertEqual(summary["evidence_tier"], "tier_1_clinical_priority")

    def test_gwas_requires_genome_wide_significance_effect_and_publication(self):
        weak = evaluate_gwas_hit(
            {
                "risk_allele_match": True,
                "p_value": "0.01",
                "effect_size": "",
                "pubmed_id": "",
            }
        )
        self.assertFalse(weak["eligible"])

    def test_one_valid_gwas_locus_never_becomes_high(self):
        hit = {
            "risk_allele_match": True,
            "p_value": "1e-12",
            "effect_size": "1.12",
            "pubmed_id": "12345678",
            "initial_sample_size": "10,000 European ancestry participants",
        }
        summary = summarize_level([], [hit], 0)
        self.assertEqual(summary["assessment_label"], "supportive_gene_level_evidence_only")

    def test_many_gwas_loci_without_validated_prs_stay_supportive(self):
        hits = [
            {
                "rsid": f"rs{index}",
                "risk_allele_match": True,
                "p_value": "1e-12",
                "effect_size": "1.12",
                "pubmed_id": str(10000000 + index),
                "initial_sample_size": "10,000 participants",
            }
            for index in range(5)
        ]
        summary = summarize_level([], hits, 0)
        self.assertEqual(summary["assessment_label"], "supportive_gene_level_evidence_only")

    def test_pathogenic_for_another_condition_does_not_escalate(self):
        result = evaluate_direct_hit(
            {
                "clinvar_significance": "Pathogenic",
                "clinvar_review_status": "reviewed_by_expert_panel",
                "genotype": "0/1",
                "condition_concordant": False,
                "matched_sources": {"OMIM": ["Report trait (Autosomal dominant)"]},
            }
        )
        self.assertNotEqual(result["decision"], "high_confidence_direct_evidence")

    def test_called_alt_alleles_uses_genotype_not_presence_of_alt_column(self):
        self.assertEqual(called_alt_alleles("A", "C,G", "0/2"), {"G"})
        self.assertEqual(called_alt_alleles("A", "C,G", "0/0"), set())


if __name__ == "__main__":
    unittest.main()
