from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path


MODULE_PATH = Path(__file__).resolve().parents[1] / "a100_runtime" / "generate_evidence_bounded_16.py"
SPEC = importlib.util.spec_from_file_location("a100_report_generator", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


class A100ReportGeneratorTests(unittest.TestCase):
    def test_template_normalization_assigns_ids_and_clears_demo_results(self) -> None:
        template = {
            "root": [{
                "name_cn": "脚趾长度",
                "name_en": "Toe Length",
                "level": "高风险",
                "analysis": "演示样本解释",
            }]
        }
        stats = MODULE.normalize_template_definition(template)
        item = template["root"][0]
        self.assertEqual(item["trait_id"], "research_toe_length")
        self.assertEqual(item["level"], "")
        self.assertEqual(item["analysis"], "")
        self.assertEqual(stats["assigned_item_ids"], 1)
        self.assertEqual(stats["cleared_prefilled_items"], 1)

    def test_recursive_item_collection(self) -> None:
        template = {"root": {"traits": [{"trait_id": "x", "name_en": "Example", "level": "", "analysis": ""}]}}
        self.assertEqual(len(MODULE.collect_items(template)), 1)

    def test_nested_item_inherits_parent_trait_identity_for_matching(self) -> None:
        template = {
            "root": {"traits": [{
                "trait_id": "alcohol_metabolism", "name_cn": "酒精代谢",
                "items": [{"index_id": "primary_degradation", "name_cn": "一级降解", "level": "", "analysis": ""}],
            }]}
        }
        entry = MODULE.collect_items(template)[0]
        identities = MODULE.identity_alternatives(entry["match_item"])
        self.assertTrue(any("alcohol_metabolism" in value for value in identities))
        self.assertTrue(any("primary_degradation" in value for value in identities))

    def test_pharmgkb_drug_name_is_part_of_evidence_identity(self) -> None:
        item = {"index_id": "clopidogrel", "name_en": "Clopidogrel"}
        variant = {
            "PharmGKB_Drugs": ["Clopidogrel"],
            "PharmGKB_Phenotypes": ["Drug response"],
            "Genotype": "0/1",
        }
        self.assertGreaterEqual(MODULE.pharmgkb_condition_concordance(item, variant), 0.72)
        result = MODULE.classify_region_burden_match(item, variant, "deterministic_lexical")
        self.assertEqual(result["decision"], "pharmgkb_drug_support")

    def test_parent_context_can_route_but_cannot_raise_child_level(self) -> None:
        item = {
            "index_id": "vitamin_b1", "name_cn": "B1",
            "_context_identities": ["b_vitamins | B族维生素"],
        }
        variant = {
            "OMIM_Phenotypes": "Vitamin B metabolism disorder",
            "Genotype": "0/1",
        }
        self.assertGreater(MODULE.concordance_score(item, variant), 0)
        result = MODULE.classify_region_burden_match(item, variant, "deterministic_lexical")
        self.assertEqual(result["decision"], "gene_or_annotation_support")

    def test_disease_acronym_expands_before_matching(self) -> None:
        item = {"trait_id": "dmd", "name_cn": "杜氏肌营养不良"}
        variant = {"OMIM_Phenotypes": "Duchenne muscular dystrophy"}
        self.assertGreaterEqual(MODULE.omim_condition_concordance(item, variant), 0.72)

    def test_legacy_disease_aliases_match_omim_names(self) -> None:
        huntington = {"trait_id": "huntingtons_disease"}
        huntington_variant = {"OMIM_Phenotypes": "Huntington disease, autosomal dominant"}
        self.assertGreaterEqual(MODULE.omim_condition_concordance(huntington, huntington_variant), 0.72)
        mcc2d = {"trait_id": "mcc2d"}
        mcc2d_variant = {"OMIM_Phenotypes": "3-Methylcrotonyl-CoA carboxylase 2 deficiency"}
        self.assertGreaterEqual(MODULE.omim_condition_concordance(mcc2d, mcc2d_variant), 0.72)

    def test_recessive_heterozygous_is_carrier_only(self) -> None:
        item = {"trait_id": "hearing_loss", "name_en": "hearing loss"}
        variant = {
            "ClinVar_Disease": "Autosomal_recessive_nonsyndromic_hearing_loss",
            "ClinVar_Significance": "Pathogenic",
            "ClinVar_ReviewStatus": "criteria_provided,_multiple_submitters,_no_conflicts",
            "Genotype": "0/1",
        }
        result = MODULE.classify_match(item, variant, "deterministic_lexical")
        self.assertEqual(result["decision"], "carrier_evidence")
        self.assertEqual(result["evidence_tier"], "tier_3_limited_support")

    def test_semantic_only_mapping_cannot_be_tier_one_without_strong_concordance(self) -> None:
        item = {"trait_id": "kidney_function", "name_en": "kidney function"}
        variant = {
            "ClinVar_Disease": "Renal_related_condition",
            "ClinVar_Significance": "Pathogenic",
            "ClinVar_ReviewStatus": "reviewed_by_expert_panel",
            "Genotype": "0/1",
        }
        result = MODULE.classify_match(item, variant, "llm_semantic")
        self.assertNotEqual(result["evidence_tier"], "tier_1_clinical_priority")

    def test_unsupported_item_has_explicit_evidence_status(self) -> None:
        item = {"trait_id": "x", "level": "old", "analysis": "old"}
        trace = MODULE.apply_item_result(item, [], 130)
        self.assertEqual(trace["evidence_status"], "no_qualified_evidence")
        self.assertEqual(trace["evidence_tier"], "tier_4_insufficient_evidence")
        self.assertEqual(item["level"], "")
        self.assertTrue(trace["reason"])
        self.assertEqual(set(item), {"trait_id", "level", "analysis"})

    def test_report_contract_only_allows_level_and_analysis_values_to_change(self) -> None:
        original = {"root": [{"trait_id": "x", "name_cn": "项目", "level": "", "analysis": ""}]}
        expected = MODULE.contract_snapshot(original)
        changed_values = {"root": [{"trait_id": "x", "name_cn": "项目", "level": "有限支持证据", "analysis": "证据"}]}
        self.assertEqual(MODULE.contract_snapshot(changed_values), expected)
        changed_structure = {"root": [{**changed_values["root"][0], "evidence_chain": {}}]}
        self.assertNotEqual(MODULE.contract_snapshot(changed_structure), expected)

    def test_short_trait_id_does_not_match_inside_unrelated_word(self) -> None:
        item = {"trait_id": "sma", "name_en": "spinal muscular atrophy"}
        variant = {"ClinVar_Disease": "Primary_erythromelalgia"}
        self.assertLess(MODULE.concordance_score(item, variant), 0.72)

    def test_deafness_and_hearing_loss_are_concordant(self) -> None:
        item = {"trait_id": "congenital_deafness"}
        variant = {"ClinVar_Disease": "Autosomal_recessive_nonsyndromic_hearing_loss_21"}
        self.assertGreaterEqual(MODULE.concordance_score(item, variant), 0.45)

    def test_similar_spelling_is_not_condition_concordance(self) -> None:
        item = {"trait_id": "achoo_syndrome"}
        variant = {"ClinVar_Disease": "Acrocallosal_syndrome"}
        self.assertEqual(MODULE.concordance_score(item, variant), 0)

    def test_outcome_evidence_does_not_prove_exposure_interaction(self) -> None:
        item = {"trait_id": "noise_hearing_loss"}
        variant = {
            "ClinVar_Disease": "Autosomal_recessive_hearing_loss",
            "ClinVar_Significance": "Pathogenic",
            "ClinVar_ReviewStatus": "reviewed_by_expert_panel",
            "Genotype": "0/1",
        }
        result = MODULE.classify_match(item, variant, "llm_semantic")
        self.assertEqual(result["evidence_score"], 0)

    def test_complement_c9_does_not_fill_complement_c4(self) -> None:
        item = {"name_cn": "补体 C4"}
        variant = {
            "GeneSymbol": "C9",
            "ClinVar_Disease": "Complement_component_9_deficiency",
            "ClinVar_Significance": "Pathogenic",
            "ClinVar_ReviewStatus": "reviewed_by_expert_panel",
            "Genotype": "0/1",
        }
        result = MODULE.classify_match(item, variant, "llm_semantic")
        self.assertEqual(result["evidence_score"], 0)

    def test_different_cancer_sites_are_not_concordant(self) -> None:
        item = {"trait_id": "nasopharyngeal_cancer"}
        variant = {"ClinVar_Disease": "Ovarian_cancer"}
        self.assertEqual(MODULE.concordance_score(item, variant), 0)

    def test_semantic_candidate_requires_clinvar_review_evidence(self) -> None:
        item = {"trait_id": "breast_cancer"}
        variant = {
            "ClinVar_Disease": "Malignant_tumor_of_breast",
            "ClinVar_Significance": "Likely_pathogenic",
            "ClinVar_ReviewStatus": "no_assertion_criteria_provided",
            "Genotype": "0/1",
        }
        result = MODULE.classify_match(item, variant, "llm_semantic")
        self.assertEqual(result["evidence_score"], 0)

    def test_generic_inheritance_words_do_not_match_unrelated_disease(self) -> None:
        item = {"trait_id": "autosomal_dominant_spastic_ataxia", "name_en": "autosomal dominant spastic ataxia"}
        variant = {
            "ClinVar_Disease": "Autosomal_dominant_PRRT2-related_disorders|Infantile_epilepsy",
            "ClinVar_Significance": "Pathogenic",
            "ClinVar_ReviewStatus": "criteria_provided,_multiple_submitters,_no_conflicts",
            "OMIM_Phenotypes": "Episodic kinesigenic dyskinesia, Autosomal dominant",
            "Genotype": "0/1",
        }
        result = MODULE.classify_match(item, variant, "deterministic_lexical")
        self.assertEqual(result["evidence_score"], 0)

    def test_ctd_term_cannot_replace_clinvar_condition_concordance(self) -> None:
        item = {"trait_id": "leukemia", "name_en": "leukemia"}
        variant = {
            "ClinVar_Disease": "KMT2C-related_neurodevelopmental_disorder",
            "CTD_DiseaseNames": ["Leukemia"],
            "ClinVar_Significance": "Pathogenic",
            "ClinVar_ReviewStatus": "criteria_provided,_multiple_submitters,_no_conflicts",
            "OMIM_Phenotypes": "Neurodevelopmental disorder, Autosomal dominant",
            "Genotype": "0/1",
        }
        result = MODULE.classify_match(item, variant, "deterministic_lexical")
        self.assertEqual(result["evidence_score"], 0)

    def test_common_pathogenic_label_is_not_high_priority(self) -> None:
        item = {"trait_id": "example_disease", "name_en": "example disease"}
        variant = {
            "ClinVar_Disease": "example_disease",
            "ClinVar_Significance": "Pathogenic",
            "ClinVar_ReviewStatus": "criteria_provided,_multiple_submitters,_no_conflicts",
            "OMIM_Phenotypes": "Example disease, Autosomal dominant",
            "Genotype": "0/1",
            "AF_eas": 0.2,
        }
        result = MODULE.classify_match(item, variant, "deterministic_lexical")
        self.assertEqual(result["evidence_score"], 0)

    def test_quality_gate_rejects_invalid_tier_one_even_if_output_is_tampered(self) -> None:
        template = {"root": [{"trait_id": "example_disease", "level": "临床优先证据（需确认）", "analysis": "证据"}]}
        key = MODULE.collect_items(template)[0]["key"]
        traces = {
            key: {
                "evidence_tier": "tier_1_clinical_priority",
                "variants": [{
                    "variant_id": "rs1",
                    "evaluation": {
                        "decision": "clinical_priority_evidence",
                        "alt_dosage": 0,
                        "clinvar_condition_concordance_score": 0.2,
                        "population_af_used": 0.2,
                        "significance_class": MODULE.BENIGN,
                        "clinvar_review_strength": 0,
                        "inheritance": "autosomal_recessive",
                    },
                }],
            },
        }
        errors = MODULE.audit_output(template, {"rs1"}, traces, MODULE.contract_snapshot(template))
        self.assertTrue(any("alternate_allele_not_called" in error for error in errors))
        self.assertTrue(any("clinvar_condition_not_directly_concordant" in error for error in errors))
        self.assertTrue(any("population_frequency_too_high" in error for error in errors))
        self.assertTrue(any("non_actionable_clinvar_significance" in error for error in errors))
        self.assertTrue(any("clinvar_review_strength_insufficient" in error for error in errors))
        self.assertTrue(any("single_recessive_allele_cannot_be_tier_1" in error for error in errors))

    def test_gwas_support_requires_called_risk_allele_and_genome_wide_p_value(self) -> None:
        item = {"trait_id": "body_mass_index", "name_en": "body mass index"}
        variant = {
            "REF": "A", "ALT": "G", "Genotype": "0/1",
            "GWAS_Traits": ["Body mass index"],
            "GWAS_Associations": [{
                "GWAS_Trait": "Body mass index",
                "GWAS_RiskAllele": "rs123-G",
                "GWAS_PValue": 1e-12,
                "GWAS_EffectSize": 1.08,
            }],
        }
        result = MODULE.classify_match(item, variant, "deterministic_lexical")
        self.assertEqual(result["decision"], "gwas_risk_allele_support")
        self.assertEqual(result["evidence_tier"], "tier_3_limited_support")

        variant["GWAS_Associations"][0]["GWAS_RiskAllele"] = "rs123-T"
        result = MODULE.classify_match(item, variant, "deterministic_lexical")
        self.assertEqual(result["evidence_score"], 0)

    def test_region_burden_policy_calls_two_omim_region_variants_high(self) -> None:
        item = {"trait_id": "example_disease", "level": "", "analysis": ""}
        cards = []
        for index in (1, 2):
            cards.append({
                "variant_id": f"rs{index}", "gene": "GENE1", "genotype": "0/1",
                "evaluation": {
                    "decision": "omim_region_variant", "alt_dosage": 1,
                    "qualified_gwas_associations": [],
                },
            })
        trace = MODULE.apply_region_burden_result(item, cards, 100, "risk")
        self.assertEqual(item["level"], "高风险提示")
        self.assertEqual(trace["evidence_tier"], "region_high")
        self.assertEqual(trace["omim_region_variant_count"], 2)

    def test_region_burden_policy_outputs_insufficient_instead_of_blank(self) -> None:
        item = {"trait_id": "example_disease", "level": "", "analysis": ""}
        trace = MODULE.apply_region_burden_result(item, [], 100, "risk")
        self.assertEqual(item["level"], "证据不足")
        self.assertTrue(item["analysis"])
        self.assertEqual(trace["evidence_tier"], "region_insufficient")

    def test_ancestry_is_explicitly_not_computed_without_reference_panel(self) -> None:
        item = {"index_id": "chb", "level": "", "analysis": ""}
        trace = MODULE.apply_region_burden_result(item, [], 100, "risk", "ancestry")
        self.assertEqual(item["level"], "未计算")
        self.assertIn("祖源参考人群", item["analysis"])
        self.assertEqual(trace["evidence_tier"], "source_unavailable")

    def test_two_direct_pharmgkb_variants_produce_high_attention(self) -> None:
        item = {"index_id": "clopidogrel", "level": "", "analysis": ""}
        cards = [
            {
                "variant_id": f"rs{index}", "genotype": "0/1",
                "evaluation": {
                    "decision": "pharmgkb_drug_support", "alt_dosage": 1,
                    "qualified_gwas_associations": [],
                },
            }
            for index in (1, 2)
        ]
        trace = MODULE.apply_region_burden_result(item, cards, 100, "risk", "pharmacogenomic")
        self.assertEqual(item["level"], "高风险提示")
        self.assertEqual(trace["pharmgkb_match_count"], 2)

    def test_targeted_bam_panel_resolves_alt_only_report_gap(self) -> None:
        item = {"trait_id": "example", "level": "证据不足", "analysis": "旧"}
        trace = MODULE.apply_region_burden_result(item, [], 100, "risk", "multisource")
        panel = {
            "status": "risk_allele_carried",
            "callable_association_count": 1,
            "risk_allele_match_count": 1,
            "evidence": [{
                "variant_id": "rs1", "chrom": "chr1", "pos": 10,
                "ref": "A", "alt": ".", "genotype": "0/0", "depth": 20,
                "risk_allele": "A", "risk_allele_dosage": 2, "callable": True,
                "p_value": 1e-9, "gwas_trait": "Example", "pubmed_id": "1",
            }],
        }
        resolved = MODULE.apply_targeted_gwas_panel_result(item, trace, panel, "risk")
        self.assertEqual(item["level"], "中等遗传信号")
        self.assertEqual(resolved["targeted_panel_status"], "risk_allele_carried")
        self.assertEqual(resolved["variants"][0]["evaluation"]["mapping_method"], "targeted_bam_genotype")

    def test_region_burden_does_not_match_on_generic_susceptibility_word(self) -> None:
        item = {"trait_id": "tb_susceptibility", "name_en": "tuberculosis susceptibility"}
        unrelated = {"OMIM_Phenotypes": "Malaria susceptibility, autosomal dominant"}
        related = {"OMIM_Phenotypes": "Susceptibility to tuberculosis"}
        self.assertLess(MODULE.omim_condition_concordance(item, unrelated), 0.72)
        self.assertGreaterEqual(MODULE.omim_condition_concordance(item, related), 0.72)

    def test_region_burden_cancer_site_requires_cancer_context(self) -> None:
        item = {"trait_id": "thyroid_cancer", "name_en": "thyroid cancer"}
        unrelated = {"OMIM_Phenotypes": "Congenital hypothyroidism"}
        related = {"OMIM_Phenotypes": "Familial thyroid carcinoma"}
        self.assertLess(MODULE.omim_condition_concordance(item, unrelated), 0.72)
        self.assertGreaterEqual(MODULE.omim_condition_concordance(item, related), 0.72)


if __name__ == "__main__":
    unittest.main()
