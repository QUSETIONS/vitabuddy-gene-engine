"""Synthetic logic checks only; not personal or clinical validation."""
import copy
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from non_pgs_rule_engine_v1 import (interpret_genotype_rule, interpret_monogenic_rule,
    interpret_cpic_gene_results,translate_verified_diplotype)


class RuleEngineTests(unittest.TestCase):
    def setUp(self):
        self.call={"variant_id":"1:100:A:G","genome_build":"GRCh38","alleles":["A","G"],
            "depth":20,"gq":40,"filter":"PASS","qc_pass":True}
        self.trait={"kind":"genotype_table","coordinate_verified":True,"semantic":"trait","rule_id":"synthetic",
            "variant_id":self.call["variant_id"],"alleles":["A","G"],"genotype_labels":{"A/A":"type A","A/G":"type B","G/G":"type B"}}
        self.allele={"variant_id":self.call["variant_id"],"alleles":["A","G"],"pathogenic_allele":"G",
            "condition_id":"synthetic","gene":"GENE","gene_validity":"Definitive","inheritance":"AR",
            "classification":"Pathogenic","review_stars":2,"conflicting":False}
        self.mono={"kind":"monogenic_variant_panel","panel_reviewed":True,"condition_id":"synthetic","variants":[self.allele]}
        self.pgx={"kind":"cpic_gene_result","drug_id":"test","guideline_id":1,"required_genes":["GENE"]}
        self.gene={"gene":"GENE","lookup_value":"normal","validated":True,"qc_pass":True,"source_sha256":"a"*64}
        self.rec={"id":1,"drugid":"test","guidelineid":1,"lookupkey":{"GENE":"normal"},"population":"general"}

    def test_trait_is_category_not_risk_or_score(self):
        r=interpret_genotype_rule(self.trait,[self.call]);self.assertEqual(r["interpretation"],"type B")
        self.assertIsNone(r["score"]);self.assertIsNone(r["risk"]);self.assertFalse(r["allow_user_delivery"])

    def test_trait_no_missing_reference_defaults(self):
        self.assertEqual(interpret_genotype_rule(self.trait,[])["status"],"input_unavailable")

    def test_trait_duplicates_fail_closed(self):
        self.assertEqual(interpret_genotype_rule(self.trait,[self.call,self.call])["status"],"input_unavailable")

    def test_trait_QC_build_wrong_alleles_and_nan(self):
        for changes in ({"gq":19},{"depth":9},{"filter":"."},{"gq":float("nan")},{"depth":True},{"genome_build":"GRCh37"},{"alleles":["C","T"]},{"qc_pass":False}):
            self.assertEqual(interpret_genotype_rule(self.trait,[{**self.call,**changes}])["status"],"input_unavailable")

    def test_trait_cannot_be_drug_or_disease_rule(self):
        for semantic in ("disease_risk","drug_response"):
            with self.assertRaises(ValueError):interpret_genotype_rule({**self.trait,"semantic":semantic},[self.call])

    def test_trait_requires_coordinate_verification(self):
        with self.assertRaises(ValueError):interpret_genotype_rule({**self.trait,"coordinate_verified":False},[self.call])

    def test_recessive_single_is_not_disease(self):
        r=interpret_monogenic_rule(self.mono,[self.call]);self.assertEqual(r["finding"],"single_recessive_allele_detected")
        self.assertFalse(r["excludes_disease"]);self.assertIsNone(r["risk"])

    def test_recessive_homozygous_is_finding_not_diagnosis(self):
        r=interpret_monogenic_rule(self.mono,[{**self.call,"alleles":["G","G"]}])
        self.assertEqual(r["finding"],"inheritance_compatible_genotype_detected");self.assertTrue(r["clinical_confirmation_required"])

    def test_AD_heterozygous(self):
        self.allele["inheritance"]="AD"
        self.assertEqual(interpret_monogenic_rule(self.mono,[self.call])["finding"],"inheritance_compatible_genotype_detected")

    def test_no_detected_allele_not_low_risk(self):
        r=interpret_monogenic_rule(self.mono,[{**self.call,"alleles":["A","A"]}])
        self.assertIn("not_disease_exclusion",r["reason"]);self.assertIsNone(r["level"])

    def test_missing_calls_not_negative(self):
        self.assertEqual(interpret_monogenic_rule(self.mono,[])["status"],"input_unavailable")

    def test_condition_VUS_conflict_review_and_unsupported_inheritance(self):
        for changes in ({"condition_id":"other"},{"classification":"Uncertain_significance"},{"conflicting":True},{"review_stars":1},{"review_stars":True},{"inheritance":"XL"},{"gene_validity":"Limited"}):
            rule=copy.deepcopy(self.mono);rule["variants"][0].update(changes)
            with self.assertRaises(ValueError):interpret_monogenic_rule(rule,[self.call])

    def test_two_AR_alleles_need_same_gene_and_phase(self):
        second=copy.deepcopy(self.allele);second["variant_id"]="1:200:A:G";self.mono["variants"].append(second)
        other={**self.call,"variant_id":second["variant_id"]}
        self.assertEqual(interpret_monogenic_rule(self.mono,[self.call,other])["finding"],"multiple_recessive_alleles_phase_unresolved")
        a={**self.call,"phase_set":"P","pathogenic_haplotype":0};b={**other,"phase_set":"P","pathogenic_haplotype":1}
        self.assertEqual(interpret_monogenic_rule(self.mono,[a,b])["finding"],"inheritance_compatible_genotype_detected")
        b["phase_set"]="other"
        self.assertEqual(interpret_monogenic_rule(self.mono,[a,b])["finding"],"multiple_recessive_alleles_phase_unresolved")

    def test_pgx_exact_matching_no_doses(self):
        r=interpret_cpic_gene_results(self.pgx,[self.gene],[self.rec]);self.assertEqual(r["source_recommendation_ids"],[1])
        self.assertFalse(r["clinical_dose_generated"]);self.assertFalse(r["user_drug_recommendation_generated"])

    def test_pgx_missing_or_duplicate_gene_results(self):
        for rows in ([],[self.gene,self.gene],[{**self.gene,"validated":False}],[{**self.gene,"source_sha256":""}]):
            self.assertEqual(interpret_cpic_gene_results(self.pgx,rows,[self.rec])["status"],"input_unavailable")

    def test_pgx_no_cross_drug_or_guideline_borrow(self):
        for changes in ({"drugid":"other"},{"guidelineid":2},{"lookupkey":{"GENE":"poor"}}):
            self.assertEqual(interpret_cpic_gene_results(self.pgx,[self.gene],[{**self.rec,**changes}])["status"],"not_computed")

    def test_pgx_context_not_arbitrarily_selected(self):
        r=interpret_cpic_gene_results(self.pgx,[self.gene],[self.rec,{**self.rec,"id":2,"population":"special"}])
        self.assertEqual(r["population_contexts"],["general","special"])

    def test_verified_diplotype_official_lookup(self):
        call={"gene":"GENE","diplotype":["*2","*1"],"validated":True,"qc_pass":True,"source_sha256":"a"*64}
        table=[{"genesymbol":"GENE","diplotype":"*1/*2","generesult":"Intermediate","lookupkey":{"GENE":"Intermediate"}}]
        self.assertEqual(translate_verified_diplotype(call,table)["lookup_value"],"Intermediate")
        call["diplotype"]=[]
        with self.assertRaises(ValueError):translate_verified_diplotype(call,table)


if __name__=="__main__":unittest.main()
