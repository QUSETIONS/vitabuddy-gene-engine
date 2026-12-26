import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from build_monogenic_disease_panels_v1 import select_variant, reviewed_scopes


class ExactMonogenicPanelTests(unittest.TestCase):
    scope = [{"gene": "CFTR", "condition_id": "cystic_fibrosis", "condition_aliases": ["MONDO:0009061", "OMIM:219700"],
              "inheritance": "AR", "gene_validity": "Definitive", "disease_curie": "MONDO:0009061", "source_assertions": []}]

    def line(self, **extra):
        info = {"GENEINFO": "CFTR:1080", "CLNSIG": "Pathogenic", "CLNREVSTAT": "criteria_provided,_multiple_submitters,_no_conflicts",
                "CLNDISDB": "MONDO:MONDO:0009061,OMIM:219700", "CLNDN": "Cystic_fibrosis", "ORIGIN": "1"}
        info.update(extra)
        return "7\t100\t123\tA\tG\t.\t.\t"+";".join(k+"="+v for k,v in info.items())

    def test_exact_disease_and_gene_with_nonconflicting_pathogenic_germline_record(self):
        variants, reason = select_variant(self.line(), self.scope)
        self.assertEqual(reason, "selected")
        self.assertEqual(variants[0]["variant_id"], "7:100:A:G")
        self.assertEqual(variants[0]["review_stars"], 2)

    def test_other_condition_modifier_gene_and_multi_condition_never_promoted(self):
        for extra in ({"GENEINFO": "CEACAM3:1084"}, {"CLNDISDB": "OMIM:219701"},
                      {"CLNDISDB": "OMIM:219700|OMIM:219701"}, {"CLNDN": "Cystic_fibrosis|not_provided"}):
            self.assertFalse(select_variant(self.line(**extra), self.scope)[0])

    def test_VUS_conflicts_low_review_somatic_and_haplotype_only_fail_closed(self):
        for extra in ({"CLNSIG": "Uncertain_significance"}, {"CLNSIGCONF": "Benign(1)"},
                      {"CLNREVSTAT": "criteria_provided,_single_submitter"}, {"ORIGIN": "2"},
                      {"ORIGIN": "3"}, {"CLNSIGINCL": "123:Pathogenic"}):
            self.assertFalse(select_variant(self.line(**extra), self.scope)[0])

    def test_indel_multiallelic_and_sex_chromosome_are_outside_declared_scope(self):
        for line in (self.line().replace("\tA\tG\t", "\tA\tAG\t"),
                     self.line().replace("\tA\tG\t", "\tA\tG,C\t"), self.line().replace("7\t100", "X\t100")):
            self.assertFalse(select_variant(line, self.scope)[0])
