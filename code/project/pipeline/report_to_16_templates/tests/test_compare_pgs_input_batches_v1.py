import sys
import unittest
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from compare_pgs_input_batches_v1 import compare_sections


class PGSInputComparisonTests(unittest.TestCase):
    def section(self, genotype=("A","G"), qualified=True, identifier="1:100:A:G"):
        return {"sample_id":"RESEARCH_TEST","genome_build":"GRCh38","calls":[{
            "variant_id":identifier,"reference_allele":"A","alternate_allele":"G",
            "genotype_alleles":list(genotype),"qc_pass":qualified}]}

    def test_allele_order_irrelevant_and_dosage_change_flagged(self):
        old=self.section()
        self.assertTrue(compare_sections(old,self.section(("G","A")))["both_qualified_genotype_agreement"])
        self.assertEqual(compare_sections(old,self.section(("G","G")))["both_qualified_genotype_discordant_count"],1)

    def test_newly_qualified_and_no_longer_qualified_are_separate(self):
        low=self.section(qualified=False)
        self.assertEqual(compare_sections(low,self.section())["newly_qualified_calls"],1)
        self.assertEqual(compare_sections(self.section(),low)["no_longer_qualified_calls"],1)
        self.assertEqual(compare_sections(low,self.section())["both_qualified_calls"],0)

    def test_identity_allele_pair_and_duplicate_call_fail_closed(self):
        old=self.section()
        changed=self.section();changed["sample_id"]="RESEARCH_OTHER"
        with self.assertRaises(ValueError):compare_sections(old,changed)
        changed=self.section();changed["calls"][0]["reference_allele"]="G"
        with self.assertRaises(ValueError):compare_sections(old,changed)
        changed=self.section();changed["calls"].append(changed["calls"][0])
        with self.assertRaises(ValueError):compare_sections(old,changed)
