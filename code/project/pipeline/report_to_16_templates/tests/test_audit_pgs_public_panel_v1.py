import sys
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from audit_pgs_public_panel_v1 import population_map, panel_reference_header, require_observed_region, phased_allele_counts, exact_panel_match, overlapping_symbolic_record, target_result


class PublicPanelAuditTests(unittest.TestCase):
    def test_contig_prefix_alias_and_length_check(self):
        result=panel_reference_header("##contig=<ID=5,length=100>","chr5",100)
        self.assertEqual(result["panel_contig_name"],"5")
        self.assertTrue(result["contig_length_verified"])
        with self.assertRaises(ValueError):panel_reference_header("##contig=<ID=5,length=101>","chr5",100)
        with self.assertRaises(ValueError):panel_reference_header("##contig=<ID=5,length=100>","chr5",None)

    def test_empty_region_query_is_not_negative_variant_evidence(self):
        with self.assertRaises(ValueError):require_observed_region(0)
        require_observed_region(1)

    def test_missing_length_only_known_reference_permitted_and_not_marked_verified(self):
        uri="ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
        result=panel_reference_header("##contig=<ID=5>\n##reference="+uri,"chr5",100)
        self.assertFalse(result["contig_length_verified"])
        self.assertFalse(result["whole_panel_build_identity_verified"])
        with self.assertRaises(ValueError):panel_reference_header("##contig=<ID=5>","chr5",100)

    def test_ambiguous_contig_alias_rejected(self):
        with self.assertRaises(ValueError):panel_reference_header("##contig=<ID=5,length=100>\n##contig=<ID=chr5,length=100>","chr5",100)

    def record(self,alt="G",pos="100",info=".",fmt="GT",calls=("0|1","1|1","0|0")):
        return ["chr1",pos,"public_variant","A",alt,".",".",info,fmt,*calls]

    def test_population_map_and_duplicate_rejection(self):
        rows=population_map("sample pop super_pop gender\na CHB EAS female\nb GBR EUR male\n")
        self.assertEqual(rows["a"],("CHB","EAS"))
        with self.assertRaises(ValueError):population_map("sample pop super_pop\na CHB EAS\na CHS EAS")
        with self.assertRaises(ValueError):population_map("sample wrong columns\na CHB EAS")

    def test_exact_match_does_not_use_ID_or_overlapping_SV(self):
        self.assertTrue(exact_panel_match(self.record(),"1:100:A:G"))
        self.assertFalse(exact_panel_match(self.record(alt="<DEL>",pos="90",info="END=110"),"1:100:A:G"))
        self.assertFalse(exact_panel_match(self.record(alt="G,C"),"1:100:A:G"))
        self.assertFalse(exact_panel_match(self.record(),"1:100:G:A"))

    def test_overlapping_symbolic_SV_never_satisfies_a_SNP(self):
        fields=self.record(alt="<DEL>",pos="90",info="END=110")
        self.assertTrue(overlapping_symbolic_record(fields,"1:100:A:G"))
        result=target_result("1:100:A:G",[],1)
        self.assertEqual(result["status"],"no_exact_biallelic_target_record_do_not_infer_reference")
        self.assertFalse(result["personal_genotype_or_sample_deletion_inferred"])
        self.assertFalse(overlapping_symbolic_record(self.record(alt="<DEL>",info="END=bad"),"1:100:A:G"))

    def test_aggregate_phased_counts_select_population_not_all_samples(self):
        result=phased_allele_counts(self.record(),[0,2])
        self.assertEqual(result["called_alleles"],4)
        self.assertEqual(result["alternate_allele_count"],1)
        self.assertEqual(result["alternate_allele_frequency"],.25)
        self.assertNotIn("0|1",str(result))

    def test_missing_unphased_and_unsupported_calls_are_separate(self):
        result=phased_allele_counts(self.record(calls=(".|.","0/1","0|2")),[0,1,2])
        self.assertEqual(result["missing_samples"],1)
        self.assertEqual(result["unphased_diploid_samples"],1)
        self.assertEqual(result["unsupported_genotype_samples"],1)
        self.assertIsNone(result["alternate_allele_frequency"])

    def test_GT_field_position_and_absence(self):
        result=phased_allele_counts(self.record(fmt="DP:GT",calls=("20:0|1",)),[0])
        self.assertEqual(result["alternate_allele_count"],1)
        result=phased_allele_counts(self.record(fmt="DP",calls=("20",)),[0])
        self.assertTrue(result["GT_field_absent"])

    def test_duplicate_exact_records_not_resolved_by_picking_one(self):
        result=target_result("1:100:A:G",[{"phased_diploid_samples":3}]*2,0)
        self.assertEqual(result["status"],"duplicate_exact_panel_records_do_not_use")
        self.assertIsNone(result["aggregate_panel_calls"])

    def test_presence_is_not_imputation_accuracy_validation(self):
        result=target_result("1:100:A:G",[{"phased_diploid_samples":3}],0)
        self.assertEqual(result["status"],"exact_record_present_requires_imputation_validation")
        self.assertFalse(result["imputation_accuracy_established"])

    def test_multiallelic_target_not_mislabeled_as_absent_or_ready(self):
        result=target_result("1:100:A:G",[],0,same_position_records=1,multiallelic_matches=1)
        self.assertEqual(result["status"],"multiallelic_target_representation_requires_review_do_not_use")
        self.assertEqual(result["matching_allele_in_multiallelic_records"],1)
        self.assertFalse(result["imputation_accuracy_established"])


if __name__ == '__main__':unittest.main()
