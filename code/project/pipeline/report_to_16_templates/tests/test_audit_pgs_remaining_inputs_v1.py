import io
import sys
import unittest
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from audit_pgs_remaining_inputs_v1 import (
    reference_to_ALT, decode_packed_window, native_record_metadata, compare_native_calls, zero_run_summary,
    compare_primary_read_payloads, model_input_compatibility,
)


class RemainingPGSInputAuditTests(unittest.TestCase):
    def sam(self, flag=65, sequence="ACGN", quality="ABCD", name="private_read"):
        return "\t".join([name,str(flag),"chr1","100","60","4M","=","200","100",sequence,quality])

    def test_payload_comparison_restores_orientation_without_exporting_reads(self):
        result=compare_primary_read_payloads(self.sam(),self.sam(flag=81,sequence="NCGT",quality="DCBA"))
        self.assertEqual(result["shared_payload_mismatches"],0)
        self.assertNotIn("private_read",str(result))
        self.assertNotIn("ACGN",str(result))
        ambiguous=compare_primary_read_payloads(self.sam(sequence="RYKM"),self.sam(flag=81,sequence="KMRY",quality="DCBA"))
        self.assertEqual(ambiguous["shared_payload_mismatches"],0)

    def test_payload_comparison_tracks_loss_addition_and_changed_quality(self):
        result=compare_primary_read_payloads(self.sam(),self.sam(quality="ABCC"))
        self.assertEqual(result["shared_payload_mismatches"],1)
        result=compare_primary_read_payloads(self.sam(),self.sam(name="other_private_read"))
        self.assertEqual(result["reads_only_in_original"],1)
        self.assertEqual(result["reads_only_in_repaired"],1)

    def test_payload_duplicates_missing_quality_and_ambiguous_mate_rejected(self):
        for sam in (self.sam()+"\n"+self.sam(),self.sam(quality="*"),self.sam(flag=1)):
            with self.assertRaises(ValueError):compare_primary_read_payloads(sam,self.sam())

    def test_secondary_reads_not_counted_as_primary_payloads(self):
        result=compare_primary_read_payloads(self.sam()+"\n"+self.sam(flag=321),self.sam())
        self.assertEqual(result["original_primary_reads"],1)

    def method_input(self, qualified=True):
        spec={"condition_id":"research_condition","genome_build":"GRCh38",
              "source_provenance":{"source_pgs_id":"PGS000001","reference_sha256":"abc"},
              "loci":[{"variant_id":"1:100:A:G"},{"variant_id":"1:200:T:C"}]}
        section={"genome_build":"GRCh38","reference_sha256":"abc","calls":[
            {"variant_id":"1:100:A:G","qc_pass":True},
            {"variant_id":"1:200:T:C","qc_pass":qualified}]}
        return spec,section

    def test_complete_inputs_do_not_establish_source_method_or_clinical_risk(self):
        spec,section=self.method_input()
        source={"source_pgs_id":"PGS000001","cohort_input":"array_phased_imputed"}
        result=model_input_compatibility(spec,section,source)
        self.assertEqual(result["complete_input_status"],"complete_research_input")
        self.assertEqual(result["source_method_status"],"different_input_pipeline_requires_method_review")
        self.assertFalse(result["source_method_equivalence_established"])
        self.assertFalse(result["clinical_risk_ready"])

    def test_low_QC_and_missing_loci_remain_distinct_not_filled(self):
        spec,section=self.method_input(qualified=False)
        result=model_input_compatibility(spec,section)
        self.assertEqual(result["called_but_low_QC_loci"],1)
        self.assertEqual(result["missing_loci"],0)
        self.assertEqual(result["complete_input_status"],"incomplete_do_not_score")
        section["calls"].pop()
        result=model_input_compatibility(spec,section)
        self.assertEqual(result["missing_loci"],1)
        self.assertFalse(result["missing_loci_filled"])
        self.assertEqual(result["source_method_status"],"source_method_not_established")

    def test_method_bindings_duplicates_and_foreign_loci_rejected(self):
        spec,section=self.method_input()
        with self.assertRaises(ValueError):model_input_compatibility(spec,section,{"source_pgs_id":"wrong"})
        section["reference_sha256"]="wrong"
        with self.assertRaises(ValueError):model_input_compatibility(spec,section)
        section["reference_sha256"]="abc"
        section["calls"].append(section["calls"][0].copy())
        with self.assertRaises(ValueError):model_input_compatibility(spec,section)
        section["calls"][-1]["variant_id"]="1:300:A:G"
        with self.assertRaises(ValueError):model_input_compatibility(spec,section)
        spec["loci"]=[]
        with self.assertRaises(ValueError):model_input_compatibility(spec,section)

    def test_truthy_non_boolean_QC_is_not_accepted(self):
        spec,section=self.method_input()
        section["calls"][0]["qc_pass"]="false"
        with self.assertRaises(ValueError):model_input_compatibility(spec,section)

    def test_zero_run_stops_at_covered_neighbor(self):
        counts=zero_run_summary({98:3,99:0,100:0,101:0,102:4},100,98,102)
        self.assertEqual(counts["anchor_zero_run_bp"],3)
        self.assertFalse(counts["zero_run_reaches_window_edge"])
        self.assertEqual(counts["regional_positions_with_coverage"],2)

    def test_zero_run_reports_edge_and_does_not_infer_missing_depth(self):
        self.assertTrue(zero_run_summary({99:0,100:0,101:0},100,99,101)["zero_run_reaches_window_edge"])
        self.assertEqual(zero_run_summary({100:3},100,99,101)["anchor_zero_run_bp"],0)
        with self.assertRaises(ValueError):zero_run_summary({},100,99,101)
    def placement(self,flag=0,cigar="2S3M2D2M1I2M"):
        return ["chr6_TEST_alt",str(flag),"chr6","100","60",cigar,"*","0","0","*","*"]

    def test_forward_mapping_handles_clip_and_insertion(self):
        lengths={"chr6":1000,"chr6_TEST_alt":10}
        self.assertEqual(reference_to_ALT(self.placement(),101,lengths)["ALT_position"],4)
        self.assertEqual(reference_to_ALT(self.placement(),107,lengths)["ALT_position"],9)
        self.assertEqual(reference_to_ALT(self.placement(),103,lengths)["status"],"primary_position_in_ALT_alignment_gap")
        self.assertEqual(reference_to_ALT(self.placement(),90,lengths)["status"],"outside_ALT_alignment")

    def test_reverse_mapping_and_hard_clip_include_full_ALT_coordinate(self):
        lengths={"chr6":1000,"chr6_TEST_alt":10}
        self.assertEqual(reference_to_ALT(self.placement(flag=16),101,lengths)["ALT_position"],7)
        self.assertEqual(reference_to_ALT(self.placement(cigar="2H8M"),100,lengths)["ALT_position"],3)

    def test_invalid_placement_and_length_mismatch_rejected(self):
        for cigar in ("3MZ7M","0M10M","*"):
            with self.assertRaises(ValueError):reference_to_ALT(self.placement(cigar=cigar),100,{"chr6":1000,"chr6_TEST_alt":10})
        with self.assertRaises(ValueError):reference_to_ALT(self.placement(),100,{"chr6":1000,"chr6_TEST_alt":9})
        with self.assertRaises(ValueError):reference_to_ALT(self.placement(flag=4),100,{"chr6":1000,"chr6_TEST_alt":10})

    def test_packed_index_unaligned_offset_and_truncation(self):
        packed=io.BytesIO(bytes([0b00011011,0b11100100]))
        self.assertEqual(decode_packed_window(packed,1,6),"CGTTGC")
        with self.assertRaises(ValueError):decode_packed_window(packed,1,12)

    def native(self,alt="G",values="0/1:20:40",fmt="GT:DP:GQ"):
        return ["chr1","100",".","A",alt,".",".",".",fmt,values]

    def test_native_missing_GQ_never_inferred(self):
        target={"variant_id":"1:100:A:G"}
        row=native_record_metadata(self.native(alt=".",values="0/0:20",fmt="GT:DP"),target)
        self.assertEqual(row["genotype"],["A","A"])
        self.assertFalse(row["qc_pass"])
        self.assertFalse(row["quality_complete"])

    def test_native_foreign_alleles_and_missing_GT_are_not_hidden(self):
        target={"variant_id":"1:100:A:G"}
        self.assertTrue(native_record_metadata(self.native(alt="G,C",values="0/2:20:40"),target)["outside_model_alleles"])
        self.assertIsNone(native_record_metadata(self.native(values="./.:20:40"),target))
        self.assertIsNone(native_record_metadata(self.native(alt="<*>",values="0/1:20:40"),target))

    def test_comparison_separates_quality_disagreement_from_genotype_disagreement(self):
        old={"1:100:A:G":{"genotype_alleles":["G","A"],"qc_pass":True}}
        row=native_record_metadata(self.native(values="0/1:20:40"),{"variant_id":"1:100:A:G"})
        counts=compare_native_calls(old,{"1:100:A:G":row})
        self.assertEqual(counts["both_QC_pass"],1)
        self.assertEqual(counts["both_QC_pass_genotype_discordant"],0)
        row["genotype"]=["G","G"];row["qc_pass"]=False
        counts=compare_native_calls(old,{"1:100:A:G":row})
        self.assertEqual(counts["all_available_genotype_discordant"],1)
        self.assertEqual(counts.get("both_QC_pass",0),0)
        self.assertNotIn("genotype_alleles",str(counts))
