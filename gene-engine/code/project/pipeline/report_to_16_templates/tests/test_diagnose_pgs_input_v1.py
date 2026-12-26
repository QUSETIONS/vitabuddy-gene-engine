import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from diagnose_pgs_input_v1 import anchor_observation, summarize_observations, classify_failure, reference_context_hint


class PGSInputDiagnosisTests(unittest.TestCase):
    def context(self, status="primary_position_in_ALT_alignment_gap"):
        return {"reference_sha256":"bound", "model_locus_ALT_context":[{
            "variant_id":"6:100:T:C", "ALT_placements":[{"ALT":"chr6_TEST_alt","status":status}]}]}

    def test_reference_gap_hint_is_not_a_sample_deletion_assertion(self):
        hint=reference_context_hint(self.context(),"6:100:T:C","bound")
        self.assertEqual(hint["hint"],"no_direct_ALT_base_correspondence")
        self.assertTrue(hint["not_sample_deletion_evidence"])

    def test_mapped_ALT_and_absent_ALT_have_distinct_hints(self):
        hint=reference_context_hint(self.context("mapped"),"6:100:T:C","bound")
        self.assertEqual(hint["hint"],"direct_ALT_correspondence_present_requires_coordinate_and_allele_review")
        hint=reference_context_hint(self.context(),"5:100:A:G","bound")
        self.assertEqual(hint["hint"],"no_overlapping_ALT_alignment_in_audited_asset")

    def test_reference_context_hash_mismatch_is_rejected(self):
        with self.assertRaises(ValueError):reference_context_hint(self.context(),"6:100:T:C","different")

    def fields(self, cigar="10M", start=100, qualities="I"*10, flag=0, mapq=60, extras=()):
        return ["PRIVATE_READ",str(flag),"chr1",str(start),str(mapq),cigar,"*","0","0","A"*len(qualities),qualities,*extras]

    def test_matches_soft_clips_insertions_reverse_reads_and_missing_qualities(self):
        observed = anchor_observation(self.fields("2S3M2I5M", qualities="!!III!!IIIII", flag=16), 103)
        self.assertEqual(observed["category"], "aligned_base")
        self.assertEqual(observed["baseq"], 40)
        self.assertNotIn("PRIVATE_READ",str(observed))
        self.assertEqual(anchor_observation(self.fields(qualities="*"),100)["baseq"], None)
        self.assertEqual(anchor_observation(self.fields(),99)["category"],"outside_aligned_reference_span")

    def test_deletions_reference_skips_hard_clips_and_bad_CIGAR(self):
        self.assertEqual(anchor_observation(self.fields("3M2D5M"),103)["category"],"deletion_gap")
        self.assertEqual(anchor_observation(self.fields("3M2N5M"),104)["category"],"reference_skip")
        self.assertEqual(anchor_observation(self.fields("2H10M"),100)["baseq"],40)
        with self.assertRaises(ValueError):
            anchor_observation(self.fields("2Z10M"),100)

    def test_quality_axes_flags_and_alternative_tags_are_counted_separately(self):
        observed = [anchor_observation(self.fields(mapq=0,extras=("XA:Z:PRIVATE",)),100),
                    anchor_observation(self.fields(qualities="!"*10),100),
                    anchor_observation(self.fields(flag=0x400),100),
                    anchor_observation(self.fields(),100)]
        counts = summarize_observations(observed)
        self.assertEqual(counts["usable_base_alignments_BQ0_MQ0"],3)
        self.assertEqual(counts["pass_MQ20_BQ20"],1)
        self.assertEqual(counts["mapq_zero"],1)
        self.assertEqual(counts["alternative_alignment_tag"],1)
        self.assertEqual(counts["base_alignments_excluded_by_default_flags"],1)
        self.assertNotIn("PRIVATE",str(counts))

    def test_uncovered_low_MAPQ_low_BQ_and_nonjoint_coverage_differ(self):
        self.assertEqual(classify_failure({},None),"no_anchor_base_alignment")
        self.assertEqual(classify_failure({"deletion_gap":1},None),"no_anchor_base_with_CIGAR_gap_records")
        self.assertEqual(classify_failure({"aligned_base":1},None),"all_anchor_base_alignments_excluded_by_flags")
        self.assertEqual(classify_failure({"usable_base_alignments_BQ0_MQ0":10},None),"no_MQ20_anchor_base")
        self.assertEqual(classify_failure({"usable_base_alignments_BQ0_MQ0":10,"pass_MQ20_only":10},None),"no_BQ20_anchor_base")
        self.assertEqual(classify_failure({"usable_base_alignments_BQ0_MQ0":10,"pass_MQ20_only":5,"pass_BQ20_only":5},None),"MQ_BQ_pass_on_different_records_no_joint_pass")

    def test_low_DP_GQ_call_and_missing_caller_have_distinct_reasons(self):
        counts = {"usable_base_alignments_BQ0_MQ0":20,"pass_MQ20_BQ20":20}
        self.assertEqual(classify_failure(counts,None),"caller_missing_despite_joint_quality_coverage")
        for dp,gq,expected in ((9,10,"low_DP_and_GQ"),(9,60,"low_DP"),(30,10,"low_GQ")):
            self.assertEqual(classify_failure(counts,{"depth":dp,"gq":gq}),expected)
