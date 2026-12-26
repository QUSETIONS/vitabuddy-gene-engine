import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from prepare_generic_research_bam_v2 import trim_variant_pair, coordinate_caller_record, target_index
from prepare_generic_research_bam_v2 import check_ALT_annotation, merged_calling_regions
from prepare_research_bam_input_v1 import evaluate_record


class GenericResearchBamTests(unittest.TestCase):
    def test_overlapping_windows_are_merged_without_losing_targets(self):
        targets = {("1", 100): {"reference": "A"}, ("1", 120): {"reference": "G"},
                   ("1", 300): {"reference": "A"}, ("2", 110): {"reference": "A"}}
        regions = merged_calling_regions(targets)
        self.assertEqual(regions, [("1", 79, 141), ("1", 279, 321), ("2", 89, 131)])
        for (chrom, pos) in targets:
            self.assertEqual(sum(c == chrom and start <= pos - 1 < end for c, start, end in regions), 1)
        self.assertEqual(len(targets), 4)

    def test_window_merge_keeps_indel_extent_and_boundary(self):
        regions = merged_calling_regions({("1", 1): {"reference": "ACG"}, ("1", 40): {"reference": "A"}})
        self.assertEqual(regions, [("1", 0, 61)])
        with self.assertRaises(ValueError):
            merged_calling_regions({}, True)

    def test_ALT_aware_preflight_warns_for_old_BAM_and_can_require_repaired_annotations(self):
        lengths = {"chr1":10000,"chr1_TEST_alt":1000}
        old = "@SQ\tSN:chr1\tLN:10000\n@SQ\tSN:chr1_TEST_alt\tLN:1000\n"
        self.assertEqual(check_ALT_annotation(old,lengths)["missing_ALT_annotation_count"],1)
        with self.assertRaises(ValueError):check_ALT_annotation(old,lengths,True)
        corrected = old.replace("SN:chr1_TEST_alt\tLN:1000", "SN:chr1_TEST_alt\tLN:1000\tAH:*")
        self.assertEqual(check_ALT_annotation(corrected,lengths,True)["BAM_marked_ALT_contig_count"],1)

    def test_common_suffix_prefix_padding_preserves_variant(self):
        self.assertEqual(trim_variant_pair(100, "CTTATGTTT", "CT"), (100, "CTTATGTT", "C"))
        self.assertEqual(trim_variant_pair(100, "AG", "AGG"), (100, "A", "AG"))
        self.assertEqual(trim_variant_pair(100, "ACG", "ATG"), (101, "C", "T"))

    def test_padded_reference_alt_gt_and_effect_direction_preserved(self):
        target = {"variant_id": "1:100:AG:A", "reference": "AG", "alternate": "A"}
        for gt, expected in (("0/0", ["AG", "AG"]), ("0/1", ["AG", "A"]), ("1/1", ["A", "A"])):
            fields = ["chr1", "100", ".", "AGT", "AT", ".", ".", ".", "GT:DP:GQ", gt+":30:60"]
            coordinated = coordinate_caller_record(fields, target, lambda *args: "AGT")
            call, reason = evaluate_record(coordinated, target)
            self.assertIsNone(reason)
            self.assertEqual(call["genotype_alleles"], expected)

    def test_swapped_wrong_reference_and_multiple_alts_rejected(self):
        target = {"variant_id": "1:100:AG:A", "reference": "AG", "alternate": "A"}
        fields = ["chr1", "100", ".", "AGT", "AT", ".", ".", ".", "GT:DP:GQ", "0/1:30:60"]
        with self.assertRaises(ValueError):
            coordinate_caller_record(fields, target, lambda *args: "AAA")
        for ref, alt in (("AT", "AGT"), ("AGT", "AT,AC"), ("AGT", "AC")):
            changed = list(fields)
            changed[3], changed[4] = ref, alt
            with self.assertRaises(ValueError):
                coordinate_caller_record(changed, target, lambda *args: ref)

    def test_model_coordinate_identity_and_duplicates_rejected(self):
        locus = {"variant_id": "1:100:A:G", "reference_allele": "A", "alternate_allele": "G"}
        self.assertEqual(len(target_index({"loci": [locus]})), 1)
        with self.assertRaises(ValueError):
            target_index({"loci": [locus, locus]})
        with self.assertRaises(ValueError):
            target_index({"loci": [{**locus, "reference_allele": "T"}]})
