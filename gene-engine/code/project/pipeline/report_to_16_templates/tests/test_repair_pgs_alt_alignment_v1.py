import tempfile
import unittest
import sys
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from repair_pgs_alt_alignment_v1 import (
    read_fai, selection_regions, restoration_record_metadata, validate_restoration_counts,
)


class ALTAlignmentRepairTests(unittest.TestCase):
    def test_restoration_safety_accepts_complete_unflagged_reads(self):
        fields=["private", "99", "chr1", "1", "60", "10M", "=", "1", "0", "A"*10, "I"*10]
        counts=restoration_record_metadata(fields)
        self.assertEqual(validate_restoration_counts(counts)["selected_primary_records"],1)
        self.assertNotIn("private",str(counts))
        self.assertNotIn("sequence", counts)

    def test_restoration_rejects_flags_that_FASTQ_would_erase(self):
        for flag in (99|0x400,99|0x200):
            fields=["private",str(flag),"chr1","1","60","10M","=","1","0","A"*10,"I"*10]
            with self.assertRaises(ValueError):validate_restoration_counts(restoration_record_metadata(fields))

    def test_restoration_rejects_unrecoverable_clipping_or_missing_data(self):
        for cigar,sequence,quality in (("2H8M","A"*8,"I"*8),("10M","*","*"),("10M","A"*10,"*")):
            fields=["private","99","chr1","1","60",cigar,"=","1","0",sequence,quality]
            with self.assertRaises(ValueError):validate_restoration_counts(restoration_record_metadata(fields))
        with self.assertRaises(ValueError):validate_restoration_counts({})

    def test_all_ALT_regions_selected_and_primary_target_flanks_merged(self):
        lengths={"chr1":10000,"chr2":5000,"chr1_TEST_alt":1000,"chrUn_TEST":1000}
        specs=[{"loci":[{"variant_id":"1:100:A:G"},{"variant_id":"1:600:C:T"},{"variant_id":"2:4900:A:AT"}]}]
        result=selection_regions(lengths,specs,padding=500)
        self.assertEqual(result,[("chr1",0,1101),("chr2",4399,5000),("chr1_TEST_alt",0,1000)])
        self.assertNotIn(("chrUn_TEST",0,1000),result)

    def test_missing_ALT_outside_coordinate_and_insufficient_flanks_fail(self):
        spec=[{"loci":[{"variant_id":"1:100:A:G"}]}]
        with self.assertRaises(ValueError):selection_regions({"chr1":1000},spec)
        with self.assertRaises(ValueError):selection_regions({"chr1":50,"chr1_T_alt":100},spec)
        with self.assertRaises(ValueError):selection_regions({"chr1":1000,"chr1_T_alt":100},spec,padding=100)

    def test_reference_index_preserves_order_and_rejects_duplicate_or_bad_length(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/"ref.fai"
            p.write_text("chr2\t2000\t0\t60\t61\nchr1\t1000\t0\t60\t61\nchr1_TEST_alt\t100\t0\t60\t61\n")
            self.assertEqual(list(read_fai(p)),["chr2","chr1","chr1_TEST_alt"])
            p.write_text("chr1\t100\nchr1\t100\n")
            with self.assertRaises(ValueError):read_fai(p)
            p.write_text("chr1\t0\n")
            with self.assertRaises(ValueError):read_fai(p)
