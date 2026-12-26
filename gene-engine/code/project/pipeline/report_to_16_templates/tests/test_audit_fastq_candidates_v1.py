import gzip
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from audit_fastq_candidates_v1 import fastq_as_sam
from audit_pgs_remaining_inputs_v1 import compare_primary_read_payloads


class RawCandidatePayloadTests(unittest.TestCase):
    def paths(self,root,left,right):
        paths=[root/"one.gz",root/"two.gz"]
        for p,text in zip(paths,(left,right)):
            with gzip.open(p,"wt") as f:f.write(text)
        return paths

    def test_original_sequence_and_quality_bound_with_mate_normalization(self):
        with tempfile.TemporaryDirectory() as d:
            a,b=self.paths(Path(d),"@PRIVATE/1\nACGT\n+\nABCD\n","@PRIVATE/2\nTGCA\n+\nIIII\n")
            sam,names=fastq_as_sam(a,b)
            self.assertEqual(len(names),1)
            self.assertEqual(compare_primary_read_payloads(sam,sam)["shared_read_identities"],2)

    def test_raw_payload_matches_original_reverse_orientation(self):
        with tempfile.TemporaryDirectory() as d:
            a,b=self.paths(Path(d),"@PRIVATE/1\nACGT\n+\nABCD\n","@PRIVATE/2\nTGCA\n+\nIIII\n")
            sam,_=fastq_as_sam(a,b)
            rows=sam.splitlines();one=rows[0].split("\t");one[1]=str(65|16);one[10]="DCBA"
            original="\t".join(one)+"\n"+rows[1]
            self.assertEqual(compare_primary_read_payloads(sam,original)["shared_payload_mismatches"],0)

    def test_empty_candidate_pair_valid(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(fastq_as_sam(*self.paths(Path(d),"","")),("",set()))

    def test_pair_name_count_and_payload_structure_fail_closed(self):
        left="@PRIVATE/1\nACGT\n+\nIIII\n"
        for right in ("", "@OTHER/2\nACGT\n+\nIIII\n", "@PRIVATE/2\nACGT\n+\nIII\n"):
            with tempfile.TemporaryDirectory() as d:
                with self.assertRaises(ValueError):fastq_as_sam(*self.paths(Path(d),left,right))

    def test_duplicate_candidate_template_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            left="@PRIVATE/1\nACGT\n+\nIIII\n";right=left.replace("/1","/2")
            with self.assertRaises(ValueError):fastq_as_sam(*self.paths(Path(d),left+left,right+right))
