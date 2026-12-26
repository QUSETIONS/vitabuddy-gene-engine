import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from audit_pgs_original_reads_v1 import union_primary_sam, fastq_prefix_check, anchor_base, summarize_base_evidence


class OriginalReadAuditTests(unittest.TestCase):
    def fields(self, cigar="4M", sequence="ACGT", qualities="IIII", flag=65, mapq=60, name="PRIVATE"):
        return [name,str(flag),"chr1","100",str(mapq),cigar,"=","200","0",sequence,qualities]

    def test_overlapping_queries_deduplicate_identical_primary_reads(self):
        line="\t".join(self.fields())
        union,names=union_primary_sam([line,line])
        self.assertEqual(len(union.splitlines()),1)
        self.assertEqual(len(names),1)

    def test_conflicting_primary_or_ambiguous_mate_rejected(self):
        a="\t".join(self.fields())
        b="\t".join(self.fields(mapq=20))
        with self.assertRaises(ValueError):union_primary_sam([a,b])
        with self.assertRaises(ValueError):union_primary_sam(["\t".join(self.fields(flag=0))])

    def test_secondary_records_not_counted_as_retained_primary(self):
        sam="\t".join(self.fields(flag=321))
        self.assertEqual(union_primary_sam([sam]),("",set()))

    def test_CIGAR_insertion_clipping_and_gap(self):
        self.assertEqual(anchor_base(self.fields("1S2M1I2M","NACAGT","IIIIII"),102),"G")
        self.assertIsNone(anchor_base(self.fields("2M2D2M"),102))
        self.assertEqual(anchor_base(self.fields("2M2D2M"),104),"G")

    def test_low_quality_excluded_flags_or_missing_quality_do_not_provide_base(self):
        for fields in (self.fields(mapq=0),self.fields(qualities="!!!!"),self.fields(qualities="*"),
                       self.fields(flag=65|0x400)):
            self.assertIsNone(anchor_base(fields,100))

    def test_nonmodel_and_mate_disagreement_return_counts_not_payloads(self):
        rows=[self.fields(sequence="ACGT"),self.fields(sequence="TCGT",flag=129),
              self.fields(sequence="GCGT",name="OTHER_PRIVATE")]
        result=summarize_base_evidence("\n".join("\t".join(r) for r in rows),100,{"A","T"})
        self.assertEqual(result["quality_passing_base_records"],3)
        self.assertEqual(result["non_model_base_records"],1)
        self.assertEqual(result["quality_passing_template_count"],2)
        self.assertEqual(result["templates_with_disagreeing_base_records"],1)
        self.assertNotIn("PRIVATE",str(result))

    def test_FASTQ_prefix_valid_does_not_claim_full_validation(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"private.fq.gz"
            with gzip.open(path,"wb") as f:f.write(b"@PRIVATE\nACGT\n+\nIIII\n")
            result=fastq_prefix_check(path)
            self.assertTrue(result["prefix_record_valid"])
            self.assertFalse(result["full_gzip_or_all_reads_validated"])
            self.assertNotIn("PRIVATE",str(result))

    def test_invalid_FASTQ_prefix_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"private.fq"
            path.write_bytes(b"@PRIVATE\nACGT\n+\nIII\n")
            with self.assertRaises(ValueError):fastq_prefix_check(path)
