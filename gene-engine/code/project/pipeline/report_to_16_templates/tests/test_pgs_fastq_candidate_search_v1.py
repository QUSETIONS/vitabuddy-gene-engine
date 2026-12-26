import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

PIPELINE=Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"
sys.path.insert(0,str(PIPELINE))
from run_pgs_fastq_candidate_search_v1 import canonical_seed, high_complexity, flanking_seeds


class SeedPolicyTests(unittest.TestCase):
    def test_reverse_complement_same_seed(self):
        seq="ACGTACCGTAGCTAGGCTACGTAGCTAGCTA"
        self.assertEqual(canonical_seed(seq),canonical_seed(seq.translate(str.maketrans("ACGT","TGCA"))[::-1]))

    def test_low_complexity_and_ambiguous_seeds_excluded(self):
        for seq in ("A"*31,("AT"*16)[:31],"N"*31):self.assertFalse(high_complexity(seq))

    def test_changing_anchor_allele_does_not_change_seeds(self):
        rng=random.Random(12); seq="".join(rng.choices("ACGT",k=200))
        other=seq[:100]+("A" if seq[100]!="A" else "T")+seq[101:]
        self.assertEqual(flanking_seeds(seq,100),flanking_seeds(other,100))
        with self.assertRaises(ValueError):flanking_seeds(seq,201)


class PairedScannerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.build=tempfile.TemporaryDirectory()
        supplied=os.environ.get("VB_TEST_SCANNER_BINARY")
        if sys.platform=="darwin" and not supplied:
            raise unittest.SkipTest("Native scanner integration runs on A40 Linux; set VB_TEST_SCANNER_BINARY for a local build")
        if supplied:
            cls.binary=Path(supplied)
        else:
            compiler=shutil.which("c++")
            if not compiler:raise unittest.SkipTest("C++ compiler unavailable")
            cls.binary=Path(cls.build.name)/"scanner"
            subprocess.run([compiler,"-std=c++17","-O2","-pthread",str(PIPELINE/"search_paired_fastq_seeds_v1.cpp"),
                            "-lz","-o",str(cls.binary)],check=True,capture_output=True,timeout=60)

    @classmethod
    def tearDownClass(cls):cls.build.cleanup()

    def setup(self,root):
        seq="".join(random.Random(11).choices("ACGT",k=150))
        (root/"seeds.tsv").write_text(canonical_seed(seq[:31])+"\t1\n"+canonical_seed(seq[1:32])+"\t1\n")
        (root/"excluded.txt").write_text("OLD\n")
        return seq

    def record(self,name,seq,mate):return f"@{name}/{mate}\n{seq}\n+\n{'I'*len(seq)}\n"

    def execute(self,root,one,two):
        for filename,text in (("one.fq.gz",one),("two.fq.gz",two)):
            with gzip.open(root/filename,"wb") as f:f.write(text.encode())
        return subprocess.run([str(self.binary),str(root/"seeds.tsv"),str(root/"excluded.txt"),
                               str(root/"one.fq.gz"),str(root/"two.fq.gz"),str(root/"output")],
                              capture_output=True,text=True,timeout=15)

    def test_both_mates_preserved_and_prior_templates_not_reemitted(self):
        with tempfile.TemporaryDirectory() as directory:
            r=Path(directory);seq=self.setup(r);other="C"*150
            one=self.record("NEW",seq,1)+self.record("OLD",seq,1)+self.record("NONE",other,1)
            two=self.record("NEW",other,2)+self.record("OLD",other,2)+self.record("NONE",other,2)
            result=self.execute(r,one,two);self.assertEqual(result.returncode,0,result.stderr)
            summary=json.loads((r/"output/search.summary.json").read_text())
            self.assertEqual(summary["paired_records_scanned"],3)
            self.assertEqual(summary["candidate_pairs"],2)
            self.assertEqual(summary["novel_candidate_pairs"],1)
            self.assertTrue(summary["source_files_read_to_EOF"])
            for mate,s in ((1,seq),(2,other)):
                with gzip.open(r/f"output/novel_{mate}.private.fq.gz","rt") as f:self.assertEqual(f.read(),self.record("NEW",s,mate))
            self.assertNotIn("NEW",json.dumps(summary))

    def test_reverse_complement_in_second_mate_selects_original_pair(self):
        with tempfile.TemporaryDirectory() as directory:
            r=Path(directory);seq=self.setup(r);reverse=seq.translate(str.maketrans("ACGT","TGCA"))[::-1]
            result=self.execute(r,self.record("NEW","C"*150,1),self.record("NEW",reverse,2))
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(json.loads((r/"output/search.summary.json").read_text())["novel_candidate_pairs"],1)

    def test_one_repeated_seed_not_sufficient(self):
        with tempfile.TemporaryDirectory() as directory:
            r=Path(directory);seq=self.setup(r)
            result=self.execute(r,self.record("NEW",seq[:31],1),self.record("NEW",seq[:31],2))
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(json.loads((r/"output/search.summary.json").read_text())["candidate_pairs"],0)

    def test_names_counts_truncated_records_and_duplicate_candidates_rejected(self):
        for mode in ("names","count","truncated","duplicate"):
            with self.subTest(mode=mode),tempfile.TemporaryDirectory() as directory:
                r=Path(directory);seq=self.setup(r);a=self.record("NEW",seq,1);b=self.record("NEW",seq,2)
                if mode=="names":b=self.record("OTHER",seq,2)
                if mode=="count":b=""
                if mode=="truncated":b="@NEW/2\nACGT\n+\n"
                if mode=="duplicate":a+=a;b+=b
                result=self.execute(r,a,b);self.assertNotEqual(result.returncode,0)
                self.assertFalse((r/"output/search.summary.json").exists())

    def test_corrupt_gzip_not_marked_complete(self):
        with tempfile.TemporaryDirectory() as directory:
            r=Path(directory);self.setup(r)
            (r/"one.fq.gz").write_bytes(b"\x1f\x8b\x08badgzip")
            with gzip.open(r/"two.fq.gz","wb") as f:f.write(b"")
            result=subprocess.run([str(self.binary),str(r/"seeds.tsv"),str(r/"excluded.txt"),str(r/"one.fq.gz"),
                                   str(r/"two.fq.gz"),str(r/"output")],capture_output=True,text=True,timeout=15)
            self.assertNotEqual(result.returncode,0)
            self.assertFalse((r/"output/search.summary.json").exists())

    def test_reference_frequency_separates_primary_and_ALT_and_both_strands(self):
        with tempfile.TemporaryDirectory() as directory:
            r=Path(directory);seq=self.setup(r);seed=canonical_seed(seq[:31]);rev=seed.translate(str.maketrans("ACGT","TGCA"))[::-1]
            (r/"reference.fa").write_text(f">chr1\n{seed[:15]}\n{seed[15:]}\n>chr6_TEST_alt\n{rev}\n>chr2\n{seed}\n")
            result=subprocess.run([str(self.binary),"--count-reference-seeds",str(r/"seeds.tsv"),str(r/"reference.fa"),str(r/"freq.tsv")],capture_output=True,text=True,timeout=15)
            self.assertEqual(result.returncode,0,result.stderr)
            counts={s:(int(p),int(t)) for s,p,t in (line.split("\t") for line in (r/"freq.tsv").read_text().splitlines())}
            self.assertEqual(counts[seed],(2,3))
