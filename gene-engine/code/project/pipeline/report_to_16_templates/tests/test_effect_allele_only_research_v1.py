import copy
import gzip
import hashlib
import sys
from pathlib import Path
import unittest
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from effect_allele_only_research_v1 import evaluate_native_record, evaluate_native_substitution, evaluate_callset, parse_source, score_complete, fasta_sequence, all_snv_targets, bcftools_commands
from repair_pgs_alt_alignment_v1 import selection_regions
from effect_allele_only_research_v1 import covering_record_index, covering_records


class EffectCountTests(unittest.TestCase):
    def test_index_matches_naive_covering_records_with_nested_overlaps(self):
        records=[]
        for chromosome in ('chr1', 'chr2'):
            for start, length in ((1,100), (5,1), (5,10), (20,2), (100,3)):
                f=self.fields(); f[0],f[1],f[3]=chromosome,str(start),'A'*length
                records.append(f)
        index=covering_record_index(list(reversed(records)))
        for chromosome in ('chr1','chr2','chr3'):
            for position in range(1,105):
                expected=[f for f in records if f[0]==chromosome and int(f[1])<=position<int(f[1])+len(f[3])]
                actual=covering_records(index,chromosome,position)
                self.assertCountEqual(actual,expected)

    def test_canonical_decimal_sum_accepts_trailing_zeros(self):
        locus={**self.locus(),'weight_text':'0.200000000000000000'}
        call,_=evaluate_native_record(self.fields(),locus)
        self.assertEqual(score_complete([locus],[call])['raw_score_exact_decimal'],'0.2')

    def test_ungapped_MNV_base_count_retains_native_quality(self):
        f = self.fields("0/1", "TG"); f[1], f[3] = "99", "CA"
        call, reason = evaluate_native_substitution(f, self.locus(), "CA")
        self.assertIsNone(reason); self.assertEqual(call["genotype_alleles"], ["A", "G"])
        self.assertEqual(call["gq"], 60); self.assertEqual(call["depth"], 30)
        self.assertEqual(call["quality_scope"], "native_ungapped_haplotype_FORMAT_GQ")
        self.assertEqual(score_complete([self.locus()], [call])["raw_score_exact_decimal"], "0.2")

    def test_different_haplotypes_sharing_one_base_count_literally(self):
        f = self.fields("1/2", "TG,CG"); f[1], f[3] = "99", "CA"
        call, _ = evaluate_native_substitution(f, self.locus(), "CA")
        self.assertEqual(call["genotype_alleles"], ["G", "G"])

    def test_MNV_no_indel_symbolic_wrong_REF_or_missing_GQ_projection(self):
        f = self.fields("0/1", "TG"); f[1], f[3] = "99", "CA"
        for alternative in ("G", "TGA", "*", "<NON_REF>", "TN"):
            bad = f.copy(); bad[4] = alternative
            self.assertIsNone(evaluate_native_substitution(bad, self.locus(), "CA")[0])
        self.assertIsNone(evaluate_native_substitution(f, self.locus(), "TA")[0])
        self.assertIsNone(evaluate_native_substitution(f, {**self.locus(), "reference_allele": "C"}, "CA")[0])
        bad = f.copy(); bad[9] = "0/1:30:."
        self.assertIsNone(evaluate_native_substitution(bad, self.locus(), "CA")[0])

    def test_callset_overlap_is_not_resolved_by_picking_a_record(self):
        f = self.fields("0/1", "TG"); f[1], f[3] = "99", "CA"
        with patch("effect_allele_only_research_v1.subprocess.check_output", return_value=">chr1:99-100\nCA\n"):
            calls, failures = evaluate_callset([f], [self.locus()], "reference")
            self.assertEqual(len(calls), 1); self.assertEqual(failures, {})
        calls, failures = evaluate_callset([f, self.fields()], [self.locus()], "reference")
        self.assertEqual(calls, []); self.assertEqual(failures, {"missing_or_duplicate_native_record": 1})

    def test_all_SNV_hypotheses_not_source_OA_or_sample_selected(self):
        self.assertEqual(all_snv_targets([self.locus()]), "chr1\t100\tA,C,G,T\n")
        self.assertEqual(all_snv_targets([{**self.locus(), "reference_allele": "G", "effect_allele": "T"}]), "chr1\t100\tG,A,C,T\n")
        self.assertNotIn("other_allele", self.locus())

    def test_constrained_calling_still_requires_native_GQ_no_missed_insertion(self):
        commands = bcftools_commands("ref", "bed", "bam", "pileup", "calls", "targets.gz")
        self.assertIn("FORMAT/DP", commands[0]); self.assertIn("GQ", commands[1])
        self.assertEqual(commands[1][-5:], ["-C", "alleles", "-T", "targets.gz", "pileup"])
        self.assertNotIn("-i", commands[1]); self.assertNotIn("-F", commands[1])
        self.assertNotIn("-C", bcftools_commands("ref", "bed", "bam", "pileup", "calls")[1])

    def test_reference_softmask_is_not_an_ambiguous_base(self):
        self.assertEqual(fasta_sequence(">chr1:100-100\ng\n"), "G")
        self.assertEqual(fasta_sequence(">chr1:100-100\nN\n"), "N")

    def locus(self):
        return {"chromosome": "1", "position": 100, "reference_allele": "A", "effect_allele": "G", "weight_text": "0.2"}

    def fields(self, gt="1/2", alt="C,G", depth="30", gq="60"):
        return ["chr1", "100", ".", "A", alt, ".", ".", ".", "GT:DP:GQ", gt+":"+depth+":"+gq]

    def source(self, modify=None):
        row = {"chr_name": "1", "chr_position": "100", "effect_allele": "G", "effect_weight": "0.2",
               "hm_chr": "1", "hm_pos": "100", "hm_source": "Author-reported", "hm_match_chr": "True", "hm_match_pos": "True"}
        if modify: row.update(modify)
        text = "#format_version=2.0\n#pgs_id=PGS000001\n#trait_reported=Synthetic\n#weight_type=beta\n#variants_number=1\n#genome_build=GRCh38\n#HmPOS_build=GRCh38\n"
        text += "\t".join(row)+"\n"+"\t".join(row.values())+"\n"
        raw = gzip.compress(text.encode())
        return raw, {"pgs_id": "PGS000001", "trait_reported": "Synthetic", "weight_type": "beta",
                     "variants_number": 1, "source_sha256": hashlib.sha256(raw).hexdigest()}

    def test_optional_OA_and_rsID_not_invented(self):
        raw, review = self.source(); _, rows = parse_source(raw, review)
        self.assertNotIn("other_allele", rows[0]); self.assertNotIn("rsID", rows[0])

    def test_native_multiallelic_EA_count_not_coerced(self):
        call, reason = evaluate_native_record(self.fields(), self.locus())
        self.assertIsNone(reason); self.assertEqual(call["genotype_alleles"], ["C", "G"])
        result = score_complete([self.locus()], [call])
        self.assertEqual(result["raw_score_exact_decimal"], "0.2")
        self.assertTrue(result["independent_exact_sum_checked"])

    def test_reference_effect_allele_is_counted(self):
        locus = {**self.locus(), "effect_allele": "A"}
        call, _ = evaluate_native_record(self.fields("0/0"), locus)
        self.assertEqual(score_complete([locus], [call])["raw_score_exact_decimal"], "0.4")

    def test_native_monomorphic_record_requires_actual_GT_DP_GQ(self):
        locus = {**self.locus(), "effect_allele": "A"}
        call, _ = evaluate_native_record(self.fields("0/0", alt="."), locus)
        self.assertEqual(score_complete([locus], [call])["raw_score_exact_decimal"], "0.4")
        self.assertIsNone(evaluate_native_record(self.fields("0/0", alt=".", gq="."), locus)[0])

    def test_QC_missing_or_low_never_filled(self):
        for dp, gq in (("9", "60"), ("30", "19")):
            call, reason = evaluate_native_record(self.fields(depth=dp, gq=gq), self.locus())
            self.assertEqual(reason, "depth_or_gq_below_threshold"); self.assertIsNone(score_complete([self.locus()], [call]))
        self.assertIsNone(evaluate_native_record(self.fields(gq="."), self.locus())[0])
        self.assertIsNone(score_complete([self.locus()], []))

    def test_wrong_ref_mnv_missing_GT_non_diploid_invalid_allele_indices(self):
        for gt in ("./.", "1", "0/3", "0/1/2"):
            self.assertIsNone(evaluate_native_record(self.fields(gt), self.locus())[0])
        self.assertIsNone(evaluate_native_record(self.fields(alt="CG"), self.locus())[0])
        self.assertIsNone(evaluate_native_record(self.fields(), {**self.locus(), "reference_allele": "T"})[0])

    def test_duplicate_calls_and_false_QC_claim_rejected(self):
        call, _ = evaluate_native_record(self.fields(), self.locus())
        with self.assertRaises(ValueError): score_complete([self.locus()], [call, call])
        call["depth"] = 0
        with self.assertRaises(ValueError): score_complete([self.locus()], [call])

    def test_mapped_reverse_ambiguous_or_nonadditive_source_not_accepted(self):
        for modification in ({"hm_pos": "101"}, {"hm_match_pos": "False"}, {"hm_chr": "X", "chr_name": "X"},
                             {"effect_allele": "AT"}, {"is_haplotype": "True"}, {"effect_weight": "NaN"}):
            raw, review = self.source(modification)
            with self.assertRaises(ValueError): parse_source(raw, review)
        raw, review = self.source(); review["source_sha256"] = "bad"
        with self.assertRaises(ValueError): parse_source(raw, review)

    def test_EA_only_selection_has_no_fake_alternate(self):
        spec = {"loci": [self.locus()]}
        regions = selection_regions({"chr1": 10000, "chr1_alt": 100}, [spec], 500)
        self.assertIn(("chr1", 0, 601), regions); self.assertIn(("chr1_alt", 0, 100), regions)
        self.assertNotIn("alternate_allele", spec["loci"][0])


if __name__ == "__main__": unittest.main()
