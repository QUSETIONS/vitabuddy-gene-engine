import itertools
from decimal import Decimal
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from bounded_full_model_band_v1 import full_model_envelope, deidentified_envelope
from experimental_weight_grade_v1 import band_exact_score
from pgs_exact_arithmetic_v1 import decimal_text


class EnvelopeTests(unittest.TestCase):
    def loci(self, weights):
        return [{"key":str(i),"weight_text":str(w),"effect_allele":"G"} for i,w in enumerate(weights)]

    def call(self, key, dosage=1, **values):
        return {"key":str(key),"genotype_alleles":["G"]*dosage+["A"]*(2-dosage),"depth":30,"gq":60,"qc_pass":True,**values}

    def test_small_missing_effect_crosses_new_fifty_boundary(self):
        r=full_model_envelope(self.loci([1,Decimal('.01')]),[self.call(0)])
        self.assertIsNone(r['interval_proven_experimental_band'])
        self.assertEqual(r['status'],'unknown_genotypes_can_change_engineering_band')
        self.assertFalse(r['exact_score_computed']);self.assertEqual(r['unknown_locus_count'],1)
        self.assertEqual(r['weighted_score_interval_lower_exact'],'1');self.assertEqual(r['weighted_score_interval_upper_exact'],'1.02')

    def test_missing_not_zero_even_when_reported_GT_is_reference(self):
        a=full_model_envelope(self.loci([1,1]),[self.call(0),self.call(1,0,qc_pass=False,depth=0,gq=0)])
        b=full_model_envelope(self.loci([1,1]),[self.call(0)])
        self.assertEqual(a,b);self.assertIsNone(a['interval_proven_experimental_band'])

    def test_envelope_contains_every_missing_genotype_combination(self):
        weights=[Decimal('1'),Decimal('-.03'),Decimal('.02')];r=full_model_envelope(self.loci(weights),[self.call(0)])
        lo,hi=Decimal(r['weighted_score_interval_lower_exact']),Decimal(r['weighted_score_interval_upper_exact'])
        lower=sum(2*min(w,Decimal(0)) for w in weights);upper=sum(2*max(w,Decimal(0)) for w in weights)
        for dosages in itertools.product(range(3),repeat=2):
            score=weights[0]+sum(w*n for w,n in zip(weights[1:],dosages))
            self.assertTrue(lo<=score<=hi)
            if r['interval_proven_experimental_band'] is not None:
                self.assertEqual(band_exact_score(decimal_text(score),lower,upper)[0],r['interval_proven_experimental_band'])
        self.assertIsNone(r['interval_proven_experimental_band'])
        self.assertEqual({band_exact_score(decimal_text(weights[0]+sum(w*n for w,n in zip(weights[1:],ds))),lower,upper)[0] for ds in itertools.product(range(3),repeat=2)}, {'low','medium'})

    def test_all_missing_is_not_rated_and_full_source_is_retained(self):
        r=full_model_envelope(self.loci([1,-2]),[])
        self.assertEqual(r['score_interval_index_lower'],0);self.assertEqual(r['score_interval_index_upper'],100)
        self.assertIsNone(r['interval_proven_experimental_band']);self.assertEqual(r['unknown_locus_count'],2)

    def test_exact_complete_score_and_boundary_not_float_rounded(self):
        r=full_model_envelope(self.loci([1,2]),[self.call(0,2),self.call(1,0)])
        self.assertEqual(r['interval_proven_experimental_band'],'low');self.assertTrue(r['exact_score_computed'])
        self.assertEqual(r['score_interval_index_lower'],r['score_interval_index_upper'])

    def test_duplicate_extra_and_false_QC_rejected(self):
        with self.assertRaises(ValueError):full_model_envelope(self.loci([1]),[self.call(0),self.call(0)])
        with self.assertRaises(ValueError):full_model_envelope(self.loci([1]),[self.call(2)])
        for vals in ({'depth':0},{'gq':19},{'gq':True},{'genotype_alleles':['<NON_REF>','G']}):
            with self.assertRaises(ValueError):full_model_envelope(self.loci([1]),[self.call(0,**vals)])

    def test_no_raw_score_or_probability_export(self):
        r=deidentified_envelope(full_model_envelope(self.loci([1]),[self.call(0)]))
        self.assertNotIn('weighted_score_interval_lower_exact',r)
        self.assertIsNone(r['risk_level']);self.assertFalse(r['user_delivery_enabled'])
