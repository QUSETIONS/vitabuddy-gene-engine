import unittest,copy,sys,json,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from algorithm import calculate,replay,VERSION
from vendor.score_band_policy_v2 import band_index

def fixture():
 m=dict(schema_version='disease-algorithm-model-v1',condition_id='synthetic',model_id='synthetic',model_version='1',result_type='research_raw_score',model_kind='research_pgs',model_status='research_only',outcome='synthetic',population_label='synthetic',genome_build='GRCh38',use_status='research_only_not_for_personal_tiering',weight_semantics='additive_diploid',missing_policy='require_all',input_qc_policy={'min_gq':20,'min_depth':10,'filter':'PASS'},evidence={'external_validation':False,'calibration':False,'population_applicability':False,'threshold_review':False,'license_cleared':True},loci=[{'variant_id':'1:100:A:G','reference_allele':'A','alternate_allele':'G','effect_allele':'G','weight':0.5},{'variant_id':'1:200:C:T','reference_allele':'C','alternate_allele':'T','effect_allele':'C','weight':-0.25}])
 calls=[dict(variant_id=l['variant_id'],reference_allele=l['reference_allele'],alternate_allele=l['alternate_allele'],genotype_alleles=g,filter='PASS',gq=60,depth=30,qc_pass=True)for l,g in zip(m['loci'],[['A','G'],['C','C']])]
 return dict(kind='pgs_additive',model=m,sample={'sample_id':'SYNTHETIC','callset_sha256':'a'*64,'genome_build':'GRCh38','calls':calls})
class Tests(unittest.TestCase):
 def test_signed_weights(self):
  o=calculate(fixture());self.assertAlmostEqual(o['score'],100/3);self.assertEqual(o['raw_score_exact'],'0');self.assertIsNone(o['absolute_risk'])
 def test_exact_boundaries(self):
  for x,b in [('0','low'),('49.999999999999','low'),('50','medium'),('69.99999999999','medium'),('70','high'),('100','high')]:self.assertEqual(band_index(x),b)
 def test_reverse_requires_source(self):
  j=fixture();j['target_transform']='reverse_engineering_index'
  with self.assertRaises(ValueError):calculate(j)
  j['target_transform_source']='synthetic declaration';self.assertAlmostEqual(calculate(j)['score'],200/3)
 def test_missing_is_not_zero(self):
  j=fixture();j['sample']['calls'].pop();self.assertIsNone(calculate(j)['score'])
 def test_subset_explicit(self):
  j=fixture();j['missing_policy']='observed_subset'
  with self.assertRaises(ValueError):calculate(j)
  j['subset_declared_before_scoring']=True;j['sample']['calls'].pop();o=calculate(j);self.assertEqual(o['score'],50);self.assertFalse(o['full_declared_model'])
 def test_subset_empty(self):
  j=fixture();j.update(missing_policy='observed_subset',subset_declared_before_scoring=True);j['sample']['calls']=[];self.assertIsNone(calculate(j)['score'])
 def test_low_qc_excluded_not_imputed(self):
  j=fixture();j.update(missing_policy='observed_subset',subset_declared_before_scoring=True);j['sample']['calls'][1]['gq']=19;o=calculate(j);self.assertEqual(o['score'],50);self.assertEqual(len(o['excluded']),1)
 def test_minimum_qc_enforced(self):
  j=fixture();j['model']['input_qc_policy']['min_depth']=1;j['sample']['calls'][0]['depth']=9;self.assertIsNone(calculate(j)['score'])
 def test_boolean_depth(self):
  j=fixture();j['sample']['calls'][0]['depth']=True;self.assertIsNone(calculate(j)['score'])
 def test_allele_mismatch(self):
  j=fixture();j.update(missing_policy='observed_subset',subset_declared_before_scoring=True);j['sample']['calls'][0]['alternate_allele']='T'
  with self.assertRaises(ValueError):calculate(j)
 def test_build_mismatch(self):
  j=fixture();j['sample']['genome_build']='GRCh37';self.assertIsNone(calculate(j)['score'])
 def test_duplicate_call(self):
  j=fixture();j['sample']['calls'].append(j['sample']['calls'][0])
  with self.assertRaises(ValueError):calculate(j)
 def test_zero_weights(self):
  j=fixture()
  for l in j['model']['loci']:l['weight']=0
  self.assertIsNone(calculate(j)['score'])
 def test_negative_model_weight_remains(self):
  j=fixture();before=copy.deepcopy(j);calculate(j);self.assertEqual(j,before)
 def test_count_not_risk(self):
  j=fixture();j['kind']='marker_count'
  for l in j['model']['loci']:l['weight']=1
  o=calculate(j);self.assertEqual(o['copies'],3);self.assertEqual(o['score'],75);self.assertIsNone(o['display_band'])
 def test_table_not_dosage(self):
  j=fixture();j['kind']='genotype_table';j['model']['loci']=j['model']['loci'][:1];j['sample']['calls']=j['sample']['calls'][:1];j['model']['loci'][0]['weight']=1;j.update(table={'0':100,'1':0,'2':0},table_source='synthetic');o=calculate(j);self.assertEqual(o['score'],0);self.assertIsNone(o['display_band'])
 def test_table_missing(self):
  j=fixture();j['kind']='genotype_table'
  with self.assertRaises(ValueError):calculate(j)
 def test_unsupported_route(self):
  with self.assertRaises(ValueError):calculate({'kind':'automatic_diagnosis'})
 def test_replay_nan(self):
  with self.assertRaises(ValueError):replay([dict(item_id='x',sample_alias='RESEARCH_01',score=float('nan'),score_unit='index_0_100')])
 def test_replay_duplicate(self):
  a=dict(item_id='x',sample_alias='RESEARCH_01',score=None)
  with self.assertRaises(ValueError):replay([a,a])
 def test_replay_missing(self):
  o=replay([dict(item_id='x',sample_alias='RESEARCH_01',score=None)])[0];self.assertIsNone(o['score']);self.assertFalse(o['algorithm_v1']['new_genomic_computation'])
 def test_replay_repeated_normalization(self):
  with self.assertRaises(ValueError):replay([dict(item_id='x',sample_alias='RESEARCH_01',score=0,normalization={'applied':True})])
 def test_input_sample_not_silently_substituted(self):
  with self.assertRaises(ValueError):replay([dict(item_id='x',sample_alias='OTHER',score=None)])
if __name__=='__main__':unittest.main()
