import pytest
from missing_aware_score_v1 import estimate_score,posterior_dosage

def loci():return [{'key':'a','weight_text':'0.2','effect_allele':'A'},{'key':'b','weight_text':'-0.3','effect_allele':'G'}]

def test_minimax_explicit_not_exact_or_personal():
    r=estimate_score(loci(),{})
    assert r['estimated_weighted_score_exact_decimal']=='-0.1'
    assert r['reference_only_not_personalized'] and r['point_estimate_is_not_complete_observed_PGS']
    assert r['clinical_risk'] is None and not r['hard_genotypes_imputed']

def test_frequency_no_fake_genotype():
    r=estimate_score(loci(),{'a':{'kind':'external_EAF','frequency':'.25','exact_identity_verified':True,'source':'reference-test'}})
    assert r['estimated_weighted_score_exact_decimal']=='-0.2'
    assert r['full_model_envelope']['unknown_locus_count']==2

def test_exact_input_unchanged():
    r=estimate_score(loci(),{'a':{'kind':'qualified_observed_dosage','dosage':2,'qc_pass':True,'depth':15,'gq':40},'b':{'kind':'qualified_observed_dosage','dosage':1,'qc_pass':True,'depth':15,'gq':40}})
    assert r['estimated_weighted_score_exact_decimal']=='0.1'
    assert not r['point_estimate_is_not_complete_observed_PGS']

def test_negative_weight_endpoints_preserved():
    r=estimate_score(loci(),{});e=r['full_model_envelope']
    assert e['weighted_score_interval_lower_exact']=='-0.6' and e['weighted_score_interval_upper_exact']=='0.4'

@pytest.mark.parametrize('row',[{'kind':'external_EAF','frequency':.5,'source':'X'}, {'kind':'external_EAF','frequency':2,'source':'X','exact_identity_verified':True}, {'kind':'genotype_posterior','dosage_probabilities':[.2,.2,.2],'depth':4,'source':'X'}, {'kind':'qualified_observed_dosage','dosage':1,'qc_pass':True,'depth':1,'gq':1}])
def test_untrusted_inputs_rejected(row):
    with pytest.raises(ValueError):estimate_score(loci(),{'a':row})

def test_NumberG_order():
    assert posterior_dosage(['A','G'],[0,1000,1000],'A')==pytest.approx([0,0,1],abs=1e-90)
    assert posterior_dosage(['A','C','G'],[1000,1000,1000,0,1000,1000],'G')==pytest.approx([0,1,0],abs=1e-90)

def test_bad_NumberG_rejected():
    with pytest.raises(ValueError):posterior_dosage(['A','G'],[0,10],'A')

def test_float_probability_roundoff_normalized():
    single=[{'key':'a','weight_text':'1','effect_allele':'A'}]
    r=estimate_score(single,{'a':{'kind':'genotype_posterior','dosage_probabilities':[0,1e-16,1.0],'depth':15,'source':'native-test'}})
    from decimal import Decimal
    assert 0<=Decimal(r['estimated_weighted_score_exact_decimal'])<=2
    assert r['estimated_engineering_index']<=100
