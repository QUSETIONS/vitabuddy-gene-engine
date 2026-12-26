import pytest
from disease_gap_assessment_v1 import bind_gap_results,MONOGENIC_IDS

def fixtures():
 s=[{'condition_id':k,'name_cn':k,'counts':{'total_candidate_alleles':10,'high_likelihood_candidate_checks':8},'candidate_variant_count':0,'clinical_risk':None,'whole_disease_negative':False} for k in MONOGENIC_IDS]
 w=[{'condition_id':k,'clinical_risk':None,'reference_only_not_personalized':False,'estimated_engineering_index':50.,'estimated_engineering_band':'medium','score_kind':'test_research_weights','source_locus_count':10,'input_mode_counts':{'observed':8},'measured_absolute_weight_fraction':.8} for k in ('gallbladder_cancer','ocd','dyslexia','restless_legs_syndrome','lymphoma_nhl','leukemia_cll','leukemia_all')]
 return s,w

def test_all37_present_no_disease_risk_fabricated():
 s,w=fixtures();d=bind_gap_results(s,w);assert len(d['results'])==37 and d['clinical_risk_grades_generated']==0
 assert all(r['clinical_risk'] is None and r['risk_level'] is None for r in d['results'])

def test_no_signal_does_not_become_low_risk():
 s,w=fixtures();r=next(r for r in bind_gap_results(s,w)['results'] if r['condition_id']=='pku');assert r['score']==0 and r['risk_level'] is None and not r['whole_disease_negative']

def test_parents_never_average_or_maximize_subtype_scores():
 s,w=fixtures();d=bind_gap_results(s,w);r=next(r for r in d['results'] if r['condition_id']=='leukemia');assert r['score'] is None and len(r['subtype_scores'])==2

@pytest.mark.parametrize('bad',['duplicate','missing','negative','false_low','reference_only'])
def test_invalid_or_dishonest_bindings_rejected(bad):
 s,w=fixtures()
 if bad=='duplicate':s.append(s[0])
 elif bad=='missing':s.pop()
 elif bad=='negative':s[0]['candidate_variant_count']=-1
 elif bad=='false_low':s[0]['clinical_risk']='low'
 else:w[0]['reference_only_not_personalized']=True
 with pytest.raises(ValueError):bind_gap_results(s,w)
