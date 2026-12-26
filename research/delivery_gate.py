"""Research review gate, not a clinical delivery policy."""
import copy
KNOWN={'weighted','clinical_count','marker_count','source_association_group','genotype_rule','repeat'}
NONORDINAL={'clinical_count','marker_count','source_association_group','genotype_rule','repeat'}
def gate(rule,row):
 m=rule.get('report',{}).get('model_detail',{})
 kind=m.get('kind');evidence=row.get('observed_evidence') or {}
 a,b=row.get('observed_loci'),row.get('listed_loci')
 q,l=evidence.get('qualified_unique_positions'),evidence.get('listed_unique_positions')
 reasons=[]
 if row.get('score') is None:reasons.append('result_not_computed')
 if kind not in KNOWN:reasons.append('unrecognized_rule_kind')
 if kind in NONORDINAL:reasons.append('not_a_generic_ordinal_risk_model')
 if rule.get('report',{}).get('full_item_clinical_model_validated') is not True:reasons.append('source_has_no_full_item_clinical_validation')
 if not (isinstance(a,int) and isinstance(b,int) and b>0 and a==b and isinstance(q,int) and isinstance(l,int) and l>0 and q==l):
  reasons.append('incomplete_or_unverified_locus_coverage')
 if rule.get('index_band_policy') is None:reasons.append('item_band_policy_not_registered_at_top_level')
 out=copy.deepcopy(row)
 out['legacy_presentation_band']=row.get('band')
 out['band']=None
 out['clinical_risk_grade']=None
 out['absolute_risk']=None
 out['delivery_gate']={'allowed':False,'status':'review_required','rule_kind':kind,'reasons':reasons,
    'note':'Candidate gate only; automatic admission is disabled until calibrated item policy and evidence are independently approved. Existing score is retained as private research data.'}
 return out
def test():
 rule={'report':{'model_detail':{'kind':'weighted'},'full_item_clinical_model_validated':False},'index_band_policy':None}
 row={'score':50.0,'band':'中档','observed_loci':1,'listed_loci':1,
      'observed_evidence':{'qualified_unique_positions':1,'listed_unique_positions':1}}
 before=copy.deepcopy(row);new=gate(rule,row)
 assert row==before and new['score']==row['score'] and new['band'] is None and new['legacy_presentation_band']=='中档'
 assert not new['delivery_gate']['allowed']
 for kind in NONORDINAL:
  r=copy.deepcopy(rule);r['report']['model_detail']['kind']=kind
  assert 'not_a_generic_ordinal_risk_model' in gate(r,row)['delivery_gate']['reasons']
 missing={**row,'score':None,'observed_loci':0}
 assert 'result_not_computed' in gate(rule,missing)['delivery_gate']['reasons']
 assert 'incomplete_or_unverified_locus_coverage' in gate(rule,missing)['delivery_gate']['reasons']
 print('GATE_TEST_PASS preserve_scores no_ordinal_for_count genotype_association_repeat incomplete_blocked')

if __name__=="__main__":
 test()
