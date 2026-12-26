"""Bind 37 disease tasks without conflating variant screens, PRS and diagnosis."""
import copy
from score_band_policy_v2 import band_index, display_fields
from regrade_score_policy_v2 import regrade_tree
HEALTH_IDS={'gallbladder_cancer','ocd','dyslexia','restless_legs_syndrome','lymphoma','leukemia'}
MONOGENIC_IDS={'dmd','sma','autosomal_dominant_spastic_ataxia','emery_dreifuss_muscular_dystrophy','huntingtons_disease','mcc2d','cpt_deficiency','pku','maple_syrup_urine_disease','glycogen_storage_disease','thalassemia','hemophilia','sickle_cell_anemia','scid','albinism','epidermolysis_bullosa','ectodermal_dysplasia','marfan_syndrome','osteogenesis_imperfecta','congenital_deafness','retinitis_pigmentosa','usher_syndrome','leber_congenital_amaurosis','21_hydroxylase_deficiency','17_alpha_hydroxylase_deficiency','congenital_hypothyroidism','pkd','congenital_diarrhea','cystic_fibrosis','tufting_enteropathy','wilson_disease'}

def _unique(rows):
 d={r['condition_id']:r for r in rows}
 if len(d)!=len(rows):raise ValueError('duplicate_condition_results')
 return d

def bind_gap_results(candidate_screens,weighted_results,prior_subtypes=None):
 screens=_unique(candidate_screens);weights=_unique(weighted_results)
 if set(screens)!=MONOGENIC_IDS:raise ValueError('exact_31_monogenic_ids_required')
 required={'gallbladder_cancer','ocd','dyslexia','restless_legs_syndrome','lymphoma_nhl','leukemia_cll','leukemia_all'}
 if set(weights)!=required:raise ValueError('exact_weighted_endpoint_bindings_required')
 out=[]
 for key,s in screens.items():
  counts=s['counts'];total=counts['total_candidate_alleles'];assessed=counts.get('high_likelihood_candidate_checks',0);signals=s['candidate_variant_count']
  if any(type(v)is not int or v<0 for v in (total,assessed,signals)) or not signals<=assessed<=total:raise ValueError('invalid_screen_counts')
  if s['clinical_risk'] is not None or s.get('whole_disease_negative') is not False:raise ValueError('candidate_screen_cannot_assert_disease_risk_or_exclusion')
  alert='candidate_signal_requires_condition_and_inheritance_review' if signals else 'no_signal_in_assessed_candidates_not_disease_exclusion'
  out.append({'condition_id':key,'name_cn':s['name_cn'],'template':'遗传性疾病','assessment_kind':'candidate_SNV_signal_count','calculation_executed':True,'score':signals,'score_unit':'候选变异信号个数，不是风险分数','genetic_score_index':None,'candidate_alleles':total,'assessed_candidates':assessed,'unassessed_candidates':total-assessed,'finding':alert,'clinical_risk':None,'risk_level':None,'whole_disease_negative':False,'clinical_panel_admitted':False,'structural_or_repeat_variants_assessed':False,'allow_user_delivery':False})
 for key in sorted(HEALTH_IDS-{'lymphoma','leukemia'}):
  r=weights[key]
  if r['clinical_risk'] is not None or r['reference_only_not_personalized']:raise ValueError('real_person_input_required_no_clinical_risk_upgrade')
  index=r['estimated_engineering_index']
  if not isinstance(index,(float,int)) or not 0<=index<=100:raise ValueError('finite_score_index_required')
  band=band_index(index)
  out.append({**display_fields(band),'condition_id':key,'template':'健康风险','assessment_kind':r['score_kind'],'calculation_executed':True,'score':index,'score_unit':'探索性遗传评分指数，非患病概率','engineering_band':band,'source_locus_count':r['source_locus_count'],'input_mode_counts':copy.deepcopy(r['input_mode_counts']),'measured_absolute_weight_fraction':r['measured_absolute_weight_fraction'],'clinical_risk':None,'risk_level':None,'is_published_complete_PRS':False,'personal_background_used':False,'allow_user_delivery':False})
 for parent,children in [('lymphoma',['lymphoma_nhl']),('leukemia',['leukemia_cll','leukemia_all'])]:
  subs=[copy.deepcopy(weights[k]) for k in children]
  if any(s['clinical_risk'] is not None or s['reference_only_not_personalized'] for s in subs):raise ValueError('subtype_input_required_no_parent_risk_upgrade')
  for s in subs:
   band=band_index(s['estimated_engineering_index']);s.update(display_fields(band),estimated_engineering_band=band)
  out.append({'condition_id':parent,'template':'健康风险','assessment_kind':'subtype_score_vector_not_whole_parent_score','calculation_executed':True,'score':None,'score_unit':'分别保留亚型分数，不擅自合成全病种分数','subtype_scores':subs,'previous_subtype_scores':regrade_tree((prior_subtypes or {}).get(parent,[])),'clinical_risk':None,'risk_level':None,'allow_user_delivery':False})
 assert len(out)==37
 return {'schema_version':'disease37-gap-assessment-v1','processed_items':37,'clinical_risk_grades_generated':0,'production_changed':False,'personal_background_used':False,'results':out}
