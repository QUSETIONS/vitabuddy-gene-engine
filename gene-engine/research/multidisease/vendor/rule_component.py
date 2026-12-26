import math
def evaluate(rule,genotype=None,dp=None,gq=None,assembly='GRCh38',context=None):
 """Return a source association component, never a clinical probability/grade."""
 out={'model_id':rule['model_id'],'personal_risk':None,'clinical_grade':None,'genetic_component':None,'association_ratio':None}
 if rule['status']!='ready_research_component':return dict(out,status='orientation_pending')
 if assembly!='GRCh38':return dict(out,status='assembly_mismatch')
 if not isinstance(genotype,(tuple,list))or len(genotype)!=2 or any(a is None for a in genotype):return dict(out,status='genotype_missing')
 if not all(a in rule['forward_alleles']for a in genotype):return dict(out,status='unsupported_allele')
 if dp is None or gq is None:return dict(out,status='quality_missing')
 if isinstance(dp,bool)or isinstance(gq,bool)or not isinstance(dp,(int,float))or not isinstance(gq,(int,float))or not math.isfinite(dp)or not math.isfinite(gq)or dp<10 or gq<20:return dict(out,status='quality_failed')
 dosage=sum(a==rule['forward_effect_allele']for a in genotype)
 ratio=rule['reported_ratios'];kind=rule['kind']
 if kind=='categorical_log_or':b=math.log(float(ratio[str(dosage)]))
 elif kind=='additive_log_or':b=dosage*math.log(float(ratio['per_copy']))
 elif kind in ('dominant_log_or','dominant_log_shr'):b=int(dosage>0)*math.log(float(ratio['carrier']))
 else:raise ValueError('Unsupported inheritance/ratio model')
 context=context or {};missing=[k for k in rule['required_context']if k not in context or context[k]is None]
 rejected=[k for k in rule['required_context']if k in context and context[k]is not None and context[k]is not True]
 return dict(out,status='research_component_only',genetic_component=b,association_ratio=math.exp(b),ratio_type=rule['ratio_type'],applicability='not_matched'if rejected else('unknown'if missing else'matches_source_cohort'),missing_context=missing)
