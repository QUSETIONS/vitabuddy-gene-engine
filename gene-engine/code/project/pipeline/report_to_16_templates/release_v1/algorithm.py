"""VitaBuddy v1.0.0: frozen research scoring and presentation, not a diagnostic model.

replay reuses historical raw results. calculate consumes validated model/call jobs.
No upstream assets or production files are modified by either operation.
"""
from pathlib import Path
import sys,json,hashlib,argparse,math
from copy import deepcopy
from decimal import Decimal,localcontext
sys.path.insert(0,str(Path(__file__).resolve().parent/'vendor'))
from normalize import normalize_row
from disease_algorithm_kernel_v1 import validate_model_spec, validate_sample_input, admit_result, SampleInputError
from score_band_policy_v2 import band_index
from rule_component import evaluate
VERSION='VB_RESEARCH_1.0.0_20261010'

def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode()).hexdigest()

def number(x):
    if isinstance(x,bool) or not isinstance(x,(int,float,str,Decimal)):raise ValueError('numeric_value_required')
    d=Decimal(str(x))
    if not d.is_finite():raise ValueError('finite_value_required')
    return d

def fields():
    return dict(algorithm_version=VERSION,clinical_risk_grade=None,absolute_risk=None,current_diagnosis=None,
                background={},background_used=False,genotypes_imputed=False,clinical_validation=False)

def replay(rows):
    """Normalize archived results only; do not claim to recall DNA or redo PGS."""
    if len({r['item_id']for r in rows})!=len(rows):raise ValueError('duplicate_item_id')
    out=[]
    for row in rows:
        if row.get('sample_alias')!='RESEARCH_01':raise ValueError('archive_sample_mismatch')
        if row.get('normalization'):raise ValueError('normalization_already_applied')
        new=normalize_row(row)
        new['algorithm_v1']={**fields(),'mode':'historical_result_replay',
            'source_row_sha256':digest(row),'raw_score':row['score'],'raw_unit':row.get('score_unit'),
            'raw_measure':row.get('score_measure'),'normalized_value':new['score'],
            'normalization_policy':'VB_PRESENTATION_MINMAX_V1','new_genomic_computation':False}
        out.append(new)
    return out

def additive(job):
    model=validate_model_spec(job['model']);sample=deepcopy(job['sample'])
    if model['result_type']!='research_raw_score':raise ValueError('research_additive_model_required')
    model=deepcopy(model)
    model['input_qc_policy']['min_depth']=max(10,model['input_qc_policy']['min_depth'])
    model['input_qc_policy']['min_gq']=max(20,model['input_qc_policy']['min_gq'])
    transform=job.get('target_transform','identity')
    if transform not in ('identity','reverse_engineering_index'):raise ValueError('unknown_target_transform')
    if transform!='identity' and not job.get('target_transform_source'):raise ValueError('explicit_direction_binding_required')
    policy=job.get('missing_policy','require_all')
    if policy not in ('require_all','observed_subset'):raise ValueError('unsupported_missing_policy')
    calls=sample.get('calls',[])
    if not isinstance(calls,list)or any(not isinstance(c,dict)for c in calls):raise ValueError('calls_list_required')
    ids=[c.get('variant_id')for c in calls];expected={l['variant_id']for l in model['loci']}
    if len(set(ids))!=len(ids)or set(ids)-expected:raise ValueError('duplicate_or_unbound_call')
    selected=deepcopy(model);excluded=[]
    if policy=='observed_subset':
        if job.get('subset_declared_before_scoring')is not True:raise ValueError('subset_policy_must_be_explicit')
        if sample.get('genome_build')!=model['genome_build']:raise ValueError('genome_build_mismatch')
        good=[];loci=[];mapping={c['variant_id']:c for c in calls}
        for locus in model['loci']:
            call=mapping.get(locus['variant_id'])
            if call is None:excluded.append({'variant_id':locus['variant_id'],'reason':'missing'});continue
            one={**model,'loci':[locus]};inp={**sample,'calls':[call]}
            try:validate_sample_input(inp,one)
            except SampleInputError as e:
                # Identity errors do not become a silently dropped quality failure.
                if str(e)not in {'call_qc_failed','gq_below_threshold','depth_below_threshold'}:raise
                excluded.append({'variant_id':locus['variant_id'],'reason':str(e)});continue
            loci.append(locus);good.append(call)
        if not loci:return {**fields(),'status':'not_computed','reason':'no_qualified_observation','score':None,'excluded':excluded}
        selected['loci']=loci;sample['calls']=good
    val=admit_result(selected,sample,include_exact_decimal=True)
    if val['status']!='scored_research_only':
        return {**fields(),'status':'not_computed','score':None,'reasons':val.get('not_rated_reasons',[])}
    # Use the same normalized decimal coefficients as the frozen historical kernel.
    with localcontext()as c:
        c.prec=400
        weights=[number(l['weight'])for l in selected['loci']]
        lo=sum((2*min(w,Decimal(0))for w in weights),Decimal(0))
        hi=sum((2*max(w,Decimal(0))for w in weights),Decimal(0))
        s=number(val['raw_score_exact_decimal']);idx=None if hi==lo else 100*(s-lo)/(hi-lo)
        if idx is not None and not 0<=idx<=100:raise ValueError('score_out_of_bounds')
        source_idx=idx
        if idx is not None and transform=='reverse_engineering_index':idx=100-idx
    return {**fields(),'status':'computed','kind':'additive_genetic_component','score':None if idx is None else float(idx),
        'raw_score_exact':str(s),'lower_exact':str(lo),'upper_exact':str(hi),
        'source_index':None if source_idx is None else float(source_idx),'target_transform':transform,
        'display_band':None if idx is None else band_index(idx),'band_semantics':'score_band_not_disease_risk',
        'model_sha256':digest(model),'callset_sha256':sample.get('callset_sha256'),
        'observed_loci':len(selected['loci']),'declared_model_loci':len(model['loci']),
        'full_declared_model':len(selected['loci'])==len(model['loci']),
        'original_published_model_complete':job.get('original_published_model_complete',False) and len(selected['loci'])==len(model['loci']),
        'missing_policy':policy,'excluded':excluded,'comparable_only_with_same_model_and_observed_locus_set':True}

def calculate(job):
    kind=job.get('kind')
    if kind=='pgs_additive':return additive(job)
    if kind=='marker_count':
        if job.get('target_transform','identity')!='identity':raise ValueError('count_cannot_reverse')
        model=validate_model_spec(job['model'])
        if any(l['weight']!=1 for l in model['loci']):raise ValueError('count_route_requires_unit_weights')
        val=additive(job)
        if val['status']=='computed':
            val.update(kind='specified_allele_count',copies=int(number(val['raw_score_exact'])),display_band=None,
                       band_semantics='count_fraction_not_trait_or_drug_risk')
        return val
    if kind=='genotype_table':
        model=validate_model_spec(job['model'])
        if len(model['loci'])!=1 or model['loci'][0]['weight']!=1:raise ValueError('single_unit_weight_locus_required')
        table=job.get('table',{})
        if set(table)!={'0','1','2'} or not job.get('table_source'):raise ValueError('complete_sourced_genotype_table_required')
        if any(not 0<=number(v)<=100 for v in table.values()):raise ValueError('table_value_outside_range')
        if job.get('target_transform','identity')!='identity':raise ValueError('table_cannot_reverse')
        val=additive({**job,'missing_policy':'require_all'})
        if val['status']=='computed':
            copies=int(number(val['raw_score_exact']))
            val.update(kind='genotype_group_code',score=float(number(table[str(copies)])),display_band=None,
                       table_source=job['table_source'],band_semantics='group_code_not_strength_or_risk')
        return val
    if kind=='source_association':
        rule=job['rule'];inp=job['input']
        for r in rule.get('reported_ratios',{}).values():
            if number(r)<=0:raise ValueError('positive_ratio_required')
        val=evaluate(rule,**inp)
        if val['genetic_component']is None:return {**fields(),**val,'score':None}
        ratio=rule['reported_ratios'];k=rule['kind']
        dosage=sum(a==rule['forward_effect_allele']for a in inp['genotype'])
        if k=='categorical_log_or':chosen=ratio[str(dosage)]
        elif k in ('dominant_log_or','dominant_log_shr'):chosen=ratio['carrier']if dosage else '1'
        else:raise ValueError('source_model_not_registered_in_v1')
        row={'score':val['genetic_component'],'score_unit':'原文关联分（ln比值）',
             'score_measure':'source_log_association_component','source_effect_rule':rule,'association_ratio_source_text':chosen}
        normalized=normalize_row(row)
        return {**fields(),**val,'score':normalized['score'],'normalization':normalized['normalization'],
                'kind':'source_association_component','display_band':None,'rule_sha256':digest(rule),
                'ratio_type':rule['ratio_type'],'context_used_for_applicability_only':True}
    raise ValueError('unregistered_algorithm_route:'+str(kind))

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['replay','calculate']);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists()or a.input.resolve()==a.output.resolve():raise ValueError('new_output_path_required')
    inp=json.loads(a.input.read_text());out=replay(inp)if a.mode=='replay'else[calculate(j)for j in inp]
    text=json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+'\n';a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x')as f:f.write(text)
    a.output.chmod(0o600)
    print(f'{a.mode.upper()} PASS rows={len(out)} numeric={sum(r.get("score")is not None for r in out)} version={VERSION}')
if __name__=='__main__':main()
