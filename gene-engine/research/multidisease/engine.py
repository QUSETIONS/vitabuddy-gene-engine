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

def shadow(job, *, reference, expected_sha256, population):
    """Offline comparison, never a user-facing result or a disease probability."""
    from pgs_reference_distribution_v1 import compare_raw_score, ReferenceDistributionError

    def result(status, reason, **fields):
        return {"status": status, "reason": reason, "research_band": None,
                "clinical_risk_grade": None, "absolute_risk": None, **fields}

    if job.get("kind") != "pgs_additive" or job.get("target_transform", "identity") != "identity":
        return result("not_rated", "unsupported_score_route_or_direction")
    try:
        model = validate_model_spec(job["model"])
        if not isinstance(population, str) or not population.strip() or model["population_label"] != population:
            return result("not_rated", "model_target_population_mismatch")
        qc = model["input_qc_policy"]
        if qc["min_depth"] < 10 or qc["min_gq"] < 20:
            return result("not_rated", "model_qc_below_pilot_policy")
        score = additive({**job, "missing_policy": "require_all"})
        if score["status"] != "computed" or score["score"] is None:
            return result("not_rated", "full_model_calls_or_score_unavailable",
                          score_reasons=score.get("reasons", []))
        cmp = compare_raw_score(model, float(score["raw_score_exact"]), reference,
                                expected_sha256=expected_sha256, population_label=population,
                                raw_score_exact_decimal=score["raw_score_exact"])
    except ReferenceDistributionError as e:
        return result("not_rated", str(e))
    except (ValueError, KeyError, TypeError, ArithmeticError):
        return result("not_rated", "invalid_model_or_call_input")

    n = cmp["reference_count"]
    comparison = dict(reference_count=n, reference_synthetic=cmp["reference_synthetic"],
                      percentile=cmp["percentile"], reference_sha256=cmp["reference_sha256"],
                      raw_score_exact=score["raw_score_exact"])
    if cmp["outside_observed_range"]:
        return result("not_rated", "outside_observed_reference_range", **comparison)
    if n < 1000:
        return result("not_rated", "reference_below_pilot_size", **comparison)

    # Include ties and an empirical CDF sampling guard. Its 95% interpretation
    # assumes IID representative reference members, not just n records.
    margin = 100 * math.sqrt(math.log(40) / (2 * n))
    lower, upper = cmp["percentile_tie_range"]
    lower, upper = max(0, lower - margin), min(100, upper + margin)
    comparison.update(tie_and_sampling_guard=[lower, upper])
    if upper <= 25:
        band = "low"
    elif lower >= 75:
        band = "high"
    elif lower > 25 and upper < 75:
        band = "medium"
    else:
        return result("not_rated", "reference_band_unstable", **comparison)
    return {**result("compared_research_only", "stable_reference_band", **comparison),
            "research_band": band}


def load_pgs_asset(root, asset):
    """Load an immutable candidate, admitting only complete direct biallelic SNVs."""
    import csv, gzip, io, re
    pgs = asset["id"]
    if not re.fullmatch(r"PGS[0-9]{6}", pgs):
        raise ValueError("invalid_pgs_id")
    source = (root / (pgs+"_hmPOS_GRCh38.txt.gz")).read_bytes()
    if hashlib.sha256(source).hexdigest() != asset["sha256"]:
        raise ValueError("pgs_asset_sha256_mismatch")
    meta, data = {}, []
    with gzip.open(io.BytesIO(source), "rt") as f:
        for line in f:
            if line.startswith("#"):
                if "=" in line:
                    k,v = line.lstrip("#").strip().split("=",1)
                    meta[k] = v
            else:
                data.append(line)
    expected = {"pgs_id":pgs, "trait_reported":asset["trait"], "HmPOS_build":"GRCh38",
                "variants_number":str(asset["n"]), "weight_type":asset["weight"]}
    if any(meta.get(k)!=v for k,v in expected.items()):
        raise ValueError("pgs_asset_endpoint_or_metadata_mismatch")
    if asset["weight"] not in {"beta","log(OR)","ln(OR)"}:
        raise ValueError("pgs_weight_semantics_unregistered")
    reader = csv.DictReader(data,delimiter="\t")
    cols = {"hm_rsID","hm_chr","hm_pos","effect_allele","other_allele","effect_weight","hm_source"}
    if not cols <= set(reader.fieldnames or []):
        raise ValueError("pgs_asset_needs_other_allele_or_coordinates")
    rows = list(reader)
    if len(rows) != asset["n"] or not rows:
        raise ValueError("pgs_locus_count_mismatch")
    loci, seen = [], set()
    for r in rows:
        chrom, pos, rs = r["hm_chr"],r["hm_pos"],r["hm_rsID"]
        effect, other = r["effect_allele"],r["other_allele"]
        if effect not in {"A","C","G","T"} or other not in {"A","C","G","T"} or effect==other:
            raise ValueError("pgs_asset_needs_special_allele_normalization")
        if chrom in {"X","Y"}:
            raise ValueError("pgs_asset_needs_sex_chromosome_dosage_policy")
        if (chrom not in {str(i) for i in range(1,23)} or not re.fullmatch(r"[1-9][0-9]*",pos)
                or not re.fullmatch(r"rs[0-9]+",rs) or r["hm_source"] not in {"ENSEMBL","Author-reported"}
                or (r.get("hm_inferOtherAllele") or "").strip().lower() not in {"","false"}):
            raise ValueError("pgs_locus_identity_requires_review")
        if (chrom,pos) in seen:
            raise ValueError("duplicate_model_position")
        seen.add((chrom,pos))
        weight = number(r["effect_weight"])
        if abs(weight)>100:
            raise ValueError("pgs_weight_out_of_bounds")
        loci.append((chrom,int(pos),rs,effect,other,weight))
    return loci


def multidisease(sample, catalog, root):
    """One already-called sample; all registered endpoints, independently gated."""
    from collections import Counter
    from monogenic_inheritance_rules_v2 import evaluate_panel
    if catalog.get("schema") != "multidisease-research-catalog-1":
        raise ValueError("unknown_catalog_schema")
    if sample.get("genome_build") != "GRCh38":
        raise ValueError("genome_build_mismatch")
    index = {}
    for call in sample["calls"]:
        chrom, pos = call["chromosome"], call["position"]
        if not isinstance(chrom,str) or type(pos) is not int or pos <= 0:
            raise ValueError("invalid_sample_coordinate")
        if (chrom,pos) in index:
            raise ValueError("duplicate_sample_position")
        index[(chrom,pos)] = call

    def dose(call, rs, effect, other):
        if call is None or call.get("rsid") != rs or call.get("filter") != "PASS" or call.get("qc_pass") is not True:
            return None
        if {call.get("ref"),call.get("alt")} != {effect,other}:
            return None
        dp,gq,gt = call.get("depth"),call.get("gq"),call.get("genotype_alleles")
        if (type(dp) is not int or dp<10 or type(gq) not in {int,float}
            or not math.isfinite(gq) or not 20<=gq<=999 or not isinstance(gt,list)
            or len(gt)!=2 or any(a not in (effect,other) for a in gt)):
            return None
        return gt.count(effect)

    out=[]
    for cid,c in catalog["conditions"].items():
        row=dict(condition_id=cid,name=c["name"],target=c["target"],raw_score=None,
                 clinical_diagnosis=None,absolute_risk=None,risk_grade=None)
        if c.get("asset"):
            asset=c["asset"]
            row.update(model_id=asset["id"], model_sha256=asset["sha256"], expected_loci=asset["n"])
            try:
                loci=load_pgs_asset(root,asset)
            except (OSError, ValueError, ArithmeticError) as e:
                row.update(status="model_not_admitted",
                           reason=str(e) if isinstance(e, ValueError) else "pgs_asset_unreadable")
            else:
                qualified=[(dose(index.get((chrom,pos)),rs,ea,oa),w) for chrom,pos,rs,ea,oa,w in loci]
                row["qualified_loci"]=sum(d is not None for d,w in qualified)
                if row["qualified_loci"]!=len(loci):
                    row.update(status="not_scored",reason="full_model_calls_required")
                else:
                    with localcontext() as ctx:
                        ctx.prec=400
                        score=sum((d*w for d,w in qualified),Decimal(0))
                    row.update(status="research_score_only",raw_score=str(score),
                               reason="needs_matched_reference_and_external_endpoint_calibration")
        elif c.get("synthetic_panel") and sample.get("input_kind")=="synthetic_test":
            panel=c["synthetic_panel"]
            if c["target"]!="germline_finding" or panel["condition_id"]!=cid:
                raise ValueError("synthetic_panel_wrong_endpoint")
            finding=evaluate_panel(panel, sample.get("synthetic_panel_calls",[]))
            row.update(status="synthetic_germline_finding",reason="test_panel_not_an_assay_for_this_disease",
                       finding_statuses=finding["finding_statuses"])
        elif c.get("assay_required"):
            row.update(status="special_assay_required",reason=c["assay_required"])
        elif c["target"]=="infection_or_host_response_requires_endpoint_review":
            row.update(status="endpoint_review_required",reason="host_DNA_is_not_a_current_pathogen_test")
        elif c["target"]=="germline_finding":
            row.update(status="no_bound_variant_panel",reason="condition_specific_variant_and_inheritance_evidence_required")
        else:
            row.update(status="no_bound_prediction_model",reason="candidate_model_not_yet_bound_to_endpoint")
        out.append(row)
    return {"schema":"multidisease-research-result-1","rows":out,
            "counts":dict(Counter(r["status"] for r in out))}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['replay','calculate','shadow','multidisease']);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--catalog',type=Path);p.add_argument('--assets',type=Path);a=p.parse_args()
    if a.output.exists()or a.input.resolve()==a.output.resolve():raise ValueError('new_output_path_required')
    inp=json.loads(a.input.read_text())
    if a.mode=='multidisease':
        if a.catalog is None or a.assets is None:
            p.error("multidisease requires --catalog and --assets")
        out=multidisease(inp,json.loads(a.catalog.read_text()),a.assets)
    elif a.mode=='shadow':
        out=[shadow(j,reference=inp['reference'],expected_sha256=inp['reference_sha256'],
                    population=inp['population']) for j in inp['jobs']]
    else:
        out=replay(inp)if a.mode=='replay'else[calculate(j)for j in inp]
    text=json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+'\n';a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x')as f:f.write(text)
    a.output.chmod(0o600)
    if a.mode=='multidisease':
        print(f"MULTIDISEASE PASS entries={len(out['rows'])} research_scores={out['counts'].get('research_score_only',0)} clinical_grades={sum(r['risk_grade'] is not None for r in out['rows'])}")
        return
    if a.mode=='shadow':
        print(f'SHADOW PASS rows={len(out)} research_bands={sum(r["research_band"] is not None for r in out)} not_rated={sum(r["status"]=="not_rated" for r in out)}')
        return
    print(f'{a.mode.upper()} PASS rows={len(out)} numeric={sum(r.get("score")is not None for r in out)} version={VERSION}')
if __name__=='__main__':main()
