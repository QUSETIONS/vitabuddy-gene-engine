"""Reparse private source calls and prove complete-model score envelopes.

No private genotypes or weighted scores exported; old full scores immutable.
This is a research execution receipt, not clinical calibration or diagnosis.
"""
import argparse
from collections import Counter
import copy
from decimal import Decimal,localcontext
import hashlib
import json
import os
from pathlib import Path

from bounded_full_model_band_v1 import native_envelope,generic_envelope,deidentified_envelope
from effect_allele_only_research_v1 import parse_source,evaluate_callset,score_complete,covering_record_index,covering_records
from experimental_weight_grade_v1 import band_exact_score
from pgs_exact_arithmetic_v1 import decimal_text
from prepare_generic_research_bam_v2 import merged_calling_regions
from prepare_research_bam_input_v1 import file_sha256
from research_input_manifest_v1 import load_research_input_manifest
from run_large_effect_count_batch_v1 import bulk_reference
from run_full_disease_weight_batch_v1 import REFERENCE,FREEBAYES,SOURCE_ALIGNMENT
from run_research_scores_v1 import _atomic_write

BASE_SHA='85d8f396333ef218f2460e6a0f62879518640c336b4b7dcc03a5fe2bf4d96a4d'


def render_inventory(final):
    labels={'low':'低档','medium':'中档','high':'高档'}
    lines=['# 全部疾病的真实计算进度','',
        f"完整精确得分模型 {final['complete_model_scores_count']} 套；另有 {final['nonexact_constant_band_envelopes_count']} 套只证明了分数范围不会跨试验档位，不计入完整精确得分。",'',
        '以下全部是研究型遗传评分或其范围。展示分档采用0至不足50、50至不足70、70至100，不是人群百分位、经过临床校准的患病风险或当前诊断。个人背景留空，未训练模型。','',
        '| 健康模板条目 | 实际模型范围／编号 | 合格位点 | 分数区间指数 | 计算状态 |',
        '| --- | --- | --- | --- | --- |']
    for r in final['results']:
        if r['template']!='健康风险':continue
        e=r.get('full_model_envelope',{});grade=r.get('experimental_weight_grade');idx=r.get('algebraic_interval_index')
        if grade:state='完整精确得分；'+labels[grade];value=f'{idx:.2f}'
        elif e.get('interval_proven_experimental_band'):
            state='仅范围；'+labels[e['interval_proven_experimental_band']];value=f"{e['score_interval_index_lower']:.4f}–{e['score_interval_index_upper']:.4f}"
        elif any(x.get('experimental_weight_grade') for x in r.get('alternative_model_results',[])):
            state='仅部分亚型有完整得分，未合并';value='—'
        else:state='已调用，仍无可判断结果' if r.get('real_calling_attempted') else '尚未接通调用';value='—'
        model=r.get('pgs_id') or r.get('model_id') or '—'
        if r.get('published_endpoint'):model=str(model)+'；'+r['published_endpoint']
        count=f"{e.get('qualified_locus_count',r.get('qc_pass_call_count','—'))}/{e.get('full_model_locus_count',r.get('model_locus_count','—'))}"
        values=(r['name_cn'],model,count,value,state)
        lines.append('| '+' | '.join(str(v).replace('|','／').replace('\n',' ') for v in values)+' |')
    lines+=['','广泛性焦虑模型只对应所列端点，不能推广为所有焦虑障碍；血液肿瘤亚型不能合并成淋巴瘤或白血病大类的风险。','',
        '## 遗传病模板的31项','',
        '这31项本轮仍未执行。它们需要致病变异及遗传方式规则，不能把常见病PGS分数复制过来。已有有限SNV资料也不代表已检测或排除整个遗传病。','',
        '| 条目 | 状态 |','| --- | --- |']
    for r in final['results']:
        if r['template']=='遗传病':lines.append('| '+r['name_cn'].replace('|','／')+' | 本轮未执行 |')
    return '\n'.join(lines)+'\n'


def independent_bounds(loci,calls,expected):
    """Enumerate per-locus dosage contributions before independent extrema sums."""
    by_key={c['key']:c for c in calls}
    with localcontext() as context:
        context.prec=450
        choices=[];full_choices=[]
        for l in reversed(loci):
            w=Decimal(l['weight_text']);full_choices.append([w*n for n in range(3)])
            c=by_key.get(l['key'])
            dosages=[sum(a==l['effect_allele'] for a in c['genotype_alleles'])] if c and c.get('qc_pass') is True else range(3)
            choices.append([w*n for n in dosages])
        lo=sum((min(x) for x in choices),Decimal(0));hi=sum((max(x) for x in choices),Decimal(0))
        lower=sum((min(x) for x in full_choices),Decimal(0));upper=sum((max(x) for x in full_choices),Decimal(0))
    if (decimal_text(lo),decimal_text(hi))!=(expected['weighted_score_interval_lower_exact'],expected['weighted_score_interval_upper_exact']):
        raise ValueError('independent_missing_dosage_extrema_disagree')
    if upper!=lower:
        a,low_index=band_exact_score(decimal_text(lo),lower,upper);b,high_index=band_exact_score(decimal_text(hi),lower,upper)
        if (a if a==b else None)!=expected['interval_proven_experimental_band'] or (low_index,high_index)!=(expected['score_interval_index_lower'],expected['score_interval_index_upper']):
            raise ValueError('independent_full_model_band_disagrees')


def verify_batch(assets,directory,baseline_alignment,reference_hash,caller_hash,audit_dir):
    progress=json.loads((directory/'progress.json').read_text())
    if progress['stage']!='completed':raise ValueError('batch_not_completed')
    align_dir=directory/'alignment';align=json.loads((align_dir/'alignment.provenance.private.json').read_text())
    for key in ('source_bam','source_bam_size','source_bam_mtime_ns','reference_sha256'):
        if align[key]!=baseline_alignment[key]:raise ValueError('different_original_person_or_reference')
    if reference_hash!=align['reference_sha256'] or file_sha256(align_dir/'targeted.altaware.bam')!=align['output_BAM_sha256']:
        raise ValueError('reference_or_derived_BAM_changed')
    rows=json.loads((directory/'results.deidentified.json').read_text())['results']
    reviews=json.loads((assets/'reviews.json').read_text())['models']
    if sorted(r['pgs_id'] for r in rows)!=sorted(r['pgs_id'] for r in reviews):raise ValueError('partial_or_extra_batch_models')
    for row in rows:
        pgs=row['pgs_id'];review=next(r for r in reviews if r['pgs_id']==pgs)
        model_path=directory/(pgs+'.model.public.json');model=json.loads(model_path.read_text())
        if file_sha256(model_path)!=row['model_sha256'] or model['condition_id']!=review['condition_id'] or row['condition_id']!=model['condition_id']:
            raise ValueError('source_model_binding_changed')
        metadata,source=parse_source((assets/(pgs+'.txt.gz')).read_bytes(),review)
        if metadata!=model['metadata'] or model['source_provenance']['source_score_sha256']!=review['source_sha256'] or row['source_score_sha256']!=review['source_sha256']:
            raise ValueError('original_model_identity_changed')
        if len(source)!=len(model['loci']) or any((r['hm_chr'],int(r['hm_pos']),r['effect_allele'],r['effect_weight'])!=(l['chromosome'],l['position'],l['effect_allele'],l['weight_text']) for r,l in zip(source,model['loci'])):
            raise ValueError('full_original_weights_or_EA_changed')
        bases=bulk_reference([f"chr{l['chromosome']}:{l['position']}-{l['position']}" for l in model['loci']],REFERENCE,audit_dir/(pgs+'.source_positions.public.txt'))
        if any(bases[f"chr{l['chromosome']}:{l['position']}-{l['position']}"]!=l['reference_allele'] for l in model['loci']):
            raise ValueError('model_reference_base_changed')
        root=directory/'inputs'/pgs;stored=json.loads((root/'results.private.json').read_text());fresh=[];receipts=[]
        for receipt in stored['receipts']:
            chrom=receipt['chromosome'];part=root/('chr'+chrom);vcf=part/'calls.private.vcf'
            if json.loads((part/'provenance.private.json').read_text())!=receipt:raise ValueError('partition_receipt_changed')
            if file_sha256(vcf)!=receipt['source_VCF_sha256'] or file_sha256(part/'calls.private.json')!=receipt['derived_calls_sha256'] or receipt['model_sha256']!=row['model_sha256'] or receipt['caller_sha256']!=caller_hash:
                raise ValueError('private_callset_or_caller_changed')
            loci=[l for l in model['loci'] if l['chromosome']==chrom];targets={(l['chromosome'],l['position']):{'reference':l['reference_allele']} for l in loci}
            bed=part/'targets.public.bed'
            if bed.read_text()!=''.join(f'chr{c}\t{s}\t{e}\n' for c,s,e in merged_calling_regions(targets)):raise ValueError('complete_native_calling_regions_changed')
            expected_command=[str(FREEBAYES),'-f',str(REFERENCE),'-t',str(bed),'--genotype-qualities','--report-monomorphic','--haplotype-length','0','--min-mapping-quality','20','--min-base-quality','20','--ploidy','2',str(align_dir/'targeted.altaware.bam')]
            actual_command=receipt['command'].copy()
            for command in (actual_command,expected_command):
                for i in (0,2,4,len(command)-1):
                    value=Path(command[i])
                    if not value.is_absolute():value=directory.parent/value
                    command[i]=str(value.resolve())
            if actual_command!=expected_command:raise ValueError('native_caller_policy_changed')
            records=[line.split('\t') for line in vcf.read_text().splitlines() if not line.startswith('#')]
            spans=[];index=covering_record_index(records)
            for l in loci:
                matches=covering_records(index,'chr'+chrom,l['position'])
                if len(matches)==1 and len(matches[0][3])>1:
                    f=matches[0];spans.append(f'{f[0]}:{f[1]}-{int(f[1])+len(f[3])-1}')
            sequences=bulk_reference(spans,REFERENCE,audit_dir/(pgs+'.chr'+chrom+'.spans.public.txt')) if spans else {}
            calls,failures=evaluate_callset(records,loci,REFERENCE,lambda c,p,n:sequences[f'{c}:{p}-{p+n-1}'])
            if calls!=json.loads((part/'calls.private.json').read_text())['calls'] or failures!=receipt['call_failure_reason_counts'] or len(calls)!=receipt['input_call_count'] or sum(c['qc_pass'] for c in calls)!=receipt['qc_pass_call_count']:
                raise ValueError('native_VCF_reparse_failed')
            fresh.extend(calls);receipts.append(receipt)
        if len({r['chromosome'] for r in receipts})!=len(receipts) or {r['chromosome'] for r in receipts}!={l['chromosome'] for l in model['loci']}:raise ValueError('all_chromosomes_required')
        fresh.sort(key=lambda c:(int(c['chromosome']),c['position']))
        exact=score_complete(model['loci'],fresh);envelope=native_envelope(model,fresh)
        independent_bounds([{**l,'key':(l['chromosome'],l['position'])} for l in model['loci']],[{**c,'key':(c['chromosome'],c['position'])} for c in fresh],envelope)
        if fresh!=stored['calls'] or exact!=stored['exact'] or envelope!=stored['envelope'] or deidentified_envelope(envelope)!=row['full_model_envelope']:
            raise ValueError('full_model_result_not_reproduced')
        if row['experimental_weight_grade']!=(exact['experimental_weight_grade'] if exact else None) or row['algebraic_interval_index']!=(exact['algebraic_interval_index'] if exact else None):raise ValueError('exported_exact_score_changed')
        row.update(native_source_VCF_reparsed=True,independent_full_model_bounds_verified=True,
                   qc_pass_call_count=envelope['qualified_locus_count'],model_locus_count=len(model['loci']),
                   input_call_count=len(fresh),source_scope_not_expanded=True)
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--prior-root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();os.umask(0o077)
    a.output.mkdir(mode=0o700,parents=True,exist_ok=False);audit_dir=a.output/'verification_private';audit_dir.mkdir(mode=0o700)
    baseline_path=a.prior_root/'finalized_v3/全疾病更新结果_去标识.json'
    if file_sha256(baseline_path)!=BASE_SHA:raise ValueError('verified_baseline_changed')
    base=json.loads(baseline_path.read_text());original=json.loads((SOURCE_ALIGNMENT/'alignment.provenance.private.json').read_text())
    bam=Path(original['source_bam'])
    if bam.stat().st_size!=original['source_bam_size'] or bam.stat().st_mtime_ns!=original['source_bam_mtime_ns']:raise ValueError('original_BAM_changed')
    refhash=file_sha256(REFERENCE);callerhash=file_sha256(FREEBAYES)
    new=verify_batch(a.root/'公开资产',a.root/'executed_v1',original,refhash,callerhash,audit_dir)
    new+=verify_batch(a.root/'口腔癌公开资产',a.root/'oral_executed_v1',original,refhash,callerhash,audit_dir)
    public_ranges=json.loads((a.root/'existing_envelopes_v1/full_model_ranges.deidentified.json').read_text())['results']
    private_ranges=json.loads((a.root/'existing_envelopes_v1/full_model_ranges.private.json').read_text())['results']
    for row in public_ranges:
        directory=a.prior_root/'merged_windows'/row['condition_id'];manifest=directory/'input-manifest.json'
        sample,assets,_=load_research_input_manifest(manifest);model=json.loads(assets['full_model']);calls=sample['full_model']['calls']
        envelope=generic_envelope(model,calls)
        independent_bounds([{'key':l['variant_id'],'weight_text':str(l['weight']),'effect_allele':l['effect_allele']} for l in model['loci']],[{**c,'key':c['variant_id']} for c in calls],envelope)
        if file_sha256(manifest)!=row['manifest_sha256'] or hashlib.sha256(assets['full_model']).hexdigest()!=row['model_sha256'] or model['model_id']!=row['model_id']:raise ValueError('existing_full_model_binding_changed')
        previous=next(r for r in private_ranges if r['condition_id']==row['condition_id'])
        if any(previous.get(k)!=v for k,v in envelope.items()) or any(row.get(k)!=v for k,v in deidentified_envelope(envelope).items()):raise ValueError('existing_bounds_not_reproduced')
        row['independent_full_model_bounds_verified']=True
    final=copy.deepcopy(base);by_id={r['trait_id']:r for r in final['results']}
    if len(by_id)!=66 or len(new)!=4 or len({r['condition_id'] for r in new})!=4:raise ValueError('complete_unique_inventory_required')
    for row in new:
        parent=by_id[row['condition_id']]
        if parent['template']!='健康风险' or parent.get('experimental_weight_grade'):raise ValueError('must_not_replace_old_exact_model')
        parent['previous_status']=parent.get('status');parent.update(row,real_calling_attempted=True,
            model_id=row['pgs_id']+'-literal-EA-count-GRCh38-v1',qualified_calls=row['qc_pass_call_count'],
            status='full_model_exact_research_score' if row['experimental_weight_grade'] else 'full_model_range_research_only',
            reason='genetic_score_or_range_not_clinical_risk',scope_note='广泛性焦虑模型，不代表所有焦虑障碍' if row['condition_id']=='anxiety_disorder' else '仅限所列公开模型端点')
        if parent.get('admission_failure') is not None:
            parent['historical_admission_failure']=parent.pop('admission_failure')
    for row in public_ranges:
        parent=by_id[row['condition_id']];parent['full_model_envelope']=row
    exact=base['complete_model_scores_count']+sum(r['experimental_weight_grade'] is not None for r in new)
    ranges=public_ranges+[{'condition_id':r['condition_id'],**r['full_model_envelope']} for r in new if not r['experimental_weight_grade']]
    constant=sum(r['interval_proven_experimental_band'] is not None for r in ranges)
    health=[r for r in final['results'] if r['template']=='健康风险']
    counts={'complete_model_scores_count':exact,'new_full_exact_scores_count':exact-base['complete_model_scores_count'],
        'complete_model_calling_attempt_count':29,'new_models_called':4,'health_entries_with_direct_exact_model':sum(bool(r.get('experimental_weight_grade')) for r in health),
        'health_entries_with_proven_nonexact_band':sum(not r.get('experimental_weight_grade') and bool(r.get('full_model_envelope',{}).get('interval_proven_experimental_band')) for r in health),
        'nonexact_constant_band_envelopes_count':constant,'health_real_calling_attempt_count':sum(bool(r.get('real_calling_attempted')) for r in health),
        'health_not_yet_called_count':sum(not r.get('real_calling_attempted') for r in health),'monogenic_entries_not_run':31}
    final.update(schema_version='full-disease-broad-research-v1',**counts,
        resolved_models=base['resolved_models']+len(new),
        computed_score_band_count=counts['health_entries_with_direct_exact_model'],real_calling_attempted_count=counts['health_real_calling_attempt_count'],
        health_entries_with_any_score_count=counts['health_entries_with_direct_exact_model']+base['subtype_only_health_entry_count'],
        experimental_grade_counts=dict(Counter([r['experimental_weight_grade'] for r in health if r.get('experimental_weight_grade')]+[r['experimental_weight_grade'] for p in health for r in p.get('alternative_model_results',[]) if r.get('experimental_weight_grade')])),
        clinical_risk_is_not_estimated=True,user_delivery_enabled=False,background_used=False,raw_scores_exported=False,genotypes_exported=False)
    _atomic_write(a.output/'全疾病更新结果_去标识.json',final)
    (a.output/'全疾病更新结果.md').write_text(render_inventory(final))
    _atomic_write(a.output/'新增四套完整模型_去标识.json',{'results':new})
    _atomic_write(a.output/'完整模型分数范围_去标识.json',{'results':public_ranges})
    receipt={**counts,'baseline_sha256':BASE_SHA,'prior_exact_scores_preserved':True,'source_VCFs_reparsed':True,
        'full_original_weights_and_effect_alleles_verified':True,'independent_unknown_dosage_extrema_verified':True,
        'same_original_person_and_reference_verified':True,'original_BAM_full_hash_not_recomputed':True,
        'reference_and_new_target_BAM_full_hashes_verified':True,'clinical_validation_completed':False,
        'production_changed':False,'final_result_sha256':file_sha256(a.output/'全疾病更新结果_去标识.json')}
    _atomic_write(a.output/'最终核查.json',receipt);print(json.dumps(receipt,ensure_ascii=False),flush=True)


if __name__=='__main__':main()
