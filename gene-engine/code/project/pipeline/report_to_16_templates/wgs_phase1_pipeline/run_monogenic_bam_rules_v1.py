"""Execute existing bounded SNV panels on the previously selected source BAM.

The same caller/QC policy is retained. No PGS, default low risk, or negative
whole-disease diagnosis is produced. Private genotypes remain on the host.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import json
import os
from pathlib import Path
import shutil
import subprocess
from types import SimpleNamespace

from effect_allele_only_research_v1 import evaluate_callset
from non_pgs_rule_engine_v1 import interpret_monogenic_rule
from prepare_generic_research_bam_v2 import merged_calling_regions
from prepare_research_bam_input_v1 import file_sha256
from repair_pgs_alt_alignment_v1 import run as realign
from run_full_disease_weight_batch_v1 import SOURCE_ALIGNMENT,REFERENCE,FREEBAYES
from run_research_scores_v1 import _atomic_write
from verify_public_snv_reference_v1 import index_fasta,fetch_base


def adapt_panel_calls(rule,calls):
    by_key={(c['chromosome'],c['position']):c for c in calls}
    if len(by_key)!=len(calls):raise ValueError('duplicate_derived_native_calls')
    out=[]
    for variant in rule['variants']:
        chrom,pos,ref,alt=variant['variant_id'].split(':');c=by_key.get((chrom,int(pos)))
        if c is not None:
            out.append({'variant_id':variant['variant_id'],'genome_build':'GRCh38',
                'alleles':c['genotype_alleles'],'depth':c['depth'],'gq':c['gq'],'qc_pass':c['qc_pass'],
                'filter':'PASS' if c['raw_filter'] in ('.','PASS') and c['qc_pass'] else 'FAIL',
                'source_native_filter':c['raw_filter'],'phase_status':'not_resolved',
                'call_source':'unchanged_native_FreeBayes_GT_DP_GQ'})
    return out


def run(library_path,output,threads):
    os.umask(0o077);output.mkdir(parents=True,mode=0o700,exist_ok=False)
    def progress(stage,**kw):
        data={'stage':stage,**kw};_atomic_write(output/'progress.json',data);print(json.dumps(data),flush=True)
    library=json.loads(library_path.read_text());rules=[r for r in library['rules'] if r['kind']=='monogenic_variant_panel']
    if len(rules)!=7 or len({r['condition_id'] for r in rules})!=7:raise ValueError('expected_seven_distinct_existing_panels')
    # Invoke the existing interpreter with absent inputs to validate every rule.
    for rule in rules:interpret_monogenic_rule(rule,[])
    source=json.loads((SOURCE_ALIGNMENT/'alignment.provenance.private.json').read_text());bam=Path(source['source_bam'])
    first=json.loads(Path('/tmp/vb_input_repair_20261001.sISzIW/RESEARCH_01/alignment.provenance.private.json').read_text())
    if bam.resolve()!=Path(first['source_bam']).resolve():raise ValueError('not_the_previously_selected_person')
    if bam.stat().st_size!=source['source_bam_size'] or bam.stat().st_mtime_ns!=source['source_bam_mtime_ns']:
        raise ValueError('original_BAM_stat_changed')
    if shutil.disk_usage(output).free<20*1024**3:raise ValueError('insufficient_isolated_job_storage')
    index=index_fasta(Path(str(REFERENCE)+'.fai'));loci={}
    with REFERENCE.open('rb') as f:
        for rule in rules:
            for variant in rule['variants']:
                chrom,pos,ref,alt=variant['variant_id'].split(':');pos=int(pos)
                if len(ref)!=len(alt) or len(ref)!=1 or ref==alt or ref not in 'ACGT' or alt not in 'ACGT':
                    raise ValueError('bounded_panels_require_literal_SNV')
                if fetch_base(f,index,chrom,pos)!=ref:raise ValueError('panel_REF_does_not_match_actual_FASTA')
                key=chrom,pos
                if key in loci and loci[key]['reference_allele']!=ref:raise ValueError('conflicting_reference_at_panel_locus')
                loci[key]={'chromosome':chrom,'position':pos,'reference_allele':ref}
    reference_digest=file_sha256(REFERENCE)
    spec={'genome_build':'GRCh38','source_provenance':{'reference_sha256':reference_digest},'loci':list(loci.values())}
    model=output/'selection.public.json';_atomic_write(model,spec)
    progress('panels_and_reference_verified',panel_count=7,variant_count=sum(len(r['variants']) for r in rules),unique_loci=len(loci))
    realign(SimpleNamespace(bam=bam,reference=REFERENCE,model=[model],output_dir=output/'alignment',threads=threads))
    groups={}
    for locus in loci.values():groups.setdefault(locus['chromosome'],[]).append(locus)
    def call_partition(item):
        chrom,targets=item;folder=output/('chr'+chrom);folder.mkdir(mode=0o700)
        bed=folder/'targets.public.bed';positions={(chrom,l['position']):{'reference':l['reference_allele']} for l in targets}
        bed.write_text(''.join(f'chr{c}\t{s}\t{e}\n' for c,s,e in merged_calling_regions(positions)))
        vcf=folder/'native.private.vcf'
        cmd=[str(FREEBAYES),'-f',str(REFERENCE),'-t',str(bed),'--genotype-qualities','--report-monomorphic',
            '--haplotype-length','0','--min-mapping-quality','20','--min-base-quality','20','--ploidy','2',
            str(output/'alignment/targeted.altaware.bam')]
        with vcf.open('w') as f,(folder/'stderr.private.log').open('wb') as err:
            subprocess.run(cmd,stdout=f,stderr=err,check=True)
        records=[line.split('\t') for line in vcf.read_text().splitlines() if not line.startswith('#')]
        calls,failures=evaluate_callset(records,targets,REFERENCE)
        _atomic_write(folder/'calls.private.json',{'calls':calls,'failures':failures})
        _atomic_write(folder/'provenance.private.json',{'command':cmd,'VCF_sha256':file_sha256(vcf),
            'caller_sha256':file_sha256(FREEBAYES),'reference_sha256':reference_digest,'call_count':len(calls),'failures':failures})
        return calls
    progress('native_panel_calling',partitions=len(groups));calls=[]
    with ThreadPoolExecutor(max_workers=min(4,threads)) as pool:
        for future in as_completed([pool.submit(call_partition,item) for item in groups.items()]):calls.extend(future.result())
    private=[];public=[]
    for rule in rules:
        adapted=adapt_panel_calls(rule,calls);result=interpret_monogenic_rule(rule,adapted)
        qualified=sum(c['qc_pass'] and all(a in v['alleles'] for a in c['alleles']) for v in rule['variants'] for c in adapted if c['variant_id']==v['variant_id'])
        private.append({'condition_id':rule['condition_id'],'calls':adapted,'result':result})
        public.append({'condition_id':rule['condition_id'],'rule_id':rule['rule_id'],
            'panel_variant_count':len(rule['variants']),'qualified_panel_calls':qualified,
            'real_calling_attempted':True,'status':result['status'],'finding':result.get('finding'),
            'reason':result['reason'],'score':None,'risk_level':None,'whole_disease_excluded':False})
    _atomic_write(output/'results.private.json',{'private_sample_alias':'RESEARCH_01','results':private,
        'reference_sha256':reference_digest,'rule_library_sha256':file_sha256(library_path)})
    summary={'panel_count':7,'panel_variant_count':sum(len(r['variants']) for r in rules),'unique_loci':len(loci),
        'same_previously_selected_source_BAM_verified':True,'source_BAM_stat_verified_after_execution':
        bam.stat().st_size==source['source_bam_size'] and bam.stat().st_mtime_ns==source['source_bam_mtime_ns'],
        'background_used':False,'genotypes_exported':False,'new_PGS_scores':0,'clinical_risk_grades_generated':0,
        'results':public,'production_changed':False}
    if not summary['source_BAM_stat_verified_after_execution']:raise ValueError('source_BAM_changed_during_execution')
    _atomic_write(output/'results.deidentified.json',summary)
    progress('completed',panel_count=7,qualified_panel_calls=sum(r['qualified_panel_calls'] for r in public))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--library',required=True,type=Path)
    p.add_argument('--output',required=True,type=Path);p.add_argument('--threads',type=int,default=16)
    a=p.parse_args()
    if not 1<=a.threads<=32:raise ValueError('bounded_thread_count_required')
    run(a.library,a.output,a.threads)
