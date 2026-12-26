"""Batch full GRCh38 author-coordinate models, exact scores or proven envelopes.

Purely controlled genetic research. No fitting, fabricated alleles, production
changes, clinical risk, or selecting genotypes from different callers.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from types import SimpleNamespace

from bounded_full_model_band_v1 import native_envelope, deidentified_envelope
from effect_allele_only_research_v1 import parse_source, evaluate_callset, score_complete, covering_record_index, covering_records
from prepare_generic_research_bam_v2 import merged_calling_regions
from prepare_research_bam_input_v1 import file_sha256
from repair_pgs_alt_alignment_v1 import run as realign
from run_research_scores_v1 import _atomic_write
from run_full_disease_weight_batch_v1 import SOURCE_ALIGNMENT, REFERENCE, FREEBAYES

SELECTION=[
    ('nasopharyngeal_cancer','PGS018470','deliverables/缺口批量取数_20261005/pgs/scoring_files/PGS018470_hmPOS_GRCh38.txt.gz'),
    ('anxiety_disorder','PGS018943','analysis/risk-data-collection-20260927/raw/pgs/scoring_files/PGS018943_hmPOS_GRCh38.txt.gz'),
    ('migraine','PGS018988','analysis/risk-data-collection-20260927/raw/pgs/scoring_files/PGS018988_hmPOS_GRCh38.txt.gz'),
]


def prepare(workspace,output):
    output.mkdir(mode=0o700,parents=True,exist_ok=False);reviews=[]
    for condition,pgs,relative in SELECTION:
        path=workspace/relative;raw=path.read_bytes()
        meta=dict(l.lstrip('#').split('=',1) for l in gzip.decompress(raw).decode().splitlines() if l.startswith('#') and '=' in l)
        if meta['pgs_id']!=pgs:raise ValueError('selected_model_changed')
        review={'condition_id':condition,'pgs_id':pgs,'source_sha256':hashlib.sha256(raw).hexdigest(),
                'variants_number':int(meta['variants_number']),'trait_reported':meta['trait_reported'],'weight_type':meta['weight_type'],
                'commercial_license_cleared':False,'research_use_authorized':True,
                'scope_note':'Published endpoint only. GAD is not all anxiety disorders; no current-disease diagnosis.'}
        parse_source(raw,review);shutil.copyfile(path,output/(pgs+'.txt.gz'));reviews.append(review)
    _atomic_write(output/'reviews.json',{'models':reviews,'selected_before_individual_results':True})
    print(json.dumps({'prepared_models':len(reviews),'full_model_loci':sum(r['variants_number'] for r in reviews)}),flush=True)


def bulk_reference(regions,reference,path):
    regions=sorted(set(regions));path.write_text('\n'.join(regions)+'\n')
    data=subprocess.check_output(['samtools','faidx','-r',str(path),str(reference)],text=True)
    result={};key=None;parts=[]
    def save():
        if key is not None:
            if key in result:raise ValueError('duplicate_reference_region')
            result[key]=''.join(parts).upper()
    for line in data.splitlines():
        if line.startswith('>'):save();key=line[1:];parts=[]
        else:parts.append(line)
    save()
    if set(result)!=set(regions):raise ValueError('missing_reference_region')
    for key,seq in result.items():
        left,right=key.rsplit(':',1)[1].split('-')
        if len(seq)!=int(right)-int(left)+1:raise ValueError('incomplete_reference_sequence')
    return result


def run(assets,output,threads):
    os.umask(0o077);output.mkdir(mode=0o700,parents=True,exist_ok=False)
    def progress(stage,**values):
        d={'stage':stage,**values};_atomic_write(output/'progress.json',d);print(json.dumps(d),flush=True)
    reviews=json.loads((assets/'reviews.json').read_text())['models'];refhash=file_sha256(REFERENCE);models=[];all_rows=[]
    for review in reviews:
        meta,rows=parse_source((assets/(review['pgs_id']+'.txt.gz')).read_bytes(),review);models.append((review,meta,rows));all_rows.extend(rows)
    reference=bulk_reference([f"chr{r['hm_chr']}:{r['hm_pos']}-{r['hm_pos']}" for r in all_rows],REFERENCE,output/'reference_loci.public.txt')
    paths=[];ready=[]
    for review,meta,rows in models:
        loci=[]
        for row in rows:
            chrom,pos=row['hm_chr'],int(row['hm_pos']);base=reference[f'chr{chrom}:{pos}-{pos}']
            if base not in 'ACGT' or len(base)!=1:raise ValueError('ambiguous_reference_base')
            loci.append({'chromosome':chrom,'position':pos,'reference_allele':base,'effect_allele':row['effect_allele'],
                         'weight_text':row['effect_weight'],'EA_identity_source':'pinned_unchanged_author_GRCh38_coordinate'})
        model={'schema_version':'effect-allele-count-research-model-v1','genome_build':'GRCh38','condition_id':review['condition_id'],
               'pgs_id':review['pgs_id'],'metadata':meta,'source_provenance':{'source_score_sha256':review['source_sha256'],
               'reference_sha256':refhash,'weights_changed':False,'other_alleles_invented':False},'loci':loci}
        path=output/(review['pgs_id']+'.model.public.json');_atomic_write(path,model);paths.append(path);ready.append((path,model))
    if shutil.disk_usage(output).free<200*1024**3:raise ValueError('insufficient_storage_for_bounded_research_job')
    source=json.loads((SOURCE_ALIGNMENT/'alignment.provenance.private.json').read_text());original=Path(source['source_bam'])
    if original.stat().st_size!=source['source_bam_size'] or original.stat().st_mtime_ns!=source['source_bam_mtime_ns']:raise ValueError('source_BAM_changed')
    progress('full_models_verified_preparing_original_BAM',model_count=len(ready),locus_count=sum(len(m['loci']) for _,m in ready))
    realign(SimpleNamespace(bam=original,reference=REFERENCE,model=paths,output_dir=output/'alignment',threads=threads))
    public=[]
    for path,model in ready:
        pgs=model['pgs_id'];root=output/'inputs'/pgs;root.mkdir(mode=0o700,parents=True)
        groups={}
        for l in model['loci']:groups.setdefault(l['chromosome'],[]).append(l)
        def call_chromosome(item):
            chrom,loci=item;d=root/('chr'+chrom);d.mkdir(mode=0o700)
            bed=d/'targets.public.bed';targets={(l['chromosome'],l['position']):{'reference':l['reference_allele']} for l in loci}
            bed.write_text(''.join(f'chr{c}\t{s}\t{e}\n' for c,s,e in merged_calling_regions(targets)))
            vcf=d/'calls.private.vcf'
            command=[str(FREEBAYES),'-f',str(REFERENCE),'-t',str(bed),'--genotype-qualities','--report-monomorphic',
                     '--haplotype-length','0','--min-mapping-quality','20','--min-base-quality','20','--ploidy','2',str(output/'alignment/targeted.altaware.bam')]
            with vcf.open('w') as out,(d/'stderr.private.log').open('wb') as log:subprocess.run(command,stdout=out,stderr=log,check=True)
            records=[l.split('\t') for l in vcf.read_text().splitlines() if not l.startswith('#')]
            index=covering_record_index(records);regions=[]
            for locus in loci:
                matches=covering_records(index,'chr'+chrom,locus['position'])
                if len(matches)==1 and len(matches[0][3])>1:
                    f=matches[0];regions.append(f"{f[0]}:{f[1]}-{int(f[1])+len(f[3])-1}")
            sequences=bulk_reference(regions,REFERENCE,d/'reference_spans.public.txt') if regions else {}
            def fetch(c,p,n):return sequences[f'{c}:{p}-{p+n-1}']
            calls,failures=evaluate_callset(records,loci,REFERENCE,reference_fetch=fetch)
            _atomic_write(d/'calls.private.json',{'calls':calls})
            receipt={'chromosome':chrom,'model_locus_count':len(loci),'input_call_count':len(calls),
                     'qc_pass_call_count':sum(c['qc_pass'] for c in calls),'call_failure_reason_counts':failures,
                     'source_VCF_sha256':file_sha256(vcf),'derived_calls_sha256':file_sha256(d/'calls.private.json'),
                     'command':command,'caller_sha256':file_sha256(FREEBAYES),'model_sha256':file_sha256(path)}
            _atomic_write(d/'provenance.private.json',receipt)
            return calls,receipt
        progress('full_model_native_calling',pgs_id=pgs,loci=len(model['loci']))
        calls=[];receipts=[]
        with ThreadPoolExecutor(max_workers=4) as pool:
            for future in as_completed([pool.submit(call_chromosome,item) for item in groups.items()]):
                c,receipt=future.result();calls.extend(c);receipts.append(receipt)
                _atomic_write(root/'partition_progress.deidentified.json',{'completed':len(receipts),'total':len(groups)})
        calls.sort(key=lambda c:(int(c['chromosome']),c['position']))
        exact=score_complete(model['loci'],calls);envelope=native_envelope(model,calls)
        if exact and envelope['interval_proven_experimental_band']!=exact['experimental_weight_grade']:raise ValueError('exact_and_envelope_disagree')
        _atomic_write(root/'results.private.json',{'calls':calls,'exact':exact,'envelope':envelope,'receipts':receipts})
        row={'condition_id':model['condition_id'],'pgs_id':pgs,'published_endpoint':model['metadata']['trait_reported'],
             'full_model_locus_count':len(model['loci']),'model_sha256':file_sha256(path),'source_score_sha256':model['source_provenance']['source_score_sha256'],
             'experimental_weight_grade':exact['experimental_weight_grade'] if exact else None,
             'algebraic_interval_index':exact['algebraic_interval_index'] if exact else None,
             'independent_exact_sum_checked':exact['independent_exact_sum_checked'] if exact else None,
             'full_model_envelope':deidentified_envelope(envelope),'real_calling_attempted':True,'background_used':False,'clinical_risk_fields_null':True}
        public.append(row);_atomic_write(output/'results.deidentified.json',{'results':public,'genotypes_exported':False,
                    'raw_scores_exported':False,'production_changed':False,'user_delivery_enabled':False})
    progress('completed',models=len(public),exact_scores=sum(r['experimental_weight_grade'] is not None for r in public),
             constant_band_envelopes=sum(r['full_model_envelope']['interval_proven_experimental_band'] is not None for r in public))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--prepare-workspace',type=Path);p.add_argument('--assets',type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--threads',type=int,default=32);a=p.parse_args()
    if not 1<=a.threads<=32:raise ValueError('bounded_threads_required')
    if a.prepare_workspace:prepare(a.prepare_workspace,a.output)
    else:run(a.assets,a.output,a.threads)
