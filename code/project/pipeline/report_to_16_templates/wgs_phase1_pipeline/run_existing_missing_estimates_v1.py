"""Real selected-sample estimates for six already audited incomplete models."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from missing_aware_score_v1 import estimate_score
from research_input_manifest_v1 import load_research_input_manifest

GENERIC=Path('/nfsdata_a40/.vitabuddy_wgs_sync/research_validation/disease_gap_repair_20261005.jHJ7k9/merged_windows')
BROAD=Path('/nfsdata_a40/.vitabuddy_wgs_sync/research_validation/disease_broad_batch_20261005.3eCbdo')
FREQ=Path('/nfsdata_a40/.vitabuddy_wgs_sync/derived_annotation_db/v1/gnomad.af.vcf.gz')


def frequency_input(locus):
    if not FREQ.exists():return None
    chrom,pos=locus['chromosome'],locus['position']
    text=subprocess.check_output(['bcftools','view','-H','-r',f'chr{chrom}:{pos}-{pos}',str(FREQ)],text=True)
    records=[r.split('\t') for r in text.splitlines() if r and int(r.split('\t')[1])==pos]
    for r in records:
        ref=r[3];alts=r[4].split(',');values=dict(v.split('=',1) for v in r[7].split(';') if '=' in v)
        try:afs=[float(a) for a in values['AF'].split(',')]
        except (ValueError,KeyError):continue
        if len(afs)!=len(alts) or any(not 0<=a<=1 for a in afs) or sum(afs)>1:continue
        ea=locus['effect_allele']
        if ref!=locus.get('reference_allele',ref):continue
        allowed=locus.get('allowed_alleles')
        if allowed and not (set(allowed)<=set([ref]+alts)):continue
        if ea in alts:p=afs[alts.index(ea)]
        elif ea==ref and len(records)==1:p=1-sum(afs)
        else:continue
        return {'kind':'external_EAF','frequency':str(p),'exact_identity_verified':True,
            'source':str(FREQ),'population':'gnomAD aggregate; individual ancestry deferred',
            'source_record_sha256':hashlib.sha256('\t'.join(r).encode()).hexdigest(),
            'source_REF':ref,'source_ALT':alts,'chromosome':chrom,'position':pos}
    return None


def run(output):
    os.umask(0o077);output.mkdir(parents=True,exist_ok=False);data=[]
    for condition in ['bladder_cancer','lung_cancer','colorectal_cancer']:
        manifest=GENERIC/condition/'input-manifest.json';sample,assets,_=load_research_input_manifest(manifest)
        model=json.loads(assets['full_model']);calls=sample['full_model']['calls']
        loci=[]
        for l in model['loci']:
            chrom,pos,ref,alt=l['variant_id'].split(':')
            loci.append({'key':l['variant_id'],'chromosome':chrom,'position':int(pos),'reference_allele':ref,
                'effect_allele':l['effect_allele'],'weight_text':str(l['weight']),'allowed_alleles':[ref,alt]})
        data.append((condition,model['model_id'],loci,calls,'generic',hashlib.sha256(assets['full_model']).hexdigest()))
    for condition,pgs,folder in [('oral_cancer','PGS018455','oral_executed_v1'),('anxiety_disorder','PGS018943','executed_v1'),('migraine','PGS018988','executed_v1')]:
        p=BROAD/folder/(pgs+'.model.public.json');model=json.loads(p.read_text())
        source=json.loads((BROAD/folder/'inputs'/pgs/'results.private.json').read_text())
        loci=[{**l,'key':str(i)} for i,l in enumerate(model['loci'])]
        calls=source['calls'];data.append((condition,pgs,loci,calls,'native',hashlib.sha256(p.read_bytes()).hexdigest()))
    private=[];public=[]
    for condition,model_id,loci,calls,kind,digest in data:
        if kind=='generic':by_key={c['variant_id']:c for c in calls}
        else:by_key={(c['chromosome'],c['position']):c for c in calls}
        inputs={};fallbacks=[]
        for l in loci:
            call=by_key.get(l['key'] if kind=='generic' else (l['chromosome'],l['position']))
            if call and call['qc_pass']:
                inputs[l['key']]={'kind':'qualified_observed_dosage','dosage':call['genotype_alleles'].count(l['effect_allele']),
                    'qc_pass':True,'depth':call['depth'],'gq':call['gq']}
            else:
                f=frequency_input(l)
                if f:inputs[l['key']]=f
                else:fallbacks.append(l['key'])
        result=estimate_score(loci,inputs)
        # Independent reverse-order sum including every original source weight.
        from decimal import Decimal,localcontext
        with localcontext() as ctx:
            ctx.prec=400;independent=Decimal(0)
            for l in reversed(loci):
                r=inputs.get(l['key'],{});dose=Decimal(r['dosage']) if r.get('kind')=='qualified_observed_dosage' else 2*Decimal(r['frequency']) if r.get('kind')=='external_EAF' else Decimal(1)
                independent+=Decimal(l['weight_text'])*dose
        if independent!=Decimal(result['estimated_weighted_score_exact_decimal']):raise ValueError('independent_estimated_sum_failed')
        private.append({'condition_id':condition,'model_id':model_id,'model_sha256':digest,'loci':loci,'inputs':inputs,'result':result})
        public.append({'condition_id':condition,'model_id':model_id,'model_sha256':digest,
            'estimated_engineering_index':result['estimated_engineering_index'],'estimated_engineering_band':result['estimated_engineering_band'],
            'source_locus_count':len(loci),'input_mode_counts':result['input_mode_counts'],
            'measured_absolute_weight_fraction':result['measured_absolute_weight_fraction'],
            'point_estimate_is_not_complete_observed_PGS':True,'independent_estimated_sum_checked':True,
            'original_score_bounds_retained':True,'bounds_lower':result['full_model_envelope']['score_interval_index_lower'],
            'bounds_upper':result['full_model_envelope']['score_interval_index_upper'],'clinical_risk':None})
        (output/'results.private.json').write_text(json.dumps({'results':private},indent=2)+'\n')
        (output/'results.deidentified.json').write_text(json.dumps({'results':public,'genotypes_exported':False,'background_used':False,'production_changed':False},indent=2)+'\n')
        print('MISSING_MODEL_ESTIMATED',condition,result['estimated_engineering_index'],result['input_mode_counts'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args();run(a.output)
