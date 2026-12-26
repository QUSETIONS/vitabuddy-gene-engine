"""Exploratory likelihood-expected PGS, retaining every source row and weight.

Uses full original BAM in a separate trial, not a replacement for audited
ALT-aware calls. Harmonized allele orientation is a remaining model-validation
limitation. Unresolved coordinates/alleles remain explicit minimax estimates.
All displayed bands are engineering score bands, not clinical disease risk.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor,as_completed
import csv,gzip,hashlib,io,json,os,re,subprocess
from pathlib import Path

from missing_aware_score_v1 import estimate_score,posterior_dosage
from verify_public_snv_reference_v1 import index_fasta,fetch_base

REFERENCE=Path('/nfsdata_a40/.vitabuddy_wgs_sync/organized_databases/v1/reference/GRCh38.fa')
SELECTION={'PGS000133':'schizophrenia','PGS002786':'bipolar_disorder','PGS000327':'autism','PGS003753':'adhd'}


def run(root,workers):
    os.umask(0o077);out=root/'posterior_v1';out.mkdir(mode=0o700,exist_ok=False)
    def progress(stage,**kw):
        r={'stage':stage,**kw};(out/'progress.json').write_text(json.dumps(r)+'\n');print(json.dumps(r),flush=True)
    source=json.loads(Path('/tmp/vitabuddy_selected_vcfs_20261007.private.json').read_text());bam=Path(source['source_bam'])
    initial=(bam.stat().st_size,bam.stat().st_mtime_ns)
    models={};targets={};coordinates={};blocked={};fai=index_fasta(Path(str(REFERENCE)+'.fai'))
    for pgs in SELECTION:
        p=root/'assets'/(pgs+'.txt.gz');raw=p.read_bytes();rows=[];meta={}
        for l in gzip.decompress(raw).decode().splitlines():
            if l.startswith('#') and '=' in l:k,v=l.lstrip('#').split('=',1);meta[k]=v
            elif l and not l.startswith('#'):rows.append(l)
        rows=list(csv.DictReader(io.StringIO('\n'.join(rows)),delimiter='\t'))
        if int(meta['variants_number'])!=len(rows) or meta['HmPOS_build']!='GRCh38':raise ValueError('full_GRCh38_model_required')
        loci=[];lookup={};problems=Counter()
        for i,r in enumerate(rows):
            key=pgs+':'+str(i);ea=r['effect_allele'];oa=r.get('other_allele') or r.get('hm_inferOtherAllele','')
            loci.append({'key':key,'effect_allele':ea,'weight_text':r['effect_weight']})
            c,pos=r.get('hm_chr',''),r.get('hm_pos','')
            if c not in {str(i) for i in range(1,23)} or not pos.isdecimal():problems['unresolved_or_nonprimary_coordinate']+=1;continue
            if not re.fullmatch('[ACGT]',ea) or (oa and not re.fullmatch('[ACGT]',oa)):problems['complex_or_ambiguous_allele']+=1;continue
            if oa and {ea,oa} in ({'A','T'},{'C','G'}):problems['palindromic_orientation_not_independently_verified']+=1;continue
            coord=c,int(pos);lookup[key]=coord;targets[coord]=None
        models[pgs]={'loci':loci,'lookup':lookup,'source_rows':rows,'source_sha256':hashlib.sha256(raw).hexdigest(),'blocked':problems}
    progress('checking_full_target_reference',unique_positions=len(targets))
    # Positions are processed in genomic order, minimizing remote random I/O.
    with REFERENCE.open('rb') as f:
        for c,pos in sorted(targets,key=lambda p:(int(p[0]),p[1])):targets[c,pos]=fetch_base(f,fai,c,pos)
    for pgs,m in models.items():
        invalid=[]
        for key,coord in m['lookup'].items():
            r=m['source_rows'][int(key.split(':')[1])];ea=r['effect_allele'];oa=r.get('other_allele') or r.get('hm_inferOtherAllele','')
            if targets[coord] not in 'ACGT' or (oa and targets[coord] not in {ea,oa}):invalid.append(key)
        for key in invalid:m['lookup'].pop(key);m['blocked']['FASTA_ref_not_in_declared_allele_pair']+=1
        del m['source_rows']
    used={coord for m in models.values() for coord in m['lookup'].values()}
    groups={}
    for c,pos in sorted(used,key=lambda p:(int(p[0]),p[1])):groups.setdefault(c,[]).append(pos)
    progress('native_likelihood_calling',model_count=4,unique_positions=len(used),partitions=len(groups))
    def partition(item):
        chrom,positions=item;d=out/('chr'+chrom);d.mkdir(mode=0o700)
        bed=d/'positions.public.bed';bed.write_text(''.join(f'chr{chrom}\t{p-1}\t{p}\n' for p in positions))
        target=d/'alleles.public.tsv';target.write_text(''.join(f'chr{chrom}\t{p}\t'+','.join([targets[chrom,p]]+[a for a in 'ACGT' if a!=targets[chrom,p]])+'\n' for p in positions))
        subprocess.run(['bgzip','-f',str(target)],check=True);target=Path(str(target)+'.gz')
        subprocess.run(['tabix','-f','-s','1','-b','2','-e','2',str(target)],check=True)
        cmds=[['bcftools','mpileup','-f',str(REFERENCE),'-R',str(bed),'-q','20','-Q','20','-d','200','-a','FORMAT/DP','-Ou',str(bam)],
            ['bcftools','call','-m','-A','-a','GQ','-C','alleles','-T',str(target),'--ploidy','2','-Ov']]
        path=d/'native.private.vcf'
        with path.open('w') as f,(d/'stderr.private.log').open('wb') as err:
            a=subprocess.Popen(cmds[0],stdout=subprocess.PIPE,stderr=err)
            b=subprocess.run(cmds[1],stdin=a.stdout,stdout=f,stderr=err);a.stdout.close();rc=a.wait()
        if rc or b.returncode:raise ValueError('native_likelihood_partition_failed:'+chrom)
        calls={};failures=Counter()
        with path.open() as f:
            for line in f:
                if line.startswith('#'):continue
                r=line.rstrip().split('\t');coord=chrom,int(r[1])
                if coord in calls:raise ValueError('duplicate_native_record')
                alleles=[r[3]]+([] if r[4]=='.' else r[4].split(','));cell=dict(zip(r[8].split(':'),r[9].split(':')))
                if r[3]!=targets.get(coord) or not all(re.fullmatch('[ACGT]',a) for a in alleles) or len(alleles)<2:failures['nonliteral_or_uninformative_alleles']+=1;continue
                try:dp=int(cell['DP']);pls=[float(v) for v in cell['PL'].split(',')]
                except (KeyError,ValueError):failures['likelihood_or_depth_missing']+=1;continue
                if dp<1 or len(pls)!=len(alleles)*(len(alleles)+1)//2:failures['uninformative_or_invalid_likelihoods']+=1;continue
                calls[coord]={'alleles':alleles,'depth':dp,'PL':pls,'source':str(path)}
        (d/'provenance.private.json').write_text(json.dumps({'commands':cmds,'native_VCF_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'retained_likelihood_sites':len(calls),'failures':dict(failures)},indent=2)+'\n')
        return calls,chrom
    calls={};completed=0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for future in as_completed([pool.submit(partition,item) for item in groups.items()]):
            c,chrom=future.result();calls.update(c);completed+=1;progress('native_likelihood_calling',completed=completed,total=len(groups),last_chromosome=chrom)
    public=[]
    for pgs,m in models.items():
        inputs={}
        for l in m['loci']:
            coord=m['lookup'].get(l['key']);call=calls.get(coord)
            if call and l['effect_allele'] in call['alleles']:
                inputs[l['key']]={'kind':'genotype_posterior','dosage_probabilities':posterior_dosage(call['alleles'],call['PL'],l['effect_allele']),
                    'depth':call['depth'],'source':call['source'],'prior':'flat over native diploid genotypes; not a population-calibrated posterior'}
        result=estimate_score(m['loci'],inputs)
        (out/(pgs+'.result.private.json')).write_text(json.dumps({'loci':m['loci'],'inputs':inputs,'result':result},indent=2)+'\n')
        public.append({'condition_id':SELECTION[pgs],'pgs_id':pgs,'source_sha256':m['source_sha256'],
            'source_locus_count':len(m['loci']),'estimated_engineering_index':result['estimated_engineering_index'],
            'estimated_engineering_band':result['estimated_engineering_band'],'input_mode_counts':result['input_mode_counts'],
            'measured_absolute_weight_fraction':result['measured_absolute_weight_fraction'],'blocked_source_row_counts':dict(m['blocked']),
            'point_estimate_is_not_complete_observed_PGS':True,'clinical_risk':None,
            'score_method':'native genotype-likelihood expected dosage + explicit minimax unknown dosage',
            'alignment_method':'previous original full GRCh38 BAM; distinct from audited ALT-aware target BAMs',
            'clinical_allele_orientation_validation_complete':False})
    if (bam.stat().st_size,bam.stat().st_mtime_ns)!=initial:raise ValueError('source_BAM_changed')
    (out/'results.deidentified.json').write_text(json.dumps({'results':public,'background_used':False,'production_changed':False,'genotypes_exported':False},indent=2)+'\n')
    progress('completed',model_count=4)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',required=True,type=Path);p.add_argument('--workers',type=int,default=4);a=p.parse_args()
    if not 1<=a.workers<=4:raise ValueError('bounded_worker_count_required')
    run(a.root,a.workers)
