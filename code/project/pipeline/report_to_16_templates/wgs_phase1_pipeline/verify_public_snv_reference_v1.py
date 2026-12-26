"""Verify public SNV candidate REF bases using a local uncompressed FASTA/FAI.

Does not read personal reads/VCF. Returns candidates, not admitted disease rules.
"""
import argparse
import hashlib
import json
from pathlib import Path


def index_fasta(fai):
    index={}
    for line in fai.read_text().splitlines():
        f=line.split('\t')
        if len(f)<5 or f[0] in index:raise ValueError('invalid_or_duplicate_FAI_entry')
        values=tuple(map(int,f[1:5]))
        if min(values[:3])<0 or values[2]<1 or values[3]<values[2]:raise ValueError('invalid_FAI_dimensions')
        index[f[0]]=values
    return index


def fetch_base(stream,index,chrom,pos):
    name='chr'+chrom if 'chr'+chrom in index else chrom
    if name not in index:raise ValueError('contig_missing')
    length,offset,line_bases,line_width=index[name]
    if not 1<=pos<=length:raise ValueError('position_out_of_reference')
    n=pos-1;stream.seek(offset+(n//line_bases)*line_width+n%line_bases)
    return stream.read(1).decode('ascii').upper()


def verify(vcf,reference,output):
    index=index_fasta(Path(str(reference)+'.fai'));checked=passed=0;failures=[]
    with reference.open('rb') as stream,vcf.open() as variants:
        for line in variants:
            if line.startswith('#'):continue
            chrom,pos,identity,ref,alt,*_=line.rstrip().split('\t');checked+=1
            try:
                base=fetch_base(stream,index,chrom,int(pos))
                if ref==base and ref in 'ACGT' and len(ref)==len(alt)==1 and alt in 'ACGT' and ref!=alt:passed+=1
                else:failures.append({'chrom':chrom,'pos':pos,'id':identity,'ref':ref,'alt':alt,'reference_base':base,'reason':'reference_or_literal_allele_mismatch'})
            except (ValueError,UnicodeError) as e:
                failures.append({'chrom':chrom,'pos':pos,'id':identity,'reason':str(e)})
    result={'public_candidate_count':checked,'reference_matched_count':passed,'reference_failed_count':len(failures),
        'candidate_vcf_sha256':hashlib.sha256(vcf.read_bytes()).hexdigest(),
        'FAI_sha256':hashlib.sha256(Path(str(reference)+'.fai').read_bytes()).hexdigest(),
        'reference_path':str(reference),'reference_sha256_not_recomputed_in_this_check':True,
        'failed_public_candidates':failures,'condition_rules_admitted':0,'patient_data_read':False}
    output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='failed_public_candidates'},ensure_ascii=False))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--vcf',required=True,type=Path)
    p.add_argument('--reference',required=True,type=Path);p.add_argument('--output',required=True,type=Path)
    a=p.parse_args();verify(a.vcf,a.reference,a.output)
