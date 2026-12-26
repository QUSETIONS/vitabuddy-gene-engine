"""Classify public PGS coordinate obstacles without touching personal DNA."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path


def audit(path):
    raw=path.read_bytes();metadata={};lines=[]
    for line in gzip.decompress(raw).decode().splitlines():
        if line.startswith('#') and '=' in line:
            k,v=line.lstrip('#').split('=',1);metadata[k]=v
        elif line and not line.startswith('#'):lines.append(line)
    counts=Counter();problems=[];rows=0
    for r in csv.DictReader(io.StringIO('\n'.join(lines)),delimiter='\t'):
        rows+=1;chrom,pos=r.get('hm_chr',''),r.get('hm_pos','')
        if not chrom or not pos:kind='missing_harmonized_coordinate'
        elif chrom in ('X','Y','XY','MT','M'):kind='sex_or_mitochondrial_coordinate'
        elif chrom not in {str(i) for i in range(1,23)}:kind='alternate_or_nonprimary_contig'
        elif not pos.isdecimal() or int(pos)<1:kind='invalid_coordinate'
        else:kind='primary_autosomal_coordinate'
        counts[kind]+=1
        if kind!='primary_autosomal_coordinate':
            problems.append({'source_chr':r.get('chr_name'),'source_pos':r.get('chr_position'),
                'rsID':r.get('rsID'),'hm_chr':chrom,'hm_pos':pos,'obstacle':kind})
    if rows!=int(metadata['variants_number']):raise ValueError('all_source_rows_required')
    return {'pgs_id':metadata['pgs_id'],'published_endpoint':metadata['trait_reported'],
        'source_genome_build':metadata['genome_build'],'source_sha256':hashlib.sha256(raw).hexdigest(),
        'source_locus_count':rows,'coordinate_class_counts':dict(counts),'problem_rows':problems,
        'not_an_admission_or_personal_score':True,'source_rows_deleted':False}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,action='append',required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result={'models':[audit(path) for path in a.source],'personal_DNA_accessed':False}
    a.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
