"""Validate matching local result files; returns a research record only."""
import hashlib,json,re
from pathlib import Path
def check(x):
    if not x: raise ValueError('HTT identity, quality or integrity mismatch')
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p): return json.loads(p.read_text())
def result(name, directory):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', name):
        raise ValueError('invalid sample name')
    loc=Path(directory)
    j=load(loc/(name+'.json'))
    h=j['LocusResults']['HTT'];v=h['Variants']['HTT']
    check(h['AlleleCount']==2 and v['VariantId']=='HTT' and v['ReferenceRegion']=='chr4:3074876-3074933' and v['RepeatUnit']=='CAG')
    rows=[line.split('\t') for line in (loc/(name+'.vcf')).read_text().splitlines() if not line.startswith('##')]
    check(rows[0][-1]==j['SampleParameters']['SampleId']==name+'.sorted')
    row,=[r for r in rows[1:] if 'VARID=HTT' in r[7].split(';')]
    check(row[:2]==['chr4','3074876'] and row[6]=='PASS' and {'END=3074933','RU=CAG','REF=19'}<=set(row[7].split(';')))
    fmt=dict(zip(row[8].split(':'),row[9].split(':')))
    check(fmt['REPCN']==v['Genotype'] and fmt['REPCI']==v['GenotypeConfidenceInterval'] and fmt['SO']=='SPANNING/SPANNING')
    dp=h['Coverage'];check(dp>=10 and abs(dp-float(fmt['LC']))<1e-5)
    counts=list(map(int,fmt['REPCN'].split('/')))
    ci=[list(map(int,p.split('-'))) for p in fmt['REPCI'].split('/')]
    # Only handle these normal-range calls. Stop on an ambiguous or expanded allele.
    check(len(ci)==len(counts)==2 and all(0<a<=c<=b<=26 for c,(a,b) in zip(counts,ci)))
    s={int(k):int(a) for k,a in re.findall(r'\((\d+), (\d+)\)',v['CountsOfSpanningReads'])}
    sp=[s[c] for c in counts];check(min(sp)>0 and sp==list(map(int,fmt['ADSP'].split('/'))))
    anchors=load(loc/'evidence.json');support=[anchors['templates'][str(c)] for c in counts]
    check(min(support)>0 and anchors['conflict']==0)
    note='两条等位基因均有跨越重复区的读段支持。'
    if min(support)==1:
        note=f'{counts[support.index(1)]} 次这一结果仅有 1 个完整匹配两侧序列的片段支持，证据较弱，建议复核。'
    msg={'label':'正常范围（研究估计）','interpretation':'根据本次测序数据估计，您的 HTT 基因 CAG 重复次数在正常范围内。',
         'locus_record':f'两条等位基因的 CAG 重复次数估计分别为 {counts[0]} 次和 {counts[1]} 次。','quality_note':note,
         'scope':'本结果来自已有短读长全基因组测序数据的专项分析，不替代临床确证检测。'}
    return dict(score=float(max(counts)),status='computed',reason=None,observed_loci=2,band=None,
        detail=dict(repeat_counts=counts,confidence_intervals=ci,coverage=dp,spanning_reads=sp,anchor_templates=support,
                    method='ExpansionHunter v5.0.0',reference='GRCh38',region=v['ReferenceRegion'],repeat_unit='CAG',
                    evidence_sha256=digest(loc/(name+'.json')),vcf_sha256=digest(loc/(name+'.vcf'))),
        htt_display=msg)
