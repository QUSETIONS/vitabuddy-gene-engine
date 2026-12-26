"""Match score endpoints and join PGS performance rows to exact sample-set IDs.

A sample-set score field can contain a comma-separated list of multiple PGS
IDs. Never equate a cross-trait performance row to a disease-specific model.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile
from import_clinvar_retrieval_v1 import decode_name

MODELS={'PGS000133','PGS002786','PGS000327','PGS003753'}
TERMS=['autism','attention deficit','schizophrenia','bipolar','gallbladder cancer','obsessive','dyslexia','amyotrophic','restless']


def join_performance(performance,samples,models):
    selected=[r for r in performance if r['Evaluated Score'] in models]
    ids={r['PGS Sample Set (PSS)'] for r in selected}
    matching=[r for r in samples if r['PGS Sample Set (PSS)'] in ids]
    by_id={r['PGS Sample Set (PSS)']:r for r in matching}
    if len(by_id)!=len(matching):raise ValueError('duplicate_sample_set_identity')
    for row in selected:
        sample=by_id.get(row['PGS Sample Set (PSS)'])
        if sample is None:raise ValueError('evaluation_sample_set_missing')
        if row['Evaluated Score'] not in {v.strip() for v in sample['Polygenic Score (PGS) ID'].split(',')}:
            raise ValueError('evaluated_score_not_in_sample_set_score_list')
    return {'performance_rows':selected,'evaluation_sample_rows':matching,'performance_count':len(selected),
        'sample_set_row_count':len(matching),'PGS_ids':sorted(models),'unmatched_PSS':[],
        'join_key':'PGS Sample Set (PSS); original comma-separated evaluated score list retained',
        'clinical_calibration_established':False}


def run(archive,inventory,output):
    known={r['file']:r for r in json.loads(inventory.read_text())};sources=[]
    with zipfile.ZipFile(archive) as z:
        files={decode_name(i):i for i in z.infolist() if not i.is_dir()}
        def table(suffix):
            names=[n for n in files if n.endswith('/PGS_全量元数据/'+suffix)]
            if len(names)!=1:raise ValueError('unique_metadata_member_required')
            name=names[0];raw=z.read(files[name]);digest=hashlib.sha256(raw).hexdigest()
            if digest!=known[name]['sha256']:raise ValueError('metadata_source_hash_mismatch')
            sources.append({'source_member':name,'sha256':digest})
            return list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
        scores=table('pgs_all_metadata_scores.csv')
        candidates={term:[r for r in scores if term in ' '.join(r.get(k,'') for k in
            ['Reported Trait','Mapped Trait(s) (EFO label)']).lower()] for term in TERMS}
        result=join_performance(table('pgs_all_metadata_performance_metrics.csv'),
            table('pgs_all_metadata_evaluation_sample_sets.csv'),MODELS)
    output.mkdir(exist_ok=True,parents=True);result['source_members']=sources
    (output/'健康缺口_现有模型精确端点检索.json').write_text(json.dumps(candidates,ensure_ascii=False,indent=2)+'\n')
    (output/'四套PGS_表现与评估人群关联.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PGS_EVIDENCE_JOINED',result['performance_count'],result['sample_set_row_count'],
        'UNMATCHED_PSS='+str(len(result['unmatched_PSS'])))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',required=True,type=Path)
    p.add_argument('--inventory',required=True,type=Path);p.add_argument('--output',required=True,type=Path)
    a=p.parse_args();run(a.archive,a.inventory,a.output)
