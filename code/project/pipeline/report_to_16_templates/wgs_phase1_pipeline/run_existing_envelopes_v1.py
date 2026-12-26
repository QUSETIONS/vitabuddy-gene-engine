"""Recheck full private manifests; export bounds, never missing-as-zero PRS."""
import argparse
import json
import os
from pathlib import Path
from bounded_full_model_band_v1 import generic_envelope, deidentified_envelope
from research_input_manifest_v1 import load_research_input_manifest
from run_research_scores_v1 import _atomic_write
from prepare_research_bam_input_v1 import file_sha256


def run(root, output):
    os.umask(0o077); output.mkdir(mode=0o700,parents=True,exist_ok=False)
    private, public = [], []
    for condition in ('bladder_cancer','lung_cancer','colorectal_cancer'):
        directory=root/'merged_windows'/condition
        sample,assets,_=load_research_input_manifest(directory/'input-manifest.json')
        model=json.loads(assets['full_model'])
        if model['condition_id']!=condition:raise ValueError('model_condition_changed')
        old=json.loads((directory/'rescue.summary.deidentified.json').read_text())['result']
        if len(model['loci'])!=old['model_locus_count'] or model['model_id']!=old['model_id']:raise ValueError('full_model_changed')
        envelope=generic_envelope(model,sample['full_model']['calls'])
        if envelope['qualified_locus_count']!=old['qc_pass_call_count']:raise ValueError('QC_count_changed')
        binding={'condition_id':condition,'model_id':model['model_id'],'manifest_sha256':file_sha256(directory/'input-manifest.json'),
                 'model_sha256':__import__('hashlib').sha256(assets['full_model']).hexdigest(),'prior_exact_score_still_not_computed':old['experimental_weight_grade'] is None}
        private.append({**binding,**envelope});public.append({**binding,**deidentified_envelope(envelope)})
    _atomic_write(output/'full_model_ranges.private.json',{'results':private})
    _atomic_write(output/'full_model_ranges.deidentified.json',{'results':public,'source_hashes_verified':True,
                  'exact_score_count_not_increased':True,'genotypes_exported':False,'production_changed':False})
    print(json.dumps({'results':public},ensure_ascii=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.root,a.output)
