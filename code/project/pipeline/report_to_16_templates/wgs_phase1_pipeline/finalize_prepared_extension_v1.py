"""Finalize intact model inputs after an isolated preparation failure.

Never consumes a partial caller VCF. All usable inputs go through the existing
hash-bound genetic runner; unprepared models remain explicitly unavailable.
"""
from __future__ import annotations
import argparse
import copy
import json
import os
from pathlib import Path
from extend_single_sample_models_v1 import verify_preserved_results
from run_genetic_only_round_v1 import run_round
from run_research_scores_v1 import _atomic_write
from single_sample_all_templates_v1 import (build_item_catalog,build_item_registry,build_single_sample_report,sha)


def finalize(args):
    os.umask(0o077)
    base,root=args.base_run,args.prepared_run
    selection=json.loads((base/"selection.private.json").read_text())
    source=args.source_provenance.read_bytes()
    if selection["source_alignment_provenance_sha256"]!=sha(source) or selection["private_sample_alias"]!=args.sample_alias:
        raise ValueError("original_source_selection_mismatch")
    trace=json.loads(source);bam=Path(trace["source_bam"]);stat=bam.stat()
    if str(bam)!=selection["source_bam"] or stat.st_size!=trace["source_bam_size"] or stat.st_mtime_ns!=trace["source_bam_mtime_ns"]:
        raise ValueError("original_BAM_changed")
    destination=root/"finalized"
    destination.mkdir(mode=0o700,exist_ok=False)
    templates={p.name:p.read_bytes() for p in (root/"current_templates").glob("*.json")}
    catalog=build_item_catalog(templates)
    previous_registry=json.loads((base/"item_registry.public.json").read_text())
    if catalog["template_hashes"]!=previous_registry["template_hashes"]:raise ValueError("base_template_hash_changed")
    reviews=json.loads(args.admitted_reviews.read_text())
    bundle=json.loads((base/"jobs.private.json").read_text())
    bindings={i["binding"]["condition_id"]:{k:i["binding"][k] for k in ("model_file_sha256","input_key")}
              for i in previous_registry["items"] if "binding" in i}
    receipt=[]
    for review in reviews["models"]:
        condition,pgs=review["condition_id"],review["pgs_id"]
        if condition in bindings:raise ValueError("existing_condition_must_not_be_replaced")
        model=root/"models"/pgs/"model.json";spec=json.loads(model.read_text());digest=sha(model.read_bytes())
        if spec["condition_id"]!=condition or spec["source_provenance"]["source_score_sha256"]!=review["source_sha256"]:
            raise ValueError("admitted_model_identity_mismatch")
        key=pgs.lower(); bindings[condition]={"model_file_sha256":digest,"input_key":key}
        manifest=root/"inputs"/pgs/"input-manifest.json"
        if manifest.exists():
            bundle["jobs"].append({"manifest":str(manifest),"input_key":key,"model":str(model),"model_file_sha256":digest})
            receipt.append({"pgs_id":pgs,"prepared_input_available":True})
        else:
            # Do not inspect or reuse any caller output from a failed process.
            receipt.append({"pgs_id":pgs,"prepared_input_available":False,"reason":"preparation_failed_no_complete_manifest"})
    private,technical=run_round(bundle)
    preserved=verify_preserved_results(json.loads((base/"genetic_round/round.private.json").read_text()),private,args.sample_alias)
    registry=build_item_registry(catalog,bindings)
    documents,_,summary=build_single_sample_report(templates,registry,private,args.sample_alias)
    reports=destination/"all_16_reports";reports.mkdir(mode=0o700)
    output_hashes={}
    for name,document in documents.items():
        path=reports/name;_atomic_write(path,document);output_hashes[name]=sha(path.read_bytes())
    _atomic_write(destination/"round.private.json",private)
    _atomic_write(destination/"jobs.private.json",bundle)
    _atomic_write(destination/"item_registry.public.json",registry)
    _atomic_write(destination/"model_bindings.public.json",bindings)
    _atomic_write(reports/"technical.summary.json",summary)
    _atomic_write(reports/"manifest.private.json",{"source_template_hashes":catalog["template_hashes"],
        "output_hashes":output_hashes,"patient_data_export_allowed":False})
    verification={"item_count":summary["item_count"],"template_count":summary["template_count"],
        "registered_health_models":len(bindings),"executed_health_models":len(private["results"]),
        "existing_results_preserved":preserved,"scored_item_count":summary["scored_item_count"],
        "graded_item_count":summary["graded_item_count"],"preparation_receipts":receipt,
        "background_status":"deferred_by_request","partial_caller_outputs_consumed":False,
        "allow_user_delivery":False,"patient_values_included":False}
    _atomic_write(destination/"verification.public.json",verification)
    print(json.dumps(verification),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("base-run","prepared-run","admitted-reviews","source-provenance"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--sample-alias",required=True)
    finalize(parser.parse_args())


if __name__=="__main__":main()
