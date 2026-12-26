"""Independently admit reviewed fixed assets; one public model error is not global."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import subprocess
from import_reviewed_pgs_asset_v1 import build
from run_research_scores_v1 import _atomic_write


def admit_batch(args, importer=build):
    reviews=json.loads(args.reviews.read_text())
    if reviews.get("schema_version")!="reviewed-pgs-research-assets-v1" or not reviews.get("models"):
        raise ValueError("reviewed_models_required")
    identities=[r["pgs_id"] for r in reviews["models"]]
    if len(set(identities))!=len(identities): raise ValueError("duplicate_public_model_id")
    args.output_directory.mkdir(parents=True,mode=0o700,exist_ok=False)
    admitted, receipts=[],[]
    for review in reviews["models"]:
        pgs=review["pgs_id"]
        try:
            importer(argparse.Namespace(reviews=args.reviews,pgs_id=pgs,
                asset=args.assets_directory/(pgs+"_hmPOS_GRCh38.txt.gz"),reference=args.reference,
                dbsnp=args.dbsnp,registry=args.registry,policy=args.policy,
                output_dir=args.output_directory/pgs,indel_reviews=None))
            admitted.append(review)
            receipts.append({"pgs_id":pgs,"condition_id":review["condition_id"],"coordinate_verified":True})
        except (ValueError, OSError, subprocess.SubprocessError) as error:
            receipts.append({"pgs_id":pgs,"condition_id":review["condition_id"],"coordinate_verified":False,
                             "public_asset_error":type(error).__name__+":"+str(error)[:700]})
        print(json.dumps(receipts[-1]),flush=True)
    _atomic_write(args.output_directory/"admitted.reviews.json",{**reviews,"models":admitted})
    _atomic_write(args.output_directory/"batch_admission.public.json",{"models_checked":len(receipts),
        "models_admitted":len(admitted),"receipts":receipts,"patient_data_read":False,
        "weights_changed":False,"loci_dropped":0,"clinical_risk_generated":False})
    return receipts


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("reviews","assets-directory","reference","dbsnp","registry","policy","output-directory"):
        p.add_argument("--"+name,type=Path,required=True)
    admit_batch(p.parse_args())


if __name__=="__main__":main()
