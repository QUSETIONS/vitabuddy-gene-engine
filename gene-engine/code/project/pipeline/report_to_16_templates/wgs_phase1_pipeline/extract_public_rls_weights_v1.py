"""Extract native public RLS weight objects without running an R closure.

Keep EA/OA explicit: the alphabetically encoded UID does NOT specify the effect
allele. No coordinate liftover, allele swap, model registration or prediction.
"""
from __future__ import annotations
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import zipfile
from run_research_scores_v1 import _atomic_write


def validate_rows(records,uid_list):
    if len(records)!=216 or len(uid_list)!=216:raise ValueError("complete_author_216_rows_required")
    if [r["uid"] for r in records]!=uid_list or len(set(uid_list))!=216:raise ValueError("source_UID_order_or_uniqueness_mismatch")
    for row in records:
        if not re.fullmatch(r"rs[0-9]+",row["rsid"]):raise ValueError("explicit_source_rsid_required")
        chrom,position,a,b=row["uid"].split("_")
        if int(chrom)!=row["CHR"] or int(position)!=row["BP"] or {a,b}!={row["EA"],row["OA"]}:
            raise ValueError("source_coordinate_or_allele_identity_mismatch")
        if not 1<=row["CHR"]<=22 or row["BP"]<=0:raise ValueError("source_autosomal_positive_coordinate_required")
        if row["EA"]==row["OA"] or any(not re.fullmatch(r"[ACGT]+",row[k]) for k in ("EA","OA")):
            raise ValueError("explicit_distinct_source_alleles_required")
        if not math.isfinite(row["BETA"]):raise ValueError("finite_source_weight_required")


def extract(path,output):
    import rdata
    source_receipt=json.loads(path.with_name(path.name+'.receipt.json').read_text())
    source_bytes=path.read_bytes()
    if (source_receipt['source_url']!='https://zenodo.org/api/records/10804907/files/PRS_models.zip/content'
        or len(source_bytes)!=source_receipt['bytes']
        or hashlib.sha256(source_bytes).hexdigest()!=source_receipt['sha256']):
        raise ValueError('downloaded_author_archive_identity_mismatch')
    with zipfile.ZipFile(path) as archive:
        serialized=archive.read("PRS_model_set_bin.rda")
        readme=archive.read("README").decode("utf-8")
    if "hg19" not in readme:raise ValueError("source_build_statement_required")
    parsed=rdata.parser.parse_data(serialized);obj=parsed.object;selected={}
    while obj.info.type.name=="LIST":
        value,next_object=obj.value
        name=str(rdata.conversion.convert(obj.tag))
        if name in ("beta_meta_sexdif_add","snp_uid_list_sexdif"):
            selected[name]=rdata.conversion.convert(value)
        # In particular predict_rls (an R closure) is never converted or called.
        obj=next_object
    frame=selected["beta_meta_sexdif_add"];frame.columns=[str(c) for c in frame.columns]
    records=frame.to_dict(orient="records");uids=[str(s) for s in selected["snp_uid_list_sexdif"]]
    validate_rows(records,uids)
    output.mkdir(parents=True,exist_ok=True)
    csv_path=output/"RLS_216_原始位点权重_hg19.csv"
    # Binary R double precision is retained. Hex values in the JSON provide an
    # exact independent round-trip, not a claim about additional study precision.
    frame.to_csv(csv_path,index=False,float_format="%.17g",encoding="utf-8-sig")
    variants=[]
    for row in records:
        variants.append({"rsid":row["rsid"],"source_uid":row["uid"],"source_chromosome":row["CHR"],
            "source_position":row["BP"],"effect_allele":row["EA"],"other_allele":row["OA"],
            "source_beta":repr(row["BETA"]),"source_beta_float64_hex":row["BETA"].hex(),
            "weight_type":"source_additive_BETA_not_calibrated_current_disease_probability"})
    signs=Counter("positive" if v["BETA"]>0 else "negative" if v["BETA"]<0 else "zero" for v in records)
    receipt={"source_zip_sha256":hashlib.sha256(source_bytes).hexdigest(),"source_download_receipt_verified":True,
        "source_RData_sha256":hashlib.sha256(serialized).hexdigest(),"source_object":"beta_meta_sexdif_add",
        "rdata_parser_version":rdata.__version__,"source_build":"hg19_GRCh37",
        "source_rows":216,"source_uid_order_verified":True,"source_effect_column":"EA_not_first_UID_allele",
        "weight_sign_counts":dict(signs),"complex_allele_rows":sum(len(r['EA'])>1 or len(r['OA'])>1 for r in records),
        "CSV_sha256":hashlib.sha256(csv_path.read_bytes()).hexdigest(),"author_prediction_code_executed":False,
        "coordinate_verified":False,"input_method_equivalence_verified":False,"model_registered":False,
        "patient_data_read":False,"commercial_license_cleared":False,"allow_user_delivery":False,
        "next_step":"review_author_endpoint_and_dosage_method_then_prove_all_GRCh38_allele_mappings_before_registration"}
    _atomic_write(output/"RLS_216_来源与核查.json",{"receipt":receipt,"variants":variants})
    print(__import__('json').dumps(receipt,ensure_ascii=False),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-zip",type=Path,required=True);p.add_argument("--output-directory",type=Path,required=True)
    args=p.parse_args();extract(args.source_zip,args.output_directory)


if __name__=="__main__":main()
