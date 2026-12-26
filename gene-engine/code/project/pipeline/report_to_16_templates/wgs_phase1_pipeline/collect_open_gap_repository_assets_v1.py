"""Save bounded public repository files for gaps not covered by fixed PGS assets.

Author code is never executed. Top-SNP summary statistics and predictive model
code are not relabeled as validated complete PGS weights or personal risk.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import zipfile
from collect_gap_sources_batch_v1 import snapshot
from run_research_scores_v1 import _atomic_write


def zip_inventory(path):
    with zipfile.ZipFile(path) as archive:
        entries=archive.infolist()
        if sum(e.file_size for e in entries)>150_000_000:
            raise ValueError("archive_exceeds_inspection_budget")
        bad=archive.testzip()
        if bad:raise ValueError("archive_CRC_failed:"+bad)
        return [{"name":e.filename,"uncompressed_bytes":e.file_size} for e in entries]


def build(root):
    root.mkdir(parents=True,exist_ok=True);findings=[]
    # Repository and content URLs were read from the original papers and their
    # public repository records, not guessed from a different phenotype.
    rls={"condition":"restless_legs_syndrome","publication":"https://www.nature.com/articles/s41588-024-01763-1",
        "record_url":"https://zenodo.org/records/10804907","assets":[],"model_registered":False}
    try:
        path,receipt=snapshot(root,"gap_repositories/rls/record.json","https://zenodo.org/api/records/10804907")
        record=json.loads(path.read_text());rls["metadata_receipt"]=receipt;rls["repository_license"]=record["metadata"].get("license")
        for row in record["files"]:
            if row["key"] not in ("PRS_models.zip","sumstats_10K.zip"):continue
            file_path,rec=snapshot(root,"gap_repositories/rls/"+row["key"],row["links"]["self"],10_000_000)
            if file_path.stat().st_size!=row["size"] or hashlib.md5(file_path.read_bytes()).hexdigest()!=row["checksum"].split(":")[-1]:
                raise ValueError("repository_file_checksum_or_size_mismatch")
            rls["assets"].append({"file":str(file_path.relative_to(root)),"receipt":rec,
                "upstream_checksum_verified":True,"zip_CRC_verified":True,"archive_members":zip_inventory(file_path),
                "source_kind":"author_prediction_model_code_requires_inspection" if row["key"]=="PRS_models.zip" else "top_10000_GWAS_SNPs_not_complete_PGS"})
        rls["status"]="repository_files_downloaded_not_model_admission"
    except Exception as error:rls.update(status="repository_collection_failed",error=type(error).__name__+":"+str(error))
    findings.append(rls)
    dys={"condition":"dyslexia","publication":"https://www.nature.com/articles/s41588-022-01192-y",
        "record_url":"https://doi.org/10.7488/ds/3465","assets":[],"model_registered":False}
    files={"top_10K_variants_for_publication.txt":"b7fd7fc7-3e45-45de-a7d8-903154c9459d",
           "end_user_licence.bin":"fcb3a72d-7ca5-4c00-ae60-416eb8a5a612",
           "depositor_agreement.bin":"8b9fc227-7aa1-47ea-a9fc-5d73764300d7"}
    try:
        _,rec=snapshot(root,"gap_repositories/dyslexia/record.html","https://datashare.ed.ac.uk/items/94b8a2e6-4f8d-4bb4-aba4-3e598a3c5df9")
        dys["metadata_receipt"]=rec
        for name,identity in files.items():
            path,receipt=snapshot(root,"gap_repositories/dyslexia/"+name,"https://datashare.ed.ac.uk/bitstreams/"+identity+"/download",10_000_000)
            dys["assets"].append({"file":str(path.relative_to(root)),"receipt":receipt,
                "source_kind":"top_10000_GWAS_SNPs_not_complete_PGS" if name.endswith('.txt') else "source_terms_for_review_not_authorization"})
        dys["status"]="public_top_SNP_source_and_terms_downloaded"
    except Exception as error:dys.update(status="repository_collection_failed",error=type(error).__name__+":"+str(error))
    findings.append(dys)
    ocd={"condition":"ocd","publication":"https://www.nature.com/articles/s41588-025-02189-z",
         "record_url":"https://doi.org/10.6084/m9.figshare.28707155","model_registered":False}
    try:
        _,rec=snapshot(root,"gap_repositories/ocd/PGC_download_index.html","https://pgc.unc.edu/for-researchers/download-results/")
        ocd["PGC_index_receipt"]=rec
        path,rec=snapshot(root,"gap_repositories/ocd/record.json","https://api.figshare.com/v2/articles/28707155")
        record=json.loads(path.read_text());ocd["repository_receipt"]=rec;ocd["files_metadata"]=record.get("files",[])
        ocd["status"]="repository_metadata_saved_no_weight_file_download"
    except Exception as error:ocd.update(status="direct_repository_unavailable_source_link_retained",error=type(error).__name__+":"+str(error))
    findings.append(ocd)
    summary={"items":findings,"author_code_executed":False,"training_performed":False,
             "patient_data_read":False,"model_registry_changed":False,"allow_user_delivery":False}
    _atomic_write(root/"缺口病种公开仓库文件.json",summary)
    print(json.dumps({i["condition"]:{"status":i["status"],"downloaded_assets":len(i.get("assets",[]))} for i in findings},ensure_ascii=False),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-directory",type=Path,required=True)
    build(parser.parse_args().output_directory)


if __name__=="__main__":main()
