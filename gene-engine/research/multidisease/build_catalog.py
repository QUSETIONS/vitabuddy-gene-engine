"""Snapshot three source-template inventories and bind reviewed research assets."""
import csv, json, hashlib
from pathlib import Path

D = Path(__file__).resolve().parent
W = D.parents[1] / "code"
sources = [("健康风险", "polygenic_susceptibility"),
           ("遗传性疾病", "germline_finding"),
           ("感染抗性", "infection_or_host_response_requires_endpoint_review")]
assets = {
    "esophageal_cancer": ("PGS005160", "Esophageal cancer", 11, "beta"),
    "gastric_cancer": ("PGS005161", "Stomach cancer", 12, "beta"),
    "lung_cancer": ("PGS005163", "Lung cancer", 42, "beta"),
    "colorectal_cancer": ("PGS004240", "Colorectal cancer", 89, "log(OR)"),
    "alzheimers_disease": ("PGS004863", "Alzheimer's disease", 74, "log(OR)"),
    "type_2_diabetes_mellitus": ("PGS004225", "Type 2 diabetes", 46, "beta"),
    "multiple_myeloma": ("PGS003450", "Multiple myeloma", 24, "log(OR)"),
    "neuroblastoma": ("PGS002261", "Neuroblastoma", 22, "log(OR)"),
}
catalog = {}
hashes = {}
for template, target in sources:
    p = W/"project/frontend/src/data/gene-report"/(template+".json")
    hashes[template] = hashlib.sha256(p.read_bytes()).hexdigest()
    items = next(iter(json.loads(p.read_text()).values()))["categories"]
    for cat in items:
        for row in cat["traits"]:
            cid = row["trait_id"]
            if cid in catalog:
                raise ValueError("duplicate_catalog_id:"+cid)
            catalog[cid] = {"name":row["name_cn"],"template":template,"target":target}

catalog["type_2_diabetes_mellitus"] = {"name":"2 型糖尿病","template":"补充研究候选","target":"polygenic_susceptibility"}
for cid,(pgs,trait,n,weight) in assets.items():
    import os
    file = Path(os.environ.get("VB_PGS_ASSETS", D / "assets"))/(pgs+"_hmPOS_GRCh38.txt.gz")
    catalog[cid]["asset"] = dict(id=pgs, trait=trait, n=n, weight=weight,
                                sha256=hashlib.sha256(file.read_bytes()).hexdigest())

for cid, assay in {"huntingtons_disease":"HTT_repeat", "sma":"SMN1_copy_number",
                   "dmd":"DMD_SNV_indel_and_exon_CNV"}.items():
    catalog[cid]["assay_required"] = assay
snapshot = {"schema":"multidisease-research-catalog-1","source_template_sha256":hashes,
            "conditions":catalog}
(D/"catalog.json").write_text(json.dumps(snapshot, ensure_ascii=False, indent=2)+"\n")
with (D/"病种路线清单.csv").open("w",encoding="utf-8-sig",newline="") as f:
    w=csv.writer(f)
    w.writerow(["ID","名称","来源","目标","研究评分候选","需专用检测"])
    for cid,c in catalog.items():
        w.writerow([cid,c["name"],c["template"],c["target"],c.get("asset",{}).get("id",""),c.get("assay_required","")])
print(f"CATALOG PASS entries={len(catalog)} score_assets={len(assets)}")
