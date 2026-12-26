"""Batch-discover and snapshot public assets. Discovery never registers a model.

Only public inputs are used. Hash-pinned older downloads can be reused without
copying. Exact endpoint/ancestry/allele review and commercial permission remain
separate from keyword matches, successful downloads and structural inspection.
"""
from __future__ import annotations
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request

from build_monogenic_source_inventory_v1 import SEARCH_TERMS
from collect_public_rule_assets_v1 import inspect_score
from run_research_scores_v1 import _atomic_write

PGS_METADATA = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/pgs_all_metadata_scores.csv"
PANEL_API = "https://panelapp.genomicsengland.co.uk/api/v1/panels/"
RELEASE_API = "https://api.github.com/repos/PharmGKB/PharmCAT/releases/latest"
# Explicit broader source panels discovered in this fixed public catalogue.
# These are discovery links, not assertions that all genes apply to the item.
BROAD_PANEL_NAMES = {
    "autosomal_dominant_spastic_ataxia": ["Hereditary ataxia", "Hereditary ataxia, adult onset"],
    "emery_dreifuss_muscular_dystrophy": ["Limb girdle muscular dystrophies, myofibrillar myopathies and distal myopathies"],
    "huntingtons_disease": ["Hereditary ataxia, adult onset"],
    "mcc2d": ["Undiagnosed metabolic disorders"],
    "cpt_deficiency": ["Undiagnosed metabolic disorders", "Rhabdomyolysis and metabolic muscle disorders"],
    "maple_syrup_urine_disease": ["Undiagnosed metabolic disorders"],
    "thalassemia": ["Sickle cell, thalassaemia and other haemoglobinopathies"],
    "hemophilia": ["Inherited bleeding disorders", "Bleeding and platelet disorders"],
    "scid": ["Primary immunodeficiency or monogenic inflammatory bowel disease"],
    "marfan_syndrome": ["Thoracic aortic aneurysm or dissection (GMS)"],
    "retinitis_pigmentosa": ["Retinal disorders"],
    "usher_syndrome": ["Retinal disorders", "Monogenic hearing loss"],
    "leber_congenital_amaurosis": ["Retinal disorders"],
    "21_hydroxylase_deficiency": ["Congenital adrenal hyperplasia"],
    "17_alpha_hydroxylase_deficiency": ["Congenital adrenal hyperplasia"],
    "pkd": ["Cystic kidney disease", "Cystic renal disease"],
    "tufting_enteropathy": ["Intestinal failure or congenital diarrhoea"],
}
GWAS_GAPS = {
    "gallbladder_cancer": "Gallbladder cancer", "ocd": "Obsessive-compulsive disorder",
    "dyslexia": "Dyslexia", "restless_legs_syndrome": "Restless legs syndrome",
    "als": "Amyotrophic lateral sclerosis",
}
HEALTH_ALIASES = {
    "alzheimers_disease": ["alzheimer disease", "alzheimer's disease"],
    "parkinsons_disease": ["parkinson disease", "parkinson's disease"],
    "ocd": ["obsessive compulsive disorder", "obsessive-compulsive disorder"],
    "als": ["amyotrophic lateral sclerosis"],
    "adhd": ["attention deficit hyperactivity disorder", "attention-deficit/hyperactivity disorder"],
    "autism": ["autism spectrum disorder"],
    "renal_cancer": ["kidney cancer", "renal cell carcinoma"],
    "major_depressive_disorder": ["major depression", "major depressive disorder"],
}


def normalize(value):
    value = str(value or "").lower().replace("’", "'")
    return re.sub(r"[^a-z0-9]+", " ", value).strip()


def digest(content):
    return hashlib.sha256(content).hexdigest()


def get_bytes(url, max_bytes=20_000_000):
    request = urllib.request.Request(url, headers={"User-Agent": "VitaBuddy-public-gap-collection/1"})
    for attempt in range(3):
        try:
            response = urllib.request.urlopen(request, timeout=40)
            break
        except urllib.error.HTTPError as error:
            if error.code != 429 or attempt == 2: raise
            retry = error.headers.get("Retry-After", "10")
            if not retry.isdecimal() or int(retry) > 30: raise
            time.sleep(max(1, int(retry)))
    with response:
        declared = response.headers.get("Content-Length", "")
        if declared.isdecimal() and int(declared) > max_bytes:
            raise ValueError("source_exceeds_explicit_download_budget")
        chunks = []; total = 0
        while True:
            block = response.read(min(1024 * 1024, max_bytes + 1 - total))
            if not block: break
            chunks.append(block); total += len(block)
            if total > max_bytes: raise ValueError("source_exceeds_explicit_download_budget")
        content = b"".join(chunks)
        if len(content) > max_bytes:
            raise ValueError("source_exceeds_explicit_download_budget")
        if declared.isdecimal() and len(content) != int(declared):
            raise ValueError("incomplete_source_download")
        return content, {"source_url": url, "resolved_url": response.geturl(), "bytes": len(content),
                         "sha256": digest(content), "last_modified": response.headers.get("Last-Modified")}


def snapshot(root, relative, url, max_bytes=20_000_000):
    path = root / relative
    receipt = path.with_name(path.name + ".receipt.json")
    if path.exists() and receipt.exists():
        recorded = json.loads(receipt.read_text())
        if recorded["source_url"] != url or digest(path.read_bytes()) != recorded["sha256"]:
            raise ValueError("cached_public_source_identity_changed")
        return path, recorded
    content, recorded = get_bytes(url, max_bytes)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    _atomic_write(receipt, recorded)
    return path, recorded


def score_candidate(row):
    return {"pgs_id": row["Polygenic Score (PGS) ID"], "reported_trait": row["Reported Trait"],
            "mapped_traits": row["Mapped Trait(s) (EFO label)"],
            "variant_count": int(row["Number of Variants"]),
            "weight_type": row["Type of Variant Weight"], "doi": row["Publication (doi)"],
            "release_date": row["Release Date"], "license_terms": row["License/Terms of Use"],
            "evaluation_ancestry": row["Ancestry Distribution (%) - PGS Evaluation"],
            "commercial_license_cleared": False, "endpoint_reviewed": False,
            "coordinate_verified": False, "rule_registered": False}


def match_scores(aliases, rows):
    names = {normalize(a) for a in aliases if a and len(normalize(a)) >= 4}
    matches = []
    for row in rows:
        reported = normalize(row["Reported Trait"])
        mapped = {normalize(t) for t in row["Mapped Trait(s) (EFO label)"].split("|")}
        if reported in names or names & mapped:
            record = score_candidate(row)
            record["match_kind"] = "exact_normalized_reported_or_mapped_label_requires_endpoint_review"
            matches.append(record)
    return matches


def health_collection(args, root, inventory):
    metadata, receipt = snapshot(root, "pgs/pgs_all_metadata_scores.csv", PGS_METADATA)
    rows = list(csv.DictReader(io.StringIO(metadata.read_text(encoding="utf-8-sig"))))
    ids = [r["Polygenic Score (PGS) ID"] for r in rows]
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate_PGS_metadata_identity")
    old = json.loads(args.old_registry.read_text())
    reused = {e["pgs_id"]: e for g in old.values() for e in g["entries"] if e.get("downloaded")}
    registered = {i["item_id"] for i in json.loads(args.health_registry.read_text())["items"] if "binding" in i}
    findings, selected = [], {}
    for item in (i for i in inventory["items"] if i["template_name"] == "健康风险"):
        aliases = [item["trait_id"].replace("_", " "), *HEALTH_ALIASES.get(item["trait_id"], [])]
        aliases.extend(e["reported_trait"] for e in old.get(item["trait_id"], {}).get("entries", []))
        candidates = match_scores(aliases, rows)
        candidates.sort(key=lambda c: ("East Asian" not in c["evaluation_ancestry"], c["variant_count"], c["pgs_id"]))
        for candidate in candidates:
            identity = candidate["pgs_id"]
            if identity in reused:
                path = args.old_scores / (identity + "_hmPOS_GRCh38.txt.gz")
                if not path.exists() or digest(path.read_bytes()) != reused[identity]["downloaded"]["sha256"]:
                    raise ValueError("old_score_asset_hash_mismatch")
                candidate.update(file_status="reused_verified_existing_source", existing_path=str(path),
                                 source_sha256=reused[identity]["downloaded"]["sha256"])
            else:
                candidate["file_status"] = "metadata_found_not_downloaded"
        if item["item_id"] not in registered:
            small = [c for c in candidates if c["pgs_id"] not in reused and c["variant_count"] <= args.max_variant_rows]
            for c in small[:args.models_per_condition]:
                selected[c["pgs_id"]] = c
        findings.append({"item_id": item["item_id"], "trait_id": item["trait_id"], "name_cn": item["name_cn"],
                         "already_registered": item["item_id"] in registered, "aliases": aliases,
                         "candidates": candidates, "absence_scope": "this_public_metadata_snapshot_only"})
    def download(candidate):
        identity = candidate["pgs_id"]
        url = ("https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/" + identity +
               "/ScoringFiles/Harmonized/" + identity + "_hmPOS_GRCh38.txt.gz")
        try:
            path, rec = snapshot(root, "pgs/scoring_files/" + identity + "_hmPOS_GRCh38.txt.gz", url, 8_000_000)
            audit = inspect_score(path)
            return identity, {"file_status": "new_source_downloaded_and_structurally_audited", "file":str(path.relative_to(root)),
                              "source_receipt": rec, "structural_audit": audit}
        except Exception as error:
            return identity, {"file_status": "download_or_audit_failed", "error": type(error).__name__ + ":" + str(error)}
    results = {}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for identity, rec in pool.map(download, selected.values()):
            results[identity] = rec
            print(json.dumps({"phase":"PGS_source", "id":identity, "status":rec["file_status"]}), flush=True)
    for item in findings:
        for candidate in item["candidates"]:
            if candidate["pgs_id"] in results: candidate.update(results[candidate["pgs_id"]])
    _atomic_write(root / "健康病种批量候选.json", {"metadata_receipt":receipt, "catalog_score_count":len(rows), "items":findings,
        "new_downloads":len([r for r in results.values() if r["file_status"]=="new_source_downloaded_and_structurally_audited"]),
        "download_failures":len([r for r in results.values() if r["file_status"]=="download_or_audit_failed"]), "patient_data_read":False})
    # Trait names are queried independently: they are not mapped to diseases or
    # clinical laboratory values simply because a PGS label happens to match.
    traits = []
    for item in inventory["items"]:
        if item["template_name"] in ("健康风险", "遗传性疾病", "药物指南"): continue
        aliases = [str(item.get("trait_id") or "").replace("_", " "), str(item.get("index_id") or "").replace("_", " ")]
        matches = match_scores(aliases, rows)
        traits.append({"item_id":item["item_id"],"name_cn":item["name_cn"],"semantic":item["semantic"],
                       "aliases":aliases,"candidates":matches,"rule_registered":False})
    _atomic_write(root / "其他特征PGS批量检索.json", {"items":traits,"item_count":len(traits),"patient_data_read":False})
    return {"metadata_scores":len(rows),"health_items_queried":len(findings),
            "unregistered_health_items_queried":sum(not i["already_registered"] for i in findings),
            "health_items_with_candidates":sum(bool(i["candidates"]) for i in findings),
            "new_PGS_files":sum(r["file_status"]=="new_source_downloaded_and_structurally_audited" for r in results.values()),
            "PGS_download_failures":sum(r["file_status"]=="download_or_audit_failed" for r in results.values()),
            "other_trait_items_queried":len(traits),"other_trait_items_with_candidate":sum(bool(i["candidates"]) for i in traits)}


def pharmcat_collection(args, root, inventory):
    release_path, _ = snapshot(root,"pharmcat/latest_release.json",RELEASE_API)
    release = json.loads(release_path.read_text()); tag = release["tag_name"]
    tree_url = "https://api.github.com/repos/PharmGKB/PharmCAT/git/trees/" + tag + "?recursive=1"
    tree_path, _ = snapshot(root,"pharmcat/release_tree.json",tree_url)
    tree = json.loads(tree_path.read_text())
    if tree.get("truncated"): raise ValueError("incomplete_upstream_release_tree")
    commit = tree["sha"]; base = "https://raw.githubusercontent.com/PharmGKB/PharmCAT/" + commit + "/"
    prefix = "src/main/resources/org/pharmgkb/pharmcat/"
    files = [r for r in tree["tree"] if r["type"]=="blob" and (
        r["path"]=="LICENSE" or r["path"]==prefix+"reporter/prescribing_guidance.json" or
        r["path"].startswith(prefix+"definition/alleles/") or r["path"].startswith(prefix+"phenotype/"))]
    outcomes = []
    def collect(row):
        relative = "pharmcat/assets/" + row["path"]
        try:
            path, rec = snapshot(root,relative,base+row["path"],25_000_000)
            if len(path.read_bytes())!=row["size"]:raise ValueError("upstream_tree_file_size_mismatch")
            return {"status":"downloaded", "path":relative, "receipt":rec}
        except Exception as error:return {"status":"failed","path":relative,"error":type(error).__name__+":"+str(error)}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for outcome in pool.map(collect,files):outcomes.append(outcome)
    _atomic_write(root/"pharmcat/asset_manifest.json", {"tag":tag,"release_published_at":release["published_at"],
        "commit":commit,"assets":outcomes,"commercial_license_cleared":False,"patient_data_read":False})
    path = root/("pharmcat/assets/"+prefix+"reporter/prescribing_guidance.json")
    packages = json.loads(path.read_text())["guidelines"]
    findings = []
    for item in (i for i in inventory["items"] if i["template_name"]=="药物指南"):
        names = {normalize(item.get("index_id"))}
        matches = []
        for package in packages:
            guide = package["guideline"]
            drugs = {normalize(d["name"]) for d in guide.get("relatedChemicals",[])}
            if names & drugs:
                matches.append({"guideline_id":guide["id"],"source":guide["source"],"name":guide["name"],
                    "source_url":package.get("url"),"version":guide["version"],
                    "genes":[g.get("symbol") for g in guide.get("relatedGenes",[])],
                    "recommendation_count":len(package.get("recommendations",[])),
                    "lookup_rows":sum(len(r.get("lookupKey",[])) for r in package.get("recommendations",[])),
                    "recommendation_declared":guide.get("recommendation"),"rule_registered":False})
        findings.append({"item_id":item["item_id"],"name_cn":item["name_cn"],"drug_name":item.get("index_id"),"sources":matches})
    _atomic_write(root/"药物多来源批量检索.json", {"release":tag,"commit":commit,"items":findings,
        "commercial_license_cleared":False,"patient_data_read":False,"personal_results_computed":0})
    print(json.dumps({"phase":"PharmCAT","release":tag,"downloaded_files":sum(o['status']=='downloaded' for o in outcomes)}),flush=True)
    return {"PharmCAT_release":tag,"PharmCAT_public_files_downloaded":sum(o["status"]=="downloaded" for o in outcomes),
            "PharmCAT_download_failures":sum(o["status"]=="failed" for o in outcomes),
            "drug_items_queried":len(findings),"drug_items_with_multisource_guidance":sum(bool(i["sources"]) for i in findings),
            "guideline_sources":dict(Counter(p["guideline"]["source"] for p in packages))}


def panel_collection(args, root, inventory):
    panels = []; url = PANEL_API+"?page=1"; page=0; seen_urls=set(); expected=None
    while url:
        if url in seen_urls or not url.startswith(PANEL_API) or page>=30:raise ValueError("invalid_panel_pagination")
        seen_urls.add(url); page+=1
        path, _ = snapshot(root,"panelapp/pages/page_%02d.json" % page,url)
        document = json.loads(path.read_text())
        if expected is not None and expected!=document["count"]:raise ValueError("panel_catalog_changed_between_pages")
        expected=document["count"]; panels.extend(document["results"]); url=document["next"]
    if len(panels)!=expected or len({p['id'] for p in panels})!=expected:raise ValueError("incomplete_panel_catalog")
    findings=[]; selected={}
    for item in (i for i in inventory["items"] if i["template_name"]=="遗传性疾病"):
        terms=SEARCH_TERMS[item["trait_id"]]
        names={normalize(term) for term in terms}
        matches=[]
        broad={normalize(n) for n in BROAD_PANEL_NAMES.get(item["trait_id"],[])}
        for source_panel in panels:
            panel_name=normalize(source_panel["name"])
            direct=any(term in panel_name for term in names)
            if direct or panel_name in broad:
                panel=dict(source_panel)
                panel["match_kind"]="panel_title_term_candidate" if direct else "explicit_broader_panel_requires_gene_condition_subset_review"
                matches.append(panel)
        for panel in matches:selected[panel["id"]]=panel
        findings.append({"item_id":item["item_id"],"name_cn":item["name_cn"],"trait_id":item["trait_id"],
            "discovery_terms":terms,"candidate_panels":matches,"panel_approved":False,
            "matching_note":"Panel-name discovery only; review disease, subtype, inheritance and testing scope before use."})
    def collect(panel):
        try:
            url=PANEL_API+str(panel["id"])+"/?version="+panel["version"]
            path, rec=snapshot(root,"panelapp/panels/"+str(panel["id"])+".json",url)
            document=json.loads(path.read_text())
            if str(document["version"])!=panel["version"]:raise ValueError("panel_version_mismatch")
            genes=document.get("genes",[])
            return panel["id"],{"status":"downloaded_version_pinned_panel","receipt":rec,
                "green_genes":[{"symbol":g["gene_data"]["gene_symbol"],"mode_of_inheritance":g.get("mode_of_inheritance"),
                    "phenotypes":g.get("phenotypes",[]),"confidence_level":g["confidence_level"]}
                    for g in genes if str(g.get("confidence_level"))=="3"],
                "STR_count":len(document.get("strs",[])),"region_count":len(document.get("regions",[])),
                "panel_approved_for_this_product":False,"variant_panel_complete":False}
        except Exception as error:return panel["id"],{"status":"download_failed","error":type(error).__name__+":"+str(error)}
    outcomes={}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for identity,outcome in pool.map(collect,selected.values()):outcomes[identity]=outcome
    for finding in findings:
        for panel in finding["candidate_panels"]:panel["retrieval"]=outcomes[panel["id"]]
    _atomic_write(root/"遗传病PanelApp批量检索.json",{"catalog_panels":len(panels),"items":findings,
        "fully_approved_variant_panels":0,"patient_data_read":False,"commercial_license_cleared":False})
    print(json.dumps({"phase":"PanelApp","catalog_panels":len(panels),"downloaded_panels":sum(o['status']=='downloaded_version_pinned_panel' for o in outcomes.values())}),flush=True)
    return {"PanelApp_catalog_panels":len(panels),"monogenic_items_queried":len(findings),
            "monogenic_items_with_candidate_panel":sum(bool(i["candidate_panels"]) for i in findings),
            "version_pinned_panels_downloaded":sum(o["status"]=="downloaded_version_pinned_panel" for o in outcomes.values()),
            "panel_download_failures":sum(o["status"]=="download_failed" for o in outcomes.values())}


def gwas_collection(args,root,inventory):
    base="https://www.ebi.ac.uk/gwas/rest/api/studies/search/findByDiseaseTrait"
    findings=[]
    for condition,term in GWAS_GAPS.items():
        time.sleep(2)
        item=next(i for i in inventory["items"] if i["template_name"]=="健康风险" and i["trait_id"]==condition)
        query=base+"?"+urllib.parse.urlencode({"diseaseTrait":term,"size":100,"page":0})
        studies=[]; pages=[]; expected=None; seen=set()
        try:
            while query:
                if query in seen or len(pages)>=20 or not query.startswith("https://www.ebi.ac.uk/gwas/rest/api/"):
                    raise ValueError("invalid_GWAS_pagination")
                seen.add(query)
                path,rec=snapshot(root,"gwas/"+condition+"/studies_%02d.json" % len(pages),query)
                document=json.loads(path.read_text()); meta=document["page"]
                if expected is not None and expected!=meta["totalElements"]:raise ValueError("GWAS_catalog_changed_during_query")
                expected=meta["totalElements"]; pages.append(rec)
                studies.extend(document.get("_embedded",{}).get("studies",[]))
                query=document.get("_links",{}).get("next",{}).get("href")
            if len(studies)!=expected or len({s['accessionId'] for s in studies})!=expected:raise ValueError("incomplete_GWAS_study_query")
            exact=[s for s in studies if normalize(s["diseaseTrait"]["trait"])==normalize(term) and not s.get("gxe") and not s.get("gxg")]
            exact.sort(key=lambda s:s["publicationInfo"].get("publicationDate", ""),reverse=True)
            assets=[]
            for study in exact[:2]:
                time.sleep(2)
                identity=study['accessionId']
                url=study['_links']['associations']['href']+'?size=100&page=0'
                try:
                    path,rec=snapshot(root,'gwas/'+condition+'/'+identity+'.associations_first_page.json',url)
                    doc=json.loads(path.read_text()); rows=doc.get('_embedded',{}).get('associations',[])
                    assets.append({'accession_id':identity,'status':'curated_association_first_page_saved',
                        'source_receipt':rec,'rows_saved':len(rows),'total_curated_associations':doc.get('page',{}).get('totalElements'),
                        'full_GWAS_summary_statistics_downloaded':False,'PGS_weight_file':False})
                except Exception as error:assets.append({'accession_id':identity,'status':'association_download_failed','error':type(error).__name__+':'+str(error)})
            findings.append({'item_id':item['item_id'],'name_cn':item['name_cn'],'trait_id':condition,'query':term,
                'status':'GWAS_source_metadata_saved','study_count':len(studies),'exact_noninteraction_study_count':len(exact),
                'study_ids':[s['accessionId'] for s in exact],'source_page_receipts':pages,'association_assets':assets,
                'source_kind':'GWAS_discovery_and_curated_associations_not_fixed_PGS_model','model_registered':False})
        except Exception as error:
            findings.append({'item_id':item['item_id'],'name_cn':item['name_cn'],'trait_id':condition,'query':term,
                'status':'source_query_failed','error':type(error).__name__+':'+str(error),'absence_inferred':False})
        print(json.dumps({'phase':'GWAS','condition':condition,'status':findings[-1]['status']}),flush=True)
    _atomic_write(root/'五个缺口病种GWAS来源.json',{'items':findings,'patient_data_read':False,
        'PGS_models_generated':0,'training_performed':False,'allow_user_delivery':False})
    return {'gap_conditions_queried':len(findings),'conditions_with_successful_GWAS_query':sum(f['status']=='GWAS_source_metadata_saved' for f in findings),
            'curated_association_pages_saved':sum(a['status']=='curated_association_first_page_saved' for f in findings for a in f.get('association_assets',[])),
            'curated_association_rows_saved':sum(a.get('rows_saved',0) for f in findings for a in f.get('association_assets',[])),
            'full_PGS_weight_files_from_GWAS':0}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("inventory","old-registry","old-scores","health-registry","output-directory"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--max-variant-rows",type=int,default=100000)
    parser.add_argument("--models-per-condition",type=int,default=2)
    parser.add_argument("--phase",choices=("all","pgs","pharmcat","panels","gwas"),default="all")
    args=parser.parse_args();root=args.output_directory
    if shutil.disk_usage(root.parent).free<500_000_000:raise ValueError("insufficient_disk_headroom")
    root.mkdir(parents=True,exist_ok=True)
    inventory=json.loads(args.inventory.read_text()); results={}
    for name,handler in (("pgs",health_collection),("pharmcat",pharmcat_collection),("panels",panel_collection),("gwas",gwas_collection)):
        if args.phase not in ("all",name):continue
        try:results[name]={"status":"completed",**handler(args,root,inventory)}
        except Exception as error:results[name]={"status":"failed","error":type(error).__name__+":"+str(error)}
        _atomic_write(root/(name+".collection_receipt.json"),results[name])
    summary={"created_at_utc":datetime.now(timezone.utc).isoformat(),"phases":results,"patient_data_read":False,
             "model_registry_changed":False,"patient_results_computed":0,"allow_user_delivery":False}
    _atomic_write(root/(args.phase+".batch_receipt.json"),summary)
    print(json.dumps(summary,ensure_ascii=False),flush=True)


if __name__=="__main__":main()
