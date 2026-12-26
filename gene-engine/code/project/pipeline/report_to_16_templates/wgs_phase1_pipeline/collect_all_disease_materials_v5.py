"""Account for all 66 disease template items and acquire missing public sources.

An association dataset, chapter or gene assertion is not a finished PGS or a
diagnosis. Large prior scoring files are re-opened in place, never recopied.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import json
from pathlib import Path
import time
import urllib.parse
import xml.etree.ElementTree as ET

from collect_gap_sources_batch_v1 import snapshot
from collect_disease_gap_round3_v1 import audit_weights
from collect_disease_materials_round4_v1 import file_hash
from run_research_scores_v1 import _atomic_write

BOOK_QUERIES = {
    "dmd": ["Dystrophinopathies"], "sma": ["Spinal Muscular Atrophy"],
    "autosomal_dominant_spastic_ataxia": ["Hereditary Spastic Paraplegia Overview", "Hereditary Ataxia Overview"],
    "emery_dreifuss_muscular_dystrophy": ["Emery-Dreifuss Muscular Dystrophy"],
    "huntingtons_disease": ["Huntington Disease"],
    "mcc2d": ["3-Methylcrotonyl", "Methylcrotonyl"],
    "cpt_deficiency": ["Carnitine Palmitoyltransferase I Deficiency", "Carnitine Palmitoyltransferase II Deficiency"],
    "pku": ["Phenylalanine Hydroxylase Deficiency"], "maple_syrup_urine_disease": ["Maple Syrup Urine Disease"],
    "glycogen_storage_disease": ["Glycogen Storage Disease", "Pompe Disease"],
    "thalassemia": ["Alpha-Thalassemia", "Beta-Thalassemia"], "hemophilia": ["Hemophilia A", "Hemophilia B"],
    "sickle_cell_anemia": ["Sickle Cell Disease"], "scid": ["Severe Combined Immunodeficiency", "Adenosine Deaminase Deficiency"],
    "albinism": ["Oculocutaneous Albinism", "Ocular Albinism"],
    "epidermolysis_bullosa": ["Epidermolysis Bullosa"], "ectodermal_dysplasia": ["Hypohidrotic Ectodermal Dysplasia"],
    "marfan_syndrome": ["FBN1-Related Marfan Syndrome"], "osteogenesis_imperfecta": ["Osteogenesis Imperfecta"],
    "congenital_deafness": ["Genetic Hearing Loss Overview"], "retinitis_pigmentosa": ["Retinitis Pigmentosa Overview"],
    "usher_syndrome": ["Usher Syndrome"], "leber_congenital_amaurosis": ["Leber Congenital Amaurosis"],
    "21_hydroxylase_deficiency": ["21-Hydroxylase-Deficient Congenital Adrenal Hyperplasia"],
    "17_alpha_hydroxylase_deficiency": ["17-Hydroxylase", "17-Alpha-Hydroxylase"],
    "congenital_hypothyroidism": ["Congenital Hypothyroidism"], "pkd": ["Polycystic Kidney Disease"],
    "congenital_diarrhea": ["Congenital Diarrhea", "Congenital Sodium Diarrhea", "Congenital Chloride Diarrhea"],
    "cystic_fibrosis": ["Cystic Fibrosis"], "tufting_enteropathy": ["Tufting Enteropathy"],
    "wilson_disease": ["Wilson Disease"],
}
PREFERRED = {
    "lung_cancer": "PGS005163", "gastric_cancer": "PGS019954", "liver_cancer": "PGS018505",
    "colorectal_cancer": "PGS004240", "esophageal_cancer": "PGS005160", "pancreatic_cancer": "PGS000386",
    "thyroid_cancer": "PGS000087", "breast_cancer": "PGS000050", "prostate_cancer": "PGS004601",
    "nasopharyngeal_cancer": "PGS002291", "laryngeal_cancer": "PGS000362", "oral_cancer": "PGS000357",
    "renal_cancer": "PGS004245", "bladder_cancer": "PGS001807", "melanoma": "PGS000410",
    "neuroblastoma": "PGS002261", "lymphoma": "PGS004248", "leukemia": "PGS003453",
    "multiple_myeloma": "PGS000654", "alzheimers_disease": "PGS004863", "parkinsons_disease": "PGS001774",
    "schizophrenia": "PGS000133", "bipolar_disorder": "PGS002786", "major_depressive_disorder": "PGS004591",
    "anxiety_disorder": "PGS018943", "autism": "PGS000327", "adhd": "PGS003753",
    "epilepsy": "PGS018991", "migraine": "PGS004797", "narcolepsy": "PGS000757",
}
SPECIAL_SCOPE = {
    "liver_cancer": "原发性肝恶性肿瘤编码模型，不可自动解释为肝细胞癌；HCC原模型系数仍另缺。",
    "lymphoma": "非霍奇金及各亚型模型，不代表所有淋巴瘤。",
    "leukemia": "所选CLL模型只代表慢性淋巴细胞白血病；ALL和其他亚型另存，不能覆盖所有白血病。",
    "anxiety_disorder": "GAD模型仅广泛性焦虑，不能覆盖所有焦虑障碍。",
    "narcolepsy": "无权重计数模型，须审查原疾病亚型与HLA等规则，不等于白天打瞌睡。",
    "breast_cancer": "本表PGS原文件用于材料盘点，不替代已注册coordinated研究模型。",
    "oral_cancer": "原文训练病种范围需要核对，含非自动常染色体位点，不裁剪。",
}
SPECIAL_GENETIC = {
    "dmd": "需要X染色体倍性、外显子缺失/重复和小变异；仅SNV面板不完整。",
    "sma": "需要SMN1/SMN2区分、拷贝数及静默携带者范围；拷贝数不是完整诊断。",
    "huntingtons_disease": "HTT重复长度和中断结构，不可用普通SNP替代。",
    "21_hydroxylase_deficiency": "CYP21A2与假基因、基因转换、CNV及小变异。",
    "thalassemia": "区分α/β及HBA1/HBA2高同源、缺失和小变异。",
    "hemophilia": "区分A/B及F8倒位、CNV、F9变异和X倍性。",
    "autosomal_dominant_spastic_ataxia": "模板为组合表型，须拆分痉挛性截瘫/共济失调及具体遗传亚型。",
    "glycogen_storage_disease": "包含多个生化与遗传亚型，不能把单一基因的关联当整个大类。",
    "congenital_diarrhea": "组合病种范围，须区分离子转运、上皮病和其他遗传性腹泻。",
}
DOCUMENTS = {
    "ocd/2025_article.html": "https://www.nature.com/articles/s41588-025-02189-z",
    "ocd/2025_supplementary_tables.xlsx": "https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41588-025-02189-z/MediaObjects/41588_2025_2189_MOESM3_ESM.xlsx",
    "ocd/PGC_access_terms.html": "https://pgc.unc.edu/for-researchers/download-results/",
    "dyslexia/2022_article.html": "https://www.nature.com/articles/s41588-022-01192-y",
    "dyslexia/2022_supplementary_tables.xlsx": "https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41588-022-01192-y/MediaObjects/41588_2022_1192_MOESM4_ESM.xlsx",
    "dyslexia/top_10000_associations.tsv": "https://datashare.ed.ac.uk/server/api/core/bitstreams/b7fd7fc7-3e45-45de-a7d8-903154c9459d/content",
    "dyslexia/end_user_license.txt": "https://datashare.ed.ac.uk/server/api/core/bitstreams/fcb3a72d-7ca5-4c00-ae60-416eb8a5a612/content",
}


def audit_association_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not {"assay.name", "scaffold", "position", "effect_allele", "other_allele", "effect", "stderr", "pvalue"} <= set(reader.fieldnames or []):
            raise ValueError("unexpected_association_schema")
        rows, invalid, indels, nonautosomal, duplicates = 0, 0, 0, 0, 0
        seen = set()
        for r in reader:
            rows += 1
            try:
                values = [Decimal(r[k]) for k in ("effect", "stderr", "pvalue")]
                bad = not all(x.is_finite() for x in values) or values[1] <= 0 or not 0 <= values[2] <= 1
            except (InvalidOperation, KeyError):
                bad = True
            ea, oa = r["effect_allele"], r["other_allele"]
            bad |= not r["position"].isdigit() or int(r["position"]) <= 0 or not ea or not oa or ea == oa
            invalid += bad
            indels += len(ea) != 1 or len(oa) != 1
            nonautosomal += r["scaffold"] not in {f"chr{i}" for i in range(1, 23)}
            key = (r["scaffold"], r["position"], ea, oa)
            duplicates += key in seen
            seen.add(key)
    return {"actual_rows": rows, "invalid_rows": invalid, "complex_allele_rows": indels,
            "non_autosomal_rows": nonautosomal, "duplicate_encoded_rows": duplicates,
            "all_rows_inspected": True, "is_fixed_pgs_model": False, "model_registered": False,
            "LD_independence_established": False, "source_build_independently_verified": False}


def collect_documents(root):
    entries = []
    for relative, url in DOCUMENTS.items():
        try:
            p, receipt = snapshot(root, relative, url, 6_000_000)
            data = p.read_bytes()
            if relative.endswith(".xlsx") and not data.startswith(b"PK"):
                raise ValueError("not_a_workbook_response")
            if relative.endswith(".html") and any(t in data.lower() for t in (b"recaptcha", b"checking your browser", b"verify you are human")):
                raise ValueError("access_challenge_no_bypass")
            entry = {"file": relative, "receipt": receipt, "status": "downloaded_public_source"}
            if relative.endswith(".tsv"):
                entry["audit"] = audit_association_tsv(p)
                if entry["audit"]["actual_rows"] != 10000 or entry["audit"]["invalid_rows"]:
                    raise ValueError("top_10000_association_audit_failed")
            elif relative.endswith(".xlsx"):
                entry["workbook_contents_interpreted"] = False
            entries.append(entry)
        except (OSError, ValueError) as e:
            entries.append({"requested_file": relative, "url": url, "status": "not_acquired_or_not_accepted", "error": str(e)})
    _atomic_write(root / "三项剩余疾病_新来源回执.json", entries)
    return entries


def collect_gwas(root):
    entries = []
    for study in ("GCST004201", "GCST001404", "GCST90255405"):
        url = f"https://www.ebi.ac.uk/gwas/rest/api/studies/{study}/associations?projection=associationByStudy&size=100&page=0"
        record = {"study": study, "is_pgs_weight_file": False, "pages": [], "rows": []}
        try:
            for n in range(20):
                path, receipt = snapshot(root, f"gallbladder/associations/{study}.page{n}.json", url, 6_000_000)
                data = json.loads(path.read_bytes())
                rows = data.get("_embedded", {}).get("associations", [])
                if not rows:
                    raise ValueError("empty_or_unsupported_association_response_not_evidence_of_no_associations")
                record["pages"].append(receipt)
                record["rows"].extend(rows)
                next_url = data.get("_links", {}).get("next", {}).get("href")
                if not next_url:
                    record["status"] = "curated_associations_pages_exhausted_not_full_gwas"
                    break
                if urllib.parse.urlparse(next_url).netloc != "www.ebi.ac.uk":
                    raise ValueError("unexpected_association_pagination_host")
                url = next_url
            else:
                raise ValueError("association_page_budget_exhausted_incomplete")
        except (OSError, ValueError) as e:
            record.update(status="source_failed_or_incomplete", error=str(e), absence_inferred=False)
        entries.append(record)
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=28274756,22318345,36777999&retmode=xml"
    try:
        path, receipt = snapshot(root, "gallbladder/three_primary_publications.xml", url, 2_000_000)
        xml = ET.fromstring(path.read_bytes())
        articles = [{"pmid": a.findtext(".//PMID"), "title": "".join(a.find(".//ArticleTitle").itertext()),
                     "doi": [e.text for e in a.findall(".//ArticleId") if e.get("IdType") == "doi"]}
                    for a in xml.findall("PubmedArticle")]
        if {a["pmid"] for a in articles} != {"28274756", "22318345", "36777999"}:
            raise ValueError("primary_publication_set_mismatch")
        _atomic_write(root / "胆囊癌原始研究.json", {"receipt": receipt, "articles": articles,
            "fixed_PGS_recovered": False, "is_gallstone_model": False, "model_registered": False})
    except (OSError, ValueError) as e:
        entries.append({"primary_publication_retrieval": "failed", "error": str(e)})
    _atomic_write(root / "胆囊癌关联记录.json", entries)
    return entries


def collect_books(root):
    """Fetch supported NCBI public metadata API, not challenge-protected book pages."""
    searches, all_ids = {}, set()
    for trait, terms in BOOK_QUERIES.items():
        term = "(" + " OR ".join(f'"{t}"[Title]' for t in terms) + ") AND gene[Book]"
        query = urllib.parse.urlencode({"db": "books", "term": term, "retmode": "json", "retmax": 200})
        try:
            path, receipt = snapshot(root, f"genereviews/search/{trait}.json", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + query, 2_000_000)
            data = json.loads(path.read_bytes())["esearchresult"]
            ids = data["idlist"]
            searches[trait] = {"query": term, "receipt": receipt, "ids": ids, "source_count": int(data["count"]),
                               "all_search_results_retrieved": len(ids) == int(data["count"]), "status": "searched"}
            all_ids.update(ids)
        except (OSError, ValueError, KeyError) as e:
            searches[trait] = {"query": term, "status": "search_failed", "error": str(e), "absence_inferred": False}
        time.sleep(0.4)
        print("GeneReviews", trait, searches[trait]["status"], flush=True)
    summaries = {}
    ids = sorted(all_ids)
    for start in range(0, len(ids), 75):
        batch = ids[start:start+75]
        query = urllib.parse.urlencode({"db": "books", "id": ",".join(batch), "retmode": "json"})
        path, receipt = snapshot(root, f"genereviews/summary/batch{start//75}.json", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + query, 5_000_000)
        result = json.loads(path.read_bytes())["result"]
        if set(result["uids"]) != set(batch):
            raise ValueError("book_summary_identifier_set_mismatch")
        summaries.update({i: {**result[i], "source_receipt": receipt} for i in batch})
        time.sleep(0.4)
    items = []
    for trait, search in searches.items():
        chapters = {}
        for uid in search.get("ids", []):
            record = summaries[uid]
            if record.get("book") != "gene" or record.get("rtype") != "chapter":
                continue
            nbk = record.get("chapteraccessionid", "")
            if not nbk.startswith("NBK") or not nbk[3:].isdigit() or nbk == "NBK1116":
                continue
            chapters[nbk] = {"title": record["title"], "accession": nbk, "uid": uid,
                             "url": f"https://www.ncbi.nlm.nih.gov/books/{nbk}/", "metadata_receipt": record["source_receipt"],
                             "chapter_full_text_downloaded": False, "exact_product_disease_scope_approved": False}
        items.append({"trait_id": trait, "search": search, "chapter_candidates": list(chapters.values()),
                      "title_matching_is_not_full_disease_scope_approval": True})
    _atomic_write(root / "遗传病31项_GeneReviews章节检索.json", {"items": items, "public_metadata_records": len(summaries),
        "chapter_full_text_downloaded": False, "commercial_license_cleared": False})
    return items


def catalog_inventory(root, workspace):
    prior = workspace / "deliverables"
    registry_path = prior / "疾病模型实际接入_20261005/item_registry.public.json"
    registry = json.loads(registry_path.read_text())
    items = [r for r in registry["items"] if r["template_name"] in ("健康风险", "遗传性疾病")]
    if len(items) != 66 or len({i["item_id"] for i in items}) != 66:
        raise ValueError("disease_template_count_changed")
    metadata_path = prior / "疾病材料第四批_20261005/pgs/pgs_all_metadata_scores.csv"
    with metadata_path.open(encoding="utf-8-sig", newline="") as stream:
        metadata = {r["Polygenic Score (PGS) ID"]: r for r in csv.DictReader(stream)}
    score_dirs = [workspace / "analysis/risk-data-collection-20260927/raw/pgs/scoring_files"] + [
        prior / folder / "pgs/scoring_files" for folder in ("缺口批量取数_20261005", "缺口批量取数_第二批_20261005",
                                                          "疾病缺口继续找源_20261005", "疾病材料第四批_20261005")]
    weights = {}
    for folder in score_dirs:
        for path in folder.glob("PGS*_hmPOS_GRCh38.txt.gz"):
            weights.setdefault(path.name[:9], path)
    inventory = []
    for item in items:
        trait = item["trait_id"]
        base = {"item_id": item["item_id"], "trait_id": trait, "name_cn": item["name_cn"],
                "template": item["template_name"], "existing_binding": item.get("binding"),
                "new_registration": False, "commercial_license_cleared": False}
        if item["template_name"] != "健康风险":
            continue
        if trait in PREFERRED:
            pgid = PREFERRED[trait]
            if pgid not in weights or pgid not in metadata:
                raise ValueError("selected_disease_weight_asset_missing:" + trait)
            path = weights[pgid]
            got = audit_weights(path)
            row = metadata[pgid]
            if got["actual_variant_rows"] != int(row["Number of Variants"]) or got["metadata"].get("pgs_id") != pgid or not got["row_count_matches"]:
                raise ValueError("full_weight_identity_failed:" + pgid)
            base.update(material_status="full_candidate_weight_file_in_workspace", score_id=pgid,
                source_path=str(path), sha256=file_hash(path), audit=got,
                reported_trait=row["Reported Trait"], publication_doi=row["Publication (doi)"],
                source_url=f"https://www.pgscatalog.org/score/{pgid}/", scope_note=SPECIAL_SCOPE.get(trait, "仍需具体端点、人群、输入和参考序列核验。"))
        elif trait in ("als", "restless_legs_syndrome"):
            path = (prior / "疾病材料第四批_20261005/ALS完整原始权重核查.json" if trait == "als" else
                    prior / "疾病缺口继续找源_20261005/rls/RLS_216_原始位点权重_hg19.csv")
            base.update(material_status="full_candidate_weight_file_in_workspace", source_path=str(path), sha256=file_hash(path),
                        scope_note="完整原始权重已保存，未做完坐标及复杂等位基因核验，不增加注册。")
        else:
            if trait not in ("ocd", "dyslexia", "gallbladder_cancer"):
                raise ValueError("unaccounted_health_disease")
            base.update(material_status="association_material_found_fixed_score_still_missing", scope_note="关联记录不是原发表固定评分模型，不自行训练或相加。")
        inventory.append(base)
        print("health inventory", trait, base["material_status"], flush=True)
    _atomic_write(root / "健康疾病35项_全量材料核查.json", {
        "items": inventory, "registry_path": str(registry_path), "registry_sha256": file_hash(registry_path),
        "metadata_path": str(metadata_path), "metadata_sha256": file_hash(metadata_path), "copied_large_weights": False})
    return inventory


def genetic_inventory(root, workspace):
    prior = workspace / "deliverables"
    evidence_path = prior / "缺口批量取数_第二批_20261005/遗传病_GenCC逐项关系证据.json"
    panel_path = prior / "缺口批量取数_20261005/遗传病PanelApp批量检索.json"
    evidence = json.loads(evidence_path.read_text())
    panels = {r["trait_id"]: r for r in json.loads(panel_path.read_text())["items"]}
    books = {r["trait_id"]: r for r in json.loads((root / "遗传病31项_GeneReviews章节检索.json").read_text())["items"]}
    records, table = [], []
    source_csv = prior / "缺口批量取数_第二批_20261005/gencc/submissions_new.csv"
    if file_hash(source_csv) != evidence["source_receipt"]["sha256"]:
        raise ValueError("whole_GenCC_source_hash_changed")
    if len(evidence["items"]) != 31 or set(panels) != set(books) or set(books) != set(BOOK_QUERIES):
        raise ValueError("genetic_disease_scope_not_whole_31")
    for item in evidence["items"]:
        trait = item["trait_id"]
        for a in item["assertions"]:
            table.append({"trait_id": trait, "name_cn": item["name_cn"], **a,
                          "relation_status": "original_title_candidate_not_automatically_approved"})
        candidate_panels = panels[trait]["candidate_panels"]
        for panel in candidate_panels:
            receipt = panel.get("retrieval", {}).get("receipt")
            if receipt:
                path = prior / "缺口批量取数_20261005/panelapp/panels" / (str(panel["id"]) + ".json")
                if file_hash(path) != receipt["sha256"]:
                    raise ValueError("pinned_panel_hash_changed")
        record = {"trait_id": trait, "name_cn": item["name_cn"], "original_gencc_candidates": item["assertions"],
                  "gencc_classification_counts": dict(Counter(a.get("classification_title", a.get("classification", "unknown")) for a in item["assertions"])),
                  "panel_candidates": candidate_panels, "chapter_candidates": books[trait]["chapter_candidates"],
                  "scope_note": SPECIAL_GENETIC.get(trait, "逐基因、具体疾病、遗传方式审核，之后联接ClinVar并核对检测范围。"),
                  "full_variant_detection_rule_complete": False, "new_registration": False}
        records.append(record)
        _atomic_write(root / "genetic_items" / (trait + ".json"), record)
    with (root / "遗传病31项_逐基因原始关系.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        columns = sorted({k for r in table for k in r})
        writer = csv.DictWriter(stream, fieldnames=columns); writer.writeheader(); writer.writerows(table)
    _atomic_write(root / "遗传病31项_材料总索引.json", {"items": records,
        "gencc_evidence_path": str(evidence_path), "gencc_evidence_sha256": file_hash(evidence_path),
        "gencc_original_csv": str(source_csv), "gencc_original_sha256": file_hash(source_csv),
        "panel_index_path": str(panel_path), "panel_index_sha256": file_hash(panel_path),
        "new_relation_assertions_generated": False, "commercial_license_cleared": False})
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.output
    root.mkdir(parents=True, exist_ok=True)
    if (root / "文件清单.json").exists():
        raise ValueError("sealed_output_is_immutable")
    jobs = {"new_sources": lambda: collect_documents(root), "gallbladder_sources": lambda: collect_gwas(root),
            "books": lambda: collect_books(root), "health_inventory": lambda: catalog_inventory(root, args.workspace)}
    status = {"patient_data_read": False, "new_models_registered": 0, "tasks": {}}
    with ThreadPoolExecutor(max_workers=4) as pool:
        pending = {pool.submit(job): name for name, job in jobs.items()}
        for future in as_completed(pending):
            name = pending[future]
            try:
                value = future.result()
                status["tasks"][name] = {"status": "completed", "records": len(value)}
            except Exception as e:
                status["tasks"][name] = {"status": "failed", "error": f"{type(e).__name__}: {e}"}
            print(name, status["tasks"][name], flush=True)
            _atomic_write(root / "运行状态.json", status)
    if status["tasks"].get("books", {}).get("status") == "completed":
        genetic = genetic_inventory(root, args.workspace)
        status["tasks"]["genetic_inventory"] = {"status": "completed", "records": len(genetic)}
    _atomic_write(root / "运行状态.json", status)


if __name__ == "__main__":
    main()
