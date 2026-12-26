"""Read public author tables and create a complete, non-scoring disease inventory.

Run with the bundled Python runtime (read-only openpyxl). No workbook is edited.
Association coefficients stay outside the scoring registry and patient reports.
"""
from __future__ import annotations
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import urllib.parse
import xml.etree.ElementTree as ET

from collect_all_disease_materials_v5 import audit_association_tsv
from collect_disease_materials_round4_v1 import file_hash
from collect_gap_sources_batch_v1 import snapshot
from run_research_scores_v1 import _atomic_write

# Explicit source scopes. These are named subtypes, not substitutions for a whole
# umbrella disease. An empty lookup is retained rather than guessed from a gene.
MEDLINE_SCOPES = {
    "dmd": ["duchenne-and-becker-muscular-dystrophy"], "sma": ["spinal-muscular-atrophy"],
    "autosomal_dominant_spastic_ataxia": ["spastic-paraplegia-type-4", "spinocerebellar-ataxia-type-1", "spinocerebellar-ataxia-type-2", "spinocerebellar-ataxia-type-3", "spinocerebellar-ataxia-type-6"],
    "emery_dreifuss_muscular_dystrophy": ["emery-dreifuss-muscular-dystrophy"],
    "huntingtons_disease": ["huntingtons-disease"],
    "mcc2d": ["3-methylcrotonyl-coa-carboxylase-deficiency"],
    "cpt_deficiency": ["carnitine-palmitoyltransferase-i-deficiency", "carnitine-palmitoyltransferase-ii-deficiency"],
    "pku": ["phenylketonuria"], "maple_syrup_urine_disease": ["maple-syrup-urine-disease"],
    "glycogen_storage_disease": ["glycogen-storage-disease-type-i", "glycogen-storage-disease-type-iii", "glycogen-storage-disease-type-iv", "glycogen-storage-disease-type-v", "glycogen-storage-disease-type-vi", "glycogen-storage-disease-type-vii", "glycogen-storage-disease-type-ix", "pompe-disease"],
    "thalassemia": ["alpha-thalassemia", "beta-thalassemia"], "hemophilia": ["hemophilia"],
    "sickle_cell_anemia": ["sickle-cell-disease"], "scid": ["x-linked-severe-combined-immunodeficiency", "adenosine-deaminase-deficiency"],
    "albinism": ["oculocutaneous-albinism", "ocular-albinism"],
    "epidermolysis_bullosa": ["epidermolysis-bullosa-simplex", "dystrophic-epidermolysis-bullosa", "junctional-epidermolysis-bullosa", "kindler-epidermolysis-bullosa"],
    "ectodermal_dysplasia": ["hypohidrotic-ectodermal-dysplasia"], "marfan_syndrome": ["marfan-syndrome"],
    "osteogenesis_imperfecta": ["osteogenesis-imperfecta"],
    "congenital_deafness": ["nonsyndromic-hearing-loss"],
    "retinitis_pigmentosa": ["retinitis-pigmentosa"], "usher_syndrome": ["usher-syndrome"],
    "leber_congenital_amaurosis": ["leber-congenital-amaurosis"],
    "21_hydroxylase_deficiency": ["21-hydroxylase-deficiency"],
    "17_alpha_hydroxylase_deficiency": ["17-alpha-hydroxylase-17-20-lyase-deficiency"],
    "congenital_hypothyroidism": ["congenital-hypothyroidism"], "pkd": ["polycystic-kidney-disease"],
    "congenital_diarrhea": [], "cystic_fibrosis": ["cystic-fibrosis"], "tufting_enteropathy": [],
    "wilson_disease": ["wilson-disease"],
    "lung_cancer": ["lung-cancer"], "gastric_cancer": ["hereditary-diffuse-gastric-cancer"],
    "breast_cancer": ["breast-cancer"], "prostate_cancer": ["prostate-cancer"],
    "bladder_cancer": ["bladder-cancer"], "melanoma": ["melanoma"],
    "neuroblastoma": ["neuroblastoma"], "major_depressive_disorder": ["depression"],
    "alzheimers_disease": ["alzheimer-disease"], "parkinsons_disease": ["parkinson-disease"],
    "schizophrenia": ["schizophrenia"], "bipolar_disorder": ["bipolar-disorder"],
    "ocd": ["obsessive-compulsive-disorder"], "autism": ["autism-spectrum-disorder"],
    "adhd": ["attention-deficit-hyperactivity-disorder"], "migraine": ["migraine"],
    "narcolepsy": ["narcolepsy"], "restless_legs_syndrome": ["restless-legs-syndrome"],
    "als": ["amyotrophic-lateral-sclerosis"],
}


def read_workbook_table(path, sheet_name, header_row, identifier_column):
    import openpyxl
    book = openpyxl.load_workbook(path, read_only=True, data_only=False)
    try:
        sheet = book[sheet_name]
        all_rows = list(sheet.iter_rows(values_only=True))
        headers = list(all_rows[header_row - 1])
        if len([h for h in headers if h is not None]) != len(set(h for h in headers if h is not None)):
            raise ValueError("nonunique_source_column_names")
        key_index = headers.index(identifier_column)
        rows = []
        for number, values in enumerate(all_rows[header_row:], header_row + 1):
            if not values[key_index]:
                continue
            if not str(values[key_index]).startswith("rs"):
                raise ValueError("unexpected_nonvariant_table_row")
            if any(isinstance(v, str) and v.startswith("=") for v in values):
                raise ValueError("formula_in_author_data_table")
            rows.append({"source_sheet": sheet_name, "source_row": number,
                         "source_cells": {h: v for h, v in zip(headers, values) if h is not None}})
        return {"source_file": str(path), "sha256": file_hash(path), "sheet": sheet_name,
                "header_row": header_row, "notes": [r[0] for r in all_rows[:header_row - 1] if r and r[0]],
                "source_columns": [h for h in headers if h is not None], "rows": rows}
    finally:
        book.close()


def derive_ocd(root):
    p = root / "ocd/2025_supplementary_tables.xlsx"
    main = read_workbook_table(p, "2 Significant SNPs main analys", 2, "SNP")
    joint = read_workbook_table(p, "4 GCTA-COJO", 2, "SNP")
    a = {r["source_cells"]["SNP"]: r for r in main["rows"]}
    b = {r["source_cells"]["SNP"]: r for r in joint["rows"]}
    if len(a) != 30 or len(b) != 30 or len(main["rows"]) != 30 or len(joint["rows"]) != 30 or set(a) != set(b):
        raise ValueError("ocd_30_loci_identity_or_count_changed")
    variants = []
    for snp, m in a.items():
        r, j = m["source_cells"], b[snp]["source_cells"]
        alleles = r["A1A2"].split("/")
        if len(alleles) != 2 or alleles[0] == alleles[1] or j["refA"] != alleles[0] or (j["Chr"], j["bp"]) != (r["CHR"], r["BP"]):
            raise ValueError("ocd_main_joint_allele_or_coordinate_disagreement")
        if not all(math.isfinite(float(v)) for v in (r["OR"], j["b"], j["bJ"])) or r["OR"] <= 0:
            raise ValueError("invalid_ocd_effect")
        variants.append({"rsid": snp, "source_main": m, "source_joint": b[snp],
                         "effect_allele": alleles[0], "other_allele": alleles[1],
                         "main_OR": r["OR"], "source_marginal_beta": j["b"], "source_joint_beta": j["bJ"],
                         "original_reference_label": "hg19", "reference_sequence_verified": False,
                         "coefficient_selection_for_scoring_approved": False})
    out = {"doi": "10.1038/s41588-025-02189-z", "source_file": "ocd/2025_supplementary_tables.xlsx",
           "source_sha256": file_hash(p), "source_main_notes": main["notes"], "source_joint_notes": joint["notes"],
           "variants": variants, "is_original_validated_fixed_PGS": False, "registered": False,
           "individual_current_disease_probability_available": False,
           "reason": "30个独立关联位点及COJO系数，不等于作者原PRS及已验证个人等级；边际与联合系数不能混用。"}
    _atomic_write(root / "强迫症30位点_原关联与联合系数_非已验证PRS.json", out)
    return out


def derive_dyslexia(root):
    p = root / "dyslexia/2022_supplementary_tables.xlsx"
    table = read_workbook_table(p, "Supplementary Table 1", 8, "SNP")
    significant = [r for r in table["rows"] if float(r["source_cells"]["p"]) < 5e-8]
    if len(table["rows"]) != 106 or len(significant) != 42 or len({r["source_cells"]["SNP"] for r in significant}) != 42:
        raise ValueError("dyslexia_index_variant_count_changed")
    for record in table["rows"]:
        r = record["source_cells"]
        if not r["Non-effect allele"] or not r["Effect allele"] or r["Non-effect allele"] == r["Effect allele"] or not math.isfinite(float(r["OR"])) or r["OR"] <= 0:
            raise ValueError("invalid_dyslexia_source_effect_or_alleles")
    out = {"doi": "10.1038/s41588-022-01192-y", "correction_doi": "10.1038/s41588-023-01336-8",
           "source_file": "dyslexia/2022_supplementary_tables.xlsx", "source_sha256": file_hash(p),
           "notes": table["notes"], "all_index_rows": table["rows"], "significant_index_rows": significant,
           "source_pvalue_threshold": 5e-8, "original_table_genomic_control_adjusted": True,
           "authors_polygenic_prediction_uses_GWAS_without_genomic_control": True,
           "source_reference_assembly_verified": False, "is_original_validated_fixed_PGS": False,
           "registered": False, "current_disease_probability_available": False,
           "top10000_audit": audit_association_tsv(root / "dyslexia/top_10000_associations.tsv")}
    _atomic_write(root / "阅读障碍42显著位点与106索引位点_原关联_非PRS.json", out)
    return out


def medline_records(root):
    path, receipt = snapshot(root, "medlineplus/ghr-summaries.xml", "https://medlineplus.gov/download/ghr-summaries.xml", 25_000_000)
    data = ET.parse(path).getroot()
    condition_nodes = [n for n in data if n.tag.endswith("}health-condition-summary")]
    if len(condition_nodes) < 1000:
        raise ValueError("incomplete_medlineplus_condition_compendium")
    by_slug = {n.findtext("{*}ghr-page").rstrip("/").split("/")[-1]: n for n in condition_nodes}
    mapped = {}
    for trait, slugs in MEDLINE_SCOPES.items():
        rows = []
        for slug in slugs:
            if slug not in by_slug:
                rows.append({"requested_slug": slug, "status": "source_condition_not_in_snapshot", "absence_inferred": False})
                continue
            node = by_slug[slug]
            record = {"condition_name": node.findtext("{*}name"), "url": node.findtext("{*}ghr-page"),
                "xml_condition_id": node.get("id"), "source_reviewed": node.findtext("{*}reviewed"),
                "source_published": node.findtext("{*}published"),
                "inheritance_patterns": [{"code": i.findtext("{*}code"), "name": i.findtext("{*}memo")}
                    for i in node.findall("{*}inheritance-pattern-list/{*}inheritance-pattern")],
                "related_genes": [{"symbol": g.findtext("{*}gene-symbol"), "url": g.findtext("{*}ghr-page")}
                    for g in node.findall("{*}related-gene-list/{*}related-gene")],
                "status": "official_condition_record_collected", "entire_template_scope_approved": False,
                "gene_list_is_not_complete_variant_detection": True,
                "source_xml_file": "medlineplus/ghr-summaries.xml", "source_xml_sha256": receipt["sha256"]}
            rows.append(record)
        mapped[trait] = rows
    out = {"source_receipt": receipt, "condition_records_in_compendium": len(condition_nodes),
           "items": mapped, "clinical_review_dates_are_not_download_date": True, "PGS_weights_generated": False}
    _atomic_write(root / "官方疾病知识资料_基因与遗传方式.json", out)
    return out


def supplementary_sources(root):
    jobs = {
        "dyslexia/2023_author_correction.html": "https://www.nature.com/articles/s41588-023-01336-8",
        "medlineplus/api_documentation.html": "https://medlineplus.gov/about/developers/geneticsdatafilesapi/",
        "genetic_primary/tufting_EPCAM_SPINT2_original.xml": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=24142340&retmode=xml",
    }
    results = []
    for name, url in jobs.items():
        try:
            path, receipt = snapshot(root, name, url, 2_000_000)
            text = path.read_text()
            if any(token in text.lower() for token in ("recaptcha", "checking your browser", "verify you are human")):
                raise ValueError("access_challenge_no_bypass")
            if name.endswith(".xml"):
                x = ET.fromstring(text)
                if x.findtext(".//PMID") != "24142340":
                    raise ValueError("wrong_original_study")
            results.append({"file": name, "receipt": receipt, "status": "collected"})
        except (ValueError, OSError) as e:
            results.append({"file": name, "status": "not_acquired", "error": str(e)})
    _atomic_write(root / "补充官方来源回执.json", results)
    return results


def reverse_lookup_official_genes(root, workspace, knowledge):
    """Retrieve all original assertions, preserving unrelated/disputed endpoints.

    Official gene lists repair title-search omissions. They do not authorize all
    diseases submitted for that gene, or convert modifier genes to causal genes.
    """
    source = workspace / "deliverables/缺口批量取数_第二批_20261005/gencc/submissions_new.csv"
    prior = json.loads((root / "遗传病31项_材料总索引.json").read_text())["items"]
    with source.open(encoding="utf-8-sig", newline="") as stream:
        submissions = list(csv.DictReader(stream))
    items = []
    for item in prior:
        trait = item["trait_id"]
        genes = {g["symbol"] for record in knowledge["items"].get(trait, [])
                 for g in record.get("related_genes", []) if g["symbol"]}
        if trait in ("tufting_enteropathy", "congenital_diarrhea"):
            # Both are explicitly discussed in PMID 24142340; this is not an
            # assertion that these two genes cover all congenital diarrhoea.
            genes.update({"EPCAM", "SPINT2"})
        original_genes = {a["gene_symbol"] for a in item["original_gencc_candidates"]}
        rows = [r for r in submissions if r["gene_symbol"] in genes]
        result = {"trait_id": trait, "official_source_genes": sorted(genes),
                  "genes_not_in_previous_title_candidates": sorted(genes - original_genes),
                  "original_gencc_assertions_for_official_genes": rows,
                  "other_gene_disease_endpoints_and_disputed_records_preserved": True,
                  "all_retrieved_assertions_automatically_approved": False,
                  "modifier_gene_and_causal_gene_distinction_required": True}
        items.append(result)
        path = root / "genetic_items" / (trait + ".json")
        card = json.loads(path.read_text())
        _atomic_write(path, {**card, "official_gene_reverse_lookup": result})
    out = {"source_csv": str(source), "source_csv_sha256": file_hash(source), "items": items,
           "exact_disease_and_inheritance_review_complete": False, "new_models_registered": 0}
    _atomic_write(root / "官方基因反查GenCC_原始候选关系.json", out)
    return out


def gaps_for_health(item):
    audit = item.get("audit", {})
    flags = audit.get("structural_flags", {})
    parts = []
    if item["material_status"] != "full_candidate_weight_file_in_workspace":
        parts.append("缺作者已验证固定评分文件、参考分布与个人等级映射")
    for key, label in (("missing_other_rows", "原文件缺非效应等位基因"), ("missing_position_rows", "缺统一版本坐标"),
                       ("non_autosomal_rows", "非普通常染色体记录"), ("explicit_complex_allele_rows", "复杂等位基因")):
        if flags.get(key):
            parts.append(f"{label}{flags[key]}条，须逐条核验")
    if not item.get("existing_binding"):
        parts.append("尚未接入现有评分注册表")
    parts.append(item["scope_note"])
    parts.append("仍需适用人群、参考分布、等级阈值和许可审核")
    return "；".join(parts)


def complete_inventory(root, workspace, knowledge, supplemental, reverse=None):
    health = json.loads((root / "健康疾病35项_全量材料核查.json").read_text())["items"]
    genetic = json.loads((root / "遗传病31项_材料总索引.json").read_text())["items"]
    registry = json.loads((workspace / "deliverables/疾病模型实际接入_20261005/item_registry.public.json").read_text())
    registry = {r["trait_id"]: r for r in registry["items"] if r["template_name"] in ("健康风险", "遗传性疾病")}
    primary_ok = any(r["file"].endswith("tufting_EPCAM_SPINT2_original.xml") and r["status"] == "collected" for r in supplemental)
    reverse_items = {i["trait_id"]: i for i in (reverse or {}).get("items", [])}
    rows = []
    for item in health:
        trait = item["trait_id"]
        associations = {"ocd": "强迫症30位点_原关联与联合系数_非已验证PRS.json",
                        "dyslexia": "阅读障碍42显著位点与106索引位点_原关联_非PRS.json",
                        "gallbladder_cancer": "胆囊癌关联记录.json"}
        row = {**item, "category": "健康疾病", "material_file": item.get("source_path", associations.get(trait)),
               "official_condition_records": knowledge["items"].get(trait, []),
               "remaining_work": gaps_for_health(item), "full_personal_risk_algorithm_complete": False}
        rows.append(row)
        _atomic_write(root / "health_items" / (trait + ".json"), row)
    for item in genetic:
        trait = item["trait_id"]
        reg = registry[trait]
        row = {"item_id": reg["item_id"], "trait_id": trait, "name_cn": item["name_cn"], "category": "遗传病",
            "material_status": "gene_disease_inheritance_candidates_and_specific_sources",
            "material_file": "genetic_items/" + trait + ".json", "original_assertion_count": len(item["original_gencc_candidates"]),
            "candidate_panel_count": len(item["panel_candidates"]), "chapter_candidate_count": len(item["chapter_candidates"]),
            "official_condition_records": knowledge["items"].get(trait, []),
            "supplemental_original_study": {"pmid": "24142340", "file": "genetic_primary/tufting_EPCAM_SPINT2_original.xml", "scope": "EPCAM/SPINT2簇状肠病及部分钠性腹泻，不是全部先天性腹泻"}
                if primary_ok and trait in ("tufting_enteropathy", "congenital_diarrhea") else None,
            "existing_binding": reg.get("binding"), "new_registration": False,
            "official_genes_missing_from_prior_title_candidates": reverse_items.get(trait, {}).get("genes_not_in_previous_title_candidates", []),
            "remaining_work": item["scope_note"] + " 还需逐基因具体病种核准、致病变异及CNV/重复/相位规则；阴性不自动算低风险。",
            "full_personal_risk_algorithm_complete": False}
        rows.append(row)
        _atomic_write(root / "genetic_items" / (trait + ".json"), {**item, "official_condition_records": row["official_condition_records"],
            "supplemental_original_study": row["supplemental_original_study"], "existing_binding": reg.get("binding"),
            "official_gene_reverse_lookup": reverse_items.get(trait)})
    if len(rows) != 66 or len({r["item_id"] for r in rows}) != 66 or set(registry) != {r["trait_id"] for r in rows}:
        raise ValueError("whole_disease_inventory_set_mismatch")
    summary = {"template_disease_items": 66, "health_items": len(health), "inherited_items": len(genetic),
        "health_full_candidate_files": sum(r["material_status"] == "full_candidate_weight_file_in_workspace" for r in health),
        "health_fixed_model_still_missing": [r["trait_id"] for r in health if r["material_status"] != "full_candidate_weight_file_in_workspace"],
        "existing_health_bindings": sum(bool(r.get("existing_binding")) for r in health),
        "existing_limited_genetic_bindings": sum(bool(r.get("existing_binding")) for r in rows if r["category"] == "遗传病"),
        "gene_relation_original_candidates": sum(len(r["original_gencc_candidates"]) for r in genetic),
        "GeneReviews_items_with_chapter_candidates": sum(bool(r["chapter_candidates"]) for r in genetic),
        "official_condition_items_with_record": sum(any(k.get("status") == "official_condition_record_collected" for k in r["official_condition_records"]) for r in rows),
        "all_material_collection_complete": False, "all_personal_risk_algorithms_complete": False,
        "new_models_registered": 0, "patient_data_read": False}
    _atomic_write(root / "疾病66项_逐项材料与缺口.json", {"summary": summary, "items": rows})
    lines = ["# 疾病66项：已有材料与具体缺口", "", "按实际模板逐项核查。完整候选文件不代表已接入，更不代表已验证个人患病风险。", "",
             "健康疾病35项有32项保存了完整候选权重，3项只有关联材料。31项遗传病有基因关系候选和固定版本面板资料。所有项目都保留下一步，未把未完成项改成低风险。", ""]
    for category in ("健康疾病", "遗传病"):
        lines.extend(["## " + category, "", "| 疾病 | 已有材料 | 现有注册 | 尚需完成 |", "| --- | --- | --- | --- |"])
        for row in rows:
            if row["category"] != category:
                continue
            if category == "健康疾病":
                desc = f"{row.get('score_id', '作者原始资料')}；{row.get('audit', {}).get('actual_variant_rows', '见原表')}条；完整候选" if row["material_status"] == "full_candidate_weight_file_in_workspace" else "已找到具体疾病关联资料，缺完整固定评分模型"
            else:
                desc = f"GenCC {row['original_assertion_count']}条候选；PanelApp {row['candidate_panel_count']}个候选面板；GeneReviews {row['chapter_candidate_count']}个候选章节"
                n = sum(k.get("status") == "official_condition_record_collected" for k in row["official_condition_records"])
                if n:
                    desc += f"；官方疾病记录{n}项"
                if row["supplemental_original_study"]:
                    desc += "；EPCAM/SPINT2原始研究"
                if row["official_genes_missing_from_prior_title_candidates"]:
                    desc += "；补反查先前漏检基因：" + ", ".join(row["official_genes_missing_from_prior_title_candidates"])
            target = row["material_file"]
            lines.append("| " + " | ".join([row["name_cn"], f"[{desc}]({target})", "已有研究绑定/有限规则" if row.get("existing_binding") else "未注册", row["remaining_work"].replace("|", "/")]) + " |")
        lines.append("")
    lines.extend(["## 解释", "", "GenCC条数为原始提交，不是去重基因数或已批准变异数。PanelApp和GeneReviews是候选范围，必须按具体亚型核准。材料缺口和算法缺口分别保留，不能用覆盖率替代临床有效性。", ""])
    (root / "疾病66项_已有材料与缺口.md").write_text("\n".join(lines), encoding="utf-8")
    return summary


def verify_and_seal(root, seal=False):
    receipts = list(root.rglob("*.receipt.json"))
    for path in receipts:
        r = json.loads(path.read_text())
        p = path.with_name(path.name[:-len(".receipt.json")])
        if p.stat().st_size != r["bytes"] or file_hash(p) != r["sha256"]:
            raise ValueError("source_receipt_mismatch")
    health = json.loads((root / "健康疾病35项_全量材料核查.json").read_text())["items"]
    for item in health:
        if item.get("source_path") and file_hash(Path(item["source_path"])) != item["sha256"]:
            raise ValueError("existing_health_weight_changed")
        if item["trait_id"] == "als":
            index = Path(item["source_path"])
            for model in json.loads(index.read_text())["models"]:
                if file_hash(index.parent / model["file"]) != model["receipt"]["sha256"]:
                    raise ValueError("ALS_underlying_weight_changed")
    reverse = json.loads((root / "官方基因反查GenCC_原始候选关系.json").read_text())
    if file_hash(Path(reverse["source_csv"])) != reverse["source_csv_sha256"]:
        raise ValueError("original_gene_assertions_changed")
    with Path(reverse["source_csv"]).open(encoding="utf-8-sig", newline="") as stream:
        original_assertions = {(r["sgc_id"], r["version_number"]): r for r in csv.DictReader(stream)}
    reverse_count = 0
    for item in reverse["items"]:
        for row in item["original_gencc_assertions_for_official_genes"]:
            if row != original_assertions.get((row["sgc_id"], row["version_number"])) or row["gene_symbol"] not in item["official_source_genes"]:
                raise ValueError("reverse_lookup_changed_source_assertion")
            reverse_count += 1
    gallbladder = json.loads((root / "胆囊癌关联记录.json").read_text())
    association_count = 0
    for study in gallbladder:
        original_rows = []
        for page_number, page in enumerate(study.get("pages", [])):
            path = root / "gallbladder/associations" / (study["study"] + ".page" + str(page_number) + ".json")
            original_rows.extend(json.loads(path.read_text()).get("_embedded", {}).get("associations", []))
        if study.get("rows", []) != original_rows:
            raise ValueError("gallbladder_curated_rows_changed")
        association_count += len(original_rows)
    inventory = json.loads((root / "疾病66项_逐项材料与缺口.json").read_text())
    if len(inventory["items"]) != 66 or inventory["summary"]["health_full_candidate_files"] != 32:
        raise ValueError("disease_inventory_verification_failed")
    result = {"verified_at_utc": datetime.now(timezone.utc).isoformat(), "source_receipts_verified": len(receipts),
              "disease_items_verified": 66, "existing_candidate_sources_hash_verified": 32,
              "underlying_ALS_weight_files_hash_verified": 3,
              "official_gene_reverse_lookup_rows_matched_original_csv": reverse_count,
              "gallbladder_curated_rows_matched_raw_response": association_count,
              "all_disease_cards_exist": all((root / ("health_items" if r["category"] == "健康疾病" else "genetic_items") / (r["trait_id"] + ".json")).is_file() for r in inventory["items"]),
              "new_models_registered": 0, "patient_data_read": False,
              "all_personal_risk_algorithms_complete": False}
    _atomic_write(root / "独立复核结果.json", result)
    if seal:
        seal_artifacts(root)
    return result


def seal_artifacts(root):
    if (root / "文件清单.json").exists():
        raise ValueError("sealed_output_is_immutable")
    files = [{"path": str(p.relative_to(root)), "bytes": p.stat().st_size, "sha256": file_hash(p)}
             for p in sorted(root.rglob("*")) if p.is_file() and p.name != "文件清单.json"]
    _atomic_write(root / "文件清单.json", {"files": files, "file_count_excluding_manifest": len(files), "bytes_excluding_manifest": sum(f["bytes"] for f in files)})
    verify_manifest(root)


def verify_manifest(root):
    files = json.loads((root / "文件清单.json").read_text())["files"]
    actual = {str(p.relative_to(root)) for p in root.rglob("*") if p.is_file() and p.name != "文件清单.json"}
    if actual != {r["path"] for r in files} or len(actual) != len(files):
        raise ValueError("final_manifest_file_set_mismatch")
    for row in files:
        if (root / row["path"]).stat().st_size != row["bytes"] or file_hash(root / row["path"]) != row["sha256"]:
            raise ValueError("final_manifest_hash_mismatch")
    return {"files": len(files), "bytes": sum(r["bytes"] for r in files)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--seal", action="store_true")
    args = parser.parse_args()
    if (args.root / "文件清单.json").exists():
        raise ValueError("sealed_output_is_immutable")
    if not args.verify_only:
        supplementary = supplementary_sources(args.root)
        derive_ocd(args.root)
        derive_dyslexia(args.root)
        knowledge = medline_records(args.root)
        reverse = reverse_lookup_official_genes(args.root, args.workspace, knowledge)
        print(json.dumps(complete_inventory(args.root, args.workspace, knowledge, supplementary, reverse), ensure_ascii=False))
    print(json.dumps(verify_and_seal(args.root, args.seal), ensure_ascii=False))


if __name__ == "__main__":
    main()
