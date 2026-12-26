"""Snapshot public CPIC tables and inventory all current report items.

No patient data, model training, clinical recommendations, or implicit drug
aliases. A source match is NOT a verified genotype or a computed result.
"""
from __future__ import annotations
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import re
import urllib.parse
import urllib.request

from single_sample_all_templates_v1 import build_item_catalog, resolve
from run_research_scores_v1 import _atomic_write

API = "https://api.cpicpgx.org/v1/"


def fetch_table(table, query=None, fetch=None):
    """Range-paginate even when the server caps results below our page size."""
    fetch = fetch or (lambda request: urllib.request.urlopen(request, timeout=40))
    rows, offset, expected = [], 0, None
    while True:
        url = API + table + "?" + urllib.parse.urlencode({**(query or {}),"limit":500,"offset":offset})
        request = urllib.request.Request(url, headers={"Range": f"{offset}-{offset+499}",
            "Prefer": "count=exact", "User-Agent": "VitaBuddy-public-research-assets/1"})
        with fetch(request) as response:
            page = json.load(response)
            content_range = response.headers.get("Content-Range", "")
        if not isinstance(page, list):
            raise ValueError("public_api_table_is_not_an_array")
        total = content_range.rsplit("/", 1)[-1]
        if total.isdecimal():
            if expected is not None and expected != int(total):
                raise ValueError("upstream_table_changed_during_pagination")
            expected = int(total)
        if not page:
            if expected is not None and offset != expected:
                raise ValueError("incomplete_public_table")
            break
        rows.extend(page); offset += len(page)
        if expected is not None and offset >= expected:
            if offset != expected: raise ValueError("public_table_count_mismatch")
            break
        if offset > 100000: raise ValueError("public_table_unexpectedly_large")
    fingerprints = [json.dumps(r, sort_keys=True, separators=(",", ":")) for r in rows]
    if len(set(fingerprints)) != len(rows):
        raise ValueError("repeated_public_rows_or_pagination_ignored")
    return rows


def match_drug(item, document, drugs, pairs, recommendations):
    node = resolve(document, item["path"])
    # Template index IDs are generic English drug identifiers, not gene names.
    names = {str(item.get("index_id", "")).replace("_", " ").lower(),
             node.get("name_en", "").split(" (")[0].strip().lower()}
    matching = [d for d in drugs if d["name"].lower() in names]
    ids = {d["drugid"] for d in matching}
    active = [p for p in pairs if p["drugid"] in ids and p.get("removed") is False
              and p.get("usedforrecommendation") is True and p.get("guidelineid")]
    recs = [r for r in recommendations if r["drugid"] in ids]
    return {"drug_ids": sorted(ids), "gene_drug_pairs": active,
        "recommendation_ids": [r["id"] for r in recs],
        "source_status": "guideline_rule_source_found" if active and recs else "no_exact_active_CPIC_rule_found",
        "required_genes": sorted({p["genesymbol"] for p in active}),
        "computation_status": "requires_validated_gene_result_and_context",
        "clinical_dose_generated": False}


def inspect_score(path):
    """Stream rows: missing other alleles are not mislabeled as indels."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""): digest.update(block)
    metadata, flags, count = {}, Counter(), 0
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                if "=" in line:
                    key, value = line.lstrip("#").strip().split("=", 1)
                    if key in metadata: raise ValueError("duplicate_score_metadata")
                    metadata[key] = value
            elif line.strip():
                columns = line.rstrip("\r\n").split("\t"); break
        else: raise ValueError("empty_score_asset")
        for row in csv.DictReader(stream, fieldnames=columns, delimiter="\t"):
            count += 1
            effect, other = row.get("effect_allele", ""), row.get("other_allele", "")
            inferred = row.get("hm_inferOtherAllele", "")
            flags["non_autosomal_rows"] += row.get("hm_chr") not in {str(i) for i in range(1,23)}
            flags["missing_position_rows"] += not row.get("hm_pos", "").isdecimal()
            flags["missing_rsid_rows"] += not bool(re.fullmatch(r"rs[0-9]+", row.get("rsID", "")))
            flags["missing_other_rows"] += not bool(other)
            flags["single_harmonized_other_available_rows"] += not other and bool(re.fullmatch(r"[ACGT]", inferred))
            flags["explicit_complex_allele_rows"] += bool(other) and (len(effect) != 1 or len(other) != 1)
            flags["nonadditive_rows"] += any(row.get(k, "").lower() not in ("", "false", "0")
                for k in ("is_haplotype", "is_diplotype", "is_interaction", "is_dominant", "is_recessive"))
    return {"source_sha256": digest.hexdigest(), "metadata": metadata, "columns": columns,
        "actual_variant_rows": count, "declared_variant_rows": int(metadata["variants_number"]),
        "row_count_matches": count == int(metadata["variants_number"]), "structural_flags": dict(flags),
        "coordinate_verified": False, "endpoint_verified": False, "patient_scored": False}


def build(args):
    root = args.output_directory; root.mkdir(parents=True, exist_ok=args.resume)
    if (root/"collection_receipt.json").exists(): raise ValueError("completed_snapshot_must_not_be_overwritten")
    templates = {p.name:p.read_bytes() for p in args.templates_directory.glob("*.json")}
    catalog = build_item_catalog(templates)
    tables, receipts = {}, []
    for table in ("drug", "pair", "gene", "guideline", "recommendation", "allele", "allele_definition",
                  "gene_result", "diplotype", "sequence_location", "allele_location_value"):
        path = root/"cpic"/(table+".json"); path.parent.mkdir(exist_ok=True)
        query={"genesymbol":"in.(CYP2C19,CYP2C9,SLCO1B1,TPMT,NUDT15,CYP3A5)"} if table=="diplotype" else {}
        cached=args.resume and path.exists()
        rows=json.loads(path.read_text()) if cached else fetch_table(table,query)
        tables[table] = rows
        if not cached: _atomic_write(path, rows)
        receipts.append({"source_url": API+table+"?"+urllib.parse.urlencode(query), "row_count":len(rows),
            "query_filter":query,"resumed_complete_table":cached,
            "file":str(path.relative_to(root)), "sha256":hashlib.sha256(path.read_bytes()).hexdigest()})
        print(json.dumps({"stage":"public_table_complete", "table":table,"rows":len(rows)}),flush=True)
    candidates = json.loads(args.pgs_registry.read_text())
    audited = {}
    for condition, group in candidates.items():
        audited[condition] = []
        for entry in group["entries"]:
            downloaded = entry.get("downloaded")
            if not downloaded: continue
            path = args.pgs_directory/(entry["pgs_id"]+"_hmPOS_GRCh38.txt.gz")
            try:
                record = inspect_score(path)
                record.update(pgs_id=entry["pgs_id"], condition_id=condition,
                    download_hash_matches=record["source_sha256"]==downloaded["sha256"],
                    catalog_weight_type=entry.get("catalog_weight_type"), doi=entry.get("doi"),
                    reported_trait=entry.get("reported_trait"))
            except (OSError, ValueError, KeyError) as error:
                record={"pgs_id":entry["pgs_id"],"status":"asset_audit_failed","reason":type(error).__name__+":"+str(error)}
            audited[condition].append(record)
    _atomic_write(root/"health_candidate_audit.json", audited)
    items = []
    for item in catalog["items"]:
        row = dict(item); row["rule_bound"] = False; row["patient_computed"] = False
        name = item["template_name"]
        if name == "健康风险":
            row.update(calculation_family="published_PGS", source_status="candidate_found" if audited.get(item["trait_id"]) else "local_candidate_missing",
                       candidate_ids=[r["pgs_id"] for r in audited.get(item["trait_id"],[])])
        elif name == "药物指南":
            row.update(calculation_family="pharmacogenetic_gene_result")
            row.update(match_drug(item,json.loads(templates[name+".json"]),tables["drug"],tables["pair"],tables["recommendation"]))
        elif name == "遗传性疾病":
            row.update(calculation_family="condition_specific_variant_and_inheritance", source_status="requires_exact_gene_condition_panel",
                       required_inputs=["condition_specific_pathogenic_alleles","gene_validity_and_inheritance","SNV_indel_CNV_repeat_coverage","phase_when_required"])
        else:
            family = {"ancestry":"ancestry_reference", "lab_indicator":"not_a_measured_lab_value",
                      "gene_environment_interaction":"interaction_background_deferred"}.get(item["semantic"],"trait_specific_genotype_or_PGS")
            row.update(calculation_family=family,source_status="requires_exact_trait_rule")
        items.append(row)
    _atomic_write(root/"all_item_expansion.json",{**{k:v for k,v in catalog.items() if k!="items"},
        "items":items,"rules_fully_bound":0,"patient_results_generated":0,"allow_user_delivery":False})
    with (root/"全部项目补齐清单.csv").open("w",encoding="utf-8-sig",newline="") as stream:
        writer=csv.writer(stream);writer.writerow(["模板","项目","项目身份","计算类别","来源状态","候选模型或基因","规则已绑定","个人已计算"])
        for row in items:
            writer.writerow([row["template_name"],row["name_cn"],row["item_id"],row["calculation_family"],row["source_status"],
                ";".join(row.get("candidate_ids",row.get("required_genes",[]))),False,False])
    summary={"created_at_utc":datetime.now(timezone.utc).isoformat(),"template_count":16,"item_count":len(items),
        "health_candidates_audited":sum(len(v) for v in audited.values()),
        "drug_items_with_exact_active_CPIC_source":sum(r.get("source_status")=="guideline_rule_source_found" for r in items),
        "cpic_source_tables":receipts,"patient_data_read":False,"patient_results_generated":0,"allow_user_delivery":False}
    _atomic_write(root/"collection_receipt.json",summary)
    print(json.dumps({k:v for k,v in summary.items() if k!="cpic_source_tables"}),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("templates-directory","pgs-registry","pgs-directory","output-directory"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--resume",action="store_true",help="Reuse complete table files from an interrupted public snapshot; never overwrite a complete receipt.")
    build(parser.parse_args())


if __name__=="__main__":main()
