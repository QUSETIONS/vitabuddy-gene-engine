"""Re-open acquired public assets, derive bounded source tables and seal a manifest."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

from pypdf import PdfReader
from collect_disease_materials_round4_v1 import audit_author_weights, file_hash, literal_insertion_check, primary_forward_spdi
from collect_disease_gap_round3_v1 import audit_weights
from collect_gap_sources_round2_v1 import TableParser
from run_research_scores_v1 import _atomic_write


def derive_hcc_table(root):
    path = root / "hcc/ghouse_2025_article.html"
    parser = TableParser()
    parser.feed(path.read_text())
    header = ["Chr", "Position", "Gene", "Location", "rs number", "EA", "NEA", "Beta", "SE", "p value"]
    tables = [t for t in parser.tables if t["rows"] and [c["text"] for c in t["rows"][0]] == header]
    if len(tables) != 1:
        raise ValueError("HCC_table_identity_not_unique")
    population, variants = None, []
    for row in tables[0]["rows"][1:]:
        cells = [c["text"] for c in row]
        if len(cells) == 1 and cells[0]:
            if cells[0].startswith("European ancestry"):
                population = "European"
            elif cells[0].startswith("East Asian ancestry"):
                population = "East_Asian"
            else:
                raise ValueError("unexpected_HCC_population_heading")
        elif len(cells) == 10:
            if population is None or not cells[4].startswith("rs"):
                raise ValueError("unidentified_HCC_table_row")
            variants.append({"population": population, "source_cells": dict(zip(header, cells)),
                             "coefficient_scope": "GWAS_meta_analysis_not_excluding_CHB_PRS_coefficient",
                             "reference_assembly_verified": False, "admitted_as_pgs_weight": False})
    if len(variants) != 10 or Counter(v["population"] for v in variants) != {"European": 8, "East_Asian": 2}:
        raise ValueError("HCC_table_scope_changed")
    _atomic_write(root / "肝癌2025_原关联表_非PRS权重.json", {
        "source_file": str(path.relative_to(root)), "source_sha256": file_hash(path),
        "doi": "10.1016/j.jhepr.2025.101485", "table": "Table 1", "variants": variants,
        "original_prs": {"variant_count": 8, "population": "European", "CHB_excluded_from_weight_estimation": True,
            "endpoints": ["cirrhosis_to_HCC", "HCC_to_death_from_HCC"],
            "exact_original_PRS_coefficients_recovered": False},
        "registered": False})
    return len(variants)


def quarantine_rejected_responses(root):
    path = root / "论文与补充材料回执.json"
    docs = json.loads(path.read_text())
    for entry in docs:
        if entry["status"] != "not_accepted_source":
            continue
        if "rejected_response_file" in entry:
            if not (root / entry["rejected_response_file"]).is_file():
                raise ValueError("quarantined_response_missing")
            continue
        source = root / entry["file"]
        if not source.exists():
            continue
        relative = "rejected_responses/" + entry["file"].replace("/", "_") + ".response.html"
        target = root / relative
        if target.exists():
            raise ValueError("quarantine_destination_exists")
        target.parent.mkdir(parents=True, exist_ok=True)
        source.rename(target)
        receipt = source.with_name(source.name + ".receipt.json")
        if receipt.exists():
            receipt.rename(target.with_name(target.name + ".receipt.json"))
        entry["rejected_response_file"] = relative
        entry["requested_file"] = entry.pop("file")
    _atomic_write(path, docs)
    return Counter(d["status"] for d in docs)


def verify(root):
    receipts = list(root.rglob("*.receipt.json"))
    for path in receipts:
        receipt = json.loads(path.read_text())
        original = path.with_name(path.name[:-len(".receipt.json")])
        if (not original.is_file() or original.stat().st_size != receipt["bytes"]
                or file_hash(original) != receipt["sha256"]):
            raise ValueError("source_receipt_mismatch:" + str(path))
    als = json.loads((root / "ALS完整原始权重核查.json").read_text())
    for model in als["models"]:
        audit = model["audit"]
        got = audit_author_weights(root / model["file"], audit["weight_column"],
                                   "dbSNPID" if audit["weight_column"] == "PRSCS_auto" else "ID")
        if got != audit or file_hash(root / model["file"]) != model["receipt"]["sha256"]:
            raise ValueError("ALS_full_source_audit_disagrees")
    blood = json.loads((root / "血液肿瘤亚型完整权重核查.json").read_text())
    for model in blood["models"]:
        if audit_weights(root / model["file"]) != model["audit"]:
            raise ValueError("PGS_full_source_audit_disagrees")
        if model["previous_asset"] and file_hash(Path(model["previous_asset"]["path"])) != model["receipt"]["sha256"]:
            raise ValueError("reused_source_no_longer_identical")
    rls = json.loads((root / "不宁腿13复杂位点_第二来源核查.json").read_text())
    source = Path(rls["original_source"])
    if file_hash(source) != rls["source_sha256"]:
        raise ValueError("RLS_original_source_identity_changed")
    with source.open(encoding="utf-8-sig", newline="") as stream:
        original = {r["rsid"]: r for r in csv.DictReader(stream)}
    if len(rls["variants"]) != 13 or len({v["source"]["rsid"] for v in rls["variants"]}) != 13:
        raise ValueError("RLS_complex_audit_not_complete")
    for entry in rls["variants"]:
        row = entry["source"]
        if entry["status"] != "public_record_collected" or row != original[row["rsid"]]:
            raise ValueError("RLS_original_row_changed_or_source_failed")
        raw = json.loads((root / "rls/refsnp" / (row["rsid"] + ".json")).read_text())
        if str(raw.get("refsnp_id")) != row["rsid"][2:]:
            raise ValueError("RLS_record_identity_mismatch")
        placements = primary_forward_spdi(raw)
        if placements != entry["primary_forward_placements"] or literal_insertion_check(row, placements) != entry["literal_check"]:
            raise ValueError("RLS_public_representation_audit_disagrees")
    mismatch = next(e for e in rls["variants"] if e["source"]["rsid"] == "rs564770132")
    inserted = {a["inserted_sequence"] for p in mismatch["primary_forward_placements"] for a in p["alleles"]}
    if inserted != {"", "GA", "TA"} or mismatch["literal_check"]["source_literal_insertion"] != "AA":
        raise ValueError("RLS_flagged_public_alleles_changed")
    pdf = root / "als/dou_original_supplement.pdf"
    pages = PdfReader(pdf).pages
    table4 = pages[8].extract_text()
    if len(pages) != 26 or not all(t in table4 for t in ("275", "280", "C9orf72")):
        raise ValueError("ALS_supplement_table_scope_changed")
    hcc_rows = derive_hcc_table(root)
    document_counts = quarantine_rejected_responses(root)
    counts = Counter(m["discovery_status"] for m in blood["models"])
    output = {"verified_at_utc": datetime.now(timezone.utc).isoformat(), "source_receipts_verified": len(receipts),
        "als_full_weight_models": len(als["models"]), "als_full_weight_rows": sum(m["audit"]["actual_rows"] for m in als["models"]),
        "blood_subtype_models": len(blood["models"]), "blood_subtype_rows": sum(m["audit"]["actual_variant_rows"] for m in blood["models"]),
        "blood_new_files": counts["new_weight_asset_in_this_batch"], "blood_reverified_existing_files": counts["reverified_existing_asset"],
        "rls_complex_public_records_verified": len(rls["variants"]), "hcc_association_rows_not_pgs_weights": hcc_rows,
        "document_results": dict(document_counts), "all_source_hashes_and_full_weight_rows_rechecked": True,
        "patient_data_read": False, "new_models_registered": 0, "new_personal_scores_or_tiers": 0,
        "clinical_validation_completed": False, "commercial_permissions_cleared": False}
    _atomic_write(root / "独立复核结果.json", output)
    return output


def seal(root):
    files = [{"path": str(p.relative_to(root)), "bytes": p.stat().st_size, "sha256": file_hash(p)}
             for p in sorted(root.rglob("*")) if p.is_file() and p.name != "文件清单.json"]
    manifest = {"files": files, "file_count_excluding_manifest": len(files),
                "bytes_excluding_manifest": sum(p["bytes"] for p in files)}
    _atomic_write(root / "文件清单.json", manifest)
    # Reopen both the manifest and every listed artifact after the final write.
    for entry in json.loads((root / "文件清单.json").read_text())["files"]:
        path = root / entry["path"]
        if path.stat().st_size != entry["bytes"] or file_hash(path) != entry["sha256"]:
            raise ValueError("final_manifest_mismatch")
    return {k: v for k, v in manifest.items() if k != "files"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--seal", action="store_true", help="Freeze after README and review notes are complete.")
    args = parser.parse_args()
    if (args.root / "文件清单.json").exists():
        raise ValueError("finalized_output_is_immutable_use_new_directory")
    print(json.dumps(verify(args.root), ensure_ascii=False, indent=2))
    if args.seal:
        print(json.dumps(seal(args.root), ensure_ascii=False))


if __name__ == "__main__":
    main()
