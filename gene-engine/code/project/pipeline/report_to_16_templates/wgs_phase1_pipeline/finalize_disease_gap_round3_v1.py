"""Verify public discovery receipts; do not promote them to clinical results."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
from decimal import Decimal
import gzip
import hashlib
import json
import math
from pathlib import Path
import re

from collect_disease_gap_round3_v1 import audit_weights, mapping_candidate
from run_research_scores_v1 import _atomic_write


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_manifest(root):
    path = root / "完整性清单.json"
    if path.exists():
        raise ValueError("manifest_must_not_be_overwritten")
    if not (root / "独立复核结果.json").exists() or not (root / "README.md").exists():
        raise ValueError("verification_and_readme_required")
    files = [{"path": str(file.relative_to(root)), "bytes": file.stat().st_size, "sha256": sha256(file)}
             for file in sorted(root.rglob("*")) if file.is_file() and file != path]
    _atomic_write(path, {"created_at_utc": datetime.now(timezone.utc).isoformat(),
        "file_count_excluding_manifest": len(files), "bytes_excluding_manifest": sum(r["bytes"] for r in files),
        "files": files, "patient_data_included": False})
    print(json.dumps({"manifest_files": len(files), "manifest_bytes": sum(r["bytes"] for r in files)}))


def verify(root):
    if (root / "独立复核结果.json").exists():
        raise ValueError("completed_verification_must_not_be_overwritten")
    receipt_checks = []
    for file in sorted(root.rglob("*.receipt.json")):
        asset = file.with_name(file.name[:-len(".receipt.json")])
        if file.parent.name == "rls":
            asset = file.with_name(file.name.replace(".receipt.json", ".json"))
        receipt = json.loads(file.read_text())
        if sha256(asset) != receipt["sha256"] or asset.stat().st_size != receipt["bytes"]:
            raise ValueError("source_receipt_bytes_or_hash_mismatch:" + str(asset))
        receipt_checks.append(str(file.relative_to(root)))
    pgs = json.loads((root / "PGS完整权重核查.json").read_text())
    weight_checks = []
    for candidate in pgs["candidates"]:
        if not candidate["source_status"].startswith("full_"):
            continue
        actual = audit_weights(root / candidate["file"])
        if actual != candidate["audit"] or actual["source_sha256"] != candidate["download"]["sha256"]:
            raise ValueError("weight_audit_changed:" + candidate["pgs_id"])
        if actual["nonfinite_or_invalid_weights"] or actual["duplicate_encoded_sites"]:
            raise ValueError("invalid_weight_or_duplicate_site")
        weight_checks.append(candidate["pgs_id"])
    rls = json.loads((root / "RLS216全量坐标候选核查.json").read_text())
    with next((root / "rls").glob("*.csv")).open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 216 or len(rls["rows"]) != 216:
        raise ValueError("RLS_model_not_complete")
    mappings = {assembly: {} for assembly in ("GRCh37", "GRCh38")}
    for assembly in mappings:
        for path in sorted((root / "rls").glob(assembly + ".batch[12].json")):
            request = json.loads(path.with_suffix(".request.json").read_text())
            receipt = json.loads(path.with_suffix(".receipt.json").read_text())
            request_bytes = json.dumps(request, sort_keys=True).encode()
            if hashlib.sha256(request_bytes).hexdigest() != receipt["request_sha256"]:
                raise ValueError("source_query_hash_changed")
            data = json.loads(path.read_text())
            if set(data) - set(request["ids"]) or set(mappings[assembly]) & set(data):
                raise ValueError("response_identity_or_repeated_batch")
            mappings[assembly].update(data)
        if set(mappings[assembly]) != {r["rsid"] for r in rows}:
            raise ValueError("not_all_216_identifiers_returned")
    for row, candidate in zip(rows, rls["rows"]):
        actual = mapping_candidate(row, mappings["GRCh37"][row["rsid"]], mappings["GRCh38"][row["rsid"]])
        if actual != candidate:
            raise ValueError("crosswalk_reproduction_mismatch")

    # Read the exact reviewed source table, preserving A1 and ORjoint. The
    # independent check does not substitute conditional/univariate ORs.
    from pypdf import PdfReader
    pdf = root / "npc/supplementary_information.pdf"
    if sha256(pdf) != "70dac042ad8a0f02df3c92b3cc52368517891ba6d399f9860cbafedbd84f305b":
        raise ValueError("NPC_supplement_hash_changed")
    text = PdfReader(pdf).pages[19].extract_text()
    table = text.split("Supplementary Table 3.", 1)[1].split("Supplementary Table 4.", 1)[0]
    pattern = r"(rs\d+)\s+(\d+)\s+(\d+)\s+([^\n]+?)\s+([ACGT])\s+(0\.\d+)\s+(\d+\.\d+)\s+\(([^)]+)\)"
    parsed = {match[0]: {"rsid": match[0], "chromosome": match[1], "position_hg19": match[2],
        "locus": match[3], "A1_minor_allele": match[4], "frequency_text": match[5], "ORjoint_text": match[6],
        "confidence_interval_text": match[7]} for match in re.findall(pattern, table)}
    if len(parsed) != 12 or "A1, minor allele" not in table:
        raise ValueError("source_table_not_unambiguously_extracted")
    file = root / "pgs/scoring_files/PGS002291_hmPOS_GRCh38.txt.gz"
    with gzip.open(file, "rt") as stream:
        weights = list(csv.DictReader((line for line in stream if not line.startswith("#")), delimiter="\t"))
    if {r["rsID"] for r in weights} != set(parsed):
        raise ValueError("NPC_publication_score_identity_mismatch")
    for row in weights:
        original = parsed[row["rsID"]]
        if (row["chr_name"] != original["chromosome"] or row["chr_position"] != original["position_hg19"]
                or row["effect_allele"] != original["A1_minor_allele"] or Decimal(row["OR"]) != Decimal(original["ORjoint_text"])
                or not math.isclose(float(row["effect_weight"]), math.log(float(original["ORjoint_text"])), rel_tol=0, abs_tol=1e-14)):
            raise ValueError("NPC_source_effect_or_OR_direction_mismatch:" + row["rsID"])
    _atomic_write(root / "鼻咽癌原文系数核对.json", {"model_id": "PGS002291", "source_pdf_sha256": sha256(pdf),
        "source_doi": "https://doi.org/10.1038/s41467-022-29570-4", "source_table": "Supplementary Table 3, PDF page 20",
        "all_12_original_ids_positions_A1_ORjoint_verified": True, "all_12_weights_are_log_ORjoint": True,
        "visual_table_review_completed": True, "A1_is_not_always_risk_increasing": True,
        "other_allele_unique_not_proven_by_table": True,
        "ambiguous_other_allele_ids": [r["rsID"] for r in weights if "/" in r.get("hm_inferOtherAllele", "")],
        "rows": list(parsed.values()), "registered": False})
    repositories = []
    for path in sorted((root / "detection_sources").glob("*/summary.json")):
        summary = json.loads(path.read_text())
        tree = json.loads((path.parent / "tree.json").read_text())
        blobs = {r["path"]: r for r in tree["tree"] if r["type"] == "blob"}
        for entry in summary["files"]:
            asset = path.parent / "source" / entry["path"]
            raw = asset.read_bytes()
            git_hash = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()
            if git_hash != blobs[entry["path"]]["sha"] or sha256(asset) != entry["receipt"]["sha256"]:
                raise ValueError("pinned_source_blob_mismatch")
        repositories.append({"repo": summary["repo"], "commit": summary["pinned_default_branch_commit"], "source_files_verified": len(summary["files"])})
    output = {"verified_at_utc": datetime.now(timezone.utc).isoformat(), "receipt_assets_verified": len(receipt_checks),
        "pgs_full_files_reverified": weight_checks, "pgs_total_rows": sum(r["audit"]["actual_variant_rows"] for r in pgs["candidates"]),
        "rls_source_and_all_216_crosswalk_rows_reproduced": True, "rls_reference_FASTA_verified": False,
        "npc_all_12_source_coefficients_reproduced": True, "repositories_verified": repositories,
        "patient_data_read": False, "models_registered": 0, "new_personal_scores": 0}
    _atomic_write(root / "独立复核结果.json", output)
    print(json.dumps(output, ensure_ascii=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--manifest-only", action="store_true", help="Create immutable hashes after source verification and README")
    args = parser.parse_args()
    if args.manifest_only:
        write_manifest(args.root)
    else:
        verify(args.root)


if __name__ == "__main__":
    main()
