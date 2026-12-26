"""Acquire and audit public weights, not genotypes or personal disease risk.

Keep author weights intact, distinguish subtype models and identify unresolved
indel representations without repairing or dropping source variants.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import json
from pathlib import Path
import time

from collect_gap_sources_batch_v1 import PGS_METADATA, snapshot, score_candidate
from collect_disease_gap_round3_v1 import audit_weights
from run_research_scores_v1 import _atomic_write

ALS_BASE = "https://csg.sph.umich.edu/larsf/SuppData/ALS_UKB_2023/"
ALS_FILES = {
    "alsMetaSummaryStats_march21st2018_GWAS_Hits_PRS.txt.gz":
        {"expected_rows": 13, "weight_column": "BETA", "id_column": "ID", "method": "published_GWAS_hits_weighted_sum"},
    "Dou_PRS_Weights.hg19.txt.gz":
        {"expected_rows": 275, "weight_column": "BETA", "id_column": "ID", "method": "author_supplied_Dou_score_requires_C9_scope_review"},
    "alsMetaSummaryStats_march21st2018_PRSCS_Weights.txt.gz":
        {"expected_rows": 1116947, "weight_column": "PRSCS_auto", "id_column": "dbSNPID", "method": "published_PRS_CS_auto_fixed_weights_no_training"},
}
PGS_TARGETS = {
    "PGS004248": ("非霍奇金淋巴瘤", "not_all_lymphoma"),
    "PGS003455": ("滤泡性淋巴瘤", "specific_lymphoma_subtype"),
    "PGS000874": ("慢性淋巴细胞白血病", "not_all_leukemia"),
    "PGS003448": ("急性淋巴细胞白血病", "not_all_leukemia"),
    "PGS003451": ("边缘区淋巴瘤", "specific_lymphoma_subtype"),
    "PGS003453": ("慢性淋巴细胞白血病", "not_all_leukemia"),
    "PGS003454": ("弥漫大B细胞淋巴瘤", "specific_lymphoma_subtype"),
}
PUBLIC_DOCUMENTS = {
    "als/author_landing.html": ALS_BASE,
    "als/jin_preprint.html": "https://pmc.ncbi.nlm.nih.gov/articles/PMC10996827/",
    "als/dou_original_supplement.pdf": "https://cdn-links.lww.com/permalink/nxg/a/nxg_2023_05_02_goutman_1_sdc1.pdf",
    "hcc/ghouse_2025_article.html": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12355075/",
    "hcc/ghouse_2025_supplement.pdf": "https://pmc.ncbi.nlm.nih.gov/articles/instance/12355075/bin/mmc1.pdf",
    "hcc/ghouse_2025_supplement.docx": "https://pmc.ncbi.nlm.nih.gov/articles/instance/12355075/bin/mmc2.docx",
    "hcc/2026_publication_metadata.json": "https://api.crossref.org/works/10.1016/j.xhgg.2026.100639",
}


def file_hash(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def audit_author_weights(path, weight_column, id_column):
    """Full streaming audit; no reconstruction or coefficient conversion."""
    chromosomes, examples = Counter(), []
    rows = invalid = duplicates = absent_ids = complex_alleles = 0
    seen = set()
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        header = next(stream).split()
        required = {"CHROM", "POS", "EA", "OA", weight_column, id_column}
        if not required <= set(header) or len(set(header)) != len(header):
            raise ValueError("unexpected_author_weight_schema")
        for line in stream:
            if not line.strip():
                continue
            values = line.split()
            if len(values) != len(header):
                raise ValueError("malformed_author_weight_row")
            row = dict(zip(header, values))
            rows += 1
            chromosomes[row["CHROM"]] += 1
            bad = (not row["POS"].isdigit() or int(row["POS"]) <= 0
                   or row["CHROM"] not in {str(i) for i in range(1, 23)} | {"X", "Y"}
                   or not row["EA"] or not row["OA"] or row["EA"] == row["OA"]
                   or any(b not in "ACGT" for b in row["EA"] + row["OA"]))
            try:
                bad = bad or not Decimal(row[weight_column]).is_finite()
            except InvalidOperation:
                bad = True
            invalid += bool(bad)
            complex_alleles += len(row["EA"]) != 1 or len(row["OA"]) != 1
            absent_ids += not row[id_column].startswith("rs")
            key = (row["CHROM"], row["POS"], row["EA"], row["OA"])
            duplicates += key in seen
            seen.add(key)
            if len(examples) < 2:
                examples.append(row)
    return {"actual_rows": rows, "columns": header, "weight_column": weight_column,
            "invalid_rows": invalid, "duplicate_encoded_sites": duplicates,
            "non_rsid_identifiers": absent_ids, "complex_allele_rows": complex_alleles,
            "chromosome_counts": dict(chromosomes), "example_source_rows": examples,
            "full_file_inspected": True, "source_assembly": "GRCh37",
            "reference_sequence_verified": False, "model_registered": False}


def collect_als(root):
    results = []
    for name, spec in ALS_FILES.items():
        path, receipt = snapshot(root, "als/weights/" + name, ALS_BASE + name, 32_000_000)
        audit = audit_author_weights(path, spec["weight_column"], spec["id_column"])
        if audit["actual_rows"] != spec["expected_rows"] or audit["invalid_rows"] or audit["duplicate_encoded_sites"]:
            raise ValueError("author_full_weight_audit_failed:" + name)
        results.append({"file": str(path.relative_to(root)), "receipt": receipt, "audit": audit,
                        "method": spec["method"], "source_weights_changed": False,
                        "source_status": "full_public_author_weights_downloaded_and_inspected",
                        "commercial_license_cleared": False, "personal_risk_validated": False})
    output = {"models": results, "article_doi": "10.1007/s00415-024-12644-2",
              "preprint_doi": "10.1101/2024.03.28.24305037",
              "original_dou_doi": "10.1212/NXG.0000000000200079",
              "models_registered": 0, "patient_scored": False}
    _atomic_write(root / "ALS完整原始权重核查.json", output)
    return output


def collect_pgs(root, existing):
    path, receipt = snapshot(root, "pgs/pgs_all_metadata_scores.csv", PGS_METADATA)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        records = list(csv.DictReader(stream))
    metadata = {r["Polygenic Score (PGS) ID"]: r for r in records}
    if len(metadata) != len(records):
        raise ValueError("duplicate_pgs_id")
    def one(identifier):
        entry = {**score_candidate(metadata[identifier]), "disease_cn": PGS_TARGETS[identifier][0],
                 "parent_scope_limit": PGS_TARGETS[identifier][1]}
        url = f"https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/{identifier}/ScoringFiles/Harmonized/{identifier}_hmPOS_GRCh38.txt.gz"
        name = identifier + "_hmPOS_GRCh38.txt.gz"
        path, downloaded = snapshot(root, "pgs/scoring_files/" + name, url, 8_000_000)
        audit = audit_weights(path)
        if (audit["actual_variant_rows"] != entry["variant_count"] or not audit["row_count_matches"]
                or audit["nonfinite_or_invalid_weights"] or audit["duplicate_encoded_sites"]
                or audit["metadata"].get("pgs_id") != identifier
                or audit["metadata"].get("HmPOS_build") != "GRCh38"):
            raise ValueError("pgs_full_file_audit_failed:" + identifier)
        old = existing / name
        previous = {"path": str(old), "sha256": file_hash(old)} if old.exists() else None
        if previous and previous["sha256"] != downloaded["sha256"]:
            raise ValueError("previous_asset_differs_from_live_upstream:" + identifier)
        return {**entry, "file": str(path.relative_to(root)), "receipt": downloaded, "audit": audit,
                "previous_asset": previous,
                "discovery_status": "reverified_existing_asset" if previous else "new_weight_asset_in_this_batch"}
    with ThreadPoolExecutor(max_workers=3) as pool:
        entries = list(pool.map(one, PGS_TARGETS))
    output = {"metadata_receipt": receipt, "catalogue_scores": len(records), "models": entries,
              "models_registered": 0, "patient_scored": False}
    _atomic_write(root / "血液肿瘤亚型完整权重核查.json", output)
    return output


def primary_forward_spdi(record):
    """Retain exact RefSNP alleles; no VCF normalization or inferred lift-over."""
    result = []
    for placement in record.get("primary_snapshot_data", {}).get("placements_with_allele", []):
        annot = placement.get("placement_annot", {})
        if (annot.get("is_aln_opposite_orientation") is not False
                or annot.get("is_mismatch") is not False or annot.get("seq_type") != "refseq_chromosome"):
            continue
        for assembly in annot.get("seq_id_traits_by_assembly", []):
            name = assembly.get("assembly_name", "")
            if (not name.startswith(("GRCh37.", "GRCh38.")) or not assembly.get("is_chromosome")
                    or assembly.get("is_alt") or assembly.get("is_patch")):
                continue
            alleles = [a["allele"]["spdi"] for a in placement.get("alleles", [])]
            if not alleles or any(a["seq_id"] != placement["seq_id"] for a in alleles):
                raise ValueError("refsnp_spdi_sequence_identity_mismatch")
            result.append({"assembly": name, "sequence": placement["seq_id"], "alleles": alleles})
    return result


def literal_insertion_check(source, placements):
    """Only a literal same-boundary check. Repeat-equivalent haplotypes stay held."""
    ea, oa = source["EA"], source["OA"]
    short, long = sorted((ea, oa), key=len)
    if len(short) != 1 or not long.startswith(short) or len(short) == len(long):
        return {"status": "requires_full_haplotype_review", "registered": False}
    inserted = long[len(short):]
    old = [p for p in placements if p["assembly"].startswith("GRCh37.")]
    chromosome = {"X": 23, "Y": 24}.get(source["CHR"])
    if chromosome is None:
        chromosome = int(source["CHR"])
    prefix = f"NC_{chromosome:06d}."
    old = [p for p in old if p["sequence"].startswith(prefix)]
    matches = [p for p in old if any(
        a["position"] == int(source["BP"]) and a["deleted_sequence"] == ""
        and a["inserted_sequence"] == inserted for a in p["alleles"])]
    status = ("source_assembly_primary_chromosome_unavailable" if not old else
              "literal_source_insertion_in_refsnp" if matches else "literal_source_insertion_not_confirmed")
    return {"status": status,
            "source_literal_insertion": inserted, "source_boundary_0_based": int(source["BP"]),
            "full_haplotype_verified": False, "registered": False,
            "source_error_proven": False, "source_weight_changed": False}


def collect_rls(root, source):
    expected = "3cdf6282d98424ec244f0fce246d40cb1d3322cdd277baf49ac1ad8205007614"
    if file_hash(source) != expected:
        raise ValueError("rls_source_hash_changed")
    with source.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 216 or len({r["rsid"] for r in rows}) != 216:
        raise ValueError("rls_not_whole_source")
    complex_rows = [r for r in rows if len(r["EA"]) != 1 or len(r["OA"]) != 1]
    if len(complex_rows) != 13:
        raise ValueError("rls_complex_source_scope_changed")
    entries = []
    for row in complex_rows:
        identifier = row["rsid"][2:]
        try:
            url = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/" + identifier
            path, receipt = snapshot(root, "rls/refsnp/" + row["rsid"] + ".json", url, 8_000_000)
            record = json.loads(path.read_bytes())
            if str(record.get("refsnp_id")) != identifier:
                raise ValueError("refsnp_identity_mismatch")
            placements = primary_forward_spdi(record)
            entries.append({"source": row, "receipt": receipt, "primary_forward_placements": placements,
                            "literal_check": literal_insertion_check(row, placements), "status": "public_record_collected"})
        except (OSError, ValueError, KeyError) as error:
            entries.append({"source": row, "status": "collection_failed", "error": str(error)})
        time.sleep(0.4)  # Public unauthenticated NCBI API: below three requests/s.
    previous = source.parent.parent
    ensembl = {}
    for name in ("GRCh37.batch1.json", "GRCh37.batch2.json", "GRCh38.batch1.json", "GRCh38.batch2.json"):
        path = previous / "rls" / name
        receipt_path = path.with_suffix(".receipt.json")
        receipt = json.loads(receipt_path.read_text())
        if file_hash(path) != receipt["sha256"]:
            raise ValueError("previous_ensembl_snapshot_hash_changed")
        for identifier, data in json.loads(path.read_bytes()).items():
            if identifier in {r["rsid"] for r in complex_rows}:
                ensembl.setdefault(identifier, []).extend(data.get("mappings", []))
    for entry in entries:
        entry["previous_ensembl_mappings"] = ensembl.get(entry["source"]["rsid"], [])
    output = {"original_source": str(source), "source_sha256": expected, "whole_source_rows": 216,
              "complex_rows_reviewed": len(entries), "variants": entries, "registered": False,
              "spdi_documentation": "https://www.ncbi.nlm.nih.gov/variation/notation/",
              "no_variants_removed_or_weights_changed": True}
    _atomic_write(root / "不宁腿13复杂位点_第二来源核查.json", output)
    return output


def collect_documents(root):
    results = []
    for relative, url in PUBLIC_DOCUMENTS.items():
        try:
            path, receipt = snapshot(root, relative, url, 12_000_000)
            raw = path.read_bytes()
            if relative.endswith(".pdf") and not raw.startswith(b"%PDF-"):
                raise ValueError("response_is_not_pdf_not_an_accepted_source")
            if relative.endswith(".html") and any(t in raw.lower() for t in
                (b"recaptcha", b"checking your browser", b"verify you are human")):
                raise ValueError("access_challenge_not_an_accepted_source_no_bypass_attempted")
            if relative.endswith(".docx") and not raw.startswith(b"PK"):
                raise ValueError("response_is_not_docx_not_an_accepted_source")
            if relative.endswith(".json"):
                metadata = json.loads(raw)["message"]
                if metadata["DOI"].lower() != "10.1016/j.xhgg.2026.100639":
                    raise ValueError("publication_identity_mismatch")
            results.append({"file": relative, "receipt": receipt, "status": "raw_source_downloaded",
                            "contents_interpreted": False})
        except (OSError, ValueError, KeyError) as error:
            results.append({"file": relative, "url": url, "status": "not_accepted_source", "error": str(error)})
    _atomic_write(root / "论文与补充材料回执.json", results)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rls-source", type=Path, required=True)
    parser.add_argument("--existing-pgs", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if (args.output / "文件清单.json").exists():
        raise ValueError("finalized_output_is_immutable_use_new_directory")
    jobs = {"als": lambda: collect_als(args.output), "pgs": lambda: collect_pgs(args.output, args.existing_pgs),
            "rls": lambda: collect_rls(args.output, args.rls_source), "documents": lambda: collect_documents(args.output)}
    result = {"started_utc": datetime.now(timezone.utc).isoformat(), "patient_scored": False,
              "models_registered": 0, "commercial_permissions_granted": False, "tasks": {}}
    with ThreadPoolExecutor(max_workers=4) as pool:
        pending = {pool.submit(job): name for name, job in jobs.items()}
        for future in as_completed(pending):
            name = pending[future]
            try:
                value = future.result()
                result["tasks"][name] = {"status": "collected", "records": len(value) if isinstance(value, list) else None}
            except Exception as error:
                result["tasks"][name] = {"status": "failed", "error": f"{type(error).__name__}: {error}"}
            _atomic_write(args.output / "采集运行状态.json", result)
            print(name, result["tasks"][name], flush=True)
    result["finished_utc"] = datetime.now(timezone.utc).isoformat()
    _atomic_write(args.output / "采集运行状态.json", result)


if __name__ == "__main__":
    main()
