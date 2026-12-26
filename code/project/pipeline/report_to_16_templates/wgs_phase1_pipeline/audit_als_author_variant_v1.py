"""Public-only exact original-assembly audit of all 13 ALS author loci."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import urllib.request

from run_research_scores_v1 import _atomic_write


def source_candidates(row, data):
    if data.get("refsnp_id") != row["ID"].removeprefix("rs"):
        raise ValueError("official_refsnp_identity_changed_or_merged")
    result = []
    for placement in data.get("primary_snapshot_data", {}).get("placements_with_allele", []):
        annotation = placement.get("placement_annot", {})
        if annotation.get("is_aln_opposite_orientation") is not False or annotation.get("is_mismatch") is not False:
            continue
        builds = [a["assembly_name"] for a in annotation.get("seq_id_traits_by_assembly", []) if a.get("is_chromosome")]
        if not placement["seq_id"].startswith("NC_") or not any(b.startswith("GRCh37") for b in builds):
            continue
        for allele in placement.get("alleles", []):
            spdi = allele["allele"]["spdi"]
            if spdi["deleted_sequence"] == spdi["inserted_sequence"]: continue
            result.append({"seq_id": spdi["seq_id"], "position_1based": spdi["position"]+1,
                           "reference": spdi["deleted_sequence"], "alternate": spdi["inserted_sequence"]})
    return result


def run(asset, output):
    raw = asset.read_bytes()
    if hashlib.sha256(raw).hexdigest() != "c061081631f84416694bd61d18731996cd59be9ae5fd4ba44b449b9926b8f86c":
        raise ValueError("ALS_author_asset_hash_changed")
    rows = list(csv.DictReader(gzip.decompress(raw).decode().splitlines(), delimiter="\t"))
    if len(rows) != 13 or len({r["ID"] for r in rows}) != 13: raise ValueError("all_13_author_loci_required")
    output.mkdir(mode=0o700, parents=True, exist_ok=False)
    def one(row):
        url = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/" + row["ID"].removeprefix("rs")
        base = {"source_row": row, "weights_changed": False, "patient_data_included": False}
        try:
            with urllib.request.urlopen(url, timeout=35) as response:
                data_raw = response.read(3_000_001)
            if len(data_raw) > 3_000_000: raise ValueError("response_exceeds_budget")
            path = output / (row["ID"] + ".json"); path.write_bytes(data_raw)
            _atomic_write(output / (row["ID"] + ".receipt.json"), {"url": url, "sha256": hashlib.sha256(data_raw).hexdigest(),
                          "bytes": len(data_raw), "collected_at_utc": datetime.now(timezone.utc).isoformat()})
            candidates = source_candidates(row, json.loads(data_raw))
            matches = [c for c in candidates if c["position_1based"] == int(row["POS"])
                       and c["reference"] == row["REF"] and c["alternate"] == row["ALT"]]
            return {**base, "status": "exact_original_assembly_record_found" if len(matches) == 1 else "original_assembly_identity_unresolved",
                    "official_original_assembly_candidates": candidates, "exact_source_match_count": len(matches)}
        except Exception as error:
            return {**base, "status": "public_lookup_failed", "error": type(error).__name__ + ":" + str(error)[:200]}
    with ThreadPoolExecutor(max_workers=3) as pool: result = list(pool.map(one, rows))
    summary = {"source_score_sha256": hashlib.sha256(raw).hexdigest(), "author_locus_count": 13,
               "exact_original_assembly_matches": sum(r.get("exact_source_match_count") == 1 for r in result),
               "rows": result, "model_admitted": False, "partial_score_computed": False,
               "note": "Source-coordinate identity review only. Equivalent indel representations need both-haplotype proof, not a guessed replacement rsID."}
    _atomic_write(output / "ALS原始位点核查.json", summary)
    print(json.dumps({k: v for k, v in summary.items() if k != "rows"}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__); p.add_argument("--asset", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True); a = p.parse_args(); run(a.asset, a.output)
