"""Collect public disease assets only; never register or score a person.

Full scoring files, paired Ensembl assembly snapshots and pinned detection
catalogues are evidence for later admission, not clinical-ready results.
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
import urllib.error
import urllib.request

from collect_gap_sources_batch_v1 import PGS_METADATA, snapshot, score_candidate
from collect_public_rule_assets_v1 import inspect_score
from run_research_scores_v1 import _atomic_write

TARGETS = {
    "PGS002291": ("鼻咽癌", "direct_disease_candidate"),
    "PGS004245": ("肾癌", "direct_disease_candidate"),
    "PGS000722": ("肾癌", "alternative_requires_endpoint_review"),
    "PGS000787": ("肾癌", "alternative_requires_endpoint_review"),
    "PGS004591": ("重度抑郁症", "direct_disease_candidate_population_transfer_unverified"),
    "PGS000193": ("重度抑郁症", "alternative_requires_endpoint_review"),
    "PGS003442": ("重度抑郁症", "not_admit_cognition_validation_is_not_disease_validation"),
    "PGS000357": ("口腔癌", "reported_oral_but_training_endpoint_broader_requires_review"),
    "PGS018455": ("口腔癌", "alternative_requires_endpoint_review"),
    "PGS000757": ("发作性睡病", "unweighted_and_specific_subtype_requires_review"),
}
REPOS = ("Illumina/ExpansionHunter", "Illumina/SMNCopyNumberCaller", "PacificBiosciences/paraphase", "gymreklab/GangSTR")
ADDITIONAL_PUBLIC_DOCUMENTS = {
    "npc/supplementary_data1.xlsx": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-29570-4/MediaObjects/41467_2022_29570_MOESM3_ESM.xlsx",
    "npc/supplementary_information.pdf": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-29570-4/MediaObjects/41467_2022_29570_MOESM1_ESM.pdf",
    "psychiatric/PGC_download_terms_and_index.html": "https://pgc.unc.edu/for-researchers/download-results/",
}


def collect_additional_documents(root):
    receipts = []
    for relative, url in ADDITIONAL_PUBLIC_DOCUMENTS.items():
        _, receipt = snapshot(root, relative, url, 12_000_000)
        receipts.append({"file": relative, "receipt": receipt, "automatically_interpreted": False})
    _atomic_write(root / "补充公开文档回执.json", receipts)
    return receipts


def audit_weights(path):
    audit = inspect_score(path)
    nonfinite, duplicates, seen = 0, 0, set()
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.rstrip("\r\n").split("\t")
            break
        else:
            raise ValueError("empty_score")
        for row in csv.DictReader(stream, fieldnames=columns, delimiter="\t"):
            try:
                nonfinite += not Decimal(row.get("effect_weight", "")).is_finite()
            except (InvalidOperation, ValueError):
                nonfinite += 1
            # Same genomic site and same encoded effect must be reviewed; do
            # not flag two missing coordinates as a proven duplicate site.
            if row.get("hm_chr") and row.get("hm_pos", "").isdigit():
                key = tuple(row.get(k, "") for k in ("hm_chr", "hm_pos", "effect_allele", "other_allele"))
                duplicates += key in seen
                seen.add(key)
    audit.update(nonfinite_or_invalid_weights=nonfinite, duplicate_encoded_sites=duplicates,
                 full_file_inspected=True, rule_registered=False)
    return audit


def collect_pgs(root):
    path, receipt = snapshot(root, "pgs/pgs_all_metadata_scores.csv", PGS_METADATA)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    metadata = {r["Polygenic Score (PGS) ID"]: r for r in rows}
    if len(metadata) != len(rows):
        raise ValueError("duplicate_catalogue_identifier")

    def one(identifier):
        candidate = {**score_candidate(metadata[identifier]), "disease_cn": TARGETS[identifier][0],
                     "review_scope": TARGETS[identifier][1], "catalogue_url": f"https://www.pgscatalog.org/score/{identifier}/"}
        try:
            url = f"https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/{identifier}/ScoringFiles/Harmonized/{identifier}_hmPOS_GRCh38.txt.gz"
            file, downloaded = snapshot(root, f"pgs/scoring_files/{identifier}_hmPOS_GRCh38.txt.gz", url, 8_000_000)
            audit = audit_weights(file)
            if audit["actual_variant_rows"] != candidate["variant_count"] or not audit["row_count_matches"]:
                raise ValueError("catalogue_header_actual_row_count_disagreement")
            if audit["metadata"].get("pgs_id") != identifier or audit["metadata"].get("HmPOS_build") != "GRCh38":
                raise ValueError("downloaded_model_identity_or_build_mismatch")
            candidate.update(download=downloaded, file=str(file.relative_to(root)), audit=audit,
                             source_status="full_public_weight_file_downloaded_and_inspected")
        except (OSError, ValueError, KeyError) as error:
            candidate.update(source_status="collection_failed", error=f"{type(error).__name__}: {error}")
        return candidate

    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(one, TARGETS))
    output = {"metadata_receipt": receipt, "catalogue_scores": len(rows), "candidates": results,
              "patient_scored": False, "models_registered": 0}
    _atomic_write(root / "PGS完整权重核查.json", output)
    return output


def ensembl_batch(root, assembly, identifiers, batch):
    host = "https://rest.ensembl.org" if assembly == "GRCh38" else "https://grch37.rest.ensembl.org"
    url = host + "/variation/homo_sapiens"
    body = json.dumps({"ids": identifiers}, sort_keys=True).encode()
    request = urllib.request.Request(url, data=body, headers={"Content-Type": "application/json",
        "Accept": "application/json", "User-Agent": "VitaBuddy-public-disease-sources/1"})
    path = root / "rls" / f"{assembly}.batch{batch}.json"
    receipt_path = path.with_suffix(".receipt.json")
    if path.exists() and receipt_path.exists():
        receipt = json.loads(receipt_path.read_text())
        if (receipt["url"] != url or receipt["assembly"] != assembly
                or receipt["request_sha256"] != hashlib.sha256(body).hexdigest()
                or receipt["sha256"] != hashlib.sha256(path.read_bytes()).hexdigest()):
            raise ValueError("cached_batch_identity_changed")
        return json.loads(path.read_bytes())
    with urllib.request.urlopen(request, timeout=50) as response:
        raw = response.read(12_000_001)
        if len(raw) > 12_000_000:
            raise ValueError("batch_response_exceeds_budget")
        result = json.loads(raw)
    if not isinstance(result, dict) or set(result) - set(identifiers):
        raise ValueError("unexpected_batch_response_identity")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)
    _atomic_write(path.with_suffix(".request.json"), {"ids": identifiers})
    _atomic_write(receipt_path, {"url": url, "assembly": assembly, "request_sha256": hashlib.sha256(body).hexdigest(),
        "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw), "requested_count": len(identifiers),
        "returned_count": len(result), "collected_at_utc": datetime.now(timezone.utc).isoformat(), "public_model_ids_only": True})
    return result


def mapping_candidate(row, old, new):
    """Do not complement, silently strand-flip, normalize indels or alter beta."""
    effect, other = row["EA"], row["OA"]
    base = {"source": dict(row), "source_assembly": "GRCh37", "target_assembly": "GRCh38",
            "old_mappings": old.get("mappings", []), "new_mappings": new.get("mappings", []),
            "reference_sequence_verified": False, "coordinate_verified": False, "registered": False}
    if len(effect) != 1 or len(other) != 1 or effect not in "ACGT" or other not in "ACGT":
        return {**base, "status": "complex_allele_requires_two_assembly_haplotype_review"}
    def exact(mapping, assembly, position=None):
        return (mapping.get("assembly_name") == assembly and str(mapping.get("seq_region_name")) == row["CHR"]
            and mapping.get("strand") == 1 and mapping.get("start") == mapping.get("end")
            and (position is None or mapping.get("start") == position)
            and {effect, other} <= set(mapping.get("allele_string", "").split("/")))
    old_matches = [m for m in base["old_mappings"] if exact(m, "GRCh37", int(row["BP"]))]
    new_matches = [m for m in base["new_mappings"] if exact(m, "GRCh38")]
    if len(old_matches) != 1 or len(new_matches) != 1:
        return {**base, "status": "mapping_absent_ambiguous_or_source_pair_not_confirmed"}
    return {**base, "status": "paired_forward_snv_coordinate_candidate", "target_position": new_matches[0]["start"],
            "target_chromosome": new_matches[0]["seq_region_name"], "effect_allele": effect,
            "other_allele": other, "effect_weight_text": row["BETA"]}


def collect_rls(root, source):
    raw = source.read_bytes()
    expected = "3cdf6282d98424ec244f0fce246d40cb1d3322cdd277baf49ac1ad8205007614"
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("fixed_216_weight_source_hash_changed")
    with source.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    ids = [r["rsid"] for r in rows]
    if len(ids) != 216 or len(set(ids)) != 216:
        raise ValueError("source_not_full_216_unique_loci")
    target = root / "rls" / source.name
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(raw)
    results = {"GRCh37": {}, "GRCh38": {}}
    jobs = [(assembly, ids[start:start+108], start//108+1)
            for assembly in results for start in range(0, len(ids), 108)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        pending = {pool.submit(ensembl_batch, root, *job): job for job in jobs}
        for future in as_completed(pending):
            assembly = pending[future][0]
            results[assembly].update(future.result())
    candidates = [mapping_candidate(r, results["GRCh37"].get(r["rsid"], {}), results["GRCh38"].get(r["rsid"], {})) for r in rows]
    output = {"source_sha256": expected, "source_url": "https://zenodo.org/records/10804907",
        "api_documentation": "https://rest.ensembl.org/documentation/info/variation_post",
        "source_loci": 216, "returned_by_assembly": {k: len(v) for k, v in results.items()},
        "status_counts": dict(Counter(r["status"] for r in candidates)), "rows": candidates,
        "partial_model_admitted": False, "models_registered": 0, "patient_scored": False}
    _atomic_write(root / "RLS216全量坐标候选核查.json", output)
    return output


def collect_repo(root, repo):
    prefix = "detection_sources/" + repo.split("/")[1]
    api = "https://api.github.com/repos/" + repo
    info_path, _ = snapshot(root, prefix + "/repository.json", api)
    info = json.loads(info_path.read_bytes())
    # Pin the currently reviewed default-branch revision, not an unverified
    # assertion that it is a tested release of this program.
    commit_path, _ = snapshot(root, prefix + "/commit.json", api + "/commits/" + info["default_branch"])
    sha = json.loads(commit_path.read_bytes())["sha"]
    tree_path, _ = snapshot(root, prefix + "/tree.json", api + "/git/trees/" + sha + "?recursive=1")
    tree = json.loads(tree_path.read_bytes())
    if tree.get("truncated"):
        raise ValueError("incomplete_source_tree")
    blobs = {r["path"]: r for r in tree["tree"] if r["type"] == "blob"}
    selected = [p for p in blobs if "/" not in p and (p.lower().startswith("readme") or p.lower().startswith("license") or p.lower().startswith("copyright") or p == "COPYING")]
    if repo.endswith("ExpansionHunter"):
        selected += ["variant_catalog/grch38/variant_catalog.json"]
        selected += [p for p in blobs if p.startswith("docs/") and p.endswith(".md")][:6]
    elif repo.endswith("SMNCopyNumberCaller"):
        selected += [p for p, r in blobs.items() if p.startswith("data/") and r.get("size", 0) < 500_000][:12]
    elif repo.endswith("paraphase"):
        selected += [p for p, r in blobs.items() if ("config" in p.lower() or "data" in p.lower())
                     and p.endswith((".yaml", ".yml", ".json")) and r.get("size", 0) < 500_000][:8]
    downloaded = []
    for filename in dict.fromkeys(selected):
        file, receipt = snapshot(root, prefix + "/source/" + filename,
            "https://raw.githubusercontent.com/" + repo + "/" + sha + "/" + filename, 1_000_000)
        content = file.read_bytes()
        git_blob = hashlib.sha1(b"blob " + str(len(content)).encode() + b"\0" + content).hexdigest()
        if git_blob != blobs[filename]["sha"]:
            raise ValueError("github_blob_identity_changed")
        downloaded.append({"path": filename, "receipt": receipt, "git_blob_verified": True})
    short_reads = not repo.endswith("paraphase")
    output = {"repo": repo, "source_url": "https://github.com/"+repo, "pinned_default_branch_commit": sha,
        "tested_release_claimed": False, "files": downloaded,
        "existing_short_read_input_applicable": short_reads,
        "input_scope": "short_read_aligned_BAM_requires_tool_specific_QC" if short_reads else "PacBio_HiFi_BAM_not_existing_short_read_data",
        "commercial_license_cleared": False, "rule_registered": False, "program_executed": False}
    _atomic_write(root / prefix / "summary.json", output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rls-source", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if (args.output / "collection_summary.json").exists():
        raise ValueError("completed_collection_must_not_be_overwritten")
    tasks = {"pgs": lambda: collect_pgs(args.output), "rls": lambda: collect_rls(args.output, args.rls_source)}
    tasks["additional_documents"] = lambda: collect_additional_documents(args.output)
    tasks.update({repo: lambda repo=repo: collect_repo(args.output, repo) for repo in REPOS})
    collected, failures = {}, {}
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {pool.submit(fn): key for key, fn in tasks.items()}
        for future in as_completed(jobs):
            key = jobs[future]
            try:
                collected[key] = future.result()
                print(json.dumps({"stage": "collection_complete", "source": key}), flush=True)
            except Exception as error:
                failures[key] = f"{type(error).__name__}: {error}"
                print(json.dumps({"stage": "collection_failed", "source": key, "error": failures[key]}), flush=True)
    summary = {"created_at_utc": datetime.now(timezone.utc).isoformat(), "completed_sources": list(collected),
        "failed_sources": failures, "pgs_downloads": sum(r["source_status"].startswith("full_") for r in collected.get("pgs", {}).get("candidates", [])),
        "rls_status_counts": collected.get("rls", {}).get("status_counts", {}),
        "public_inputs_only": True, "patient_data_read": False, "models_registered": 0,
        "personal_risk_results_generated": 0, "commercial_license_cleared": False}
    _atomic_write(args.output / "collection_summary.json", summary)
    print(json.dumps(summary, ensure_ascii=False), flush=True)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
