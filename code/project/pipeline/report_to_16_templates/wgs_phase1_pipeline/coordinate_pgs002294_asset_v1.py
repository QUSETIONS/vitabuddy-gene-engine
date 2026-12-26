"""Build a public, auditable GRCh38 coordinate derivative without changing weights.

Uses exact rsID/allele-pair dbSNP records, explicit NCBI merge receipts and the
actual FASTA. This is an input asset adapter, not another disease risk model.
The original score remains unchanged; the derivative has a separate identity.
"""
from __future__ import annotations

import argparse
import copy
import csv
import gzip
import json
import subprocess
from pathlib import Path

from pgs002294_research import _parse_catalog_score, SCORE_SHA256
from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write

MODEL_ID = "PGS002294-coordinated-GRCh38-v1"


def research_experiment_config(registry, policy, model_digest):
    """Bind a coordinate derivative in an isolated research-only registry copy."""
    registry, policy = copy.deepcopy(registry), copy.deepcopy(policy)
    if registry.get("absolute_risk_models") or registry.get("relative_genetic_models"):
        raise ValueError("experiment_requires_empty_approved_model_catalogs")
    relative = registry["inventory"]["breast_cancer"]["relative_genetic_risk"]
    if relative.get("status") != "research_candidate_only":
        raise ValueError("source_model_not_research_candidate")
    candidate = relative.get("candidate", {})
    if candidate.get("pgs_id") != "PGS002294" or candidate.get("scoring_file_sha256") != SCORE_SHA256:
        raise ValueError("source_registry_not_bound_to_original_score")
    relative.setdefault("research_comparators", []).append({"model_id": MODEL_ID,
        "scoring_file_sha256": model_digest, "source_scoring_file_sha256": SCORE_SHA256,
        "scope": "coordinate_derivative_research_only_not_new_clinical_model"})
    found = False
    for plugin in policy["plugins"]:
        if plugin["condition_id"] == "breast_cancer":
            if plugin.get("model_id") != "PGS002294" or plugin.get("score_asset_sha256") != SCORE_SHA256 or plugin.get("research_use_authorized") is not True:
                raise ValueError("source_plugin_not_authorized_pinned_research_asset")
            plugin.update(model_id=MODEL_ID, model_version="1", adapter_id="generic_additive",
                asset_id="coordinated", input_key="coordinated", score_asset_sha256=model_digest)
            found = True
    if not found:
        raise ValueError("source_primary_plugin_missing")
    policy["source_registry"] = "registry.research.json"
    policy["experiment_scope"] = "coordinated_asset_research_execution_not_production_registry"
    return registry, policy


def select_exact_candidate(row, records, fetch, aliases=()):
    ids = {row["rsID"], row.get("hm_rsID", ""), *aliases} - {""}
    pair = {row["effect_allele"], row["other_allele"]}
    matches = set()
    for record in records:
        if not ids.intersection(record["id"].split(";")):
            continue
        for alt in record["alternates"]:
            if {record["reference"], alt} != pair:
                continue
            if fetch(row["hm_chr"], record["position"], len(record["reference"])) != record["reference"]:
                continue
            matches.add((record["position"], record["reference"], alt))
    if len(matches) != 1:
        raise ValueError("ambiguous_or_missing_reference_verified_public_candidate")
    position, reference, alternate = matches.pop()
    if abs(position - int(row["hm_pos"])) > 1:
        raise ValueError("coordinate_delta_requires_additional_review")
    return {"position": position, "reference": reference, "alternate": alternate}


def verify_merge_receipts(old, current):
    if old.get("refsnp_id") != "141580207" or old.get("merged_snapshot_data", {}).get("merged_into") != ["112007516"]:
        raise ValueError("unexpected_rsID_merge_receipt")
    if current.get("refsnp_id") != "112007516":
        raise ValueError("unexpected_current_rsID_receipt")
    placements = current.get("primary_snapshot_data", {}).get("placements_with_allele", [])
    if not any(p.get("seq_id") == "NC_000022.11" and p.get("placement_annot", {}).get("is_aln_opposite_orientation") is False
               and p.get("placement_annot", {}).get("is_mismatch") is False for p in placements):
        raise ValueError("missing_forward_GRCh38_merge_placement")
    return {"rs141580207": ["rs112007516"]}


def build(args):
    raw = args.asset.read_bytes()
    loci = _parse_catalog_score(raw)
    lines = [l for l in gzip.decompress(raw).decode().splitlines() if l and not l.startswith("#")]
    rows = list(csv.DictReader(lines, delimiter="\t"))
    aliases = verify_merge_receipts(json.loads(args.merge_receipt.read_text()), json.loads(args.current_receipt.read_text()))
    def fetch(chrom, position, size):
        text = subprocess.check_output(["samtools", "faidx", str(args.reference), f"chr{chrom}:{position}-{position+size-1}"], text=True)
        return "".join(text.splitlines()[1:]).upper()
    contigs = {}
    for line in subprocess.check_output(["bcftools", "index", "-s", str(args.dbsnp)], text=True).splitlines():
        name = line.split("\t")[0]
        if name.startswith("NC_0000"):
            contigs[str(int(name.split(".")[0].split("_")[1]))] = name
    normalized, crosswalk = [], []
    seen = set()
    for row in rows:
        chrom, old_pos = row["hm_chr"], int(row["hm_pos"])
        effect, other = row["effect_allele"], row["other_allele"]
        if len(effect) == len(other) == 1:
            reference = fetch(chrom, old_pos, 1)
            if reference not in {effect, other}:
                raise ValueError("snv_reference_mismatch")
            target = {"position": old_pos, "reference": reference, "alternate": other if reference == effect else effect}
            evidence = "GRCh38_FASTA_exact_SNV"
        else:
            region = f"{contigs[chrom]}:{max(1,old_pos-1000)}-{old_pos+1000}"
            text = subprocess.check_output(["bcftools", "view", "-H", "-r", region, str(args.dbsnp)], text=True)
            records = []
            for line in text.splitlines():
                f = line.split("\t")
                records.append({"id": f[2], "position": int(f[1]), "reference": f[3], "alternates": f[4].split(",")})
            target = select_exact_candidate(row, records, fetch, aliases.get(row["rsID"], ()))
            evidence = "dbSNP_exact_rsID_or_verified_merge_exact_allele_pair_and_GRCh38_FASTA"
        key = (chrom, target["position"])
        if key in seen:
            raise ValueError("duplicate_coordinated_coordinate")
        seen.add(key)
        variant_id = f"{chrom}:{target['position']}:{target['reference']}:{target['alternate']}"
        weight = loci[(chrom, old_pos)]["weight"]
        normalized.append({"variant_id": variant_id, "reference_allele": target["reference"],
            "alternate_allele": target["alternate"], "effect_allele": effect, "weight": weight})
        crosswalk.append({"rsID": row["rsID"], "merged_aliases": aliases.get(row["rsID"], []),
            "source_position": old_pos, "position": target["position"], "chrom": chrom,
            "coordinate_delta": target["position"]-old_pos, "reference": target["reference"],
            "alternate": target["alternate"], "effect_allele": effect, "weight": weight,
            "evidence": evidence, "source_asset_sha256": SCORE_SHA256})
    provenance = {"source_score_sha256": SCORE_SHA256, "reference_sha256": file_sha256(args.reference),
        "merge_receipt_sha256": file_sha256(args.merge_receipt), "current_receipt_sha256": file_sha256(args.current_receipt),
        "dbsnp_path": str(args.dbsnp.resolve()), "dbsnp_size": args.dbsnp.stat().st_size,
        "dbsnp_index_sha256": file_sha256(Path(str(args.dbsnp)+".tbi")),
        "weights_changed": False, "effect_alleles_changed": False, "clinical_validation": False}
    spec = {"schema_version": "disease-algorithm-model-v1", "condition_id": "breast_cancer",
        "model_id": MODEL_ID, "model_version": "1", "outcome": "breast_cancer", "population_label": "PGS002294_research_population",
        "result_type": "research_raw_score", "model_kind": "research_pgs", "model_status": "research_only",
        "genome_build": "GRCh38", "use_status": "research_only_not_for_personal_tiering",
        "weight_semantics": "additive_diploid", "missing_policy": "require_all",
        "input_qc_policy": {"min_gq": 20, "min_depth": 10, "filter": "PASS"},
        "evidence": {"external_validation": False, "calibration": False, "population_applicability": False,
                     "threshold_review": False, "license_cleared": True},
        "source_provenance": provenance, "loci": normalized}
    args.output_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(args.output_dir / "coordinate.crosswalk.json", {"schema_version": "research-coordinate-crosswalk-v1", "provenance": provenance, "entries": crosswalk})
    _atomic_write(args.output_dir / "model.json", spec)
    if args.registry is not None:
        registry, policy = research_experiment_config(json.loads(args.registry.read_text()),
            json.loads(args.policy.read_text()), file_sha256(args.output_dir / "model.json"))
        _atomic_write(args.output_dir / "registry.research.json", registry)
        _atomic_write(args.output_dir / "catalog.policy.research.json", policy)
    shifted = sum(row["coordinate_delta"] != 0 for row in crosswalk)
    print(json.dumps({"coordinated_loci": len(normalized), "shifted_coordinates": shifted,
                      "verified_merged_rsID_count": len(aliases), "model_sha256": file_sha256(args.output_dir / "model.json"),
                      "personal_tiering_enabled": False}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("asset", "reference", "dbsnp", "merge-receipt", "current-receipt", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--registry", type=Path)
    parser.add_argument("--policy", type=Path)
    args = parser.parse_args()
    if (args.registry is None) != (args.policy is None):
        parser.error("registry and policy must be provided together")
    build(args)


if __name__ == "__main__":
    main()
