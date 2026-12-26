"""Prepare and score multiple full fixed PGS assets on controlled BAM inputs.

Run this in the input-owning server. Public assets may be exported; calls and
raw score details stay in private output directories. Stdout has counts only.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import math
import os
import re
from pathlib import Path
from types import SimpleNamespace

from import_reviewed_pgs_asset_v1 import bind_research_model
from prepare_generic_research_bam_v2 import prepare
from prepare_research_bam_input_v1 import file_sha256
from research_input_manifest_v1 import load_research_input_manifest
from run_research_scores_v1 import _atomic_write, run_research_scores


def merge_prepared_inputs(manifest_paths, sample_id):
    """Merge hashed prepared sections without changing calls, IDs or bindings.

    Verification of large source files is done once by the final manifest loader.
    """
    sample = {"sample_id": sample_id, "input_kind": "deidentified_research"}
    assets, sources, seen_assets, seen_sources = [], [], set(), set()
    for path in manifest_paths:
        manifest = json.loads(path.read_text())
        if (manifest.get("schema_version") != "research-input-manifest-v1"
                or manifest.get("data_kind") != "deidentified_research" or manifest.get("deidentified") is not True):
            raise ValueError("invalid_prepared_manifest")
        binding = manifest["sample"]
        sample_path = Path(binding["path"])
        if not sample_path.is_absolute():
            sample_path = path.parent/sample_path
        if file_sha256(sample_path) != binding["sha256"]:
            raise ValueError("prepared_sample_hash_mismatch")
        source_sample = json.loads(sample_path.read_text())
        if source_sample.get("sample_id") != sample_id or source_sample.get("input_kind") != sample["input_kind"]:
            raise ValueError("prepared_sample_identity_mismatch")
        for key, section in source_sample.items():
            if key in {"sample_id", "input_kind"}:
                continue
            if key in sample or not isinstance(section, dict) or section.get("sample_id") != sample_id:
                raise ValueError("duplicate_section_or_sample_identity_mismatch")
            sample[key] = section
        for collection, id_field, result, seen in (("assets", "asset_id", assets, seen_assets),
                                                  ("sources", "input_key", sources, seen_sources)):
            for entry in manifest[collection]:
                if entry[id_field] in seen:
                    raise ValueError("duplicate_prepared_binding")
                seen.add(entry[id_field])
                entry = json.loads(json.dumps(entry))
                bindings = [entry] if collection == "assets" else [entry["callset"], entry["reference"]]
                for file_binding in bindings:
                    file_path = Path(file_binding["path"])
                    if not file_path.is_absolute():
                        file_path = path.parent/file_path
                    file_binding["path"] = str(file_path.resolve())
                result.append(entry)
    sections = set(sample)-{"sample_id", "input_kind"}
    if not sections or seen_sources != sections:
        raise ValueError("incomplete_source_section_bindings")
    return sample, assets, sources


def check_full_scores(result, sample, models):
    """Recompute independently; return Boolean checks, never raw score values."""
    checked = []
    for row in result["results"]:
        condition = row["condition_id"]
        if condition not in models:
            continue
        spec, key = models[condition]
        if any(row.get(field) is not None for field in ("tier", "percentile", "absolute_risk")):
            raise ValueError("personal_risk_boundary_crossed")
        complete = len(sample[key]["calls"]) == len(spec["loci"]) and all(c["qc_pass"] for c in sample[key]["calls"])
        passed = None
        if row["status"] == "scored_research_only":
            if not complete:
                raise ValueError("partial_or_low_QC_score_was_admitted")
            calls = {c["variant_id"]: c for c in sample[key]["calls"]}
            expected = math.fsum(l["weight"]*sum(a == l["effect_allele"] for a in calls[l["variant_id"]]["genotype_alleles"])
                                 for l in spec["loci"])
            passed = expected == row["raw_score"] and row["locus_count"] == len(spec["loci"])
            if not passed:
                raise ValueError("independent_full_model_recalculation_failed")
        checked.append({"condition_id": condition, "status": row["status"], "complete_QC_input": complete,
                        "independent_recalculation_passed": passed, "personal_risk_fields_null": True})
    if len(checked) != len(models):
        raise ValueError("requested_model_missing_from_batch_results")
    return checked


def run(args):
    os.umask(0o077)
    root = args.output_dir.resolve()
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    reviews = json.loads(args.reviews.read_text())["models"]
    registry, policy = json.loads(args.registry.read_text()), json.loads(args.policy.read_text())
    models = {}
    review_digest = file_sha256(args.reviews)
    for model_dir in args.model_dir:
        model_path = model_dir.resolve()/"model.json"
        spec = json.loads(model_path.read_text())
        pgs_id = spec["source_provenance"]["source_pgs_id"]
        review = next(r for r in reviews if r["pgs_id"] == pgs_id)
        asset_summary = json.loads((model_dir/"asset.summary.json").read_text())
        if asset_summary["model_sha256"] != file_sha256(model_path):
            raise ValueError("imported_model_digest_mismatch")
        if spec["source_provenance"].get("review_manifest_sha256") != review_digest:
            raise ValueError("imported_model_review_manifest_mismatch")
        if len(spec["loci"]) != review["variants_number"]:
            raise ValueError("imported_full_model_locus_count_mismatch")
        if spec["source_provenance"]["source_score_sha256"] != review["source_sha256"]:
            raise ValueError("model_source_not_bound_to_review")
        condition = spec["condition_id"]
        if condition in models or condition != review["condition_id"]:
            raise ValueError("duplicate_or_inconsistent_model_condition")
        registry, policy = bind_research_model(registry, policy, spec, file_sha256(model_path), review)
        models[condition] = (spec, pgs_id.lower(), model_path)
    _atomic_write(root/"registry.research.json", registry)
    _atomic_write(root/"catalog.policy.research.json", policy)
    samples = []
    for value in args.bam:
        alias, separator, path = value.partition("=")
        if not separator or not re.fullmatch(r"RESEARCH_[A-Za-z0-9_-]+", alias) or alias in {a for a, _ in samples}:
            raise ValueError("requires_unique_deidentified_research_alias")
        samples.append((alias, Path(path).resolve()))
    # prepare() normally prints a counts-only summary. Keep batch stdout controlled.
    # redirect_stdout is process-global, so preparation is sequential within run.
    rows = []
    for alias, bam in samples:
        sample_root = root/alias
        sample_root.mkdir(mode=0o700)
        manifests, preparations = [], {}
        for condition, (spec, key, model_path) in models.items():
            directory = sample_root/key
            with contextlib.redirect_stdout(io.StringIO()):
                prepare(SimpleNamespace(model=model_path, bam=bam, reference=args.reference, freebayes=args.freebayes,
                    output_dir=directory, sample_id=alias, input_key=key, asset_id=key,
                    require_alt_aware=getattr(args, "require_alt_aware", False)))
            manifests.append(directory/"input-manifest.json")
            preparations[condition] = json.loads((directory/"preparation.summary.json").read_text())
        sample, assets, sources = merge_prepared_inputs(manifests, alias)
        sample_path = sample_root/"sample.calls.json"
        _atomic_write(sample_path, sample)
        manifest_path = sample_root/"input-manifest.json"
        _atomic_write(manifest_path, {"schema_version": "research-input-manifest-v1", "data_kind": "deidentified_research",
            "deidentified": True, "sample": {"path": str(sample_path), "sha256": file_sha256(sample_path)},
            "assets": assets, "sources": sources})
        verified_sample, verified_assets, _ = load_research_input_manifest(manifest_path)
        result = run_research_scores(policy, verified_sample, verified_assets, registry=registry, detail=True)
        _atomic_write(sample_root/"score.detail.json", result)
        checks = check_full_scores(result, verified_sample, {c: (s, k) for c, (s,k,p) in models.items()})
        _atomic_write(sample_root/"score.checks.json", {"case_level_data_included": False, "checks": checks})
        for check in checks:
            prep = preparations[check["condition_id"]]
            rows.append({**check, "full_model_loci": prep["expected_model_loci"], "derived_calls": prep["derived_calls"],
                         "qualified_calls": prep["qualified_calls"], "call_failure_reason_counts": prep["call_failure_reason_counts"]})
    summary = {"schema_version": "fixed-pgs-BAM-batch-v1", "sample_count": len(samples), "model_count": len(models),
               "rows": rows, "case_level_data_included": False, "sample_id_included": False,
               "personal_tiering_enabled": False, "clinical_performance_evaluated": False}
    _atomic_write(root/"batch.summary.json", summary)
    print(json.dumps(summary, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reviews", "registry", "policy", "reference", "freebayes", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--model-dir", type=Path, action="append", required=True)
    parser.add_argument("--bam", action="append", required=True, help="RESEARCH_alias=/absolute/path/to.bam")
    parser.add_argument("--require-alt-aware", action="store_true")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
