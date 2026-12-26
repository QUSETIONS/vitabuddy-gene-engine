"""Seal full-inventory results and compare old calls without exporting GT/raw."""
import argparse
from collections import Counter
import copy
import json
import os
from pathlib import Path

from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write


def apply_rescues(summary, rescues):
    result = copy.deepcopy(summary)
    by_condition = {r["trait_id"]: r for r in result["results"]}
    for rescue in rescues:
        condition = rescue["condition_id"]
        row = by_condition[condition]
        row["initial_single_batch_call_failed"] = row["status"] == "caller_or_preparation_failed"
        row["partition_rescue_attempted"] = True
        if "result" not in rescue:
            row["partition_failure_count"] = sum(not r["completed"] for r in rescue["receipts"])
            continue
        outcome = rescue["result"]
        if outcome["condition_id"] != condition or outcome["model_locus_count"] != row["model_locus_count"]:
            raise ValueError("rescue_must_match_original_full_model")
        if outcome.get("experimental_weight_grade") is not None and (outcome["status"] != "experimental_weight_band_computed" or outcome.get("independent_exact_sum_checked") is not True or outcome.get("clinical_risk_fields_null") is not True):
            raise ValueError("unverified_or_clinical_rescue_grade")
        row.update(outcome)
        row["qualified_calls"] = outcome["qc_pass_call_count"]
        row["call_failure_reason_counts"] = rescue.get("call_failure_reason_counts", {})
        row["calling_method"] = rescue["calling_method"]
        row.pop("failure_type", None)
    result["computed_score_band_count"] = sum(r.get("experimental_weight_grade") is not None for r in result["results"])
    result["experimental_grade_counts"] = dict(Counter(r["experimental_weight_grade"] for r in result["results"] if r.get("experimental_weight_grade")))
    result["source_single_batch_summary_preserved"] = True
    return result


def compare_previous_calls(root, prior_jobs):
    rows = []
    for job in prior_jobs:
        manifest_path = Path(job["manifest_path"])
        manifest = json.loads(manifest_path.read_text())
        path = Path(manifest["sample"]["path"])
        if not path.is_absolute(): path = manifest_path.parent / path
        if file_sha256(path) != manifest["sample"]["sha256"]: raise ValueError("old_sample_file_hash_changed")
        old = json.loads(path.read_text())[job["input_key"]]
        spec = json.loads((root / "models" / (job["condition_id"] + ".json")).read_text())
        pgs = spec["model_id"].split("-")[0].lower()
        new = json.loads((root / "inputs" / pgs / "sample.calls.json").read_text())[pgs]
        if old["sample_id"] != new["sample_id"]: raise ValueError("comparison_person_identity_mismatch")
        a = {c["variant_id"]: c for c in old["calls"] if c["qc_pass"]}
        b = {c["variant_id"]: c for c in new["calls"] if c["qc_pass"]}
        common = set(a) & set(b)
        changes = sum(sorted(a[k]["genotype_alleles"]) != sorted(b[k]["genotype_alleles"]) for k in common)
        rows.append({"condition_id": job["condition_id"], "previous_qualified_calls": len(a), "new_qualified_calls": len(b),
            "common_qualified_calls": len(common), "genotype_changes_count": changes,
            "no_genotypes_or_raw_scores_exported": True})
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--execution-root", type=Path, required=True)
    p.add_argument("--prior-jobs", type=Path, required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args(); os.umask(0o077)
    root = args.execution_root.resolve()
    source = root / "full_disease_summary.deidentified.json"
    summary = json.loads(source.read_text())
    rescues = []
    for condition in ("bladder_cancer", "neuroblastoma"):
        path = root / "rescue" / condition / "rescue.summary.deidentified.json"
        if not path.exists(): raise ValueError("all_requested_rescue_attempts_must_finish_before_finalization")
        rescue = json.loads(path.read_text())
        failures = Counter()
        for prepared in path.parent.glob("chr*/preparation.summary.json"):
            failures.update(json.loads(prepared.read_text())["call_failure_reason_counts"])
        rescue["call_failure_reason_counts"] = dict(failures)
        rescues.append(rescue)
    final = apply_rescues(summary, rescues)
    from render_full_disease_execution_v1 import render
    text = render(final)  # Independent full-row, counter and privacy checks.
    old_jobs = json.loads(args.prior_jobs.read_text())["jobs"]
    comparison = compare_previous_calls(root, old_jobs)
    bindings = {}
    for path in (root / "models").glob("*.json"):
        spec = json.loads(path.read_text())
        bindings[spec["condition_id"]] = {"model_id": spec["model_id"], "model_file_sha256": file_sha256(path),
            "full_model_loci": len(spec["loci"]), "scope": "isolated_experimental_research_binding_not_production"}
    if len(bindings) != final["resolved_models"]: raise ValueError("model_binding_count_mismatch")
    original_bam_provenance = json.loads((root / "alignment/alignment.provenance.private.json").read_text())
    original = Path(original_bam_provenance["source_bam"])
    if original.stat().st_size != original_bam_provenance["source_bam_size"] or original.stat().st_mtime_ns != original_bam_provenance["source_bam_mtime_ns"]:
        raise ValueError("original_BAM_stat_changed_during_execution")
    args.output_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(args.output_dir / "full_disease_results.deidentified.json", final)
    _atomic_write(args.output_dir / "experimental_model_bindings.public.json", bindings)
    _atomic_write(args.output_dir / "comparison_previous_6.deidentified.json", {"rows": comparison, "clinical_truth_evaluated": False})
    (args.output_dir / "全疾病逐项结果.md").write_text(text)
    audit = {"full_inventory_count": 66, "health_count": 35, "monogenic_count": 31,
        "full_models_actually_attempted": final["real_calling_attempted_count"], "complete_score_bands": final["computed_score_band_count"],
        "experimental_grade_counts": final["experimental_grade_counts"], "original_BAM_stat_unchanged": True,
        "original_BAM_full_file_hash_not_recomputed": True,
        "initial_summary_sha256": file_sha256(source),
        "final_summary_sha256": file_sha256(args.output_dir / "full_disease_results.deidentified.json"),
        "clinical_validation_completed": False, "genotypes_exported": False, "raw_scores_exported": False}
    _atomic_write(args.output_dir / "execution.audit.deidentified.json", audit)
    print(json.dumps(audit), flush=True)


if __name__ == "__main__": main()
