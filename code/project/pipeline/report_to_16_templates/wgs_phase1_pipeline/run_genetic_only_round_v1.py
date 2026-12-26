"""Genetic-only research round with explicitly deferred personal context.

Exploratory reference bands describe a named reference distribution, including
when target method/ancestry applicability is unverified. They NEVER populate
clinical tier, comprehensive research tier, probability or diagnosis fields.
"""
from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Mapping
import hashlib
import json
import os
from pathlib import Path

from disease_research_tiering_v1 import classify_percentile, validate_tier_policy
from pgs_reference_distribution_v1 import canonical_digest, model_binding, SCOPE
from research_input_manifest_v1 import load_research_input_manifest
from run_prepared_disease_assessment_v1 import evaluate_available_evidence
from run_research_scores_v1 import _atomic_write

SCHEMA = "genetic-only-research-round-v1"


def evaluate_genetic_only(model, sample, reference=None, *, reference_sha256=None, policy=None):
    if reference is not None and policy is None:
        raise ValueError("explicit_band_policy_required")
    if policy is not None:
        policy = validate_tier_policy(model, policy)
        if policy.get("interpretation") != "exploratory_reference_position_only":
            raise ValueError("unsupported_genetic_only_interpretation")
        if policy["reference_sha256"] != reference_sha256:
            raise ValueError("policy_reference_pin_mismatch")
        # No profile is inferred here. Empty applicability identifies an
        # arithmetic/rank endpoint, NOT relaxed clinical eligibility.
        if policy["applicability"] != {"required_anatomy": [], "age_range": None}:
            raise ValueError("genetic_only_cannot_apply_unknown_clinical_profile")
        if reference is not None and policy["population_label"] != reference.get("population_label"):
            raise ValueError("policy_population_mismatch")
    private, technical = evaluate_available_evidence(model, sample, reference,
        reference_sha256=reference_sha256)
    private.update({"schema_version": SCHEMA, "background": {
        "status": "deferred_by_request", "used_in_score": False,
        "age": None, "sex": None, "region": None, "lifestyle": None,
        "population_assignment": None, "anatomy": None},
        "comprehensive_research_tier": None, "exploratory_reference_band": None,
        "risk_interpretation": "genetic_component_only_not_current_disease_probability",
        "allow_user_delivery": False})
    technical["background_status"] = "deferred_by_request"
    technical["background_used_in_score"] = False
    technical["exploratory_reference_band_generated"] = False
    technical["band_policy_sha256"] = canonical_digest(policy) if policy is not None else None
    comparison = private.get("comparison")
    reason = "full_genetic_score_unavailable" if not technical["score_computed"] else "reference_distribution_missing"
    if comparison is not None:
        if comparison["reference_count"] < policy["minimum_reference_count"]:
            reason = "reference_count_below_policy_minimum"
        else:
            low, high = policy["low_upper_exclusive"], policy["high_lower_inclusive"]
            left, right = comparison["percentile_tie_range"]
            crosses = any(left < cut < right for cut in (low, high))
            private["band_policy"] = policy
            if crosses:
                reason = "reference_tie_block_crosses_band_cutpoint"
                private["possible_reference_bands"] = sorted({classify_percentile(p, low, high) for p in (left, right)})
            else:
                band = classify_percentile(comparison["percentile"], low, high)
                private["exploratory_reference_band"] = band
                private["band_explanation"] = (
                    f"遗传分数在指定公开参照中的{dict(low='低', medium='中', high='高')[band]}档；"
                    "背景资料本轮未参与，人群及调用方法适用性未必已验证；不是综合患病风险、患病概率或诊断。")
                technical["exploratory_reference_band_generated"] = True
                reason = "exploratory_rank_band_not_personal_risk"
    elif technical["score_computed"] and technical["reference_comparison_completed"] is False and reference is not None:
        reason = "reference_not_admitted"
    technical["round_reason"] = reason
    # Background/KB were deliberately deferred, not failed scoring gates.
    technical["deferred_context_reasons"] = [r for r in technical["blocking_reasons"]
        if r in {"personal_context_missing", "disease_context_knowledge_missing"}]
    technical["blocking_reasons"] = [r for r in technical["blocking_reasons"]
        if r not in technical["deferred_context_reasons"]]
    technical["status"] = "genetic_only_reference_band_research" if technical["exploratory_reference_band_generated"] else (
        "genetic_only_score_research" if technical["score_computed"] else "not_rated")
    return private, technical


def run_round(bundle):
    if not isinstance(bundle, Mapping) or bundle.get("schema_version") != SCHEMA or bundle.get("scope") != SCOPE:
        raise ValueError("genetic_round_schema_or_scope_mismatch")
    jobs = bundle.get("jobs")
    if not isinstance(jobs, list) or not jobs:
        raise ValueError("jobs_missing")
    results, technical, seen = [], [], set()
    for job in jobs:
        token = (str(Path(job["manifest"]).resolve()), job["input_key"])
        if token in seen:
            raise ValueError("duplicate_job")
        seen.add(token)
        model_raw = Path(job["model"]).read_bytes()
        if hashlib.sha256(model_raw).hexdigest() != job["model_file_sha256"]:
            raise ValueError("model_file_hash_mismatch")
        model = json.loads(model_raw)
        sample_bundle, assets, _ = load_research_input_manifest(Path(job["manifest"]))
        if model_raw not in assets.values():
            raise ValueError("model_not_bound_to_manifest")
        section = sample_bundle.get(job["input_key"])
        if not isinstance(section, Mapping) or section.get("sample_id") != sample_bundle.get("sample_id"):
            raise ValueError("prepared_section_identity_mismatch")
        sample = {**section, "input_kind": sample_bundle["input_kind"]}
        ref = json.loads(Path(job["reference"]).read_text()) if job.get("reference") else None
        policy = job.get("band_policy")
        if policy is not None:
            # Stored binding is checked, never generated/changed after seeing scores.
            if policy.get("binding") != model_binding(model):
                raise ValueError("band_policy_model_binding_mismatch")
        private, counts = evaluate_genetic_only(model, sample, ref,
            reference_sha256=job.get("reference_sha256"), policy=policy)
        results.append({"private_sample_alias": sample_bundle["sample_id"], "result": private,
            "provenance": {"manifest": job["manifest"], "input_key": job["input_key"],
                "manifest_sha256": hashlib.sha256(Path(job["manifest"]).read_bytes()).hexdigest(),
                "model_file_sha256": job["model_file_sha256"]}})
        technical.append(counts)
    conditions = {}
    for condition in sorted({t["condition_id"] for t in technical}):
        rows = [r for r in technical if r["condition_id"] == condition]
        # Only cohort counts for groups of >=3 are exported, never a sample-to-
        # band mapping, score or percentile. Private rows retain the detail.
        band_counts = Counter(r["result"]["exploratory_reference_band"] for r in results
            if r["result"]["condition_id"] == condition and r["result"]["exploratory_reference_band"] is not None)
        conditions[condition] = {"input_count": len(rows),
            "full_genetic_scores": sum(r["score_computed"] for r in rows),
            "independent_exact_sum_passed": sum(r["independent_exact_sum_passed"] for r in rows),
            "exploratory_reference_bands": sum(r["exploratory_reference_band_generated"] for r in rows),
            "exploratory_reference_band_counts": dict(band_counts) if sum(band_counts.values()) >= 3 else None,
            "qualified_calls_total": sum(r["qualified_calls"] for r in rows),
            "model_loci_total": sum(r["full_model_loci"] for r in rows),
            "reason_counts": dict(Counter(r["round_reason"] for r in rows))}
    summary = {"schema_version": SCHEMA, "scope": SCOPE, "job_count": len(results),
        "sample_count": len({r["private_sample_alias"] for r in results}), "conditions": conditions,
        "background_status": "deferred_by_request", "background_used_in_score": False,
        "full_genetic_scores": sum(t["score_computed"] for t in technical),
        "exploratory_reference_bands": sum(t["exploratory_reference_band_generated"] for t in technical),
        "comprehensive_or_clinical_tiers_generated": 0, "personal_probability_generated": False,
        "sample_identifiers_included": False, "individual_scores_or_percentiles_included": False,
        "individual_band_labels_included": False, "genotypes_included": False, "allow_user_delivery": False}
    return {"schema_version": SCHEMA, "scope": SCOPE, "results": results}, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", required=True, type=Path)
    parser.add_argument("--output-directory", required=True, type=Path)
    args = parser.parse_args(argv)
    os.umask(0o077)
    private, summary = run_round(json.loads(args.jobs.read_text()))
    args.output_directory.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(args.output_directory / "round.private.json", private)
    _atomic_write(args.output_directory / "technical.summary.json", summary)
    print(json.dumps(summary, ensure_ascii=False, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
