"""Run a prepared manifest in its owning server; export technical counts only.

Missing personal/context data does not prevent exact genetic computation, but
does prevent inventing a comprehensive risk grade. Public panel comparison may
be exploratory even when target ancestry/method equivalence is unverified.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from collections.abc import Mapping
from decimal import Decimal, localcontext
from pathlib import Path

from disease_algorithm_kernel_v1 import admit_result, validate_model_spec
from disease_assessment_v1 import evaluate_disease_assessment
from disease_research_tiering_v1 import SCHEMA as POLICY_SCHEMA
from pgs_reference_distribution_v1 import SCOPE, canonical_digest, compare_raw_score, model_binding
from research_input_manifest_v1 import load_research_input_manifest
from run_research_scores_v1 import _atomic_write


def evaluate_available_evidence(model, sample, reference, *, reference_sha256, profile=None, knowledge=None):
    """Calculate only supported components; return private detail + counts."""
    spec = validate_model_spec(model)
    scored = admit_result(spec, sample, include_exact_decimal=True)
    private = {"scope": SCOPE, "condition_id": spec["condition_id"], "score": scored,
               "comparison": None, "assessment": None, "tier": None, "absolute_risk": None}
    summary = {"schema_version": "prepared-disease-assessment-v1", "scope": SCOPE,
        "condition_id": spec["condition_id"], "model_id": spec["model_id"],
        "sample_count": 1, "full_model_loci": len(spec["loci"]),
        "qualified_calls": sum(c.get("qc_pass") is True for c in sample.get("calls", [])),
        "score_computed": scored["status"] == "scored_research_only",
        "independent_exact_sum_passed": False, "reference_comparison_completed": False,
        "comprehensive_research_grade_generated": False, "personal_tier_generated": False,
        "individual_scores_or_percentiles_included": False, "genotypes_included": False,
        "sample_identifiers_included": False, "allow_user_delivery": False,
        "missing_profile_fields": [], "blocking_reasons": []}
    if scored["status"] != "scored_research_only":
        summary["status"] = "not_rated"
        summary["blocking_reasons"] = scored.get("not_rated_reasons", [])
        return private, summary
    calls = {call["variant_id"]: call for call in sample["calls"]}
    with localcontext() as context:
        context.prec = 350
        independent = sum((Decimal(str(locus["weight"])) * sum(
            allele.upper() == locus["effect_allele"].upper()
            for allele in calls[locus["variant_id"]]["genotype_alleles"])
            for locus in spec["loci"]), Decimal(0))
    if independent != Decimal(scored["raw_score_exact_decimal"]):
        raise ValueError("independent_exact_sum_mismatch")
    summary["independent_exact_sum_passed"] = True
    if reference is None:
        summary["blocking_reasons"].append("reference_distribution_missing")
    elif reference.get("synthetic") is True and sample.get("input_kind") != "synthetic_test":
        summary["blocking_reasons"].append("synthetic_reference_requires_synthetic_target")
    else:
        comparison = compare_raw_score(spec, scored["raw_score"], reference,
            expected_sha256=reference_sha256, population_label=reference["population_label"],
            raw_score_exact_decimal=scored["raw_score_exact_decimal"])
        private["comparison"] = comparison
        private["comparison_interpretation"] = "exploratory_reference_comparison_not_personal_risk"
        summary["reference_comparison_completed"] = True
        summary["reference_count"] = comparison["reference_count"]
        summary["reference_synthetic"] = comparison["reference_synthetic"]
        summary["reference_sha256"] = comparison["reference_sha256"]
        if comparison.get("source_method_equivalence_verified") is False:
            summary["blocking_reasons"].append("target_reference_method_equivalence_unverified")
    supplied = profile if isinstance(profile, Mapping) else {}
    summary["missing_profile_fields"] = [name for name in (
        "age", "sex", "region", "lifestyle", "reference_population_label", "population_assignment_reference")
        if supplied.get(name) is None]
    if summary["missing_profile_fields"]:
        summary["blocking_reasons"].append("personal_context_missing")
    if knowledge is None:
        summary["blocking_reasons"].append("disease_context_knowledge_missing")
    if reference is not None and knowledge is not None and isinstance(profile, Mapping):
        policy = {"schema_version": POLICY_SCHEMA, "scope": SCOPE, "allow_user_delivery": False,
            "policy_id": "prepared-manifest-context-admission", "policy_version": "1",
            "binding": model_binding(spec), "reference_sha256": reference_sha256,
            "population_label": reference["population_label"], "basis": "genetic_score_percentile",
            "endpoint": "genetic_score_rank", "low_upper_exclusive": 50, "high_lower_inclusive": 95,
            "minimum_reference_count": 100,
            "threshold_rationale": "Research admission only; no clinically validated disease cutoffs.",
            "applicability": knowledge.get("applicability", {"required_anatomy": [], "age_range": None})}
        assessed = evaluate_disease_assessment(spec, sample, profile, policy, reference, knowledge,
                                              knowledge_sha256=canonical_digest(knowledge))
        private["assessment"] = assessed
        summary["comprehensive_research_grade_generated"] = assessed.get("research_tier") is not None
        summary["context_execution_status"] = assessed["status"]
        if not summary["comprehensive_research_grade_generated"]:
            summary["blocking_reasons"].append(assessed["reason"])
    summary["status"] = "assessed_research_only" if summary["comprehensive_research_grade_generated"] else "computed_components_without_comprehensive_grade"
    return private, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "model", "reference", "output-directory"):
        parser.add_argument("--" + name, required=True, type=Path)
    for name in ("input-key", "model-file-sha256", "reference-sha256"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--profile", type=Path)
    parser.add_argument("--knowledge", type=Path)
    args = parser.parse_args(argv)
    os.umask(0o077)
    raw = args.model.read_bytes()
    if hashlib.sha256(raw).hexdigest() != args.model_file_sha256:
        raise ValueError("model_file_hash_mismatch")
    model = json.loads(raw)
    sample_bundle, assets, _ = load_research_input_manifest(args.manifest)
    # Require the exact same model bytes to be bound in the existing manifest.
    if raw not in assets.values():
        raise ValueError("model_not_bound_to_prepared_manifest")
    section = sample_bundle.get(args.input_key)
    if not isinstance(section, Mapping) or section.get("sample_id") != sample_bundle.get("sample_id"):
        raise ValueError("prepared_section_identity_mismatch")
    sample = {**section, "input_kind": sample_bundle["input_kind"]}
    reference = json.loads(args.reference.read_text())
    profile = json.loads(args.profile.read_text()) if args.profile else None
    knowledge = json.loads(args.knowledge.read_text()) if args.knowledge else None
    private, summary = evaluate_available_evidence(model, sample, reference,
        reference_sha256=args.reference_sha256, profile=profile, knowledge=knowledge)
    root = args.output_directory.resolve()
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(root / "assessment.private.json", private)
    _atomic_write(root / "technical.summary.json", summary)
    _atomic_write(root / "provenance.private.json", {
        "model_file_sha256": args.model_file_sha256, "reference_sha256": args.reference_sha256,
        "manifest_sha256": hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
        "input_key": args.input_key, "manifest_path": str(args.manifest),
        "personal_inputs_unchanged": True, "source_integrity_checked_by_manifest_loader": True})
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
