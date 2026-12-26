"""Weight-only algebraic score bands for controlled research, not disease risk.

No population distribution, clinical threshold, diagnosis or user risk tier is
inferred. The algebraic interval need not be attainable under linkage. The
thresholds (50 and 70) are a user-configured display convention, not validated
medical cutoffs. Legacy equal-thirds grading remains explicitly reproducible.
"""
from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Mapping
from decimal import Decimal, localcontext
import json
from pathlib import Path

from disease_algorithm_kernel_v1 import admit_result, validate_model_spec
from pgs_exact_arithmetic_v1 import decimal_text, parse_exact_score
from pgs_reference_distribution_v1 import canonical_digest
from run_research_scores_v1 import _atomic_write
from score_band_policy_v2 import DEFAULT_POLICY, band_ratio, display_fields

SCHEMA = "experimental-weight-grade-v1"
SCOPE = "experimental_score_bands_not_for_personal_risk_or_user_delivery"
LABELS = {"low": "权重分数低档", "medium": "权重分数中档", "high": "权重分数高档"}


def weight_bounds(model):
    spec = validate_model_spec(model)
    with localcontext() as ctx:
        ctx.prec = 350 + len(str(len(spec["loci"])))
        weights = [Decimal(str(l["weight"])) for l in spec["loci"]]
        lower = sum((2 * min(w, Decimal(0)) for w in weights), Decimal(0))
        upper = sum((2 * max(w, Decimal(0)) for w in weights), Decimal(0))
    return lower, upper


def band_exact_score(score_text, lower, upper, policy=DEFAULT_POLICY):
    """Compare exact 50/70 cutoffs before rounding the optional 0-100 index."""
    score = parse_exact_score(score_text)
    if upper <= lower:
        raise ValueError("zero_weight_interval_cannot_be_graded")
    if not lower <= score <= upper:
        raise ValueError("score_outside_diploid_algebraic_interval")
    with localcontext() as ctx:
        ctx.prec = 350 + max(len(lower.as_tuple().digits), len(upper.as_tuple().digits))
        numerator, width = score - lower, upper - lower
        grade = band_ratio(numerator, width, policy)
        index = float(100 * numerator / width)
    return grade, index


def grade_weights_only(model, sample):
    spec = validate_model_spec(model)
    if spec["result_type"] != "research_raw_score":
        raise ValueError("only_controlled_research_raw_models_supported")
    base = {"schema_version": SCHEMA, "scope": SCOPE,
        "condition_id": spec["condition_id"], "model_id": spec["model_id"], "model_version": spec["model_version"],
        "model_sha256": canonical_digest(spec), "locus_count": len(spec["loci"]),
        "input_kind": sample.get("input_kind", "unspecified") if isinstance(sample, Mapping) else "unspecified",
        "background_information_used": False, "raw_score": None, "raw_score_exact_decimal": None,
        "experimental_weight_grade": None, "experimental_grade_label": None, "algebraic_interval_index": None,
        "tier": None, "risk_level": None, "absolute_risk": None, "current_diagnosis": None,
        "clinical_thresholds_validated": False, "user_delivery_enabled": False,
        "population_percentile_computed": False, "population_distribution_used": False,
        "linkage_joint_attainability_evaluated": False,
        "band_policy": DEFAULT_POLICY,
        "meaning": "只表示加权分数在逐位点独立代数区间中的档位，不是患病风险、人群百分位或诊断。"}
    scored = admit_result(spec, sample, include_exact_decimal=True)
    if scored["status"] != "scored_research_only":
        return {**base, "status": "not_computed", "reason": "model_or_genotype_quality_not_admitted",
                "not_rated_reasons": scored.get("not_rated_reasons", [])}
    base.update(raw_score=scored["raw_score"], raw_score_exact_decimal=scored["raw_score_exact_decimal"])
    lower, upper = weight_bounds(spec)
    base.update(algebraic_minimum_exact_decimal=decimal_text(lower), algebraic_maximum_exact_decimal=decimal_text(upper))
    if upper <= lower:
        return {**base, "status": "not_computed", "reason": "zero_weight_interval_cannot_be_graded"}
    grade, index = band_exact_score(scored["raw_score_exact_decimal"], lower, upper)
    return {**base, **display_fields(grade), "status": "experimental_weight_band_computed", "reason": "engineering_convention_not_validated_risk",
            "experimental_weight_grade": grade, "experimental_grade_label": LABELS[grade],
            "algebraic_interval_index": index}


def run_batch(jobs):
    if not isinstance(jobs, list) or not jobs:
        raise ValueError("nonempty_jobs_required")
    results = []
    for job in jobs:
        if not isinstance(job, Mapping):
            raise ValueError("job_not_object")
        results.append(grade_weights_only(job.get("model"), job.get("sample")))
    return {"schema_version": SCHEMA, "scope": SCOPE, "results": results,
            "job_count": len(results), "status_counts": dict(Counter(r["status"] for r in results)),
            "experimental_grade_counts": dict(Counter(r["experimental_weight_grade"] for r in results if r["experimental_weight_grade"])),
            "user_delivery_enabled": False, "clinical_validation_completed": False,
            "sample_identifiers_exported": False}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args(argv)
    if args.jobs.resolve() == args.output.resolve() or args.output.exists():
        raise ValueError("output_must_be_new_and_not_the_input")
    bundle = json.loads(args.jobs.read_text())
    if bundle.get("schema_version") != SCHEMA or bundle.get("scope") != SCOPE:
        raise ValueError("experimental_input_contract_mismatch")
    _atomic_write(args.output, run_batch(bundle.get("jobs")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
