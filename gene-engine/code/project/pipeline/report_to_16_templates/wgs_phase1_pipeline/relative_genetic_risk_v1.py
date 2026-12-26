"""Calculate a validated relative-genetic-risk tier, never absolute disease risk.

This path is intentionally separate from risk_model_v4.py. It requires an
approved, population-matched score, a validated reference distribution, and
pre-registered percentile cutoffs. No current VitaBuddy model meets that gate.
"""

from __future__ import annotations

from collections.abc import Mapping
import math
import re
import statistics
from typing import Any


class RelativeRiskInputError(ValueError):
    """The model or sample cannot support a relative genetic-risk tier."""


_SHA256 = re.compile(r"[0-9a-f]{64}")


def _text(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise RelativeRiskInputError(f"missing {field}")
    return value.strip()


def _number(value: Any, field: str, *, low: float, high: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise RelativeRiskInputError(f"invalid {field}")
    number = float(value)
    if not math.isfinite(number) or not low <= number <= high:
        raise RelativeRiskInputError(f"invalid {field}")
    return number


def _reference_percentile(score: float, reference: Mapping[str, Any]) -> float:
    distribution = reference.get("distribution")
    if distribution == "validated_normal":
        mean = _number(reference.get("mean"), "reference mean", low=-1e12, high=1e12)
        sd = _number(reference.get("sd"), "reference SD", low=1e-12, high=1e12)
        return statistics.NormalDist(mu=mean, sigma=sd).cdf(score) * 100
    if distribution != "validated_empirical":
        raise RelativeRiskInputError("unsupported or unvalidated reference distribution")
    if reference.get("interpolation_method") != "piecewise_linear_empirical_cdf":
        raise RelativeRiskInputError("unsupported empirical percentile interpolation method")
    knots = reference.get("quantile_points")
    if not isinstance(knots, list) or len(knots) < 3:
        raise RelativeRiskInputError("missing empirical reference quantiles")
    parsed: list[tuple[float, float]] = []
    for index, knot in enumerate(knots):
        if not isinstance(knot, Mapping):
            raise RelativeRiskInputError("invalid empirical reference quantile")
        x = _number(knot.get("score"), f"reference quantile score {index}", low=-1e12, high=1e12)
        p = _number(knot.get("percentile"), f"reference percentile {index}", low=0, high=100)
        if parsed and (x <= parsed[-1][0] or p <= parsed[-1][1]):
            raise RelativeRiskInputError("empirical reference quantiles must increase strictly")
        parsed.append((x, p))
    if parsed[0][1] != 0 or parsed[-1][1] != 100:
        raise RelativeRiskInputError("empirical reference must cover percentile 0 through 100")
    if score < parsed[0][0] or score > parsed[-1][0]:
        raise RelativeRiskInputError("score falls outside the validated empirical reference range")
    if score == parsed[0][0]:
        return parsed[0][1]
    if score == parsed[-1][0]:
        return parsed[-1][1]
    for (x0, p0), (x1, p1) in zip(parsed, parsed[1:]):
        if x0 <= score <= x1:
            return p0 + (score - x0) * (p1 - p0) / (x1 - x0)
    raise RelativeRiskInputError("could not locate score in empirical reference")


def compute_relative_genetic_risk(
    model: Mapping[str, Any], sample: Mapping[str, Any], *, condition_id: str,
) -> dict[str, Any]:
    """Return a reference-relative percentile and its approved three-way tier.

    The percentile is not an absolute probability of disease. Age, smoking,
    and other clinical factors are deliberately excluded; they belong in a
    separately validated absolute-risk model.
    """
    if not isinstance(sample, Mapping):
        raise RelativeRiskInputError("invalid sample record")
    if not isinstance(model, Mapping) or model.get("status") != "approved":
        raise RelativeRiskInputError("relative-genetic model is not approved")
    if model.get("model_kind") != "validated_relative_genetic_score":
        raise RelativeRiskInputError("unsupported relative-genetic model kind")
    if model.get("result_type") != "relative_genetic_risk":
        raise RelativeRiskInputError("result type is not relative genetic risk")
    if model.get("condition_id") != condition_id:
        raise RelativeRiskInputError("model condition mismatch")

    for field in (
        "model_id", "model_version", "outcome", "population_label",
        "scoring_file_id", "scoring_file_reference", "genome_build",
        "validation_reference", "reviewer_id", "reviewed_at",
        "approval_reference", "input_qc_reference",
    ):
        _text(model.get(field), field)
    digest = _text(model.get("scoring_file_sha256"), "scoring_file_sha256")
    if not _SHA256.fullmatch(digest):
        raise RelativeRiskInputError("invalid scoring file SHA-256")
    if model.get("higher_score_means_higher_risk") is not True:
        raise RelativeRiskInputError("score direction is not validated")

    _text(sample.get("sample_id"), "sample_id")
    for field in ("report_sha256", "callset_sha256"):
        if not _SHA256.fullmatch(_text(sample.get(field), field)):
            raise RelativeRiskInputError(f"invalid {field}")
    _text(sample.get("qc_review_reference"), "qc_review_reference")
    if sample.get("genome_build") != model["genome_build"]:
        raise RelativeRiskInputError("genome build mismatch")
    profile = sample.get("profile")
    if not isinstance(profile, Mapping):
        raise RelativeRiskInputError("missing profile")
    if profile.get("population_label") != model["population_label"]:
        raise RelativeRiskInputError("population is not validated for this model")
    eligibility = model.get("eligibility")
    if not isinstance(eligibility, Mapping):
        raise RelativeRiskInputError("missing model eligibility")
    age = _number(profile.get("age_years"), "age_years", low=0, high=120)
    age_min = _number(eligibility.get("age_min"), "age_min", low=0, high=120)
    age_max = _number(eligibility.get("age_max"), "age_max", low=0, high=120)
    if age_min > age_max or not age_min <= age <= age_max:
        raise RelativeRiskInputError("age outside validated model range")
    eligible_sexes = eligibility.get("sexes")
    if (not isinstance(eligible_sexes, list) or not eligible_sexes
            or profile.get("sex") not in eligible_sexes):
        raise RelativeRiskInputError("sex outside validated model range")

    qc_policy = model.get("input_qc_policy")
    if not isinstance(qc_policy, Mapping):
        raise RelativeRiskInputError("missing input QC policy")
    min_gq = _number(qc_policy.get("min_gq"), "min_gq", low=0, high=999)
    min_depth = _number(qc_policy.get("min_depth"), "min_depth", low=1, high=1000000)

    loci = model.get("loci")
    calls = sample.get("calls")
    if not isinstance(loci, list) or not loci or not isinstance(calls, list):
        raise RelativeRiskInputError("missing loci or calls")
    call_index: dict[str, Mapping[str, Any]] = {}
    for call in calls:
        if not isinstance(call, Mapping):
            raise RelativeRiskInputError("invalid genotype call")
        variant_id = _text(call.get("variant_id"), "variant_id")
        if variant_id in call_index:
            raise RelativeRiskInputError(f"duplicate genotype call: {variant_id}")
        call_index[variant_id] = call

    terms: list[float] = []
    locus_ids: set[str] = set()
    for locus in loci:
        if not isinstance(locus, Mapping):
            raise RelativeRiskInputError("invalid model locus")
        variant_id = _text(locus.get("variant_id"), "model variant_id")
        if variant_id in locus_ids:
            raise RelativeRiskInputError(f"duplicate model locus: {variant_id}")
        locus_ids.add(variant_id)
        effect = _text(locus.get("effect_allele"), f"effect allele at {variant_id}").upper()
        reference = _text(locus.get("reference_allele"), f"reference allele at {variant_id}").upper()
        alternate = _text(locus.get("alternate_allele"), f"alternate allele at {variant_id}").upper()
        if reference == alternate or effect not in {reference, alternate}:
            raise RelativeRiskInputError(f"invalid allele definition at {variant_id}")
        call = call_index.get(variant_id)
        if call is None:
            raise RelativeRiskInputError(f"missing genotype at {variant_id}")
        if call.get("qc_pass") is not True or call.get("filter") != "PASS":
            raise RelativeRiskInputError(f"unqualified genotype at {variant_id}")
        if (_number(call.get("gq"), f"GQ at {variant_id}", low=0, high=999) < min_gq
                or _number(call.get("depth"), f"depth at {variant_id}", low=0, high=1000000) < min_depth):
            raise RelativeRiskInputError(f"insufficient call quality at {variant_id}")
        if (str(call.get("reference_allele", "")).upper() != reference
                or str(call.get("alternate_allele", "")).upper() != alternate):
            raise RelativeRiskInputError(f"alleles disagree at {variant_id}")
        genotype = call.get("genotype_alleles")
        if not isinstance(genotype, list) or len(genotype) != 2 or any(
            not isinstance(allele, str)
            or allele.upper() not in {reference, alternate}
            for allele in genotype
        ):
            raise RelativeRiskInputError(f"invalid diploid genotype at {variant_id}")
        dosage = sum(allele.upper() == effect for allele in genotype)
        if "dosage" in call and call["dosage"] != dosage:
            raise RelativeRiskInputError(f"effect-allele dosage mismatch at {variant_id}")
        weight = _number(locus.get("weight"), f"weight at {variant_id}", low=-100, high=100)
        terms.append(weight * dosage)
    if set(call_index) != locus_ids:
        raise RelativeRiskInputError("call set does not exactly match model loci")

    reference = model.get("reference_distribution")
    if not isinstance(reference, Mapping):
        raise RelativeRiskInputError("unsupported or unvalidated reference distribution")
    for field in ("reference_id", "validation_reference", "distribution_validation_reference"):
        _text(reference.get(field), field)
    if reference.get("population_label") != model["population_label"]:
        raise RelativeRiskInputError("reference population mismatch")
    reference_n = reference.get("reference_sample_count")
    if isinstance(reference_n, bool) or not isinstance(reference_n, int) or reference_n < 2:
        raise RelativeRiskInputError("invalid reference sample count")

    cutoffs = model.get("tier_cutoffs")
    if not isinstance(cutoffs, Mapping):
        raise RelativeRiskInputError("missing validated tier cutoffs")
    lower = _number(cutoffs.get("low_max_percentile"), "low percentile cutoff", low=0, high=100)
    upper = _number(cutoffs.get("high_min_percentile"), "high percentile cutoff", low=0, high=100)
    if not lower < upper:
        raise RelativeRiskInputError("invalid relative-genetic tier cutoffs")
    _text(cutoffs.get("validation_reference"), "tier cutoff validation reference")
    _text(cutoffs.get("approval_reference"), "tier cutoff approval reference")

    score = math.fsum(terms)
    percentile = _reference_percentile(score, reference)
    z_score = None
    if reference.get("distribution") == "validated_normal":
        mean = float(reference["mean"])
        sd = float(reference["sd"])
        z_score = (score - mean) / sd
    tier = "low" if percentile < lower else "medium" if percentile < upper else "high"
    return {
        "condition_id": condition_id,
        "result_type": "relative_genetic_risk",
        "tier_basis": "validated_genetic_reference",
        "tier": tier,
        "estimate": {
            "metric": "prs_percentile",
            "value": percentile,
            "unit": "percentile_0_to_100",
        },
        "score": score,
        "z_score": z_score,
        "absolute_risk": None,
        "outcome": model["outcome"],
        "population_label": model["population_label"],
        "reference_id": reference["reference_id"],
        "scoring_file_id": model["scoring_file_id"],
        "scoring_file_sha256": digest,
        "model_id": model["model_id"],
        "model_version": model["model_version"],
        "threshold_reference": cutoffs["approval_reference"],
    }
