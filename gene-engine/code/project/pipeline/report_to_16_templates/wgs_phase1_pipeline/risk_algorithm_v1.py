"""Research-only layered absolute-risk estimator; it never assigns a tier.

The caller must supply a disease-specific, population-calibrated age hazard,
validated log-relative-hazard weights, and complete QC-qualified genotypes.
The module deliberately has no product/report integration.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import math
from typing import Any

from competing_risk_research import calculate_competing_risk


class RiskAlgorithmInputError(ValueError):
    """Invalid, out-of-scope, or incomplete data cannot produce a risk estimate."""

    def __init__(self, message: str, *, status: str = "not_rated") -> None:
        super().__init__(message)
        self.status = status


def _number(value: Any, name: str, *, low: float, high: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise RiskAlgorithmInputError(f"invalid {name}")
    result = float(value)
    if not math.isfinite(result) or not low <= result <= high:
        raise RiskAlgorithmInputError(f"invalid {name}")
    return result


def _text(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise RiskAlgorithmInputError(f"missing {name}")
    return value.strip()


def _check_applicability(model: Mapping[str, Any], profile: Mapping[str, Any], horizon: float) -> dict[str, Any]:
    eligibility = model.get("eligibility")
    if not isinstance(eligibility, Mapping):
        raise RiskAlgorithmInputError("missing disease eligibility definition")

    age = _number(profile.get("age_years"), "age_years", low=0, high=120)
    age_min = _number(eligibility.get("age_min"), "model age_min", low=0, high=120)
    age_max = _number(eligibility.get("age_max"), "model age_max", low=0, high=120)
    if not age_min <= age or age + horizon > age_max:
        raise RiskAlgorithmInputError(
            "current age or prediction horizon is outside the validated model range",
            status="out_of_model_scope",
        )

    allowed_sexes = eligibility.get("sexes")
    if allowed_sexes is not None:
        sex = profile.get("sex_at_birth")
        if not isinstance(allowed_sexes, list) or not allowed_sexes or not isinstance(sex, str):
            raise RiskAlgorithmInputError("missing or invalid sex eligibility information", status="needs_profile_data")
        if sex not in allowed_sexes:
            raise RiskAlgorithmInputError("sex outside the model's validated applicability", status="not_applicable")

    required_anatomy = eligibility.get("required_anatomy", [])
    anatomy = profile.get("anatomy_status")
    if not isinstance(required_anatomy, list) or not isinstance(anatomy, Mapping):
        raise RiskAlgorithmInputError("missing anatomy applicability information", status="needs_profile_data")
    for organ in required_anatomy:
        state = anatomy.get(organ)
        if state not in {"present", "absent"}:
            raise RiskAlgorithmInputError(f"unknown anatomy status for {organ}", status="needs_profile_data")
        if state == "absent":
            raise RiskAlgorithmInputError(f"required organ not present: {organ}", status="not_applicable")

    population = _text(profile.get("population_label"), "population_label")
    if population != model.get("population_label"):
        raise RiskAlgorithmInputError("population outside model scope", status="out_of_model_scope")
    return {"status": "passed", "age_years": age, "population_label": population}


def _genetic_score(model: Mapping[str, Any], sample: Mapping[str, Any]) -> tuple[float, float, int]:
    if model.get("genetic_weight_scale") != "validated_log_relative_hazard_per_effect_allele":
        raise RiskAlgorithmInputError("genetic weights are not validated on log-relative-hazard scale")
    loci = model.get("loci")
    calls = sample.get("calls")
    if not isinstance(loci, list) or not loci or not isinstance(calls, list):
        raise RiskAlgorithmInputError("missing loci or genotype calls")

    qc = model.get("genotype_qc")
    if not isinstance(qc, Mapping):
        raise RiskAlgorithmInputError("missing genotype QC policy")
    min_gq = _number(qc.get("min_gq"), "minimum GQ", low=0, high=999)
    min_depth = _number(qc.get("min_depth"), "minimum depth", low=1, high=1_000_000)
    build = _text(model.get("genome_build"), "genome_build")
    if sample.get("genome_build") != build:
        raise RiskAlgorithmInputError("genome build mismatch")

    call_index: dict[str, Mapping[str, Any]] = {}
    for call in calls:
        if not isinstance(call, Mapping):
            raise RiskAlgorithmInputError("invalid genotype call")
        variant_id = _text(call.get("variant_id"), "variant_id")
        if variant_id in call_index:
            raise RiskAlgorithmInputError(f"ambiguous duplicate call: {variant_id}")
        call_index[variant_id] = call

    seen: set[str] = set()
    raw_score = 0.0
    log_rr = 0.0
    for locus in loci:
        if not isinstance(locus, Mapping):
            raise RiskAlgorithmInputError("invalid locus definition")
        variant_id = _text(locus.get("variant_id"), "locus variant_id")
        if variant_id in seen:
            raise RiskAlgorithmInputError(f"duplicate locus definition: {variant_id}")
        seen.add(variant_id)
        ref = _text(locus.get("reference_allele"), "reference allele").upper()
        alt = _text(locus.get("alternate_allele"), "alternate allele").upper()
        effect = _text(locus.get("effect_allele"), "effect allele").upper()
        if ref == alt or effect not in {ref, alt}:
            raise RiskAlgorithmInputError(f"invalid allele definition at {variant_id}")
        call = call_index.get(variant_id)
        if call is None:
            raise RiskAlgorithmInputError(f"missing genotype at {variant_id}")
        if (call.get("qc_pass") is not True or call.get("filter") != "PASS"
                or str(call.get("reference_allele", "")).upper() != ref
                or str(call.get("alternate_allele", "")).upper() != alt):
            raise RiskAlgorithmInputError(f"unqualified or allele-mismatched call at {variant_id}")
        if (_number(call.get("gq"), f"GQ at {variant_id}", low=0, high=999) < min_gq
                or _number(call.get("depth"), f"depth at {variant_id}", low=0, high=1_000_000) < min_depth):
            raise RiskAlgorithmInputError(f"call quality below threshold at {variant_id}")
        genotype = call.get("genotype_alleles")
        if not isinstance(genotype, list) or len(genotype) != 2 or any(
            not isinstance(allele, str) or allele.upper() not in {ref, alt} for allele in genotype
        ):
            raise RiskAlgorithmInputError(f"invalid diploid genotype at {variant_id}")
        dosage = sum(allele.upper() == effect for allele in genotype)
        weight = _number(locus.get("log_relative_hazard_weight"), f"weight at {variant_id}", low=-100, high=100)
        raw_score += dosage * weight
        log_rr += dosage * weight

    if set(call_index) != seen:
        raise RiskAlgorithmInputError("genotype call set does not exactly match the model loci")
    return raw_score, log_rr, len(seen)


def _lifestyle_modifier(model: Mapping[str, Any], profile: Mapping[str, Any]) -> tuple[float, dict[str, float]]:
    factors = model.get("lifestyle_factors")
    supplied = profile.get("lifestyle_factors")
    if not isinstance(factors, list) or not isinstance(supplied, Mapping):
        raise RiskAlgorithmInputError("missing disease-specific lifestyle data", status="needs_profile_data")
    contributions: dict[str, float] = {}
    names: set[str] = set()
    for factor in factors:
        if not isinstance(factor, Mapping):
            raise RiskAlgorithmInputError("invalid lifestyle factor specification")
        name = _text(factor.get("name"), "lifestyle factor name")
        unit = _text(factor.get("unit"), f"unit for {name}")
        if name in names:
            raise RiskAlgorithmInputError(f"duplicate lifestyle factor: {name}")
        names.add(name)
        value = supplied.get(name)
        if not isinstance(value, Mapping) or value.get("unit") != unit:
            raise RiskAlgorithmInputError(f"missing or unit-mismatched lifestyle input: {name}", status="needs_profile_data")
        x = _number(value.get("model_value"), name, low=-1_000_000, high=1_000_000)
        low = _number(factor.get("min"), f"minimum for {name}", low=-1_000_000, high=1_000_000)
        high = _number(factor.get("max"), f"maximum for {name}", low=-1_000_000, high=1_000_000)
        center = _number(factor.get("center"), f"reference value for {name}", low=low, high=high)
        coefficient = _number(factor.get("log_relative_hazard_coefficient"), f"coefficient for {name}", low=-100, high=100)
        if low > high or not low <= x <= high:
            raise RiskAlgorithmInputError(f"lifestyle value outside the validated model range: {name}")
        contributions[name] = coefficient * (x - center)
    if set(supplied) != names:
        raise RiskAlgorithmInputError("lifestyle inputs do not exactly match the model specification")
    return math.fsum(contributions.values()), contributions


def estimate_research_absolute_risk(
    model: Mapping[str, Any], sample: Mapping[str, Any], profile: Mapping[str, Any], *,
    condition_id: str, horizon_years: float,
) -> dict[str, Any]:
    """Combine applicability, age-specific incidence, lifestyle, and genetic score.

    Returns a research-only cumulative-incidence estimate. It does not emit a
    high/medium/low category. Threshold grading and release approval are separate.
    """
    if not isinstance(model, Mapping) or model.get("status") != "research_only":
        raise RiskAlgorithmInputError("only explicitly research-only models are accepted")
    if model.get("condition_id") != condition_id:
        raise RiskAlgorithmInputError("condition/model mismatch")
    if model.get("target_measure") != "absolute_cumulative_incidence":
        raise RiskAlgorithmInputError("model target is not absolute cumulative incidence")
    for field in ("model_id", "model_version", "population_label", "genome_build",
                  "baseline_calibration_reference", "risk_factor_distribution_reference",
                  "genetic_effect_reference", "lifestyle_effect_reference"):
        _text(model.get(field), field)
    if not isinstance(sample, Mapping) or not _text(sample.get("sample_id"), "sample_id"):
        raise RiskAlgorithmInputError("missing sample identity")
    if not isinstance(profile, Mapping):
        raise RiskAlgorithmInputError("missing profile")

    horizon = _number(horizon_years, "horizon_years", low=0.01, high=100)
    applicability = _check_applicability(model, profile, horizon)
    raw_score, genetic_log_rr, locus_count = _genetic_score(model, sample)
    lifestyle_log_rr, lifestyle_terms = _lifestyle_modifier(model, profile)
    combined_log_rr = genetic_log_rr + lifestyle_log_rr
    if not -20 <= combined_log_rr <= 20:
        raise RiskAlgorithmInputError("combined relative-risk predictor outside safe numeric range")

    hazard_bands = model.get("age_specific_hazard_bands")
    if not isinstance(hazard_bands, Sequence) or isinstance(hazard_bands, (str, bytes)):
        raise RiskAlgorithmInputError("missing calibrated age-specific hazard bands")
    estimate = calculate_competing_risk(
        age_years=applicability["age_years"], horizon_years=horizon,
        log_relative_hazard=combined_log_rr, hazard_bands=hazard_bands,
    )
    return {
        "scope": "research_only_not_validated_not_for_user_tiering",
        "condition_id": condition_id,
        "sample_id": sample["sample_id"],
        "model_id": model["model_id"],
        "model_version": model["model_version"],
        "applicability_layer": applicability,
        "age_incidence_layer": {
            "age_years": applicability["age_years"],
            "horizon_years": horizon,
            "calibration_reference": model["baseline_calibration_reference"],
        },
        "lifestyle_layer": {
            "status": "included_using_disease_specific_coefficients",
            "log_relative_hazard_contributions": lifestyle_terms,
            "evidence_reference": model["lifestyle_effect_reference"],
        },
        "genetic_layer": {
            "formula": "sum(effect_allele_dosage * validated_log_relative_hazard_weight)",
            "raw_weighted_score": raw_score,
            "log_relative_hazard": genetic_log_rr,
            "locus_count": locus_count,
            "evidence_reference": model["genetic_effect_reference"],
        },
        "combined_log_relative_hazard": combined_log_rr,
        "absolute_risk_estimate": estimate["disease_probability"],
        "other_cause_death_probability": estimate["other_cause_death_probability"],
        "event_free_probability": estimate["event_free_probability"],
        "baseline_risk_factor_distribution_reference": model["risk_factor_distribution_reference"],
        "grade": None,
    }
