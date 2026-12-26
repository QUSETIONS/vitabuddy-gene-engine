"""Compute condition-specific absolute risk from registered, reviewed models.

This is a calculation and admission boundary, not a model validation study.
The registry separates absolute-risk and relative-genetic models. This module
executes only approved absolute-risk models; relative-genetic scoring has a
separate calculator and is rejected by the report generator until its output
contract is integrated.
No locus is inferred from a variant-only VCF or filled with reference dosage.
"""

from __future__ import annotations

from collections.abc import Mapping
import math
import statistics
from typing import Any


class RiskInputError(ValueError):
    """The sample, model, or evidence is inadequate for personal grading."""


def _text(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise RiskInputError(f"missing {field}")
    return value.strip()


def _number(value: Any, field: str, *, lower: float, upper: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise RiskInputError(f"invalid {field}")
    number = float(value)
    if not math.isfinite(number) or not lower <= number <= upper:
        raise RiskInputError(f"invalid {field}")
    return number


def _probability(value: Any, field: str) -> float:
    return _number(value, field, lower=0.0, upper=1.0)


def _expit(value: float) -> float:
    if value >= 0:
        exp_negative = math.exp(-value)
        return 1 / (1 + exp_negative)
    exp_positive = math.exp(value)
    return exp_positive / (1 + exp_positive)


def validate_registry(registry: Mapping[str, Any], template_trait_ids: set[str]) -> None:
    """Validate separately governed absolute-risk and relative-genetic catalogs."""
    if registry.get("schema_version") != "health-risk-model-registry-v2":
        raise RiskInputError("unsupported risk registry schema")
    inventory = registry.get("inventory")
    absolute_models = registry.get("absolute_risk_models")
    relative_models = registry.get("relative_genetic_models")
    if not isinstance(inventory, Mapping) or set(inventory) != template_trait_ids:
        raise RiskInputError("risk registry inventory does not match health-risk template")
    if not isinstance(absolute_models, Mapping) or not isinstance(relative_models, Mapping):
        raise RiskInputError("missing typed risk model catalogs")

    absolute_statuses = {"no_approved_model_found_in_repository", "approved"}
    relative_statuses = {
        "catalog_associations_unreviewed",
        "no_exact_label_hit_in_limited_screen",
        "research_candidate_only",
        "approved",
    }
    for condition_id, entry in inventory.items():
        if not isinstance(entry, Mapping):
            raise RiskInputError(f"invalid inventory entry: {condition_id}")

        absolute = entry.get("absolute_risk")
        relative = entry.get("relative_genetic_risk")
        if not isinstance(absolute, Mapping) or absolute.get("status") not in absolute_statuses:
            raise RiskInputError(f"invalid absolute-risk inventory status: {condition_id}")
        if not isinstance(relative, Mapping) or relative.get("status") not in relative_statuses:
            raise RiskInputError(f"invalid relative-genetic inventory status: {condition_id}")

        if absolute.get("status") == "approved":
            if condition_id not in absolute_models:
                raise RiskInputError(f"approved absolute-risk condition has no model: {condition_id}")
        elif condition_id in absolute_models:
            raise RiskInputError(f"unapproved absolute-risk model is executable: {condition_id}")
        if relative.get("status") in {"catalog_associations_unreviewed", "no_exact_label_hit_in_limited_screen"}:
            discovery = relative.get("discovery")
            if not isinstance(discovery, Mapping):
                raise RiskInputError(f"missing catalog discovery record: {condition_id}")
            count = discovery.get("exact_label_associated_score_count")
            if isinstance(count, bool) or not isinstance(count, int) or count < 0:
                raise RiskInputError(f"invalid catalog discovery count: {condition_id}")
            if discovery.get("model_selected") is not False:
                raise RiskInputError(f"catalog discovery promoted without review: {condition_id}")
            if (relative["status"] == "catalog_associations_unreviewed") != (count > 0):
                raise RiskInputError(f"catalog discovery status/count mismatch: {condition_id}")
        if relative.get("status") == "research_candidate_only":
            candidate = relative.get("candidate")
            if not isinstance(candidate, Mapping) or not candidate.get("pgs_id"):
                raise RiskInputError(f"research candidate lacks score identity: {condition_id}")
            if candidate.get("use_status") != "research_only_not_for_personal_tiering":
                raise RiskInputError(f"research score candidate has unsafe use status: {condition_id}")
            comparators = relative.get("research_comparators", [])
            if not isinstance(comparators, list):
                raise RiskInputError(f"invalid research comparator list: {condition_id}")
            seen_comparators: set[str] = set()
            for comparator in comparators:
                if not isinstance(comparator, Mapping):
                    raise RiskInputError(f"invalid research comparator: {condition_id}")
                comparator_id = _text(comparator.get("candidate_id"), "research comparator id")
                if comparator_id in seen_comparators:
                    raise RiskInputError(f"duplicate research comparator: {comparator_id}")
                seen_comparators.add(comparator_id)
                if comparator.get("use_status") != "research_only_not_for_personal_tiering":
                    raise RiskInputError(f"research comparator has unsafe use status: {comparator_id}")

        if relative.get("status") == "approved":
            if condition_id not in relative_models:
                raise RiskInputError(f"approved relative-genetic condition has no model: {condition_id}")
        elif condition_id in relative_models:
            raise RiskInputError(f"unapproved relative-genetic model is executable: {condition_id}")

    if set(absolute_models) - template_trait_ids or set(relative_models) - template_trait_ids:
        raise RiskInputError("model outside health-risk template")
    for condition_id, model in absolute_models.items():
        if (
            not isinstance(model, Mapping)
            or model.get("status") != "approved"
            or model.get("condition_id") != condition_id
        ):
            raise RiskInputError(f"invalid approved absolute-risk model: {condition_id}")
    for condition_id, model in relative_models.items():
        if (
            not isinstance(model, Mapping)
            or model.get("status") != "approved"
            or model.get("condition_id") != condition_id
            or model.get("model_kind") != "validated_relative_genetic_score"
            or model.get("result_type") != "relative_genetic_risk"
        ):
            raise RiskInputError(f"invalid approved relative-genetic model: {condition_id}")


def _calculate_absolute_risk(
    model: Mapping[str, Any], sample: Mapping[str, Any], *, condition_id: str,
    allow_unapproved: bool = False,
) -> dict[str, Any]:
    """Evaluate a pinned logistic model on complete, allele-aligned genotype calls.

    The intercept must already have been calibrated for this exact outcome,
    horizon, and population. The code does not estimate it from three samples.
    """
    if not isinstance(model, Mapping) or (
        model.get("status") not in ({"approved", "unvalidated"} if allow_unapproved else {"approved"})
    ):
        raise RiskInputError("model is not approved")
    if model.get("condition_id") != condition_id:
        raise RiskInputError("model condition mismatch")
    if model.get("model_kind") != "calibrated_logistic_absolute_risk":
        raise RiskInputError("unsupported risk model kind")
    if model.get("weight_semantics") != "calibrated_log_odds_coefficient":
        raise RiskInputError("variant weights are not verified calibrated log-odds coefficients")
    for field in (
        "model_id", "model_version", "outcome", "horizon", "population_label",
        "validation_reference", "calibration_reference", "baseline_reference",
        "threshold_reference", "reviewer_id", "reviewed_at",
        "genome_build", "input_qc_reference",
        "weight_scale_reference",
    ):
        _text(model.get(field), field)
    if model.get("status") == "approved":
        _text(model.get("approval_reference"), "approval_reference")
    _text(sample.get("sample_id"), "sample_id")
    _text(sample.get("report_sha256"), "report_sha256")
    _text(sample.get("callset_sha256"), "callset_sha256")
    _text(sample.get("qc_review_reference"), "qc_review_reference")
    if sample.get("genome_build") != model["genome_build"]:
        raise RiskInputError("genome build mismatch")
    qc_policy = model.get("input_qc_policy")
    if not isinstance(qc_policy, Mapping):
        raise RiskInputError("missing model input QC policy")
    min_gq = _number(qc_policy.get("min_gq"), "min_gq", lower=0, upper=999)
    min_depth = _number(qc_policy.get("min_depth"), "min_depth", lower=1, upper=100000)
    profile = sample.get("profile")
    if not isinstance(profile, Mapping):
        raise RiskInputError("missing profile")
    if profile.get("population_label") != model["population_label"]:
        raise RiskInputError("population not validated for this model")
    eligibility = model.get("eligibility")
    if not isinstance(eligibility, Mapping):
        raise RiskInputError("missing model eligibility")
    age = _number(profile.get("age_years"), "age_years", lower=0, upper=120)
    age_min = _number(eligibility.get("age_min"), "age_min", lower=0, upper=120)
    age_max = _number(eligibility.get("age_max"), "age_max", lower=0, upper=120)
    if not age_min <= age <= age_max:
        raise RiskInputError("age outside validated model range")
    allowed_sexes = eligibility.get("sexes")
    if not isinstance(allowed_sexes, list) or not allowed_sexes or profile.get("sex") not in allowed_sexes:
        raise RiskInputError("sex outside validated model range")

    policy = model.get("threshold_policy")
    if not isinstance(policy, Mapping) or any(
        policy.get(field) != model.get(field)
        for field in ("condition_id", "outcome", "horizon", "population_label")
    ):
        raise RiskInputError("threshold policy does not match model endpoint")
    low = _probability(policy.get("low_upper_bound"), "low_upper_bound")
    high = _probability(policy.get("high_lower_bound"), "high_lower_bound")
    if not 0 < low < high < 1:
        raise RiskInputError("invalid disease-specific thresholds")
    intercept = _number(model.get("intercept"), "intercept", lower=-100, upper=100)
    age_coefficient = _number(model.get("age_coefficient"), "age_coefficient", lower=-100, upper=100)
    age_center = _number(model.get("age_center"), "age_center", lower=0, upper=120)
    covariates = model.get("covariates")
    supplied_covariates = profile.get("covariates")
    if not isinstance(covariates, list) or not isinstance(supplied_covariates, Mapping):
        raise RiskInputError("missing model or sample covariates")
    loci = model.get("loci")
    calls = sample.get("calls")
    if not isinstance(loci, list) or not loci or not isinstance(calls, list):
        raise RiskInputError("missing loci or genotype calls")
    call_index: dict[str, Mapping[str, Any]] = {}
    for call in calls:
        if not isinstance(call, Mapping):
            raise RiskInputError("invalid genotype call")
        variant_id = _text(call.get("variant_id"), "variant_id")
        if variant_id in call_index:
            raise RiskInputError(f"ambiguous duplicate call: {variant_id}")
        call_index[variant_id] = call
    contributions = [intercept, age_coefficient * (age - age_center)]
    covariate_names: set[str] = set()
    for covariate in covariates:
        if not isinstance(covariate, Mapping):
            raise RiskInputError("invalid model covariate")
        name = _text(covariate.get("name"), "covariate name")
        unit = _text(covariate.get("unit"), f"unit for {name}")
        if name in covariate_names:
            raise RiskInputError(f"duplicate model covariate: {name}")
        covariate_names.add(name)
        supplied = supplied_covariates.get(name)
        if not isinstance(supplied, Mapping) or supplied.get("unit") != unit:
            raise RiskInputError(f"missing or unit-mismatched covariate: {name}")
        lower = _number(covariate.get("min"), f"minimum for {name}", lower=-1e9, upper=1e9)
        upper = _number(covariate.get("max"), f"maximum for {name}", lower=-1e9, upper=1e9)
        if lower > upper:
            raise RiskInputError(f"invalid range for {name}")
        value = _number(supplied.get("value"), name, lower=lower, upper=upper)
        center = _number(covariate.get("center"), f"center for {name}", lower=lower, upper=upper)
        coefficient = _number(covariate.get("coefficient"), f"coefficient for {name}", lower=-100, upper=100)
        contributions.append(coefficient * (value - center))
    if set(supplied_covariates) != covariate_names:
        raise RiskInputError("sample covariates do not match model")
    seen: set[str] = set()
    for locus in loci:
        if not isinstance(locus, Mapping):
            raise RiskInputError("invalid model locus")
        variant_id = _text(locus.get("variant_id"), "model variant_id")
        effect_allele = _text(locus.get("effect_allele"), "effect_allele").upper()
        reference_allele = _text(locus.get("reference_allele"), "reference_allele").upper()
        alternate_allele = _text(locus.get("alternate_allele"), "alternate_allele").upper()
        if reference_allele == alternate_allele or effect_allele not in {reference_allele, alternate_allele}:
            raise RiskInputError(f"invalid allele definition at {variant_id}")
        if variant_id in seen:
            raise RiskInputError(f"duplicate model locus: {variant_id}")
        seen.add(variant_id)
        call = call_index.get(variant_id)
        if call is None:
            raise RiskInputError(f"missing genotype at {variant_id}")
        if call.get("qc_pass") is not True or (
            call.get("reference_allele", "").upper() != reference_allele
            or call.get("alternate_allele", "").upper() != alternate_allele
        ):
            raise RiskInputError(f"unqualified or allele-mismatched genotype at {variant_id}")
        if call.get("filter") != "PASS" or (
            _number(call.get("gq"), f"GQ at {variant_id}", lower=0, upper=999) < min_gq
            or _number(call.get("depth"), f"depth at {variant_id}", lower=0, upper=1000000) < min_depth
        ):
            raise RiskInputError(f"insufficient call quality at {variant_id}")
        genotype = call.get("genotype_alleles")
        if not isinstance(genotype, list) or len(genotype) != 2 or any(
            not isinstance(allele, str) or allele.upper() not in {reference_allele, alternate_allele}
            for allele in genotype
        ):
            raise RiskInputError(f"invalid diploid genotype at {variant_id}")
        dosage = sum(allele.upper() == effect_allele for allele in genotype)
        if "dosage" in call and call["dosage"] != dosage:
            raise RiskInputError(f"supplied dosage disagrees with genotype at {variant_id}")
        weight = _number(locus.get("log_odds_weight"), f"weight at {variant_id}", lower=-100, upper=100)
        contributions.append(weight * dosage)
    if set(call_index) != seen:
        raise RiskInputError("genotype call set does not match model loci")
    point = _expit(math.fsum(contributions))
    baseline = _probability(model.get("baseline_risk"), "baseline_risk")
    tier = "low" if point < low else "medium" if point < high else "high"
    return {
        "condition_id": condition_id, "tier": tier, "absolute_risk": point,
        "baseline_risk": baseline, "low_upper_bound": low, "high_lower_bound": high,
        "outcome": model["outcome"], "horizon": model["horizon"],
        "population_label": model["population_label"], "model_id": model["model_id"],
        "model_version": model["model_version"], "model_kind": "integrated_absolute_risk",
        "validation_reference": model["validation_reference"],
        "calibration_reference": model["calibration_reference"],
        "baseline_reference": model["baseline_reference"],
        "threshold_reference": model["threshold_reference"],
        "approval_reference": model.get("approval_reference"),
        "reviewer_id": model["reviewer_id"], "reviewed_at": model["reviewed_at"],
        "input_qc_pass": True, "external_validation_pass": True,
        "population_applicability_confirmed": True, "calibration_pass": True,
        "independent_review_complete": True,
        "threshold_policy": dict(policy),
        "calculation": {"method": "calibrated_logistic_v1", "locus_count": len(loci),
                        "logit": math.fsum(contributions), "sample_id": sample["sample_id"],
                        "report_sha256": sample["report_sha256"],
                        "callset_sha256": sample["callset_sha256"]},
    }


def compute_absolute_risk(
    model: Mapping[str, Any], sample: Mapping[str, Any], *, condition_id: str,
) -> dict[str, Any]:
    """Return a personal risk only for an approved, registry-backed model."""
    return _calculate_absolute_risk(model, sample, condition_id=condition_id)


def summarize_validation_cohort(
    model: Mapping[str, Any], rows: list[Mapping[str, Any]], *, condition_id: str,
    cohort_metadata: Mapping[str, Any],
) -> dict[str, Any]:
    """Describe held-out outcomes; never auto-approve a clinical model.

    Every row must have complete follow-up for the model's stated horizon.
    Censored outcomes require a separately specified survival analysis.
    """
    if not isinstance(cohort_metadata, Mapping) or (
        cohort_metadata.get("sampling_design") != "unsampled_population_cohort"
        or cohort_metadata.get("condition_id") != condition_id
        or cohort_metadata.get("outcome") != model.get("outcome")
        or cohort_metadata.get("horizon") != model.get("horizon")
        or cohort_metadata.get("population_label") != model.get("population_label")
    ):
        raise RiskInputError("absolute-risk calibration requires a matching unsampled population cohort")
    _text(cohort_metadata.get("cohort_id"), "cohort_id")
    _text(cohort_metadata.get("source_reference"), "cohort source_reference")
    if not rows:
        raise RiskInputError("empty validation cohort")
    predictions: list[tuple[float, int, str]] = []
    sample_ids: set[str] = set()
    for row in rows:
        if not isinstance(row, Mapping) or row.get("follow_up_complete") is not True:
            raise RiskInputError("validation outcome is missing or censored")
        if row.get("competing_event") is not False:
            raise RiskInputError("competing events require a cumulative-incidence validation method")
        if row.get("follow_up_horizon") != model.get("horizon"):
            raise RiskInputError("validation follow-up horizon does not match model")
        if row.get("outcome_name") != model.get("outcome"):
            raise RiskInputError("validation endpoint does not match model")
        outcome = row.get("outcome_observed")
        if not isinstance(outcome, bool):
            raise RiskInputError("validation outcome must be observed boolean")
        sample = row.get("sample")
        if not isinstance(sample, Mapping):
            raise RiskInputError("missing validation sample")
        sample_id = _text(sample.get("sample_id"), "validation sample_id")
        if sample_id in sample_ids:
            raise RiskInputError("duplicate validation sample")
        sample_ids.add(sample_id)
        result = _calculate_absolute_risk(model, sample, condition_id=condition_id, allow_unapproved=True)
        predictions.append((result["absolute_risk"], int(outcome), result["tier"]))

    cases = sum(outcome for _, outcome, _ in predictions)
    controls = len(predictions) - cases
    auc: float | None = None
    if cases and controls:
        ranked = sorted(predictions)
        rank_sum = 0.0
        rank = 1
        while rank <= len(ranked):
            end = rank
            while end < len(ranked) and ranked[end][0] == ranked[rank - 1][0]:
                end += 1
            mean_rank = (rank + end) / 2
            rank_sum += mean_rank * sum(row[1] for row in ranked[rank - 1:end])
            rank = end + 1
        auc = (rank_sum - cases * (cases + 1) / 2) / (cases * controls)

    tiers: dict[str, dict[str, Any]] = {}
    for tier in ("low", "medium", "high"):
        subset = [(point, outcome) for point, outcome, group in predictions if group == tier]
        tiers[tier] = {
            "n": len(subset), "events": sum(outcome for _, outcome in subset),
            "mean_predicted": statistics.fmean(point for point, _ in subset) if subset else None,
            "observed_rate": statistics.fmean(outcome for _, outcome in subset) if subset else None,
        }
    return {
        "scope": "descriptive_validation_not_release_approval",
        "condition_id": condition_id, "cohort_id": cohort_metadata["cohort_id"],
        "n": len(predictions), "events": cases,
        "mean_predicted": statistics.fmean(point for point, _, _ in predictions),
        "observed_rate": cases / len(predictions),
        "observed_expected_ratio": cases / math.fsum(point for point, _, _ in predictions),
        "brier_score": statistics.fmean((point - outcome) ** 2 for point, outcome, _ in predictions),
        "auc": auc, "tiers": tiers,
    }
