"""Current-disease-status probability from a strictly admitted published PGS.

This path is separate from future-incidence and relative-tendency scoring.
It deliberately fails closed: the caller must provide an approved model whose
PGS effect, point-prevalence baseline, calibration reference, applicability,
and release review all target the same current-diagnosis definition.

The module is an engine, not a model. It contains no VitaBuddy disease weights,
prevalence values, or tier thresholds. The current registry has no model that
meets these requirements, so it cannot currently produce a user grade.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from datetime import date
import math
from typing import Any


class CurrentStatusInputError(ValueError):
    """A missing, incompatible, or unapproved input cannot be rated."""

    def __init__(self, message: str, *, status: str = "not_rated") -> None:
        super().__init__(message)
        self.status = status


def _text(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise CurrentStatusInputError(f"missing {name}")
    return value.strip()


def _number(value: Any, name: str, low: float, high: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise CurrentStatusInputError(f"invalid {name}")
    result = float(value)
    if not math.isfinite(result) or not low <= result <= high:
        raise CurrentStatusInputError(f"invalid {name}")
    return result


def _integer(value: Any, name: str, low: int, high: int) -> int:
    result = _number(value, name, low, high)
    if not result.is_integer():
        raise CurrentStatusInputError(f"invalid {name}")
    return int(result)


def _sha256(value: Any, name: str) -> str:
    digest = _text(value, name)
    if len(digest) != 64 or any(char not in "0123456789abcdefABCDEF" for char in digest):
        raise CurrentStatusInputError(f"invalid {name}")
    return digest.lower()


def _iso_date(value: Any, name: str) -> date:
    if not isinstance(value, str):
        raise CurrentStatusInputError(f"missing {name}", status="needs_profile_data")
    try:
        return date.fromisoformat(value[:10])
    except ValueError as exc:
        raise CurrentStatusInputError(f"invalid {name}", status="needs_profile_data") from exc


def _logistic(value: float) -> float:
    # Stable for the bounded linear predictors admitted below.
    if value >= 0:
        tail = math.exp(-value)
        return 1.0 / (1.0 + tail)
    head = math.exp(value)
    return head / (1.0 + head)


def _calibrate_intercept(target_prevalence: float, reference_predictors: Sequence[float]) -> float:
    """Find alpha so mean(sigmoid(alpha + reference eta)) matches prevalence."""
    if not reference_predictors:
        raise CurrentStatusInputError("missing matched calibration reference distribution")
    if any(not math.isfinite(value) or not -50 <= value <= 50 for value in reference_predictors):
        raise CurrentStatusInputError("invalid calibration reference predictor")

    lower, upper = -50.0, 50.0
    for _ in range(120):
        midpoint = (lower + upper) / 2.0
        mean_probability = math.fsum(
            _logistic(midpoint + predictor) for predictor in reference_predictors
        ) / len(reference_predictors)
        if mean_probability < target_prevalence:
            lower = midpoint
        else:
            upper = midpoint
    return (lower + upper) / 2.0


def _check_release(model: Mapping[str, Any], condition_id: str) -> None:
    if model.get("status") != "approved":
        raise CurrentStatusInputError(
            "no approved current-status model is registered", status="model_not_approved"
        )
    for field in (
        "model_id", "model_version", "case_definition_id", "population_label",
        "region", "genome_build", "validation_reference", "calibration_reference",
        "joint_effects_reference", "threshold_reference", "approval_reference",
        "reviewer_id", "reviewed_at",
    ):
        _text(model.get(field), field)
    if model.get("condition_id") != condition_id:
        raise CurrentStatusInputError("model condition does not match the requested disease")
    if model.get("target_outcome") != "current_diagnosis":
        raise CurrentStatusInputError(
            "model outcome is not current diagnosis", status="wrong_prediction_target"
        )
    if model.get("measure") != "current_diagnosis_probability":
        raise CurrentStatusInputError("model measure is not current-status probability")
    validation = model.get("validation")
    if not isinstance(validation, Mapping):
        raise CurrentStatusInputError("missing model validation record")
    if validation.get("reference") != model.get("validation_reference"):
        raise CurrentStatusInputError("validation reference does not match model release metadata")
    for field in (
        "external_validation_pass", "calibration_pass", "population_applicability_confirmed",
        "joint_effects_compatible",
    ):
        if validation.get(field) is not True:
            raise CurrentStatusInputError(f"model validation gate failed: {field}")
    if validation.get("joint_effects_reference") != model.get("joint_effects_reference"):
        raise CurrentStatusInputError("joint effect references are incompatible")


def _check_applicability(
    model: Mapping[str, Any], profile: Mapping[str, Any], assessment_day: date,
) -> dict[str, Any]:
    eligibility = model.get("eligibility")
    if not isinstance(eligibility, Mapping):
        raise CurrentStatusInputError("missing disease applicability definition")
    applicability_key = _text(eligibility.get("applicability_key"), "model applicability key")

    age = _number(profile.get("age_years"), "age_years", 0, 120)
    age_min = _number(eligibility.get("age_min"), "model age_min", 0, 120)
    age_max = _number(eligibility.get("age_max"), "model age_max", 0, 120)
    if age_min >= age_max or not age_min <= age < age_max:
        raise CurrentStatusInputError("age is outside the validated model scope", status="out_of_model_scope")

    for field in ("population_label", "region", "ancestry_label"):
        expected = model.get(field)
        observed = profile.get(field)
        if not isinstance(expected, str) or not expected.strip():
            raise CurrentStatusInputError(f"missing model {field}")
        if not isinstance(observed, str) or not observed.strip():
            raise CurrentStatusInputError(f"missing profile {field}", status="needs_profile_data")
        if observed.strip() != expected.strip():
            raise CurrentStatusInputError(f"{field} is outside the model scope", status="out_of_model_scope")

    allowed_sexes = eligibility.get("sexes")
    if allowed_sexes is not None:
        sex = profile.get("sex_at_birth")
        if not isinstance(sex, str) or not sex.strip():
            raise CurrentStatusInputError("missing sex applicability data", status="needs_profile_data")
        if not isinstance(allowed_sexes, list) or sex not in allowed_sexes:
            raise CurrentStatusInputError("sex is outside the model scope", status="not_applicable")

    required_anatomy = eligibility.get("required_anatomy", [])
    anatomy = profile.get("anatomy_status")
    if not isinstance(required_anatomy, list) or not isinstance(anatomy, Mapping):
        raise CurrentStatusInputError("missing anatomy applicability data", status="needs_profile_data")
    for organ in required_anatomy:
        state = anatomy.get(organ)
        if state not in ("present", "absent"):
            raise CurrentStatusInputError(
                f"unknown applicability status for {organ}", status="needs_profile_data"
            )
        if state == "absent":
            raise CurrentStatusInputError(f"required organ is absent: {organ}", status="not_applicable")

    baseline = model.get("baseline")
    if not isinstance(baseline, Mapping):
        raise CurrentStatusInputError("missing current-prevalence baseline")
    if baseline.get("measure") != "point_prevalence":
        raise CurrentStatusInputError(
            "current-status estimation requires point prevalence, not incidence or period prevalence",
            status="no_matching_current_prevalence",
        )
    for field in (
        "reference_id", "case_definition_id", "population_label", "region", "applicability_key",
    ):
        _text(baseline.get(field), f"baseline {field}")
    if baseline["case_definition_id"] != model["case_definition_id"]:
        raise CurrentStatusInputError("baseline case definition does not match model")
    if baseline["population_label"] != model["population_label"] or baseline["region"] != model["region"]:
        raise CurrentStatusInputError("baseline population does not match model")
    if baseline["applicability_key"] != applicability_key:
        raise CurrentStatusInputError("baseline sex/anatomy applicability does not match model")
    baseline_age_min = _number(baseline.get("age_min"), "baseline age_min", 0, 120)
    baseline_age_max = _number(baseline.get("age_max"), "baseline age_max", 0, 120)
    if not baseline_age_min <= age < baseline_age_max:
        raise CurrentStatusInputError(
            "no current-prevalence stratum matches the user's age", status="no_matching_current_prevalence"
        )
    baseline_year = _integer(baseline.get("year"), "baseline year", 1900, 2200)
    max_age_years = _number(baseline.get("max_age_years"), "baseline maximum age", 0, 100)
    if baseline_year > assessment_day.year or assessment_day.year - baseline_year > max_age_years:
        raise CurrentStatusInputError(
            "current-prevalence baseline is too old for this model", status="no_matching_current_prevalence"
        )
    return {"status": "passed", "age_years": age, "baseline_reference_id": baseline["reference_id"]}


def _score_pgs(
    model: Mapping[str, Any], sample: Mapping[str, Any],
) -> tuple[float, float, int]:
    pgs = model.get("pgs")
    if not isinstance(pgs, Mapping):
        raise CurrentStatusInputError("missing PGS specification", status="no_current_endpoint_pgs")
    for field in ("pgs_id", "effect_reference", "license_reference", "genome_build", "weight_type"):
        _text(pgs.get(field), f"PGS {field}")
    _sha256(pgs.get("score_file_sha256"), "PGS scoring-file SHA-256")
    if pgs.get("license_status") != "cleared_for_use":
        raise CurrentStatusInputError("PGS license/use terms are not cleared", status="model_not_approved")
    if pgs.get("genome_build") != model.get("genome_build") or sample.get("genome_build") != model.get("genome_build"):
        raise CurrentStatusInputError("genome build mismatch", status="genotype_qc_failed")
    if pgs.get("target_outcome") != "current_diagnosis":
        raise CurrentStatusInputError("PGS does not target current diagnosis", status="no_current_endpoint_pgs")
    if pgs.get("scoring_method") != "additive_diploid":
        raise CurrentStatusInputError("PGS scoring method is unsupported", status="no_current_endpoint_pgs")
    if pgs.get("weight_type") not in {"beta", "log(OR)", "log(HR)"}:
        raise CurrentStatusInputError("PGS weight scale is unknown or unsupported", status="no_current_endpoint_pgs")
    if pgs.get("missing_policy") != "require_all":
        raise CurrentStatusInputError("PGS missing-genotype rule is not supported")

    current_effect = pgs.get("current_status_effect")
    if not isinstance(current_effect, Mapping):
        raise CurrentStatusInputError("missing current-diagnosis PGS effect", status="no_current_endpoint_pgs")
    if current_effect.get("outcome") != "current_diagnosis" or current_effect.get("scale") != "log_or_per_sd":
        raise CurrentStatusInputError("PGS effect does not match current-diagnosis scale", status="no_current_endpoint_pgs")
    _text(current_effect.get("reference"), "current-diagnosis PGS effect reference")
    if current_effect["reference"] != model.get("joint_effects_reference"):
        raise CurrentStatusInputError("PGS effect is not part of the registered compatible effect set")
    beta_pgs = _number(current_effect.get("value"), "current-diagnosis PGS effect", -20, 20)

    distribution = pgs.get("reference_distribution")
    if not isinstance(distribution, Mapping):
        raise CurrentStatusInputError("missing target-population PGS distribution")
    _text(distribution.get("reference_id"), "PGS reference distribution id")
    mean = _number(distribution.get("raw_score_mean"), "PGS reference mean", -1e12, 1e12)
    sd = _number(distribution.get("raw_score_sd"), "PGS reference standard deviation", 1e-15, 1e12)
    validated_z_range = distribution.get("validated_z_range")
    if not isinstance(validated_z_range, list) or len(validated_z_range) != 2:
        raise CurrentStatusInputError("missing validated PGS score range")
    min_z = _number(validated_z_range[0], "minimum validated PGS z-score", -100, 100)
    max_z = _number(validated_z_range[1], "maximum validated PGS z-score", -100, 100)
    if min_z >= max_z:
        raise CurrentStatusInputError("invalid validated PGS score range")

    qc = model.get("genotype_qc")
    loci = pgs.get("loci")
    calls = sample.get("calls")
    if not isinstance(qc, Mapping) or not isinstance(loci, list) or not loci or not isinstance(calls, list):
        raise CurrentStatusInputError("missing genotype QC policy, PGS loci, or sample calls", status="genotype_qc_failed")
    variant_count = _integer(pgs.get("variant_count"), "PGS variant count", 1, 100_000_000)
    if variant_count != len(loci):
        raise CurrentStatusInputError("PGS scoring-file variant count does not match registered loci")
    min_gq = _number(qc.get("min_gq"), "minimum GQ", 0, 999)
    min_depth = _number(qc.get("min_depth"), "minimum depth", 1, 1_000_000)

    call_index: dict[str, Mapping[str, Any]] = {}
    for call in calls:
        if not isinstance(call, Mapping):
            raise CurrentStatusInputError("invalid genotype call", status="genotype_qc_failed")
        variant_id = _text(call.get("variant_id"), "variant id")
        if variant_id in call_index:
            raise CurrentStatusInputError(f"duplicate genotype call: {variant_id}", status="genotype_qc_failed")
        call_index[variant_id] = call

    score_terms: list[float] = []
    seen: set[str] = set()
    for locus in loci:
        if not isinstance(locus, Mapping):
            raise CurrentStatusInputError("invalid PGS locus", status="no_current_endpoint_pgs")
        variant_id = _text(locus.get("variant_id"), "PGS variant id")
        if variant_id in seen:
            raise CurrentStatusInputError(f"duplicate PGS locus: {variant_id}", status="no_current_endpoint_pgs")
        seen.add(variant_id)
        if locus.get("harmonization_status") != "verified":
            raise CurrentStatusInputError(
                f"unverified allele/build harmonization at {variant_id}", status="no_current_endpoint_pgs"
            )
        effect = _text(locus.get("effect_allele"), f"effect allele at {variant_id}").upper()
        other = _text(locus.get("other_allele"), f"other allele at {variant_id}").upper()
        chromosome = _text(locus.get("chromosome"), f"chromosome at {variant_id}").casefold()
        if chromosome.startswith("chr"):
            chromosome = chromosome[3:]
        position = _integer(locus.get("position"), f"position at {variant_id}", 1, 1_000_000_000)
        if chromosome not in {str(value) for value in range(1, 23)}:
            raise CurrentStatusInputError(
                f"unsupported non-autosomal PGS locus: {variant_id}", status="no_current_endpoint_pgs"
            )
        if effect == other:
            raise CurrentStatusInputError(f"invalid PGS alleles at {variant_id}", status="no_current_endpoint_pgs")
        weight = _number(locus.get("effect_weight"), f"weight at {variant_id}", -1e6, 1e6)
        call = call_index.get(variant_id)
        if call is None:
            raise CurrentStatusInputError(f"missing genotype at {variant_id}", status="genotype_qc_failed")
        call_ref = _text(call.get("reference_allele"), f"reference allele at {variant_id}").upper()
        call_alt = _text(call.get("alternate_allele"), f"alternate allele at {variant_id}").upper()
        call_chromosome = _text(call.get("chromosome"), f"call chromosome at {variant_id}").casefold()
        if call_chromosome.startswith("chr"):
            call_chromosome = call_chromosome[3:]
        call_position = _integer(call.get("position"), f"call position at {variant_id}", 1, 1_000_000_000)
        if (call_chromosome != chromosome or call_position != position
                or {call_ref, call_alt} != {effect, other} or call.get("qc_pass") is not True
                or call.get("filter") != "PASS"):
            raise CurrentStatusInputError(f"unqualified or allele-mismatched call at {variant_id}", status="genotype_qc_failed")
        if (_number(call.get("gq"), f"GQ at {variant_id}", 0, 999) < min_gq
                or _number(call.get("depth"), f"depth at {variant_id}", 0, 1_000_000) < min_depth):
            raise CurrentStatusInputError(f"call quality below threshold at {variant_id}", status="genotype_qc_failed")
        genotype = call.get("genotype_alleles")
        if not isinstance(genotype, list) or len(genotype) != 2 or any(
            not isinstance(allele, str) or allele.upper() not in {effect, other} for allele in genotype
        ):
            raise CurrentStatusInputError(f"invalid diploid genotype at {variant_id}", status="genotype_qc_failed")
        dosage = sum(allele.upper() == effect for allele in genotype)
        score_terms.append(dosage * weight)

    if not seen:
        raise CurrentStatusInputError("empty PGS scoring file", status="no_current_endpoint_pgs")
    raw_score = math.fsum(score_terms)
    z_score = (raw_score - mean) / sd
    if not math.isfinite(z_score) or not min_z <= z_score <= max_z:
        raise CurrentStatusInputError("standardized PGS is outside the validated range", status="out_of_model_scope")
    return raw_score, z_score, len(seen)


def _personal_factor_effects(
    model: Mapping[str, Any], profile: Mapping[str, Any], assessment_day: date,
) -> tuple[float, dict[str, float]]:
    specifications = model.get("personal_factors")
    supplied = profile.get("personal_factors")
    if not isinstance(specifications, list) or not isinstance(supplied, Mapping):
        raise CurrentStatusInputError("missing personal-factor definitions or values", status="needs_profile_data")
    contributions: dict[str, float] = {}
    names: set[str] = set()
    for specification in specifications:
        if not isinstance(specification, Mapping):
            raise CurrentStatusInputError("invalid personal-factor specification")
        name = _text(specification.get("name"), "personal-factor name")
        unit = _text(specification.get("unit"), f"unit for {name}")
        if name in names:
            raise CurrentStatusInputError(f"duplicate personal factor: {name}")
        names.add(name)
        entry = supplied.get(name)
        if not isinstance(entry, Mapping) or entry.get("unit") != unit:
            raise CurrentStatusInputError(f"missing or unit-mismatched factor: {name}", status="needs_profile_data")
        source = _text(entry.get("source"), f"source for {name}")
        observed = _iso_date(entry.get("observed_at"), f"observation date for {name}")
        max_age_days = _number(specification.get("max_age_days"), f"maximum age of {name}", 0, 36500)
        age_days = (assessment_day - observed).days
        if age_days < 0 or age_days > max_age_days:
            raise CurrentStatusInputError(f"factor is stale or from the future: {name}", status="needs_profile_data")
        value = _number(entry.get("value"), name, -1e9, 1e9)
        minimum = _number(specification.get("min"), f"minimum for {name}", -1e9, 1e9)
        maximum = _number(specification.get("max"), f"maximum for {name}", -1e9, 1e9)
        center = _number(specification.get("center"), f"reference value for {name}", minimum, maximum)
        coefficient = _number(specification.get("coefficient_log_or_per_unit"), f"effect for {name}", -20, 20)
        if minimum > maximum or not minimum <= value <= maximum:
            raise CurrentStatusInputError(f"factor value outside validated range: {name}", status="out_of_model_scope")
        effect_reference = _text(specification.get("effect_reference"), f"effect reference for {name}")
        if effect_reference != model.get("joint_effects_reference"):
            raise CurrentStatusInputError(f"incompatible published effect for factor: {name}")
        contributions[name] = coefficient * (value - center)
        # Keep the provenance requirement explicit; source is not used as a coefficient.
        _ = source
    if set(supplied) != names:
        raise CurrentStatusInputError("profile factors do not match the registered model", status="needs_profile_data")
    return math.fsum(contributions.values()), contributions


def _grade_from_interval(
    interval: Mapping[str, Any] | None,
    estimate: float,
    model: Mapping[str, Any],
    sample: Mapping[str, Any],
) -> tuple[str | None, str]:
    if interval is None:
        return None, "uncertainty_interval_missing"
    if not isinstance(interval, Mapping):
        raise CurrentStatusInputError("invalid probability uncertainty interval")
    for field in ("method", "reference", "sample_id", "callset_sha256", "report_sha256"):
        _text(interval.get(field), f"uncertainty {field}")
    if (interval["sample_id"] != sample.get("sample_id")
            or interval["callset_sha256"] != sample.get("callset_sha256")
            or interval["report_sha256"] != sample.get("report_sha256")):
        raise CurrentStatusInputError("uncertainty interval is not bound to this sample/report")
    lower = _number(interval.get("lower"), "probability interval lower", 0, 1)
    upper = _number(interval.get("upper"), "probability interval upper", 0, 1)
    if lower > estimate or estimate > upper:
        raise CurrentStatusInputError("estimate is outside its uncertainty interval")

    policy = model.get("threshold_policy")
    if not isinstance(policy, Mapping) or policy.get("basis") != "current_disease_probability":
        raise CurrentStatusInputError("missing current-disease probability threshold policy")
    if policy.get("clinical_basis_reference") != model.get("threshold_reference"):
        raise CurrentStatusInputError("threshold evidence does not match model release metadata")
    if policy.get("condition_id") != model.get("condition_id") or policy.get("population_label") != model.get("population_label"):
        raise CurrentStatusInputError("threshold policy does not match disease/population")
    _text(policy.get("clinical_basis_reference"), "threshold clinical-basis reference")
    if policy.get("registered_before_target_evaluation") is not True:
        raise CurrentStatusInputError("risk thresholds were not registered before target evaluation")
    low = _number(policy.get("low_upper_bound"), "low-risk boundary", 0, 1)
    high = _number(policy.get("high_lower_bound"), "high-risk boundary", 0, 1)
    if not 0 < low < high < 1:
        raise CurrentStatusInputError("invalid current-disease probability cutoffs")
    if upper <= low:
        return "low", "graded"
    if lower >= high:
        return "high", "graded"
    if lower > low and upper < high:
        return "medium", "graded"
    return None, "uncertainty_interval_crosses_grade_boundary"


def estimate_current_disease_probability(
    model: Mapping[str, Any],
    sample: Mapping[str, Any],
    profile: Mapping[str, Any],
    *,
    condition_id: str,
    assessment_date: str,
    probability_interval: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Estimate current-diagnosis probability and grade only with valid bounds.

    This estimates a probability, not a clinical diagnosis. Missing prevalence,
    current-endpoint effects, profile inputs, genotype QC, validation, or release
    approval cause a typed failure; they are never treated as low risk.
    """
    if not isinstance(model, Mapping) or not isinstance(sample, Mapping) or not isinstance(profile, Mapping):
        raise CurrentStatusInputError("model, sample, and profile must be mappings")
    _check_release(model, condition_id)
    day = _iso_date(assessment_date, "assessment_date")

    clinical_evidence = profile.get("current_diagnosis_evidence")
    if isinstance(clinical_evidence, Mapping) and clinical_evidence.get("status") in {
        "confirmed_current_case", "confirmed_current_non_case",
    }:
        if clinical_evidence.get("condition_id") != condition_id:
            raise CurrentStatusInputError("current diagnosis evidence is for a different condition")
        if clinical_evidence.get("case_definition_id") != model["case_definition_id"]:
            raise CurrentStatusInputError("current diagnosis evidence uses a different case definition")
        _text(clinical_evidence.get("source"), "current diagnosis evidence source")
        evidence_date = _iso_date(clinical_evidence.get("documented_at"), "current diagnosis date")
        max_evidence_age = _number(
            model.get("clinical_evidence_max_age_days"), "maximum age of current diagnosis evidence", 0, 36500
        )
        evidence_age = (day - evidence_date).days
        if evidence_age < 0 or evidence_age > max_evidence_age:
            raise CurrentStatusInputError("diagnosis evidence is stale or post-dates assessment", status="needs_current_data")
        current_state = clinical_evidence["status"]
        return {
            "semantic": "current_disease_status",
            "status": "known_current_case" if current_state == "confirmed_current_case" else "known_current_non_case",
            "condition_id": condition_id,
            "case_definition_id": model["case_definition_id"],
            "assessment_date": day.isoformat(),
            "grade": None,
            "probability": None,
            "reason": (
                "当前病例状态已有符合病例定义的诊断证据；遗传分数不覆盖该诊断。"
                if current_state == "confirmed_current_case"
                else "当前检查/判定已按同一病例定义支持非病例；遗传分数不覆盖该判定。"
            ),
        }

    _text(sample.get("sample_id"), "sample sample_id")
    _sha256(sample.get("callset_sha256"), "sample callset SHA-256")
    _sha256(sample.get("report_sha256"), "sample report SHA-256")
    _text(sample.get("qc_review_reference"), "sample qc_review_reference")
    if sample.get("identity_binding_verified") is not True:
        raise CurrentStatusInputError("sample/account identity is not verified", status="sample_identity_unverified")
    if sample.get("input_qc_pass") is not True:
        raise CurrentStatusInputError("genotype input failed sample-level QC", status="genotype_qc_failed")
    applicability = _check_applicability(model, profile, day)
    raw_score, z_score, locus_count = _score_pgs(model, sample)
    factor_log_odds, factor_contributions = _personal_factor_effects(model, profile, day)

    pgs = model["pgs"]
    pgs_effect = pgs["current_status_effect"]
    beta_pgs = float(pgs_effect["value"])
    predictor_without_intercept = beta_pgs * z_score + factor_log_odds
    if not math.isfinite(predictor_without_intercept) or not -50 <= predictor_without_intercept <= 50:
        raise CurrentStatusInputError("combined current-status predictor outside validated numeric range")

    calibration = model.get("calibration")
    if not isinstance(calibration, Mapping):
        raise CurrentStatusInputError("missing matched-population calibration")
    _text(calibration.get("reference_id"), "calibration reference id")
    if calibration.get("reference_id") != model.get("calibration_reference"):
        raise CurrentStatusInputError("calibration reference does not match model release metadata")
    if calibration.get("population_label") != model.get("population_label"):
        raise CurrentStatusInputError("calibration population does not match model")
    if calibration.get("baseline_reference_id") != applicability["baseline_reference_id"]:
        raise CurrentStatusInputError("calibration and prevalence baseline references differ")
    reference_predictors = calibration.get("reference_predictors_without_intercept")
    if calibration.get("pgs_reference_distribution_id") != pgs["reference_distribution"]["reference_id"]:
        raise CurrentStatusInputError("calibration and PGS reference distributions differ")
    if not isinstance(reference_predictors, list) or not reference_predictors:
        raise CurrentStatusInputError("missing joint PGS/factor reference distribution")
    predictors = [
        _number(value, "reference predictor", -50, 50) for value in reference_predictors
    ]

    baseline = model["baseline"]
    prevalence = _number(baseline.get("value"), "point prevalence", 1e-12, 1 - 1e-12)
    intercept = _calibrate_intercept(prevalence, predictors)
    eta = intercept + predictor_without_intercept
    estimate = _logistic(eta)
    grade, grade_status = _grade_from_interval(probability_interval, estimate, model, sample)

    return {
        "semantic": "current_disease_status",
        "status": "estimated_current_probability",
        "condition_id": condition_id,
        "case_definition_id": model["case_definition_id"],
        "assessment_date": day.isoformat(),
        "population_label": model["population_label"],
        "baseline": {
            "measure": baseline["measure"],
            "value": prevalence,
            "reference_id": baseline["reference_id"],
        },
        "genetic_layer": {
            "pgs_id": pgs["pgs_id"],
            "raw_weighted_score": raw_score,
            "standardized_score": z_score,
            "loci_scored": locus_count,
            "score_file_sha256": pgs["score_file_sha256"],
        },
        "personal_factor_log_odds_contributions": factor_contributions,
        "calibration": {
            "intercept": intercept,
            "reference_id": calibration["reference_id"],
        },
        "probability": estimate,
        "probability_interval": (
            [float(probability_interval["lower"]), float(probability_interval["upper"])]
            if probability_interval is not None else None
        ),
        "grade": grade,
        "grade_status": grade_status,
        "applicability": applicability,
        "model_id": model["model_id"],
        "model_version": model["model_version"],
        "sample_id": sample["sample_id"],
        "callset_sha256": sample["callset_sha256"],
        "report_sha256": sample["report_sha256"],
        "scope": "approved_current_diagnosis_model_only",
    }
