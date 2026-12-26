"""Disease-risk and genetic-tendency grading from validated model outputs.

This module does not infer risk from variant counts or evidence labels. Model
validation, calibration, sample binding, and genotype QC happen upstream; this
module checks those release assertions and applies pre-registered cutoffs.
"""

from __future__ import annotations

from collections.abc import Mapping
import math
from typing import Any


class GradeInputError(ValueError):
    """The model output cannot support a defensible personal grade."""


def _text(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise GradeInputError(f"missing {name}")
    return value.strip()


def _number(value: Any, name: str, lower: float, upper: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise GradeInputError(f"invalid {name}")
    result = float(value)
    if not math.isfinite(result) or not lower <= result <= upper:
        raise GradeInputError(f"invalid {name}")
    return result


def _validate_release(model: Mapping[str, Any], prediction: Mapping[str, Any]) -> None:
    if model.get("status") != "approved":
        raise GradeInputError("model is not approved")
    for field in (
        "model_id", "model_version", "model_kind", "population_label",
        "validation_reference", "calibration_reference", "threshold_reference",
        "approval_reference", "reviewer_id", "reviewed_at",
    ):
        _text(model.get(field), field)
    target_field = "condition_id" if model.get("semantic") == "disease_risk" else "trait_id"
    _text(model.get(target_field), target_field)
    for field in ("sample_id", "callset_sha256", "report_sha256", "qc_review_reference"):
        _text(prediction.get(field), field)
    if prediction.get("input_qc_pass") is not True:
        raise GradeInputError("genotype input did not pass model QC")
    if prediction.get("identity_binding_verified") is not True:
        raise GradeInputError("sample is not verified against the account")
    if prediction.get("external_validation_pass") is not True:
        raise GradeInputError("external validation is not confirmed")
    if prediction.get("calibration_pass") is not True:
        raise GradeInputError("model calibration is not confirmed")
    if prediction.get("population_applicability_confirmed") is not True:
        raise GradeInputError("model population does not match")


def _grade_interval(
    estimate: float,
    lower: float,
    upper: float,
    low_cutoff: float,
    high_cutoff: float,
) -> str:
    if not lower <= estimate <= upper:
        raise GradeInputError("estimate is outside its uncertainty interval")
    if not 0 < low_cutoff < high_cutoff:
        raise GradeInputError("invalid grade cutoffs")
    if upper <= low_cutoff:
        return "low"
    if lower >= high_cutoff:
        return "high"
    if lower > low_cutoff and upper < high_cutoff:
        return "medium"
    raise GradeInputError("uncertainty interval crosses a grade boundary")


def grade_disease_risk(
    model: Mapping[str, Any], prediction: Mapping[str, Any],
) -> dict[str, Any]:
    """Grade a calibrated probability of a specified disease outcome by horizon.

    The supplied interval must include model and calibration uncertainty from
    validation. The low/high cutoffs are specific to the disease, population,
    and horizon and must be registered before evaluation of target samples.
    """
    _validate_release(model, prediction)
    if model.get("semantic") != "disease_risk":
        raise GradeInputError("model is not registered as disease risk")
    if model.get("measure") != "absolute_probability":
        raise GradeInputError("disease-risk model must produce absolute probability")
    for field in ("outcome", "horizon"):
        _text(model.get(field), field)
        if prediction.get(field) != model[field]:
            raise GradeInputError(f"prediction {field} does not match model")
    if prediction.get("condition_id") != model["condition_id"]:
        raise GradeInputError("prediction condition does not match model")
    if prediction.get("population_label") != model["population_label"]:
        raise GradeInputError("prediction population does not match model")

    policy = model.get("threshold_policy")
    if not isinstance(policy, Mapping) or policy.get("basis") != "disease_specific_absolute_risk":
        raise GradeInputError("missing disease-specific absolute-risk threshold policy")
    if policy.get("condition_id") != model["condition_id"] or policy.get("outcome") != model["outcome"] or policy.get("horizon") != model["horizon"] or policy.get("population_label") != model["population_label"]:
        raise GradeInputError("risk thresholds do not match model endpoint")
    if not _text(policy.get("clinical_basis_reference"), "clinical_basis_reference"):
        raise GradeInputError("missing clinical basis for risk thresholds")

    point = _number(prediction.get("estimate"), "absolute risk", 0, 1)
    lower = _number(prediction.get("interval_lower"), "risk interval lower", 0, 1)
    upper = _number(prediction.get("interval_upper"), "risk interval upper", 0, 1)
    low = _number(policy.get("low_upper_bound"), "low risk boundary", 0, 1)
    high = _number(policy.get("high_lower_bound"), "high risk boundary", 0, 1)
    tier = _grade_interval(point, lower, upper, low, high)
    return {
        "semantic": "disease_risk",
        "grade": tier,
        "estimate": point,
        "interval": [lower, upper],
        "outcome": model["outcome"],
        "horizon": model["horizon"],
        "population_label": model["population_label"],
        "reason": (
            f"{model['horizon']}内该疾病的估计风险为 {point:.1%}；"
            f"经验证的不确定范围为 {lower:.1%}–{upper:.1%}。"
        ),
        "model_id": model["model_id"],
        "model_version": model["model_version"],
        "sample_id": prediction["sample_id"],
        "callset_sha256": prediction["callset_sha256"],
        "report_sha256": prediction["report_sha256"],
    }


def grade_genetic_tendency(
    model: Mapping[str, Any], prediction: Mapping[str, Any],
) -> dict[str, Any]:
    """Grade a validated trait score relative to an ancestry-matched reference.

    This produces a relative tendency grade, never a disease probability.
    Percentile boundaries are trait/model-specific and pre-registered from
    the reference distribution; they are not fitted to the three target users.
    """
    _validate_release(model, prediction)
    if model.get("semantic") != "genetic_tendency":
        raise GradeInputError("model is not registered as genetic tendency")
    if prediction.get("trait_id") != model["trait_id"]:
        raise GradeInputError("prediction trait does not match model")
    if model.get("measure") != "reference_percentile":
        raise GradeInputError("tendency model must produce reference percentile")
    reference = _text(model.get("reference_distribution_id"), "reference_distribution_id")
    ancestry = _text(model.get("ancestry_label"), "ancestry_label")
    if prediction.get("reference_distribution_id") != reference:
        raise GradeInputError("tendency reference distribution mismatch")
    if prediction.get("ancestry_label") != ancestry:
        raise GradeInputError("tendency reference ancestry mismatch")
    policy = model.get("threshold_policy")
    if not isinstance(policy, Mapping) or policy.get("basis") != "registered_reference_percentiles":
        raise GradeInputError("missing registered tendency percentile cutoffs")
    if policy.get("reference_distribution_id") != reference:
        raise GradeInputError("tendency cutoffs use a different reference distribution")
    low = _number(policy.get("low_upper_percentile"), "low percentile boundary", 0, 100)
    high = _number(policy.get("high_lower_percentile"), "high percentile boundary", 0, 100)
    if (low, high) != (25.0, 75.0):
        raise GradeInputError("genetic tendency grades must use reference quartiles")
    point = _number(prediction.get("percentile"), "tendency percentile", 0, 100)
    lower = _number(prediction.get("percentile_interval_lower"), "percentile interval lower", 0, 100)
    upper = _number(prediction.get("percentile_interval_upper"), "percentile interval upper", 0, 100)
    tier = _grade_interval(point, lower, upper, low, high)
    return {
        "semantic": "genetic_tendency",
        "grade": tier,
        "trait_id": model["trait_id"],
        "percentile": point,
        "interval": [lower, upper],
        "reference_distribution_id": reference,
        "ancestry_label": ancestry,
        "reason": f"相对匹配参照人群，该性状的遗传倾向位于第 {point:.0f} 百分位。",
        "model_id": model["model_id"],
        "model_version": model["model_version"],
        "sample_id": prediction["sample_id"],
        "callset_sha256": prediction["callset_sha256"],
        "report_sha256": prediction["report_sha256"],
    }
