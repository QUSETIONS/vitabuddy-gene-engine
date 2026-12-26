"""Versioned display thresholds; not clinically calibrated disease risk.

Only a 0..100 algebraic genetic index is eligible. Candidate counts, missing
scores, probabilities and population percentiles are different quantities.
"""
from decimal import Decimal, localcontext

DEFAULT_POLICY = "algebraic_index_50_70_display_v2"
LEGACY_POLICY = "equal_thirds_of_independent_locus_algebraic_interval_v1"
DISPLAY_LABELS = {"low": "低风险", "medium": "中风险", "high": "高风险"}


def band_ratio(numerator, width, policy=DEFAULT_POLICY):
    """Use exact cross multiplication rather than a rounded display index."""
    if (not numerator.is_finite() or not width.is_finite()
            or width <= 0 or not 0 <= numerator <= width):
        raise ValueError("finite_positive_interval_and_in_range_score_required")
    with localcontext() as ctx:
        ctx.prec = 400 + max(len(numerator.as_tuple().digits), len(width.as_tuple().digits))
        if policy == DEFAULT_POLICY:
            return "low" if 2 * numerator < width else "medium" if 10 * numerator < 7 * width else "high"
        if policy == LEGACY_POLICY:
            return "low" if 3 * numerator < width else "medium" if 3 * numerator < 2 * width else "high"
    raise ValueError("unknown_score_band_policy")


def band_index(value, policy=DEFAULT_POLICY):
    """Classify the saved full-precision index, never a formatted value."""
    if value is None or isinstance(value, bool) or not isinstance(value, (int, float, str, Decimal)):
        raise ValueError("numeric_algebraic_index_required")
    try:
        index = Decimal(str(value))
    except Exception as exc:
        raise ValueError("numeric_algebraic_index_required") from exc
    return band_ratio(index, Decimal(100), policy)


def display_fields(band):
    if band not in DISPLAY_LABELS:
        raise ValueError("valid_band_required")
    return {"band_policy": DEFAULT_POLICY, "configured_risk_band": band,
            "configured_risk_label": DISPLAY_LABELS[band],
            "risk_label_basis": "user_configured_algebraic_index_not_clinically_calibrated",
            "clinical_thresholds_validated": False}


def policy_metadata():
    return {"policy_id": DEFAULT_POLICY, "score_kind": "algebraic_genetic_index_0_100",
            "low": "0 <= score < 50", "medium": "50 <= score < 70",
            "high": "70 <= score <= 100", "round_before_classification": False,
            "clinical_thresholds_validated": False,
            "meaning": "用户指定的展示分档，不是患病概率或经过临床验证的风险阈值。"}
