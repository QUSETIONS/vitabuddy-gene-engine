"""Research-only age-specific absolute-risk arithmetic; never assigns a report tier.

Given a reviewed relative-hazard estimate and a *calibrated baseline* cause-
specific hazard table, integrate disease onset in the presence of death from
other causes. This does not fit a PRS, estimate a population baseline, validate
calibration, or establish screening thresholds.

Reference: Pal Choudhury et al., iCARE, https://doi.org/10.1371/journal.pone.0228198
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import math
from typing import Any


class ResearchRiskInputError(ValueError):
    """Incomplete or inconsistent inputs cannot be used for this calculation."""


def _number(value: Any, name: str, *, minimum: float, maximum: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ResearchRiskInputError(f"invalid {name}")
    result = float(value)
    if not math.isfinite(result) or not minimum <= result <= maximum:
        raise ResearchRiskInputError(f"invalid {name}")
    return result


def calculate_competing_risk(
    *, age_years: float, horizon_years: float, log_relative_hazard: float,
    hazard_bands: Sequence[Mapping[str, Any]],
) -> dict[str, float | str]:
    """Return cumulative disease incidence conditional on being event-free now.

    Every band is [start_age, end_age), with per-year *instantaneous* hazards
    assumed constant within the band. The table must cover the full prediction
    interval without a gap. ``log_relative_hazard`` must come from a separately
    validated model for the same endpoint and population; no PRS score may be
    passed here as if it were a log-hazard ratio.
    """
    age = _number(age_years, "age_years", minimum=0, maximum=120)
    horizon = _number(horizon_years, "horizon_years", minimum=1e-9, maximum=100)
    end = age + horizon
    if end > 120:
        raise ResearchRiskInputError("prediction interval exceeds age 120")
    log_rr = _number(log_relative_hazard, "log_relative_hazard", minimum=-20, maximum=20)
    if not isinstance(hazard_bands, Sequence) or isinstance(hazard_bands, (str, bytes)) or not hazard_bands:
        raise ResearchRiskInputError("missing hazard bands")
    relative_hazard = math.exp(log_rr)
    remaining_event_free = 1.0
    disease_probability = 0.0
    other_death_probability = 0.0
    covered_until = age
    previous_end = -1.0
    for band in hazard_bands:
        if not isinstance(band, Mapping):
            raise ResearchRiskInputError("invalid hazard band")
        start_age = _number(band.get("start_age"), "start_age", minimum=0, maximum=120)
        end_age = _number(band.get("end_age"), "end_age", minimum=0, maximum=120)
        disease_hazard = _number(
            band.get("baseline_disease_hazard_per_year"), "baseline_disease_hazard_per_year",
            minimum=0, maximum=100,
        ) * relative_hazard
        death_hazard = _number(
            band.get("other_cause_death_hazard_per_year"), "other_cause_death_hazard_per_year",
            minimum=0, maximum=100,
        )
        if end_age <= start_age or start_age < previous_end - 1e-10:
            raise ResearchRiskInputError("overlapping, unsorted, or empty hazard bands")
        previous_end = end_age
        if end_age <= age or start_age >= end:
            continue
        interval_start = max(start_age, age)
        interval_end = min(end_age, end)
        if abs(interval_start - covered_until) > 1e-10:
            raise ResearchRiskInputError("hazard table has a gap in the prediction interval")
        years = interval_end - interval_start
        total_hazard = disease_hazard + death_hazard
        if total_hazard:
            event_probability = -math.expm1(-total_hazard * years)
            disease_probability += remaining_event_free * event_probability * disease_hazard / total_hazard
            other_death_probability += remaining_event_free * event_probability * death_hazard / total_hazard
            remaining_event_free *= math.exp(-total_hazard * years)
        covered_until = interval_end
    if abs(covered_until - end) > 1e-10:
        raise ResearchRiskInputError("hazard table does not cover the full prediction interval")
    return {
        "scope": "research_arithmetic_only_not_a_report_grade",
        "disease_probability": disease_probability,
        "other_cause_death_probability": other_death_probability,
        "event_free_probability": remaining_event_free,
        "age_years": age,
        "horizon_years": horizon,
    }


def baseline_from_marginal_hazard(
    marginal_disease_hazard_per_year: float, mean_relative_hazard_among_at_risk: float,
) -> float:
    """iCARE identity at a given age: marginal hazard = baseline × mean RR.

    The mean must be measured in a representative, disease-free, at-risk
    population for that age and exact RR model. A case-control sample's mean,
    or a generic population mean without survival conditioning, is invalid.
    """
    marginal = _number(
        marginal_disease_hazard_per_year, "marginal_disease_hazard_per_year", minimum=0, maximum=100,
    )
    mean_rr = _number(
        mean_relative_hazard_among_at_risk, "mean_relative_hazard_among_at_risk",
        minimum=1e-12, maximum=1e12,
    )
    return marginal / mean_rr
