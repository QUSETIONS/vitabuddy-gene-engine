from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))

from competing_risk_research import (  # noqa: E402
    ResearchRiskInputError, baseline_from_marginal_hazard, calculate_competing_risk,
)


class CompetingRiskResearchTests(unittest.TestCase):
    @staticmethod
    def band(start, end, disease=0.02, death=0.01):
        return {
            "start_age": start, "end_age": end,
            "baseline_disease_hazard_per_year": disease,
            "other_cause_death_hazard_per_year": death,
        }

    def test_single_band_matches_closed_form_and_probabilities_sum_to_one(self):
        result = calculate_competing_risk(
            age_years=45, horizon_years=10, log_relative_hazard=0,
            hazard_bands=[self.band(40, 60)],
        )
        event = -math.expm1(-0.03 * 10)
        self.assertAlmostEqual(result["disease_probability"], event * 2 / 3)
        self.assertAlmostEqual(result["other_cause_death_probability"], event / 3)
        self.assertAlmostEqual(result["event_free_probability"], math.exp(-0.3))
        self.assertAlmostEqual(sum(result[key] for key in (
            "disease_probability", "other_cause_death_probability", "event_free_probability",
        )), 1)
        self.assertNotIn("tier", result)
        self.assertEqual(result["scope"], "research_arithmetic_only_not_a_report_grade")

    def test_age_bands_and_competing_death_change_the_probability(self):
        bands = [self.band(40, 50, disease=0.01), self.band(50, 60, disease=0.03)]
        result = calculate_competing_risk(
            age_years=45, horizon_years=10, log_relative_hazard=math.log(2), hazard_bands=bands,
        )
        first_event_free = math.exp(-0.03 * 5)
        expected = (-math.expm1(-0.03 * 5)) * 0.02 / 0.03
        expected += first_event_free * (-math.expm1(-0.07 * 5)) * 0.06 / 0.07
        self.assertAlmostEqual(result["disease_probability"], expected)
        without_death = calculate_competing_risk(
            age_years=45, horizon_years=10, log_relative_hazard=math.log(2),
            hazard_bands=[self.band(40, 50, 0.01, 0), self.band(50, 60, 0.03, 0)],
        )
        self.assertLess(result["disease_probability"], without_death["disease_probability"])

    def test_population_baseline_requires_at_risk_mean_not_case_control_fraction(self):
        self.assertAlmostEqual(baseline_from_marginal_hazard(0.003, 1.5), 0.002)
        with self.assertRaises(ResearchRiskInputError):
            baseline_from_marginal_hazard(0.003, 0)

    def test_rejects_gaps_overlaps_bad_hazards_and_invalid_range(self):
        cases = [
            [self.band(40, 49), self.band(50, 60)],
            [self.band(40, 51), self.band(50, 60)],
            [self.band(40, 50)],
            [self.band(40, 60, -0.01)],
            [self.band(40, 60, death=float("nan"))],
        ]
        for bands in cases:
            with self.subTest(bands=bands), self.assertRaises(ResearchRiskInputError):
                calculate_competing_risk(
                    age_years=45, horizon_years=10, log_relative_hazard=0, hazard_bands=bands,
                )
        with self.assertRaises(ResearchRiskInputError):
            calculate_competing_risk(
                age_years=45, horizon_years=10, log_relative_hazard=float("inf"),
                hazard_bands=[self.band(40, 60)],
            )
        with self.assertRaises(ResearchRiskInputError):
            calculate_competing_risk(
                age_years=119, horizon_years=10, log_relative_hazard=0,
                hazard_bands=[self.band(110, 120)],
            )


if __name__ == "__main__":
    unittest.main()
