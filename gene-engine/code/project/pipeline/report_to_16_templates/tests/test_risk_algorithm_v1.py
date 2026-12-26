from __future__ import annotations

import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))

from risk_algorithm_v1 import (  # noqa: E402
    RiskAlgorithmInputError, estimate_research_absolute_risk,
)


class LayeredRiskAlgorithmTests(unittest.TestCase):
    @staticmethod
    def model(**changes):
        model = {
            "status": "research_only", "condition_id": "synthetic_lung_disease",
            "target_measure": "absolute_cumulative_incidence",
            "model_id": "SYNTHETIC-LAYERED", "model_version": "1",
            "population_label": "synthetic_population", "genome_build": "GRCh38",
            "baseline_calibration_reference": "synthetic-calibrated-baseline",
            "risk_factor_distribution_reference": "synthetic-representative-risk-factor-sample",
            "genetic_effect_reference": "synthetic-log-HR-effects",
            "lifestyle_effect_reference": "synthetic-smoking-effects",
            "eligibility": {"sexes": ["female", "male"], "required_anatomy": [],
                            "age_min": 40, "age_max": 60},
            "genotype_qc": {"min_gq": 20, "min_depth": 10},
            "loci": [{"variant_id": "1:100:A:G", "reference_allele": "A",
                      "alternate_allele": "G", "effect_allele": "G",
                      "log_relative_hazard_weight": 0.3}],
            "genetic_weight_scale": "validated_log_relative_hazard_per_effect_allele",
            "lifestyle_factors": [{"name": "smoking_pack_years", "unit": "pack_years",
                                   "min": 0, "max": 80, "center": 0,
                                   "log_relative_hazard_coefficient": 0.02}],
            "age_specific_hazard_bands": [
                {"start_age": 40, "end_age": 50,
                 "baseline_disease_hazard_per_year": 0.01,
                 "other_cause_death_hazard_per_year": 0.002},
                {"start_age": 50, "end_age": 60,
                 "baseline_disease_hazard_per_year": 0.02,
                 "other_cause_death_hazard_per_year": 0.005},
            ],
        }
        model.update(changes)
        return model

    @staticmethod
    def profile(**changes):
        profile = {"age_years": 45, "sex_at_birth": "female",
                   "population_label": "synthetic_population", "anatomy_status": {},
                   "lifestyle_factors": {"smoking_pack_years": {
                       "model_value": 0, "unit": "pack_years"}}}
        profile.update(changes)
        return profile

    @staticmethod
    def sample(dosage=0, **changes):
        sample = {"sample_id": "SYNTHETIC-1", "genome_build": "GRCh38",
                  "calls": [{"variant_id": "1:100:A:G", "reference_allele": "A",
                             "alternate_allele": "G",
                             "genotype_alleles": ["G"] * dosage + ["A"] * (2 - dosage),
                             "filter": "PASS", "gq": 40, "depth": 30, "qc_pass": True}]}
        sample.update(changes)
        return sample

    def assess(self, *, dosage=0, smoking_pack_years=0, **kwargs):
        profile = self.profile(lifestyle_factors={"smoking_pack_years": {
            "model_value": smoking_pack_years, "unit": "pack_years"}})
        return estimate_research_absolute_risk(
            kwargs.get("model", self.model()), self.sample(dosage), profile,
            condition_id="synthetic_lung_disease", horizon_years=10,
        )

    def test_sum_dosage_times_weight_and_layered_combination(self):
        baseline = self.assess(dosage=0, smoking_pack_years=0)
        genetically_elevated = self.assess(dosage=2, smoking_pack_years=0)
        lifestyle_elevated = self.assess(dosage=0, smoking_pack_years=20)
        self.assertAlmostEqual(genetically_elevated["genetic_layer"]["raw_weighted_score"], 0.6)
        self.assertAlmostEqual(genetically_elevated["genetic_layer"]["log_relative_hazard"], 0.6)
        self.assertAlmostEqual(lifestyle_elevated["lifestyle_layer"]["log_relative_hazard_contributions"]["smoking_pack_years"], 0.4)
        self.assertLess(baseline["absolute_risk_estimate"], lifestyle_elevated["absolute_risk_estimate"])
        self.assertLess(lifestyle_elevated["absolute_risk_estimate"], genetically_elevated["absolute_risk_estimate"])
        self.assertIsNone(baseline["grade"])
        self.assertEqual(baseline["scope"], "research_only_not_validated_not_for_user_tiering")

    def test_sex_or_anatomy_mismatch_is_not_applicable_not_low(self):
        uterus_model = self.model(eligibility={"sexes": ["female"], "required_anatomy": ["uterus"],
                                               "age_min": 40, "age_max": 60})
        male = self.profile(sex_at_birth="male", anatomy_status={"uterus": "absent"})
        with self.assertRaises(RiskAlgorithmInputError) as caught:
            estimate_research_absolute_risk(uterus_model, self.sample(), male,
                                            condition_id="synthetic_lung_disease", horizon_years=10)
        self.assertEqual(caught.exception.status, "not_applicable")

        organ_model = self.model(eligibility={"required_anatomy": ["uterus"],
                                               "age_min": 40, "age_max": 60})
        person_with_uterus = self.profile(sex_at_birth="male", anatomy_status={"uterus": "present"})
        organ_result = estimate_research_absolute_risk(
            organ_model, self.sample(), person_with_uterus,
            condition_id="synthetic_lung_disease", horizon_years=10,
        )
        self.assertEqual(organ_result["applicability_layer"]["status"], "passed")

    def test_age_range_is_a_model_scope_check_while_age_bands_drive_risk(self):
        older = self.profile(age_years=50)
        older_result = estimate_research_absolute_risk(
            self.model(), self.sample(), older,
            condition_id="synthetic_lung_disease", horizon_years=10,
        )
        younger_result = self.assess()
        self.assertGreater(older_result["absolute_risk_estimate"], younger_result["absolute_risk_estimate"])
        outside = self.profile(age_years=55)
        with self.assertRaises(RiskAlgorithmInputError) as caught:
            estimate_research_absolute_risk(self.model(), self.sample(), outside,
                                            condition_id="synthetic_lung_disease", horizon_years=10)
        self.assertEqual(caught.exception.status, "out_of_model_scope")

    def test_missing_profile_or_genotype_quality_never_defaults_to_low_or_reference(self):
        incomplete = self.profile(lifestyle_factors={})
        with self.assertRaises(RiskAlgorithmInputError) as caught:
            estimate_research_absolute_risk(self.model(), self.sample(), incomplete,
                                            condition_id="synthetic_lung_disease", horizon_years=10)
        self.assertEqual(caught.exception.status, "needs_profile_data")

        bad_sample = self.sample(calls=[{**self.sample()["calls"][0], "filter": "."}])
        with self.assertRaises(RiskAlgorithmInputError):
            estimate_research_absolute_risk(self.model(), bad_sample, self.profile(),
                                            condition_id="synthetic_lung_disease", horizon_years=10)

    def test_non_log_hazard_weight_or_unapproved_model_is_rejected(self):
        bad_model = self.model(genetic_weight_scale="unvalidated_raw_beta")
        with self.assertRaises(RiskAlgorithmInputError):
            self.assess(model=bad_model)
        unapproved = self.model(status="approved")
        with self.assertRaises(RiskAlgorithmInputError):
            self.assess(model=unapproved)


if __name__ == "__main__":
    unittest.main()
