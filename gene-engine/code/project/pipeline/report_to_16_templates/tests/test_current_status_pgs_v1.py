from __future__ import annotations

import copy
import math
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))

from current_status_pgs_v1 import (  # noqa: E402
    CurrentStatusInputError,
    estimate_current_disease_probability,
)


class CurrentStatusPgsV1Tests(unittest.TestCase):
    @staticmethod
    def model(**changes):
        model = {
            "status": "approved",
            "model_id": "SYNTHETIC-CURRENT-1",
            "model_version": "1",
            "condition_id": "synthetic_condition",
            "case_definition_id": "synthetic-active-diagnosis-v1",
            "target_outcome": "current_diagnosis",
            "measure": "current_diagnosis_probability",
            "population_label": "synthetic_population",
            "region": "synthetic_region",
            "ancestry_label": "synthetic_ancestry",
            "genome_build": "GRCh38",
            "validation_reference": "synthetic-external-validation",
            "calibration_reference": "synthetic-calibration",
            "joint_effects_reference": "synthetic-joint-current-status-effects",
            "threshold_reference": "synthetic-clinical-thresholds",
            "approval_reference": "synthetic-approval",
            "reviewer_id": "synthetic-reviewer",
            "reviewed_at": "2026-09-28",
            "validation": {
                "reference": "synthetic-external-validation",
                "external_validation_pass": True,
                "calibration_pass": True,
                "population_applicability_confirmed": True,
                "joint_effects_compatible": True,
                "joint_effects_reference": "synthetic-joint-current-status-effects",
            },
            "eligibility": {
                "age_min": 30,
                "age_max": 70,
                "applicability_key": "synthetic-all-adults",
                "sexes": ["female", "male"],
                "required_anatomy": [],
            },
            "baseline": {
                "measure": "point_prevalence",
                "value": 0.2,
                "reference_id": "synthetic-point-prevalence",
                "case_definition_id": "synthetic-active-diagnosis-v1",
                "population_label": "synthetic_population",
                "region": "synthetic_region",
                "applicability_key": "synthetic-all-adults",
                "age_min": 30,
                "age_max": 70,
                "year": 2025,
                "max_age_years": 3,
            },
            "pgs": {
                "pgs_id": "PGS-SYNTHETIC",
                "score_file_sha256": "a" * 64,
                "effect_reference": "synthetic-pgs-publication",
                "license_reference": "synthetic-pgs-license",
                "license_status": "cleared_for_use",
                "genome_build": "GRCh38",
                "weight_type": "beta",
                "target_outcome": "current_diagnosis",
                "scoring_method": "additive_diploid",
                "missing_policy": "require_all",
                "variant_count": 2,
                "loci": [
                    {"variant_id": "1:100:A:G", "effect_allele": "G", "other_allele": "A",
                     "chromosome": "1", "position": 100, "effect_weight": 0.5,
                     "harmonization_status": "verified"},
                    {"variant_id": "2:200:C:T", "effect_allele": "T", "other_allele": "C",
                     "chromosome": "2", "position": 200, "effect_weight": -0.25,
                     "harmonization_status": "verified"},
                ],
                "reference_distribution": {
                    "reference_id": "synthetic-pgs-reference",
                    "raw_score_mean": -0.1,
                    "raw_score_sd": 0.2,
                    "validated_z_range": [-4, 4],
                },
                "current_status_effect": {
                    "outcome": "current_diagnosis",
                    "scale": "log_or_per_sd",
                    "value": 0.4,
                    "reference": "synthetic-joint-current-status-effects",
                },
            },
            "personal_factors": [
                {"name": "smoking_pack_years", "unit": "pack_years", "min": 0,
                 "max": 80, "center": 0, "max_age_days": 365,
                 "coefficient_log_or_per_unit": 0.01,
                 "effect_reference": "synthetic-joint-current-status-effects"},
            ],
            "genotype_qc": {"min_gq": 20, "min_depth": 10},
            "calibration": {
                "reference_id": "synthetic-calibration",
                "population_label": "synthetic_population",
                "baseline_reference_id": "synthetic-point-prevalence",
                "pgs_reference_distribution_id": "synthetic-pgs-reference",
                "reference_predictors_without_intercept": [-0.2, 0.0, 0.2],
            },
            "threshold_policy": {
                "basis": "current_disease_probability",
                "condition_id": "synthetic_condition",
                "population_label": "synthetic_population",
                "low_upper_bound": 0.15,
                "high_lower_bound": 0.3,
                "clinical_basis_reference": "synthetic-clinical-thresholds",
                "registered_before_target_evaluation": True,
            },
        }
        model.update(changes)
        return model

    @staticmethod
    def sample(**changes):
        sample = {
            "sample_id": "SYNTHETIC-1",
            "callset_sha256": "b" * 64,
            "report_sha256": "c" * 64,
            "qc_review_reference": "synthetic-qc-review",
            "identity_binding_verified": True,
            "input_qc_pass": True,
            "genome_build": "GRCh38",
            "calls": [
                {"variant_id": "1:100:A:G", "chromosome": "1", "position": 100,
                 "reference_allele": "A", "alternate_allele": "G",
                 "genotype_alleles": ["G", "A"], "filter": "PASS", "gq": 40,
                 "depth": 30, "qc_pass": True},
                {"variant_id": "2:200:C:T", "chromosome": "2", "position": 200,
                 "reference_allele": "C", "alternate_allele": "T",
                 "genotype_alleles": ["T", "T"], "filter": "PASS", "gq": 40,
                 "depth": 30, "qc_pass": True},
            ],
        }
        sample.update(changes)
        return sample

    @staticmethod
    def profile(**changes):
        profile = {
            "age_years": 45,
            "population_label": "synthetic_population",
            "region": "synthetic_region",
            "ancestry_label": "synthetic_ancestry",
            "sex_at_birth": "female",
            "anatomy_status": {},
            "personal_factors": {
                "smoking_pack_years": {
                    "value": 10,
                    "unit": "pack_years",
                    "observed_at": "2026-09-01",
                    "source": "synthetic-profile",
                },
            },
        }
        profile.update(changes)
        return profile

    def estimate(self, *, model=None, sample=None, profile=None, interval=None):
        return estimate_current_disease_probability(
            model or self.model(), sample or self.sample(), profile or self.profile(),
            condition_id="synthetic_condition", assessment_date="2026-09-28",
            probability_interval=interval,
        )

    def test_signed_pgs_sum_and_prevalence_calibrated_current_probability(self):
        result = self.estimate()
        # 1*0.5 + 2*(-0.25) = 0, then standardize against mean=-0.1, SD=0.2.
        self.assertAlmostEqual(result["genetic_layer"]["raw_weighted_score"], 0.0)
        self.assertAlmostEqual(result["genetic_layer"]["standardized_score"], 0.5)
        self.assertEqual(result["genetic_layer"]["loci_scored"], 2)
        self.assertAlmostEqual(result["personal_factor_log_odds_contributions"]["smoking_pack_years"], 0.1)
        self.assertGreater(result["probability"], 0.2)
        self.assertIsNone(result["grade"])
        self.assertEqual(result["grade_status"], "uncertainty_interval_missing")

        # The solved intercept makes the average probability in the supplied,
        # jointly matched reference distribution equal its point prevalence.
        alpha = result["calibration"]["intercept"]
        mean_reference_probability = sum(
            1 / (1 + math.exp(-(alpha + eta)))
            for eta in (-0.2, 0.0, 0.2)
        ) / 3
        self.assertAlmostEqual(mean_reference_probability, 0.2, places=10)

    def test_grade_requires_sample_bound_uncertainty_interval(self):
        first = self.estimate()
        p = first["probability"]
        interval = {
            "lower": p - 0.02, "upper": p + 0.02, "method": "synthetic-bootstrap",
            "reference": "synthetic-interval-reference", "sample_id": "SYNTHETIC-1",
            "callset_sha256": "b" * 64, "report_sha256": "c" * 64,
        }
        result = self.estimate(interval=interval)
        self.assertEqual(result["grade"], "medium")
        self.assertEqual(result["grade_status"], "graded")

        crossing = {**interval, "lower": p - 0.1, "upper": 0.31}
        result = self.estimate(interval=crossing)
        self.assertIsNone(result["grade"])
        self.assertEqual(result["grade_status"], "uncertainty_interval_crosses_grade_boundary")

    def test_unapproved_and_future_incidence_models_cannot_be_used(self):
        unapproved = self.model(status="research_only")
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(model=unapproved)
        self.assertEqual(caught.exception.status, "model_not_approved")

        future = self.model(target_outcome="future_incidence")
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(model=future)
        self.assertEqual(caught.exception.status, "wrong_prediction_target")

    def test_only_point_prevalence_matching_the_same_case_definition_is_accepted(self):
        period = self.model(baseline={**self.model()["baseline"], "measure": "period_prevalence"})
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(model=period)
        self.assertEqual(caught.exception.status, "no_matching_current_prevalence")

        mismatched = self.model(baseline={**self.model()["baseline"], "case_definition_id": "other"})
        with self.assertRaises(CurrentStatusInputError):
            self.estimate(model=mismatched)

    def test_sex_anatomy_age_region_and_population_are_applicability_not_low_grade(self):
        uterus_model = self.model(eligibility={
            "age_min": 30, "age_max": 70, "applicability_key": "uterus-present",
            "sexes": None, "required_anatomy": ["uterus"],
        }, baseline={**self.model()["baseline"], "applicability_key": "uterus-present"})
        profile = self.profile(anatomy_status={"uterus": "absent"})
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(model=uterus_model, profile=profile)
        self.assertEqual(caught.exception.status, "not_applicable")

        out_of_scope = self.profile(age_years=75)
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(profile=out_of_scope)
        self.assertEqual(caught.exception.status, "out_of_model_scope")

        unknown_region = self.profile(region="other_region")
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(profile=unknown_region)
        self.assertEqual(caught.exception.status, "out_of_model_scope")

    def test_missing_or_stale_personal_factors_do_not_default_to_zero(self):
        missing = self.profile(personal_factors={})
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(profile=missing)
        self.assertEqual(caught.exception.status, "needs_profile_data")

        stale_factor = {
            "smoking_pack_years": {"value": 0, "unit": "pack_years",
                                   "observed_at": "2024-01-01", "source": "synthetic-profile"}
        }
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(profile=self.profile(personal_factors=stale_factor))
        self.assertEqual(caught.exception.status, "needs_profile_data")

    def test_genotype_qc_build_allele_and_identity_gates(self):
        bad_sample = self.sample(genome_build="GRCh37")
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(sample=bad_sample)
        self.assertEqual(caught.exception.status, "genotype_qc_failed")

        wrong_alleles = copy.deepcopy(self.sample())
        wrong_alleles["calls"][0]["alternate_allele"] = "T"
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(sample=wrong_alleles)
        self.assertEqual(caught.exception.status, "genotype_qc_failed")

        unbound = self.sample(identity_binding_verified=False)
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(sample=unbound)
        self.assertEqual(caught.exception.status, "sample_identity_unverified")

    def test_incompatible_published_effects_and_current_pgs_are_rejected(self):
        factors = copy.deepcopy(self.model()["personal_factors"])
        factors[0]["effect_reference"] = "different-publication"
        with self.assertRaises(CurrentStatusInputError):
            self.estimate(model=self.model(personal_factors=factors))

        pgs = copy.deepcopy(self.model()["pgs"])
        pgs["target_outcome"] = "future_incidence"
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(model=self.model(pgs=pgs))
        self.assertEqual(caught.exception.status, "no_current_endpoint_pgs")

    def test_known_current_case_is_not_overruled_by_genetic_score(self):
        evidence = {
            "status": "confirmed_current_case",
            "condition_id": "synthetic_condition",
            "case_definition_id": "synthetic-active-diagnosis-v1",
            "documented_at": "2026-09-01",
            "source": "synthetic-clinical-record",
        }
        result = self.estimate(
            profile=self.profile(current_diagnosis_evidence=evidence),
            model=self.model(clinical_evidence_max_age_days=365),
        )
        self.assertEqual(result["status"], "known_current_case")
        self.assertIsNone(result["probability"])
        self.assertIsNone(result["grade"])

    def test_known_current_non_case_is_not_regraded_from_genetic_score(self):
        evidence = {
            "status": "confirmed_current_non_case",
            "condition_id": "synthetic_condition",
            "case_definition_id": "synthetic-active-diagnosis-v1",
            "documented_at": "2026-09-01",
            "source": "synthetic-clinical-record",
        }
        result = self.estimate(
            profile=self.profile(current_diagnosis_evidence=evidence),
            model=self.model(clinical_evidence_max_age_days=365),
        )
        self.assertEqual(result["status"], "known_current_non_case")
        self.assertIsNone(result["probability"])
        self.assertIsNone(result["grade"])

    def test_unlicensed_pgs_and_uncalibrated_score_range_are_rejected(self):
        pgs = copy.deepcopy(self.model()["pgs"])
        pgs["license_status"] = "unknown"
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(model=self.model(pgs=pgs))
        self.assertEqual(caught.exception.status, "model_not_approved")

        pgs = copy.deepcopy(self.model()["pgs"])
        pgs["reference_distribution"]["validated_z_range"] = [-0.25, 0.25]
        with self.assertRaises(CurrentStatusInputError) as caught:
            self.estimate(model=self.model(pgs=pgs))
        self.assertEqual(caught.exception.status, "out_of_model_scope")


if __name__ == "__main__":
    unittest.main()
