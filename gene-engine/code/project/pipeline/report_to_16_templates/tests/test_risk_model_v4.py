from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))

from risk_model_v4 import (  # noqa: E402
    RiskInputError, compute_absolute_risk, summarize_validation_cohort, validate_registry,
)
from relative_genetic_risk_v1 import (  # noqa: E402
    RelativeRiskInputError, compute_relative_genetic_risk,
)
from report_grading_v3 import grade_report_item  # noqa: E402


class RiskModelV4Tests(unittest.TestCase):
    @staticmethod
    def relative_model(**changes):
        model = {
            "status": "approved", "condition_id": "synthetic_disease",
            "model_kind": "validated_relative_genetic_score", "result_type": "relative_genetic_risk",
            "eligibility": {"age_min": 20, "age_max": 70, "sexes": ["female"]},
            "model_id": "synthetic-relative-only", "model_version": "1",
            "outcome": "synthetic disease association", "population_label": "synthetic population",
            "scoring_file_id": "SYNTHETIC-PGS", "scoring_file_reference": "synthetic-score-source",
            "scoring_file_sha256": "a" * 64, "genome_build": "GRCh38",
            "validation_reference": "synthetic-external-validation", "reviewer_id": "synthetic-reviewer",
            "reviewed_at": "2026-09-25", "approval_reference": "synthetic-approval",
            "input_qc_reference": "synthetic-QC-policy", "higher_score_means_higher_risk": True,
            "input_qc_policy": {"min_gq": 20, "min_depth": 10},
            "loci": [{"variant_id": "1:100:A:G", "reference_allele": "A",
                      "alternate_allele": "G", "effect_allele": "G", "weight": 1.0}],
            "reference_distribution": {
                "distribution": "validated_normal", "reference_id": "synthetic-reference",
                "validation_reference": "synthetic-reference-study",
                "distribution_validation_reference": "synthetic-distribution-check",
                "population_label": "synthetic population", "reference_sample_count": 5000,
                "mean": 1.0, "sd": 0.5,
            },
            "tier_cutoffs": {
                "low_max_percentile": 20, "high_min_percentile": 80,
                "validation_reference": "synthetic-cutoff-validation",
                "approval_reference": "synthetic-cutoff-approval",
            },
        }
        model.update(changes)
        return model

    @staticmethod
    def relative_sample(dosage=1, **changes):
        sample = {
            "sample_id": "SYNTHETIC", "report_sha256": "b" * 64,
            "callset_sha256": "c" * 64, "qc_review_reference": "synthetic-QC-review",
            "genome_build": "GRCh38", "profile": {
                "population_label": "synthetic population", "age_years": 45, "sex": "female",
            },
            "calls": [{"variant_id": "1:100:A:G", "reference_allele": "A", "alternate_allele": "G",
                       "genotype_alleles": ["G"] * dosage + ["A"] * (2 - dosage),
                       "filter": "PASS", "gq": 40, "depth": 30, "qc_pass": True}],
        }
        sample.update(changes)
        return sample

    @staticmethod
    def model(**changes):
        model = {
            "status": "approved", "condition_id": "synthetic_disease",
            "model_id": "synthetic-only", "model_version": "1",
            "model_kind": "calibrated_logistic_absolute_risk",
            "weight_semantics": "calibrated_log_odds_coefficient",
            "weight_scale_reference": "synthetic-coefficient-study",
            "outcome": "synthetic disease incidence", "horizon": "10 years",
            "population_label": "synthetic population",
            "validation_reference": "synthetic-validation", "calibration_reference": "synthetic-calibration",
            "baseline_reference": "synthetic-baseline", "threshold_reference": "synthetic-policy",
            "approval_reference": "synthetic-approval", "reviewer_id": "synthetic-reviewer",
            "reviewed_at": "2026-09-25", "genome_build": "GRCh38",
            "input_qc_reference": "synthetic-QC-policy", "input_qc_policy": {"min_gq": 20, "min_depth": 10},
            "eligibility": {"age_min": 20, "age_max": 70, "sexes": ["female"]},
            "intercept": -3.0, "age_coefficient": 0.0, "age_center": 45,
            "covariates": [],
            "baseline_risk": 0.10,
            "threshold_policy": {
                "condition_id": "synthetic_disease", "outcome": "synthetic disease incidence",
                "horizon": "10 years", "population_label": "synthetic population",
                "low_upper_bound": 0.08, "high_lower_bound": 0.20,
            },
            "loci": [{"variant_id": "1:100:A:G", "reference_allele": "A",
                      "alternate_allele": "G", "effect_allele": "G", "log_odds_weight": 1.0}],
        }
        model.update(changes)
        return model

    @staticmethod
    def sample(dosage=1, **changes):
        sample = {
            "sample_id": "SYNTHETIC", "report_sha256": "synthetic-report-digest", "genome_build": "GRCh38",
            "callset_sha256": "synthetic-callset-digest", "qc_review_reference": "synthetic-QC-review",
            "profile": {"population_label": "synthetic population", "age_years": 45,
                        "sex": "female", "covariates": {}},
            "calls": [{"variant_id": "1:100:A:G", "reference_allele": "A", "alternate_allele": "G",
                       "genotype_alleles": ["G"] * dosage + ["A"] * (2 - dosage),
                       "filter": "PASS", "gq": 40, "depth": 30, "qc_pass": True}],
        }
        sample.update(changes)
        return sample

    def test_same_model_three_people_can_have_three_tiers_without_quota(self):
        expected = ((0, "低风险"), (1, "中风险"), (2, "高风险"))
        for dosage, label in expected:
            assessment = compute_absolute_risk(self.model(), self.sample(dosage), condition_id="synthetic_disease")
            result = grade_report_item("健康风险", condition_id="synthetic_disease", risk_assessment=assessment)
            self.assertEqual(result["display_level"], label)
            self.assertEqual(result["risk_assessment"]["calculation"]["locus_count"], 1)
        self.assertLess(
            compute_absolute_risk(self.model(), self.sample(0), condition_id="synthetic_disease")["absolute_risk"],
            compute_absolute_risk(self.model(), self.sample(2), condition_id="synthetic_disease")["absolute_risk"],
        )

    def test_exact_thresholds_follow_condition_policy(self):
        point = compute_absolute_risk(self.model(), self.sample(1), condition_id="synthetic_disease")["absolute_risk"]
        policy = self.model()["threshold_policy"]
        at_low = self.model(threshold_policy={**policy, "low_upper_bound": point, "high_lower_bound": 0.20})
        at_high = self.model(threshold_policy={**policy, "low_upper_bound": 0.08, "high_lower_bound": point})
        self.assertEqual(compute_absolute_risk(at_low, self.sample(1), condition_id="synthetic_disease")["tier"], "medium")
        self.assertEqual(compute_absolute_risk(at_high, self.sample(1), condition_id="synthetic_disease")["tier"], "high")

    def test_missing_or_bad_genotype_cannot_be_assumed_reference(self):
        bad_samples = [
            self.sample(calls=[]),
            self.sample(calls=[{**self.sample()["calls"][0], "qc_pass": False}]),
            self.sample(calls=[{**self.sample()["calls"][0], "alternate_allele": "T"}]),
            self.sample(calls=[{**self.sample()["calls"][0], "filter": "."}]),
            self.sample(calls=[{**self.sample()["calls"][0], "gq": None}]),
            self.sample(calls=[{**self.sample()["calls"][0], "dosage": 2}]),
            self.sample(calls=[*self.sample()["calls"], *self.sample()["calls"]]),
            self.sample(genome_build="GRCh37"),
            self.sample(profile={**self.sample()["profile"], "population_label": "other"}),
            self.sample(profile={**self.sample()["profile"], "age_years": 75}),
            self.sample(profile={**self.sample()["profile"], "sex": "male"}),
            self.sample(callset_sha256=""),
        ]
        for sample in bad_samples:
            with self.subTest(sample=sample), self.assertRaises(RiskInputError):
                compute_absolute_risk(self.model(), sample, condition_id="synthetic_disease")

    def test_unapproved_wrong_disease_and_mismatched_policy_are_rejected(self):
        for model in (
            self.model(status="unvalidated"),
            self.model(condition_id="another_disease"),
            self.model(threshold_policy={**self.model()["threshold_policy"], "horizon": "lifetime"}),
            self.model(validation_reference=""),
            self.model(weight_semantics="NR"),
        ):
            with self.subTest(model=model), self.assertRaises(RiskInputError):
                compute_absolute_risk(model, self.sample(), condition_id="synthetic_disease")

    def test_required_clinical_covariate_changes_risk_and_missing_value_blocks_grade(self):
        model = self.model(covariates=[{
            "name": "synthetic_factor", "unit": "indicator", "min": 0, "max": 1,
            "center": 0, "coefficient": 1.0,
        }])
        with self.assertRaises(RiskInputError):
            compute_absolute_risk(model, self.sample(), condition_id="synthetic_disease")
        base = self.sample(profile={**self.sample()["profile"], "covariates": {
            "synthetic_factor": {"value": 0, "unit": "indicator"},
        }})
        elevated = self.sample(profile={**self.sample()["profile"], "covariates": {
            "synthetic_factor": {"value": 1, "unit": "indicator"},
        }})
        self.assertLess(
            compute_absolute_risk(model, base, condition_id="synthetic_disease")["absolute_risk"],
            compute_absolute_risk(model, elevated, condition_id="synthetic_disease")["absolute_risk"],
        )

    def test_validation_summary_uses_observed_outcomes_not_target_proportions(self):
        cohort = {
            "cohort_id": "synthetic-cohort", "source_reference": "synthetic-source",
            "sampling_design": "unsampled_population_cohort", "condition_id": "synthetic_disease",
            "outcome": "synthetic disease incidence", "horizon": "10 years",
            "population_label": "synthetic population",
        }
        rows = []
        for index, (dosage, outcome) in enumerate(((0, False), (1, False), (2, True))):
            rows.append({
                "sample": {**self.sample(dosage), "sample_id": f"SYNTHETIC-{index}"},
                "outcome_observed": outcome, "follow_up_complete": True,
                "follow_up_horizon": "10 years", "outcome_name": "synthetic disease incidence",
                "competing_event": False,
            })
        summary = summarize_validation_cohort(
            self.model(), rows, condition_id="synthetic_disease", cohort_metadata=cohort,
        )
        self.assertEqual(summary["n"], 3)
        self.assertEqual(summary["events"], 1)
        self.assertEqual(summary["tiers"]["high"]["events"], 1)
        self.assertEqual(summary["auc"], 1.0)
        self.assertEqual(summary["scope"], "descriptive_validation_not_release_approval")
        candidate = self.model(status="unvalidated", approval_reference=None)
        self.assertEqual(summarize_validation_cohort(
            candidate, rows, condition_id="synthetic_disease", cohort_metadata=cohort,
        )["n"], 3)
        with self.assertRaises(RiskInputError):
            compute_absolute_risk(candidate, rows[0]["sample"], condition_id="synthetic_disease")
        with self.assertRaisesRegex(RiskInputError, "unsampled population cohort"):
            summarize_validation_cohort(candidate, rows, condition_id="synthetic_disease",
                cohort_metadata={**cohort, "sampling_design": "case_control"})
        rows[0]["competing_event"] = True
        with self.assertRaisesRegex(RiskInputError, "competing events"):
            summarize_validation_cohort(self.model(), rows, condition_id="synthetic_disease", cohort_metadata=cohort)
        rows[0]["competing_event"] = False
        rows[0]["follow_up_complete"] = False
        with self.assertRaises(RiskInputError):
            summarize_validation_cohort(self.model(), rows, condition_id="synthetic_disease", cohort_metadata=cohort)

    def test_current_inventory_matches_template_and_approves_no_real_model(self):
        template = json.loads((ROOT.parent.parent / "frontend" / "src" / "data" / "gene-report" / "健康风险.json").read_text())
        trait_ids = {trait["trait_id"] for category in template["health_risk"]["categories"] for trait in category["traits"]}
        registry = json.loads((ROOT / "wgs_phase1_pipeline" / "config" / "health_risk_model_registry.json").read_text())
        self.assertEqual(len(trait_ids), 35)
        validate_registry(registry, trait_ids)
        self.assertEqual(registry["absolute_risk_models"], {})
        self.assertEqual(registry["relative_genetic_models"], {})
        self.assertEqual(
            sum(entry["relative_genetic_risk"]["status"] == "catalog_associations_unreviewed"
                for entry in registry["inventory"].values()),
            17,
        )
        self.assertEqual(
            sum(entry["relative_genetic_risk"]["status"] == "no_exact_label_hit_in_limited_screen"
                for entry in registry["inventory"].values()),
            17,
        )
        candidate = registry["inventory"]["breast_cancer"]["relative_genetic_risk"]["candidate"]
        self.assertEqual(candidate["pgs_id"], "PGS002294")
        self.assertEqual(candidate["catalog_weight_type"], "NR")
        self.assertEqual(candidate["use_status"], "research_only_not_for_personal_tiering")
        comparators = registry["inventory"]["breast_cancer"]["relative_genetic_risk"]["research_comparators"]
        self.assertEqual({item["candidate_id"] for item in comparators}, {"CKB_2025_BREAST_PRS4", "PGS000873"})
        self.assertTrue(all(item["use_status"] == "research_only_not_for_personal_tiering" for item in comparators))
        registry["inventory"]["breast_cancer"]["relative_genetic_risk"]["research_comparators"][0]["use_status"] = "approved"
        with self.assertRaisesRegex(RiskInputError, "unsafe use status"):
            validate_registry(registry, trait_ids)
        with self.assertRaises(RiskInputError):
            validate_registry(registry, trait_ids - {"breast_cancer"})

    def test_unreviewed_relative_score_candidate_cannot_enter_executable_catalog(self):
        template = json.loads((ROOT.parent.parent / "frontend" / "src" / "data" / "gene-report" / "健康风险.json").read_text())
        trait_ids = {trait["trait_id"] for category in template["health_risk"]["categories"] for trait in category["traits"]}
        registry = json.loads((ROOT / "wgs_phase1_pipeline" / "config" / "health_risk_model_registry.json").read_text())
        registry["relative_genetic_models"]["breast_cancer"] = {"status": "research_candidate"}
        with self.assertRaisesRegex(RiskInputError, "unapproved relative-genetic model"):
            validate_registry(registry, trait_ids)

    def test_relative_score_uses_percentiles_not_absolute_probability(self):
        model = self.relative_model()
        results = [
            compute_relative_genetic_risk(model, self.relative_sample(dosage), condition_id="synthetic_disease")
            for dosage in (0, 1, 2)
        ]
        self.assertEqual([result["tier"] for result in results], ["low", "medium", "high"])
        self.assertEqual([result["estimate"]["metric"] for result in results], ["prs_percentile"] * 3)
        self.assertTrue(all(result["absolute_risk"] is None for result in results))
        self.assertLess(results[0]["estimate"]["value"], results[1]["estimate"]["value"])
        self.assertLess(results[1]["estimate"]["value"], results[2]["estimate"]["value"])

    def test_relative_score_fails_closed_on_unapproved_or_incompatible_inputs(self):
        invalid_pairs = [
            (self.relative_model(status="research_candidate"), self.relative_sample()),
            (self.relative_model(), self.relative_sample(genome_build="GRCh37")),
            (self.relative_model(), self.relative_sample(profile={"population_label": "other"})),
            (self.relative_model(), self.relative_sample(profile={
                "population_label": "synthetic population", "age_years": 45, "sex": "male",
            })),
            (self.relative_model(), self.relative_sample(profile={
                "population_label": "synthetic population", "age_years": 75, "sex": "female",
            })),
            (self.relative_model(), self.relative_sample(calls=[])),
            (self.relative_model(), self.relative_sample(report_sha256="not-a-digest")),
            (self.relative_model(result_type="absolute_disease_risk"), self.relative_sample()),
        ]
        for model, sample in invalid_pairs:
            with self.subTest(model=model, sample=sample), self.assertRaises(RelativeRiskInputError):
                compute_relative_genetic_risk(model, sample, condition_id="synthetic_disease")

    def test_relative_score_can_use_a_validated_empirical_reference(self):
        model = self.relative_model(reference_distribution={
            "distribution": "validated_empirical", "reference_id": "synthetic-empirical-reference",
            "validation_reference": "synthetic-reference-study",
            "distribution_validation_reference": "synthetic-empirical-CDF-review",
            "population_label": "synthetic population", "reference_sample_count": 5000,
            "interpolation_method": "piecewise_linear_empirical_cdf",
            "quantile_points": [
                {"score": 0, "percentile": 0},
                {"score": 1, "percentile": 50},
                {"score": 2, "percentile": 100},
            ],
        })
        result = compute_relative_genetic_risk(model, self.relative_sample(1), condition_id="synthetic_disease")
        self.assertEqual(result["estimate"]["value"], 50)
        self.assertIsNone(result["z_score"])
        malformed = self.relative_model(reference_distribution={
            "distribution": "validated_empirical", "reference_id": "synthetic-reference",
            "validation_reference": "synthetic-study", "distribution_validation_reference": "synthetic-CDF",
            "population_label": "synthetic population", "reference_sample_count": 5000,
            "interpolation_method": "piecewise_linear_empirical_cdf",
            "quantile_points": [
                {"score": 0, "percentile": 0},
                {"score": 2, "percentile": 80},
                {"score": 1, "percentile": 100},
            ],
        })
        with self.assertRaises(RelativeRiskInputError):
            compute_relative_genetic_risk(malformed, self.relative_sample(1), condition_id="synthetic_disease")


if __name__ == "__main__":
    unittest.main()
