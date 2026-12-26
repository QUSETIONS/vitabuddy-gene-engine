"""Synthetic engineering tests, not medical calibration or patient validation."""
from __future__ import annotations

import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from build_research_tiering_demo_v1 import demo_jobs
from disease_assessment_v1 import (
    SCHEMA, background_points, evaluate_disease_assessment, genetic_points,
    evaluate_lifestyle, select_background, signal_grade, validate_knowledge,
)
from pgs_reference_distribution_v1 import ReferenceDistributionError, SCOPE, canonical_digest, model_binding
from run_disease_assessment_v1 import SCHEMA as BATCH_SCHEMA, main, run_assessments
from test_disease_research_tiering_v1 import fixture_model


def synthetic_knowledge(model, population):
    return {"schema_version": SCHEMA, "binding": model_binding(model), "scope": SCOPE,
        "allow_user_delivery": False, "endpoint": "current_disease_signal_hint",
        "knowledge_id": "synthetic-context", "version": "1", "input_kind": "synthetic_test",
        "case_definition_id": "synthetic-case", "population_label": population, "region": "synthetic-region",
        "threshold_rationale": "Engineering-only hypotheses; not validated medical cutoffs.",
        "baseline": {"measure": "point_prevalence", "case_definition_id": "synthetic-case",
            "source_id": "synthetic-joint-survey", "reference_population_id": "synthetic-all-adults",
            "reference_prevalence": .01, "stratified_factors": ["age", "sex"],
            "strata": [{"stratum_id": f"synthetic-{sex}-{label}", "sex": sex, "age_range": ages, "prevalence": prevalence}
                       for sex in ("female", "male")
                       for label, ages, prevalence in (("young", [18, 60], .006), ("older", [60, 86], .016))]},
        "lifestyle_factors": [{"factor_id": name, "correlation_group": group,
            "ratio": ratio, "source_id": "synthetic-not-medical-evidence",
            "measure": "adjusted_current_prevalence_ratio", "case_definition_id": "synthetic-case"}
            for name, group, ratio in (("smoking", "tobacco", 2.1), ("heavy_smoking", "tobacco", 1.5),
                                      ("inactivity", "activity", 1.5))]}


def rich_fixture_model(condition="synthetic_condition"):
    model = fixture_model(condition)
    model["loci"] = [{"variant_id": f"1:{10+i}:A:G", "reference_allele": "A", "alternate_allele": "G",
                      "effect_allele": "G" if i % 2 else "A", "weight": weight}
                     for i, weight in enumerate((1., -3., 9., 27., 81.))]
    return model


class AssessmentTests(unittest.TestCase):
    def setUp(self):
        self.model = rich_fixture_model()
        self.jobs, self.reference = demo_jobs(self.model)
        self.knowledge = synthetic_knowledge(self.model, self.reference["population_label"])

    def job(self, index=1, **profile):
        job = copy.deepcopy(self.jobs[index])
        job["profile"].update({"age": 40, "sex": "female", "region": "synthetic-region",
                              "lifestyle": {"smoking": False, "heavy_smoking": False, "inactivity": False}, **profile})
        job["knowledge"] = copy.deepcopy(self.knowledge)
        job["knowledge_sha256"] = canonical_digest(job["knowledge"])
        return job

    def evaluate(self, job):
        return evaluate_disease_assessment(job["model"], job["sample"], job["profile"], job["policy"],
            job["reference"], job["knowledge"], knowledge_sha256=job["knowledge_sha256"])

    def test_complete_callsets_reach_low_medium_high_through_one_entry(self):
        rows = [self.evaluate(self.job(0)), self.evaluate(self.job(1, age=70)), self.evaluate(self.job(2, age=70))]
        self.assertEqual([r["research_tier"] for r in rows], ["low", "medium", "high"])
        for row in rows:
            self.assertEqual(row["status"], "assessed_research_only")
            self.assertIsNone(row["tier"])
            self.assertIsNone(row["absolute_risk"])
            self.assertFalse(row["report_preview"]["deliverable_to_user"])

    def test_missing_lifestyle_does_not_default_to_medium(self):
        row = self.evaluate(self.job(0, lifestyle={}))
        self.assertEqual(row["status"], "needs_data")
        self.assertIsNone(row["research_tier"])
        self.assertEqual(row["possible_research_tiers"], ["low", "medium"])
        self.assertIn("lifestyle.smoking", row["missing_fields"])

    def test_missing_lifestyle_preserves_invariant_high_without_fake_points(self):
        row = self.evaluate(self.job(2, age=70, lifestyle={}))
        self.assertEqual(row["research_tier"], "high")
        self.assertEqual(row["components"]["lifestyle"]["points_range"], [0, 2])
        self.assertTrue(row["missing_fields"])

    def test_tied_rank_crossing_threshold_is_not_forced_into_grade(self):
        row = self.evaluate(self.job(1, lifestyle={"smoking": False, "heavy_smoking": False, "inactivity": True}))
        self.assertIsNone(row["research_tier"])
        self.assertEqual(row["reason"], "tied_ranks_change_grade")

    def test_missing_and_low_quality_calls_never_score_or_grade(self):
        for modify in (lambda j: j["sample"]["calls"].pop(),
                       lambda j: j["sample"]["calls"][0].update(gq=19),
                       lambda j: j["sample"]["calls"][0].update(depth=9)):
            job = self.job()
            modify(job)
            row = self.evaluate(job)
            self.assertIsNone(row["research_tier"])
            self.assertNotIn("raw_score", row)

    def test_anatomy_absence_is_not_low_risk(self):
        job = self.job(anatomy={"uterus": False})
        job["policy"]["applicability"]["required_anatomy"] = ["uterus"]
        self.assertEqual(self.evaluate(job)["status"], "not_applicable")
        job["profile"]["anatomy"] = {}
        self.assertEqual(self.evaluate(job)["status"], "needs_data")

    def test_joint_stratum_selection_uses_half_open_age_bands(self):
        self.assertEqual(select_background(self.knowledge, {"age": 59.99, "sex": "female"})["points"], 0)
        self.assertEqual(select_background(self.knowledge, {"age": 60, "sex": "female"})["points"], 2)

    def test_specific_joint_strata_need_sex_no_marginal_multiplication(self):
        job = self.job(sex=None)
        self.assertEqual(self.evaluate(job)["missing_fields"], ["sex"])

    def test_region_and_age_out_of_scope(self):
        self.assertEqual(self.evaluate(self.job(region="another-region"))["status"], "out_of_scope")
        self.assertEqual(self.evaluate(self.job(age=150))["status"], "needs_data")
        self.assertEqual(self.evaluate(self.job(region=None))["missing_fields"], ["region"])

    def test_correlated_moderate_exposures_count_once(self):
        knowledge = copy.deepcopy(self.knowledge)
        knowledge["lifestyle_factors"][0]["ratio"] = 1.5
        row = evaluate_lifestyle(knowledge, {"lifestyle": {"smoking": True, "heavy_smoking": True, "inactivity": False}})
        self.assertEqual(row["points_range"], [1, 1])
        row = evaluate_lifestyle(knowledge, {"lifestyle": {"smoking": True, "heavy_smoking": True, "inactivity": True}})
        self.assertEqual(row["points_range"], [2, 2])

    def test_invalid_lifestyle_answers_rejected(self):
        with self.assertRaises(ReferenceDistributionError):
            self.evaluate(self.job(lifestyle={"smoking": "yes"}))

    def test_tampered_knowledge_hash_is_rejected(self):
        job = self.job()
        job["knowledge"]["baseline"]["reference_prevalence"] = .02
        with self.assertRaisesRegex(ReferenceDistributionError, "hash_mismatch"):
            self.evaluate(job)

    def test_wrong_model_binding_is_rejected(self):
        job = self.job()
        job["knowledge"]["binding"]["model_id"] = "wrong"
        job["knowledge_sha256"] = canonical_digest(job["knowledge"])
        with self.assertRaisesRegex(ReferenceDistributionError, "model_mismatch"):
            self.evaluate(job)

    def test_future_incidence_marginal_age_and_overlapping_rows_rejected(self):
        for modifier in (lambda k: k["baseline"].update(measure="annual_incidence"),
                         lambda k: k["baseline"].update(stratified_factors=["age"]),
                         lambda k: k["baseline"]["strata"][1].update(age_range=[50, 86])):
            k = copy.deepcopy(self.knowledge)
            modifier(k)
            with self.assertRaises(ReferenceDistributionError):
                validate_knowledge(self.model, k, canonical_digest(k))

    def test_baseline_age_not_added_again_as_lifestyle(self):
        k = copy.deepcopy(self.knowledge)
        k["lifestyle_factors"][0]["factor_id"] = "age"
        with self.assertRaisesRegex(ReferenceDistributionError, "baseline_counted"):
            validate_knowledge(self.model, k, canonical_digest(k))

    def test_cannot_enable_production_with_boolean_switch(self):
        job = self.job()
        job["knowledge"]["allow_user_delivery"] = True
        job["knowledge_sha256"] = canonical_digest(job["knowledge"])
        with self.assertRaises(ReferenceDistributionError):
            self.evaluate(job)

    def test_synthetic_context_or_reference_cannot_grade_controlled_target(self):
        job = self.job()
        job["sample"]["input_kind"] = "controlled_real"
        self.assertIsNone(self.evaluate(job)["research_tier"])

    def test_reference_missing_or_tampered(self):
        job = self.job()
        job["reference"] = None
        self.assertEqual(self.evaluate(job)["reason"], "reference_distribution_missing")
        job = self.job()
        job["reference"]["scores_sorted"][0] += 1
        self.assertEqual(self.evaluate(job)["reason"], "reference_hash_mismatch")

    def test_point_cutoff_boundaries(self):
        self.assertEqual([genetic_points(p) for p in (49.9, 50, 94.9, 95, 98.9, 99)], [0, 1, 1, 2, 2, 3])
        self.assertEqual([background_points(r) for r in (.79, .8, 1.5, 1.51)], [0, 1, 1, 2])

    def test_single_strong_dimension_is_not_automatically_high(self):
        self.assertEqual(signal_grade(3, 1, 1), "medium")
        self.assertEqual(signal_grade(3, 2, 0), "high")

    def test_grade_rule_is_monotone_over_all_point_combinations(self):
        ranks = {"low": 0, "medium": 1, "high": 2}
        for g in range(4):
            for b in range(3):
                for l in range(3):
                    base = ranks[signal_grade(g, b, l)]
                    for ng, nb, nl in ((min(g + 1, 3), b, l), (g, min(b + 1, 2), l), (g, b, min(l + 1, 2))):
                        self.assertLessEqual(base, ranks[signal_grade(ng, nb, nl)])

    def test_batches_and_cli_use_same_implementation_and_private_output(self):
        jobs = [self.job(0), self.job(1, age=70), self.job(2, age=70)]
        expected = run_assessments(jobs)
        self.assertEqual(expected["research_tier_counts"], {"low": 1, "medium": 1, "high": 1})
        with tempfile.TemporaryDirectory() as folder:
            src, dst = Path(folder) / "jobs.json", Path(folder) / "output.json"
            src.write_text(json.dumps({"schema_version": BATCH_SCHEMA, "scope": SCOPE, "jobs": jobs}))
            self.assertEqual(main(["--jobs", str(src), "--output", str(dst)]), 0)
            self.assertEqual(json.loads(dst.read_text()), expected)
            self.assertEqual(dst.stat().st_mode & 0o777, 0o600)
            self.assertEqual(main(["--jobs", str(src), "--output", str(src)]), 2)


if __name__ == "__main__":
    unittest.main()
