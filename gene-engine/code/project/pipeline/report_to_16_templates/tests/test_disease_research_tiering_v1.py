"""Synthetic engineering acceptance only, not clinical grading validation."""
from __future__ import annotations

import copy
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))
from disease_algorithm_kernel_v1 import MODEL_SCHEMA_VERSION, compute_research_score
from disease_research_tiering_v1 import SCHEMA, classify_percentile, evaluate_research_disease, validate_tier_policy
from pgs_reference_distribution_v1 import (
    ReferenceDistributionError, SCOPE, build_reference_distribution,
    canonical_digest, compare_raw_score, model_binding, validate_reference_distribution,
)
from run_research_tiering_v1 import SCHEMA as BATCH_SCHEMA, main, run_research_tiering
from build_research_tiering_demo_v1 import demo_jobs, synthetic_sample


def fixture_model(condition="synthetic_condition"):
    return {
        "schema_version": MODEL_SCHEMA_VERSION, "condition_id": condition,
        "model_id": f"{condition}-model", "model_version": "1", "genome_build": "GRCh38",
        "outcome": "synthetic_outcome", "population_label": "synthetic_population",
        "result_type": "research_raw_score", "model_status": "research_only",
        "use_status": "research_only_not_for_personal_tiering", "weight_semantics": "additive_diploid",
        "missing_policy": "require_all", "score_asset_sha256": "a" * 64,
        "input_qc_policy": {"min_gq": 20, "min_depth": 10, "filter": "PASS"},
        "evidence": {"license_cleared": False, "research_use_authorized": True,
            "external_validation": False, "calibration": False,
            "population_applicability": False, "threshold_review": False},
        "loci": [
            {"variant_id": "1:10:A:G", "reference_allele": "A", "alternate_allele": "G", "effect_allele": "G", "weight": 1.0},
            {"variant_id": "2:20:C:T", "reference_allele": "C", "alternate_allele": "T", "effect_allele": "C", "weight": -0.125},
        ],
    }


def fixture_sample(identifier="SYNTHETIC_TARGET", gt1="AG", gt2="CT"):
    calls = []
    for variant, ref, alt, gt in (("1:10:A:G", "A", "G", gt1), ("2:20:C:T", "C", "T", gt2)):
        calls.append({"variant_id": variant, "reference_allele": ref, "alternate_allele": alt,
            "genotype_alleles": list(gt), "depth": 30, "gq": 60, "filter": "PASS", "qc_pass": True})
    return {"sample_id": identifier, "input_kind": "synthetic_test", "callset_sha256": "b" * 64, "genome_build": "GRCh38", "calls": calls}


def fixture_reference(model=None):
    model = model or fixture_model()
    samples = [fixture_sample(f"SYNTHETIC_REF_{i}_{j}", first, second)
               for i, first in enumerate(("AA", "AG", "GG"))
               for j, second in enumerate(("CC", "CT", "TT"))]
    return build_reference_distribution(model, samples,
        population_label="synthetic_population", input_kind="synthetic_test",
        source={"reference_id": "synthetic-panel", "reference_version": "1",
                "source_reference": "synthetic_test_not_population_data",
                "population_selection_reference": "synthetic_members_only"})


def fixture_policy(model, reference):
    return {"schema_version": SCHEMA, "scope": SCOPE, "allow_user_delivery": False,
        "policy_id": "synthetic-engineering-policy", "policy_version": "1",
        "binding": model_binding(model), "reference_sha256": reference["asset_sha256"],
        "population_label": "synthetic_population", "basis": "genetic_score_percentile",
        "endpoint": "genetic_score_rank", "low_upper_exclusive": 20,
        "high_lower_inclusive": 80, "minimum_reference_count": 9,
        "threshold_rationale": "Synthetic engineering fixture; not a medical threshold.",
        "applicability": {"required_anatomy": [], "age_range": [18, 85]}}


def fixture_profile(**updates):
    return {"age": 40, "reference_population_label": "synthetic_population",
            "population_assignment_reference": "synthetic_test_assignment", **updates}


class ReferenceDistributionTests(unittest.TestCase):
    def setUp(self):
        self.model = fixture_model()
        self.reference = fixture_reference(self.model)

    def compare(self, score, **updates):
        args = {"expected_sha256": self.reference["asset_sha256"], "population_label": "synthetic_population", **updates}
        return compare_raw_score(self.model, score, self.reference, **args)

    def test_reference_scores_reproduced_by_independent_sum(self):
        expected = sorted(first - second * .125 for first in range(3) for second in range(3))
        self.assertEqual(self.reference["scores_sorted"], expected)
        self.assertAlmostEqual(self.reference["mean"], sum(expected) / 9)
        self.assertAlmostEqual(self.reference["population_sd"], math.sqrt(sum((s - sum(expected)/9)**2 for s in expected)/9))

    def test_midrank_and_tie_range_are_empirical(self):
        result = self.compare(.875)
        self.assertEqual(result["percentile"], 50)
        self.assertEqual(result["percentile_tie_range"], [100 * 4/9, 100 * 5/9])
        self.assertEqual(result["z_score"], 0)
        self.assertEqual(result["equal_count"], 1)
        self.assertFalse(self.reference["normal_cdf_used"])

    def test_external_range_no_normal_cdf_and_no_probability(self):
        low, high = self.compare(-10), self.compare(10)
        self.assertEqual(low["percentile"], 0)
        self.assertEqual(high["percentile"], 100)
        self.assertTrue(low["outside_observed_range"])
        for result in (low, high):
            self.assertIsNone(result["absolute_risk"])
            self.assertIsNone(result["tier"])
            self.assertFalse(result["clinical_calibration_evaluated"])

    def test_population_and_external_hash_mismatch(self):
        for updates in ({"population_label": "other"}, {"expected_sha256": "0"*64}):
            with self.assertRaises(ReferenceDistributionError):
                self.compare(0, **updates)

    def test_weight_direction_qc_build_model_version_and_outcome_bound(self):
        mutations = []
        for field, value in (("model_version", "2"), ("model_id", "other"), ("genome_build", "GRCh37"), ("outcome", "current_diagnosis")):
            model = copy.deepcopy(self.model)
            model[field] = value
            mutations.append(model)
        model = copy.deepcopy(self.model)
        model["loci"][0]["weight"] = 2
        mutations.append(model)
        model = copy.deepcopy(self.model)
        model["loci"][0]["effect_allele"] = "A"
        mutations.append(model)
        model = copy.deepcopy(self.model)
        model["input_qc_policy"]["min_depth"] = 5
        mutations.append(model)
        for model in mutations:
            with self.assertRaises(ReferenceDistributionError):
                compare_raw_score(model, 0, self.reference,
                    expected_sha256=self.reference["asset_sha256"], population_label="synthetic_population")

    def test_locus_order_does_not_change_model_binding(self):
        model = copy.deepcopy(self.model)
        model["loci"].reverse()
        self.assertEqual(model_binding(model), model_binding(self.model))

    def test_asset_tampering_is_rejected(self):
        asset = copy.deepcopy(self.reference)
        asset["scores_sorted"][0] = -5
        with self.assertRaises(ReferenceDistributionError):
            compare_raw_score(self.model, 0, asset, expected_sha256=self.reference["asset_sha256"], population_label="synthetic_population")

    def test_rehashed_invalid_moments_counts_methods_and_synthetic_flags(self):
        for update in ({"mean": 99}, {"population_sd": 0}, {"sample_count": True},
                       {"input_count": 10}, {"excluded_reason_counts": {"wrong": 3}},
                       {"scores_sorted": [1, 0]}, {"normal_cdf_used": True},
                       {"synthetic": False}, {"clinical_calibration_evaluated": True}):
            asset = {k: copy.deepcopy(v) for k, v in self.reference.items() if k != "asset_sha256"}
            asset.update(update)
            asset["asset_sha256"] = canonical_digest(asset)
            with self.assertRaises(ReferenceDistributionError):
                validate_reference_distribution(self.model, asset, expected_sha256=asset["asset_sha256"], population_label="synthetic_population")

    def test_nonfinite_bool_and_string_scores_rejected(self):
        for score in (float("nan"), float("inf"), True, "1"):
            with self.assertRaises(ReferenceDistributionError):
                self.compare(score)

    def test_member_qc_exclusion_not_partial_scoring(self):
        samples = [fixture_sample("R1", "AA", "CC"), fixture_sample("R2", "GG", "TT"), fixture_sample("BAD")]
        samples[-1]["calls"] = samples[-1]["calls"][:1]
        asset = build_reference_distribution(self.model, samples, population_label="synthetic_population",
            input_kind="synthetic_test", source=self.reference["source"])
        self.assertEqual(asset["scores_sorted"], [-.25, 2])
        self.assertEqual(asset["excluded_count"], 1)
        self.assertEqual(sum(asset["excluded_reason_counts"].values()), 1)
        self.assertNotIn('"R1"', json.dumps(asset))

    def test_numeric_overflow_returns_controlled_asset_error(self):
        asset = {key: copy.deepcopy(value) for key, value in self.reference.items() if key != "asset_sha256"}
        asset["scores_sorted"] = [-1e308, 1e308]
        asset.update(sample_count=2, input_count=2)
        asset["asset_sha256"] = canonical_digest(asset)
        with self.assertRaises(ReferenceDistributionError):
            validate_reference_distribution(self.model, asset, expected_sha256=asset["asset_sha256"], population_label="synthetic_population")

    def test_empty_singleton_flat_duplicate_and_private_cohort_rejected(self):
        for samples in ([], [fixture_sample()], [fixture_sample("a"), fixture_sample("b")], [fixture_sample(), fixture_sample()]):
            with self.assertRaises(ReferenceDistributionError):
                build_reference_distribution(self.model, samples, population_label="synthetic_population", source=self.reference["source"], input_kind="synthetic_test")
        with self.assertRaises(ReferenceDistributionError):
            build_reference_distribution(self.model, [], population_label="synthetic_population", source=self.reference["source"], input_kind="private_patient_batch")

    def test_unauthorized_model_cannot_build_reference(self):
        model = copy.deepcopy(self.model)
        model["evidence"]["research_use_authorized"] = False
        samples = [fixture_sample("a", "AA", "CC"), fixture_sample("b", "GG", "TT")]
        with self.assertRaises(ReferenceDistributionError):
            build_reference_distribution(model, samples, population_label="synthetic_population", source=self.reference["source"], input_kind="synthetic_test")

    def test_synthetic_members_cannot_be_relabelled_as_public_cohort(self):
        samples = [fixture_sample("a", "AA", "CC"), fixture_sample("b", "GG", "TT")]
        with self.assertRaises(ReferenceDistributionError):
            build_reference_distribution(self.model, samples, population_label="synthetic_population", source=self.reference["source"], input_kind="public_reference")


class ResearchTieringTests(unittest.TestCase):
    def setUp(self):
        self.model = fixture_model()
        self.reference = fixture_reference(self.model)
        self.policy = fixture_policy(self.model, self.reference)

    def evaluate(self, sample=None, profile=None, policy=None, reference=None):
        return evaluate_research_disease(self.model, sample or fixture_sample(), profile or fixture_profile(), policy or self.policy, self.reference if reference is None else reference)

    def test_low_medium_high_use_same_engine(self):
        for first, second, expected in (("AA", "CC", "low"), ("AG", "CT", "medium"), ("GG", "TT", "high")):
            row = self.evaluate(fixture_sample(gt1=first, gt2=second))
            self.assertEqual(row["research_tier"], expected)
            self.assertIsNone(row["tier"])
            self.assertFalse(row["personal_tiering_enabled"])

    def test_two_conditions_only_change_model_configuration(self):
        model = fixture_model("synthetic_other_condition")
        reference = fixture_reference(model)
        row = evaluate_research_disease(model, fixture_sample(), fixture_profile(), fixture_policy(model, reference), reference)
        self.assertEqual(row["research_tier"], "medium")
        self.assertEqual(row["condition_id"], "synthetic_other_condition")

    def test_missing_lifestyle_does_not_promote_low_to_medium(self):
        sample = fixture_sample(gt1="AA", gt2="CC")
        unknown = self.evaluate(sample, fixture_profile(lifestyle=None))
        smoker = self.evaluate(sample, fixture_profile(lifestyle={"smoking": True}))
        self.assertEqual(unknown["research_tier"], "low")
        self.assertEqual(smoker["research_tier"], "low")
        self.assertFalse(unknown["lifestyle_factors_used"])

    def test_anatomy_absent_unknown_and_present_are_distinct(self):
        policy = copy.deepcopy(self.policy)
        policy["applicability"]["required_anatomy"] = ["uterus"]
        for anatomy, status in (({"uterus": False}, "not_applicable"), ({}, "needs_data"), ({"uterus": True}, "tiered_research_only")):
            row = self.evaluate(profile=fixture_profile(anatomy=anatomy), policy=policy)
            self.assertEqual(row["status"], status)
            if status != "tiered_research_only":
                self.assertIsNone(row["research_tier"])
        row = self.evaluate(profile=fixture_profile(sex="female"), policy=policy)
        self.assertEqual(row["status"], "needs_data")

    def test_age_missing_invalid_outside_and_boundary(self):
        for age, status in ((None, "needs_data"), (True, "needs_data"), (-1, "needs_data"), (17, "out_of_scope"), (86, "out_of_scope"), (18, "tiered_research_only"), (85, "tiered_research_only")):
            self.assertEqual(self.evaluate(profile=fixture_profile(age=age))["status"], status)

    def test_population_mismatch_or_missing_assignment_not_grade(self):
        self.assertEqual(self.evaluate(profile=fixture_profile(reference_population_label="other"))["status"], "out_of_scope")
        self.assertEqual(self.evaluate(profile=fixture_profile(population_assignment_reference=None))["status"], "needs_data")

    def test_missing_genotype_or_low_qc_not_grade(self):
        for mutation in ("missing", "low_gq", "low_dp", "bad_filter"):
            sample = fixture_sample()
            if mutation == "missing": sample["calls"].pop()
            if mutation == "low_gq": sample["calls"][0]["gq"] = 1
            if mutation == "low_dp": sample["calls"][0]["depth"] = 1
            if mutation == "bad_filter": sample["calls"][0]["filter"] = "."
            result = self.evaluate(sample)
            self.assertEqual(result["status"], "not_rated")
            self.assertIsNone(result["research_tier"])

    def test_missing_reference_keeps_score_but_does_not_grade(self):
        row = evaluate_research_disease(self.model, fixture_sample(), fixture_profile(), self.policy, None)
        self.assertEqual(row["reason"], "reference_distribution_missing")
        self.assertEqual(row["raw_score"], .875)
        self.assertIsNone(row["percentile"])

    def test_synthetic_reference_cannot_grade_a_real_or_unspecified_target(self):
        for kind in ("controlled_real_wgs", None):
            sample = fixture_sample()
            sample["input_kind"] = kind
            row = self.evaluate(sample)
            self.assertEqual(row["reason"], "synthetic_reference_requires_synthetic_target")
            self.assertIsNone(row["research_tier"])

    def test_small_reference_and_tie_block_prevent_experimental_grade(self):
        policy = {**self.policy, "minimum_reference_count": 10}
        self.assertEqual(self.evaluate(policy=policy)["reason"], "reference_count_below_policy_minimum")
        row = self.evaluate(fixture_sample(gt1="AA", gt2="CT"))
        self.assertEqual(row["reason"], "tied_reference_block_crosses_threshold")
        self.assertIsNone(row["research_tier"])

    def test_thresholds_exactly_low_and_high_are_medium_and_high(self):
        for percentile, grade in ((0, "low"), (19.999, "low"), (20, "medium"),
                                  (79.999, "medium"), (80, "high"), (100, "high")):
            self.assertEqual(classify_percentile(percentile, 20, 80), grade)
        for percentile in (-1, 101, float("nan"), True):
            with self.assertRaises(ReferenceDistributionError):
                classify_percentile(percentile, 20, 80)

    def test_invalid_policy_and_clinical_escape_hatches_rejected(self):
        for update in ({"allow_user_delivery": True}, {"endpoint": "current_diagnosis"},
                       {"basis": "absolute_probability"}, {"low_upper_exclusive": 90},
                       {"high_lower_inclusive": float("nan")}, {"minimum_reference_count": True},
                       {"threshold_rationale": ""}, {"applicability": {"required_anatomy": [{}]}},
                       {"binding": {}}):
            with self.assertRaises(ReferenceDistributionError):
                validate_tier_policy(self.model, {**self.policy, **update})

    def test_reference_mismatch_never_falls_back_to_other_population(self):
        row = self.evaluate(policy={**self.policy, "reference_sha256": "0"*64})
        self.assertEqual(row["reason"], "reference_hash_mismatch")
        self.assertIsNone(row["research_tier"])

    def test_inputs_unchanged_and_identifiers_not_exported(self):
        sample, profile = fixture_sample(), fixture_profile()
        before = copy.deepcopy((sample, profile, self.model, self.policy, self.reference))
        row = self.evaluate(sample, profile)
        self.assertEqual(before, (sample, profile, self.model, self.policy, self.reference))
        self.assertNotIn("SYNTHETIC_TARGET", json.dumps(row))

    def test_batch_and_cli_private_output_and_collision(self):
        jobs = [{"model": self.model, "sample": fixture_sample(), "profile": fixture_profile(),
                 "policy": self.policy, "reference": self.reference}]
        result = run_research_tiering(jobs)
        self.assertEqual(result["research_tier_counts"], {"medium": 1})
        self.assertFalse(result["contains_sample_identifiers"])
        with tempfile.TemporaryDirectory() as root:
            source, output = Path(root)/"jobs.json", Path(root)/"results.json"
            source.write_text(json.dumps({"schema_version": BATCH_SCHEMA, "scope": SCOPE, "jobs": jobs}))
            self.assertEqual(main(["--jobs", str(source), "--output", str(output)]), 0)
            self.assertEqual(output.stat().st_mode & 0o777, 0o600)
            self.assertNotIn("SYNTHETIC_TARGET", output.read_text())
            self.assertEqual(main(["--jobs", str(source), "--output", str(source)]), 2)

    def test_bad_bundle_is_atomic_no_output(self):
        with tempfile.TemporaryDirectory() as root:
            source, output = Path(root)/"jobs.json", Path(root)/"results.json"
            source.write_text(json.dumps({"schema_version": BATCH_SCHEMA, "scope": "production", "jobs": []}))
            self.assertEqual(main(["--jobs", str(source), "--output", str(output)]), 2)
            self.assertFalse(output.exists())

    def test_synthetic_builder_preserves_indel_alleles_and_negative_weights(self):
        model = copy.deepcopy(self.model)
        model["loci"][1].update(variant_id="2:20:C:CT", alternate_allele="CT")
        low = synthetic_sample(model, 1, extreme="low")
        high = synthetic_sample(model, 2, extreme="high")
        self.assertEqual(low["calls"][1]["genotype_alleles"], ["C", "C"])
        self.assertEqual(high["calls"][1]["genotype_alleles"], ["CT", "CT"])
        self.assertEqual(compute_research_score(model, low)["raw_score"], -.25)
        self.assertEqual(compute_research_score(model, high)["raw_score"], 2)
        jobs, reference = demo_jobs(model)
        self.assertTrue(reference["synthetic"])
        self.assertEqual(reference["sample_count"], 243)
        result = run_research_tiering(jobs)
        self.assertEqual(result["status_counts"]["not_rated"], 1)

    def test_invalid_job_or_malformed_model_causes_no_partial_cli_output(self):
        with tempfile.TemporaryDirectory() as root:
            source, output = Path(root)/"jobs.json", Path(root)/"results.json"
            source.write_text(json.dumps({"schema_version": BATCH_SCHEMA, "scope": SCOPE, "jobs": [{}]}))
            self.assertEqual(main(["--jobs", str(source), "--output", str(output)]), 2)
            self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
