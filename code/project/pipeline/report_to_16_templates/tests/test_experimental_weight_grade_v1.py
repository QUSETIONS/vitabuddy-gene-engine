"""Engineering bands only; synthetic inputs do not establish disease risk."""
import copy
from decimal import Decimal
import json
from pathlib import Path
import tempfile
import unittest

from test_disease_research_tiering_v1 import fixture_model, fixture_sample
from experimental_weight_grade_v1 import band_exact_score, grade_weights_only, main, run_batch, SCHEMA, SCOPE, weight_bounds
from score_band_policy_v2 import LEGACY_POLICY


class WeightBandTests(unittest.TestCase):
    def test_exact_bounds_include_negative_weights(self):
        self.assertEqual(weight_bounds(fixture_model()), (Decimal("-0.25"), Decimal("2")))

    def test_three_extremes_and_midpoint_without_profile(self):
        for gt1, gt2, grade, index in (("AA", "CC", "low", 0), ("AG", "CT", "medium", 50), ("GG", "TT", "high", 100)):
            result = grade_weights_only(fixture_model(), fixture_sample(gt1=gt1, gt2=gt2))
            self.assertEqual(result["experimental_weight_grade"], grade)
            self.assertEqual(result["algebraic_interval_index"], index)
            self.assertFalse(result["background_information_used"])

    def test_negative_effect_copies_lower_score(self):
        scores = [grade_weights_only(fixture_model(), fixture_sample(gt1="AG", gt2=g))["algebraic_interval_index"] for g in ("TT", "CT", "CC")]
        self.assertGreater(scores[0], scores[1]); self.assertGreater(scores[1], scores[2])

    def test_exact_thresholds_not_rounded(self):
        for score, expected in (("0", "low"), ("1.499999999999999999999999999999", "low"), ("1.5", "medium"), ("2.099999999999999999999999999999", "medium"), ("2.1", "high"), ("3", "high")):
            self.assertEqual(band_exact_score(score, Decimal(0), Decimal(3))[0], expected)

    def test_legacy_thresholds_explicitly_reproducible(self):
        for score, expected in (("0.999999999999999999999999999999", "low"), ("1", "medium"), ("2", "high")):
            self.assertEqual(band_exact_score(score, Decimal(0), Decimal(3), policy=LEGACY_POLICY)[0], expected)

    def test_interval_errors(self):
        for score, lower, upper in (("0", 0, 0), ("-1", 0, 3), ("4", 0, 3)):
            with self.assertRaises(ValueError):
                band_exact_score(score, Decimal(lower), Decimal(upper))

    def test_all_zero_weights_are_ungraded(self):
        model = fixture_model()
        for locus in model["loci"]: locus["weight"] = 0
        result = grade_weights_only(model, fixture_sample())
        self.assertEqual(result["raw_score_exact_decimal"], "0")
        self.assertIsNone(result["experimental_weight_grade"])

    def test_missing_calls_do_not_become_low(self):
        sample = fixture_sample(); sample["calls"].pop()
        result = grade_weights_only(fixture_model(), sample)
        self.assertEqual(result["status"], "not_computed")
        self.assertIsNone(result["raw_score"])
        self.assertIsNone(result["experimental_weight_grade"])

    def test_quality_filters_preserved(self):
        for field, value in (("depth", 1), ("gq", 1), ("filter", "FAIL"), ("qc_pass", False)):
            sample = fixture_sample(); sample["calls"][0][field] = value
            self.assertEqual(grade_weights_only(fixture_model(), sample)["status"], "not_computed")

    def test_wrong_build_preserved(self):
        sample = fixture_sample(); sample["genome_build"] = "GRCh37"
        self.assertEqual(grade_weights_only(fixture_model(), sample)["status"], "not_computed")

    def test_wrong_alleles_preserved(self):
        sample = fixture_sample(); sample["calls"][0]["genotype_alleles"] = ["T", "T"]
        self.assertEqual(grade_weights_only(fixture_model(), sample)["status"], "not_computed")

    def test_positive_scaling_invariant(self):
        model, sample = fixture_model(), fixture_sample()
        before = grade_weights_only(model, sample)
        for locus in model["loci"]: locus["weight"] *= 4
        after = grade_weights_only(model, sample)
        self.assertEqual(before["experimental_weight_grade"], after["experimental_weight_grade"])
        self.assertEqual(before["algebraic_interval_index"], after["algebraic_interval_index"])

    def test_effect_allele_flip_with_weight_sign_is_invariant(self):
        model, sample = fixture_model(), fixture_sample(gt1="GG", gt2="CT")
        before = grade_weights_only(model, sample)
        for locus in model["loci"]:
            locus["effect_allele"] = locus["reference_allele"] if locus["effect_allele"] == locus["alternate_allele"] else locus["alternate_allele"]
            locus["weight"] = -locus["weight"]
        after = grade_weights_only(model, sample)
        self.assertEqual(before["experimental_weight_grade"], after["experimental_weight_grade"])
        self.assertEqual(before["algebraic_interval_index"], after["algebraic_interval_index"])

    def test_locus_order_invariant_and_inputs_not_mutated(self):
        model, sample = fixture_model(), fixture_sample()
        originals = copy.deepcopy((model, sample))
        before = grade_weights_only(model, sample)
        self.assertEqual((model, sample), originals)
        model["loci"].reverse(); sample["calls"].reverse()
        self.assertEqual(before["raw_score_exact_decimal"], grade_weights_only(model, sample)["raw_score_exact_decimal"])

    def test_no_patient_risk_probability_or_percentile(self):
        result = grade_weights_only(fixture_model(), fixture_sample())
        for field in ("tier", "risk_level", "absolute_risk", "current_diagnosis"):
            self.assertIsNone(result[field])
        for field in ("clinical_thresholds_validated", "population_percentile_computed", "population_distribution_used", "user_delivery_enabled"):
            self.assertFalse(result[field])
        self.assertNotIn("sample_id", result)

    def test_research_authorization_required(self):
        model = fixture_model(); model["evidence"]["research_use_authorized"] = False
        self.assertEqual(grade_weights_only(model, fixture_sample())["status"], "not_computed")

    def test_batch_counts(self):
        result = run_batch([{"model": fixture_model(), "sample": fixture_sample()}])
        self.assertEqual(result["experimental_grade_counts"], {"medium": 1})
        self.assertEqual(result["job_count"], 1)

    def test_batch_invalid(self):
        for jobs in ([], None, {}, [None]):
            with self.assertRaises((ValueError, TypeError)): run_batch(jobs)

    def test_cli_contract_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as directory:
            source, dest = Path(directory) / "input.json", Path(directory) / "output.json"
            source.write_text(json.dumps({"schema_version": SCHEMA, "scope": SCOPE, "jobs": [{"model": fixture_model(), "sample": fixture_sample()}]}))
            self.assertEqual(main(["--jobs", str(source), "--output", str(dest)]), 0)
            with self.assertRaises(ValueError): main(["--jobs", str(source), "--output", str(dest)])
            with self.assertRaises(ValueError): main(["--jobs", str(source), "--output", str(source)])
            payload = json.loads(source.read_text()); payload["scope"] = "personal_risk"
            source.write_text(json.dumps(payload))
            with self.assertRaises(ValueError): main(["--jobs", str(source), "--output", str(Path(directory) / "new.json")])


if __name__ == "__main__": unittest.main()
