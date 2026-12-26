"""Public-panel admission fixtures, not clinical or ancestry validation."""
import copy
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from build_public_panel_reference_v1 import make_public_reference, score_panel_records
from disease_research_tiering_v1 import evaluate_research_disease
from pgs_reference_distribution_v1 import ReferenceDistributionError, canonical_digest, compare_raw_score, ranking_grid_score, validate_reference_distribution
from test_disease_research_tiering_v1 import fixture_model, fixture_policy, fixture_profile, fixture_sample


def panels():
    # Reverse sample order between chromosomes to test identity, not column order.
    return [{"samples": ["PUB_A", "PUB_B", "PUB_C", "UNMAPPED"],
             "records": [["chr1", "10", ".", "A", "G", ".", "PASS", ".", "GT",
                          "0|0", "0|1", "1|1", "0|0"]]},
            {"samples": ["PUB_C", "PUB_A", "PUB_B", "UNMAPPED"],
             "records": [["2", "20", ".", "C", "T", ".", "PASS", ".", "GT",
                          "1|1", "0|0", "0|1", "1|1"]]}]


def metadata():
    return {"PUB_A": ("CHB", "EAS"), "PUB_B": ("CHS", "EAS"), "PUB_C": ("JPT", "EAS")}


def quality():
    return {**{field: "a"*64 for field in ("reference_fasta_sha256", "model_file_sha256", "population_metadata_sha256", "fetch_manifest_sha256", "release_quality_document_sha256")},
            "all_model_loci_exact": True, "target_ref_verified": True, "sample_roster_consistent": True,
            "all_source_indices_checksum_verified": True, "complete_locus_count": 2,
            "dp_gq_fabricated": False, "source_method_equivalence_verified": False,
            "relationship_filter_evaluated": False, "release_quality_reference": "synthetic_protocol_fixture"}


def reference():
    provenance = {**quality(), "accepted_release_filters": ["PASS", "."],
                  "filter_dot_relabelled_as_PASS": False, "target_record_filter_counts": {"PASS": 2}}
    return make_public_reference(fixture_model(), score_panel_records(fixture_model(), panels(), metadata()),
        population_label="synthetic_population", source={"reference_id": "public-contract-fixture",
        "reference_version": "test", "source_reference": "synthetic_public_protocol_test",
        "population_selection_reference": "synthetic_metadata_fixture"}, provenance=provenance)


class PublicPanelReferenceTests(unittest.TestCase):
    def test_binary_roundoff_not_a_different_rank(self):
        model = fixture_model()
        model["loci"][0]["weight"] = .1
        model["loci"][1]["weight"] = .2
        self.assertEqual(ranking_grid_score(model, .1+.2)[0], ranking_grid_score(model, .3)[0])
        with self.assertRaisesRegex(ReferenceDistributionError, "not_on_fixed_weight_grid"):
            ranking_grid_score(model, .31)

    def test_percentile_counts_mathematically_tied_public_scores_together(self):
        model = fixture_model()
        model["loci"][0]["weight"] = .1
        model["loci"][1]["weight"] = .2
        aggregate = score_panel_records(model, panels(), metadata())
        aggregate.update(scores_sorted=[0.0, .3, .1+.2, .6], sample_count=4, input_count=4,
                         mean=.3, population_sd=(.18/4)**.5)
        from pgs_reference_distribution_v1 import _moments
        aggregate["mean"], aggregate["population_sd"] = _moments(aggregate["scores_sorted"])
        asset = make_public_reference(model, aggregate, population_label="synthetic_population",
            source=reference()["source"], provenance=reference()["public_panel_qc"])
        results = [compare_raw_score(model, score, asset, expected_sha256=asset["asset_sha256"],
                   population_label="synthetic_population") for score in (.3, .1+.2)]
        for result in results:
            self.assertEqual(result["percentile"], 50)
            self.assertEqual(result["equal_count"], 2)
            self.assertEqual(result["percentile_tie_range"], [25, 75])

    def test_real_distinct_fine_weights_not_merged_by_fixed_display_rounding(self):
        model = fixture_model()
        model["loci"][0]["weight"] = .000001
        model["loci"][1]["weight"] = .000002
        self.assertNotEqual(ranking_grid_score(model, .000001)[0], ranking_grid_score(model, .000002)[0])

    def test_insufficient_float_precision_refuses_rank(self):
        model = fixture_model()
        model["loci"][1]["weight"] = 1e-20
        with self.assertRaisesRegex(ReferenceDistributionError, "precision_insufficient"):
            ranking_grid_score(model, 1.0)

    def test_model_research_permission_required(self):
        model = fixture_model()
        model["evidence"]["research_use_authorized"] = False
        with self.assertRaisesRegex(ValueError, "research_use_not_authorized"):
            score_panel_records(model, panels(), metadata())
        model = fixture_model()
        model["result_type"] = "current_diagnosis"
        with self.assertRaisesRegex(ValueError, "not_research_raw_score"):
            score_panel_records(model, panels(), metadata())

    def test_exact_arithmetic_ref_effect_negative_weight_and_order(self):
        result = score_panel_records(fixture_model(), panels(), metadata())
        self.assertEqual(result["scores_sorted"], [-.25, .875, 2.0])
        self.assertEqual(result["sample_count"], 3)
        self.assertEqual(result["metadata_unmapped_count"], 1)
        self.assertEqual(result["excluded_count"], 0)
        self.assertEqual(sum(result["selected_population_counts"].values()), 3)

    def test_missing_call_excludes_whole_member_not_imputed(self):
        data = panels()
        data[0]["records"][0][10] = ".|1"
        result = score_panel_records(fixture_model(), data, metadata())
        self.assertEqual(result["scores_sorted"], [-.25, 2.0])
        self.assertEqual(result["excluded_reason_counts"], {"missing_GT": 1})

    def test_unphased_haploid_and_invalid_indices_exclude(self):
        for gt in ("0/1", "1", "2|1", "-1|0", "10|0"):
            data = panels()
            data[0]["records"][0][10] = gt
            result = score_panel_records(fixture_model(), data, metadata())
            self.assertEqual(result["sample_count"], 2)
            self.assertEqual(result["excluded_reason_counts"], {"unsupported_or_unphased_GT": 1})

    def test_GT_is_read_from_format_position(self):
        data = panels()
        for panel in data:
            row = panel["records"][0]
            row[8] = "DS:GT"
            row[9:] = ["0.123:" + gt for gt in row[9:]]
        self.assertEqual(score_panel_records(fixture_model(), data, metadata())["scores_sorted"], [-.25, .875, 2.0])

    def test_missing_or_duplicate_locus_aborts_not_partial_score(self):
        for mode in ("missing", "duplicate"):
            data = panels()
            if mode == "missing":
                data[0]["records"] = []
            else:
                data[0]["records"].append(copy.deepcopy(data[0]["records"][0]))
            with self.assertRaises(ValueError):
                score_panel_records(fixture_model(), data, metadata())

    def test_dot_allowed_only_by_explicit_release_policy_preserved(self):
        data = panels()
        data[0]["records"][0][6] = "."
        with self.assertRaisesRegex(ValueError, "filter_not_pass"):
            score_panel_records(fixture_model(), data, metadata())
        result = score_panel_records(fixture_model(), data, metadata(), allow_release_filter_dot=True)
        self.assertEqual(result["target_record_filter_counts"], {".": 1, "PASS": 1})
        self.assertEqual(result["scores_sorted"], [-.25, .875, 2.0])

    def test_split_multiallelic_other_record_requires_review(self):
        data = panels()
        other = copy.deepcopy(data[0]["records"][0])
        other[4] = "T"
        data[0]["records"].append(other)
        with self.assertRaisesRegex(ValueError, "multiple_same_position"):
            score_panel_records(fixture_model(), data, metadata())

    def test_ref_alt_swap_strand_flip_and_position_mismatch_rejected(self):
        for ref, alt, pos in (("G", "A", "10"), ("T", "C", "10"), ("A", "G", "11")):
            data = panels()
            data[0]["records"][0][1] = pos
            data[0]["records"][0][3:5] = [ref, alt]
            with self.assertRaisesRegex(ValueError, "targets_missing_or_duplicate"):
                score_panel_records(fixture_model(), data, metadata())

    def test_multiallelic_and_symbolic_do_not_replace_target(self):
        data = panels()
        data[0]["records"][0][4] = "G,T"
        with self.assertRaisesRegex(ValueError, "multiallelic_target_requires_review"):
            score_panel_records(fixture_model(), data, metadata())
        data[0]["records"][0][4] = "<DEL>"
        with self.assertRaisesRegex(ValueError, "targets_missing_or_duplicate"):
            score_panel_records(fixture_model(), data, metadata())

    def test_nonpass_filter_and_ambiguous_GT_abort(self):
        for field, value in ((6, "."), (6, "LowQual"), (8, "GT:GT"), (8, "DS"), (8, "GT:DS:DS")):
            data = panels()
            data[0]["records"][0][field] = value
            with self.assertRaises(ValueError):
                score_panel_records(fixture_model(), data, metadata())

    def test_duplicate_roster_different_roster_and_truncated_row_abort(self):
        for mode in ("duplicate", "different", "truncated"):
            data = panels()
            if mode == "duplicate":
                data[0]["samples"][1] = data[0]["samples"][0]
            elif mode == "different":
                data[1]["samples"][0] = "ANOTHER"
            else:
                data[0]["records"][0].pop()
            with self.assertRaises(ValueError):
                score_panel_records(fixture_model(), data, metadata())

    def test_no_population_and_insufficient_complete_members_abort(self):
        with self.assertRaisesRegex(ValueError, "no_metadata_selected"):
            score_panel_records(fixture_model(), panels(), {})
        data = panels()
        data[0]["records"][0][9:11] = [".|.", ".|."]
        with self.assertRaisesRegex(ValueError, "insufficient_complete"):
            score_panel_records(fixture_model(), data, metadata())

    def test_release_provenance_required_no_fabricated_quality_claims(self):
        asset = reference()
        for key, value in (("dp_gq_fabricated", True), ("source_method_equivalence_verified", True),
                           ("relationship_filter_evaluated", True), ("target_ref_verified", False),
                           ("model_file_sha256", "bad"), ("complete_locus_count", 1)):
            corrupted = copy.deepcopy(asset)
            corrupted["public_panel_qc"][key] = value
            corrupted["asset_sha256"] = canonical_digest({k: v for k, v in corrupted.items() if k != "asset_sha256"})
            with self.assertRaises(ReferenceDistributionError):
                validate_reference_distribution(fixture_model(), corrupted, expected_sha256=corrupted["asset_sha256"], population_label="synthetic_population")

    def test_empirical_comparison_marks_public_method_no_clinical_outputs(self):
        asset = reference()
        result = compare_raw_score(fixture_model(), .875, asset, expected_sha256=asset["asset_sha256"], population_label="synthetic_population")
        self.assertEqual(result["percentile"], 50)
        self.assertFalse(result["source_method_equivalence_verified"])
        self.assertIsNone(result["tier"])
        self.assertIsNone(result["absolute_risk"])

    def test_public_panel_does_not_silently_enable_target_grading(self):
        model, asset = fixture_model(), reference()
        policy = fixture_policy(model, asset)
        policy["minimum_reference_count"] = 3
        result = evaluate_research_disease(model, fixture_sample(), fixture_profile(), policy, asset)
        self.assertEqual(result["status"], "compared_research_only")
        self.assertIsNone(result["research_tier"])
        self.assertIn("not_validated_for_target_tiering", result["reason"])

    def test_aggregate_export_contains_no_sample_names_or_genotypes(self):
        result = score_panel_records(fixture_model(), panels(), metadata())
        serialized = str(result)
        for token in ("PUB_A", "PUB_B", "PUB_C", "UNMAPPED", "0|0", "0|1", "1|1"):
            self.assertNotIn(token, serialized)


if __name__ == "__main__":
    unittest.main()
