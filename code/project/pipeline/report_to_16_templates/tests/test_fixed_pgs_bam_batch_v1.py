import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from run_fixed_pgs_bam_batch_v1 import merge_prepared_inputs, check_full_scores
from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write
from audit_pgs_coverage_v1 import coverage_category, audit_missing


class FixedPGSBatchTests(unittest.TestCase):
    def test_coverage_audit_separates_missing_alignment_from_quality_filter_and_caller(self):
        self.assertEqual(coverage_category(0, 0), "no_usable_alignment_coverage_at_BQ0_MAPQ0")
        self.assertEqual(coverage_category(20, 0), "coverage_lost_at_MAPQ20_BQ20")
        self.assertEqual(coverage_category(20, 15), "caller_missing_with_positive_filtered_depth")
        with self.assertRaises(ValueError):
            coverage_category(10, 20)
        spec = {"condition_id": "test", "loci": [{"variant_id": "1:100:A:G"}, {"variant_id": "1:200:C:T"}]}
        section = {"calls": [{"variant_id": "1:100:A:G"}]}
        output = audit_missing(spec, section, lambda c,p,q: 0)
        self.assertEqual(output["uncalled_loci"], 1)
        self.assertNotIn("variant_id", json.dumps(output))
        with self.assertRaises(ValueError):
            audit_missing(spec, {"calls": [{"variant_id": "1:300:C:T"}]}, lambda *a: 0)

    def manifest(self, root, key="pgs1", alias="RESEARCH_TEST"):
        root.mkdir()
        sample_path = root/"sample.json"
        _atomic_write(sample_path, {"sample_id": alias, "input_kind": "deidentified_research",
            key: {"sample_id": alias, "calls": [], "callset_sha256": "a"*64, "reference_sha256": "b"*64}})
        value = {"schema_version": "research-input-manifest-v1", "data_kind": "deidentified_research", "deidentified": True,
                 "sample": {"path": "sample.json", "sha256": file_sha256(sample_path)},
                 "assets": [{"asset_id": key, "path": "model.json", "sha256": "c"*64}],
                 "sources": [{"input_key": key, "callset": {"path": "target.vcf", "sha256": "a"*64},
                              "reference": {"path": "ref.fa", "sha256": "b"*64}}]}
        _atomic_write(root/"manifest.json", value)
        return root/"manifest.json"

    def test_multiple_sections_preserved_and_relative_bindings_resolved(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paths = [self.manifest(root/"m1"), self.manifest(root/"m2", "pgs2")]
            sample, assets, sources = merge_prepared_inputs(paths, "RESEARCH_TEST")
            self.assertEqual(set(sample), {"sample_id", "input_kind", "pgs1", "pgs2"})
            self.assertEqual(len(assets), 2)
            self.assertEqual(len(sources), 2)
            self.assertTrue(all(Path(a["path"]).is_absolute() for a in assets))
            self.assertEqual(sample["pgs1"], json.loads((root/"m1/sample.json").read_text())["pgs1"])

    def test_wrong_identity_duplicate_section_and_tampered_calls_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = self.manifest(root/"m1")
            duplicate = self.manifest(root/"duplicate")
            wrong = self.manifest(root/"wrong", "pgs2", "RESEARCH_WRONG")
            for paths in ([first, duplicate], [first, wrong]):
                with self.assertRaises(ValueError):
                    merge_prepared_inputs(paths, "RESEARCH_TEST")
            (root/"m1/sample.json").write_text("{}")
            with self.assertRaises(ValueError):
                merge_prepared_inputs([first], "RESEARCH_TEST")

    def test_missing_source_binding_cannot_be_merged(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self.manifest(Path(directory)/"m1")
            value = json.loads(path.read_text())
            value["sources"] = []
            _atomic_write(path, value)
            with self.assertRaises(ValueError):
                merge_prepared_inputs([path], "RESEARCH_TEST")

    def score_fixture(self):
        spec = {"loci": [{"variant_id": "1:100:A:G", "effect_allele": "A", "weight": -0.2}]}
        sample = {"pgs1": {"calls": [{"variant_id": "1:100:A:G", "genotype_alleles": ["A", "A"], "qc_pass": True}]}}
        row = {"condition_id": "test", "status": "scored_research_only", "raw_score": -0.4, "locus_count": 1,
               "tier": None, "percentile": None, "absolute_risk": None}
        return {"results": [row]}, sample, {"test": (spec, "pgs1")}

    def test_independent_recalculation_returns_checks_not_personal_score(self):
        result, sample, models = self.score_fixture()
        checks = check_full_scores(result, sample, models)
        self.assertTrue(checks[0]["independent_recalculation_passed"])
        self.assertNotIn("raw_score", json.dumps(checks))

    def test_partial_QC_incorrect_score_missing_model_or_risk_tier_rejected(self):
        result, sample, models = self.score_fixture()
        for alteration in ({"raw_score": -0.3}, {"locus_count": 2}, {"tier": "low"}, {"percentile": 10}, {"absolute_risk": 0.1}):
            bad = {"results": [{**result["results"][0], **alteration}]}
            with self.assertRaises(ValueError):
                check_full_scores(bad, sample, models)
        sample["pgs1"]["calls"][0]["qc_pass"] = False
        with self.assertRaises(ValueError):
            check_full_scores(result, sample, models)
        with self.assertRaises(ValueError):
            check_full_scores({"results": []}, sample, models)

    def test_low_QC_not_rated_retains_no_recalculated_score(self):
        result, sample, models = self.score_fixture()
        sample["pgs1"]["calls"][0]["qc_pass"] = False
        result["results"][0].update(status="not_rated", raw_score=None)
        checks = check_full_scores(result, sample, models)
        self.assertFalse(checks[0]["complete_QC_input"])
        self.assertIsNone(checks[0]["independent_recalculation_passed"])
