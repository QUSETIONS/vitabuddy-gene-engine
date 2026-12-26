import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from audit_pgs_coordinate_revision_v1 import revision_targets, compare_unchanged, bound_section
from prepare_research_bam_input_v1 import file_sha256


class CoordinateRevisionTests(unittest.TestCase):
    def models(self):
        old = {"condition_id": "test", "genome_build": "GRCh38",
               "input_qc_policy": {"min_depth": 10}, "missing_policy": "require_all",
               "source_provenance": {"source_pgs_id": "PGS_TEST", "source_score_sha256": "a"*64,
                                     "reference_sha256": "b"*64},
               "loci": [{"variant_id": "1:10:A:G", "effect_allele": "G", "weight": -0.1},
                        {"variant_id": "2:20:CT:C", "effect_allele": "C", "weight": 0.2}]}
        new = copy.deepcopy(old)
        new["loci"][1]["variant_id"] = "2:20:C:CT"
        return old, new

    def sections(self):
        base = {"sample_id": "RESEARCH_TEST", "genome_build": "GRCh38",
                "reference_sha256": "b"*64, "qc_policy_reference": "unchanged"}
        call = {"variant_id": "1:10:A:G", "reference_allele": "A", "alternate_allele": "G",
                "genotype_alleles": ["A", "G"], "qc_pass": True}
        old_call = {**call, "variant_id": "2:20:CT:C", "reference_allele": "CT", "alternate_allele": "C",
                    "genotype_alleles": ["CT", "C"]}
        new_call = {**call, "variant_id": "2:20:C:CT", "reference_allele": "C", "alternate_allele": "CT",
                    "genotype_alleles": ["C", "C"]}
        return {**base, "calls": [call, old_call]}, {**base, "calls": [copy.deepcopy(call), new_call]}

    def test_changed_bindings_excluded_from_genotype_comparison(self):
        a, b = self.models()
        targets = revision_targets(a, b)
        self.assertEqual(tuple(len(x) for x in targets), (1, 1, 1))
        left, right = self.sections()
        counts = compare_unchanged(left, right, *targets)
        self.assertEqual(counts["both_qualified_calls"], 1)
        self.assertTrue(counts["both_qualified_genotype_agreement"])
        self.assertNotIn("genotype_alleles", str(counts))

    def test_source_reference_QC_and_locus_count_changes_rejected(self):
        a, b = self.models()
        for key, value in (("genome_build", "GRCh37"), ("input_qc_policy", {"min_depth": 1}),
                           ("missing_policy", "allow_partial"), ("loci", b["loci"][:1])):
            altered = copy.deepcopy(b)
            altered[key] = value
            with self.assertRaises(ValueError):
                revision_targets(a, altered)
        b["source_provenance"]["source_score_sha256"] = "c"*64
        with self.assertRaises(ValueError):
            revision_targets(a, b)

    def test_weight_and_direction_changes_at_either_group_rejected(self):
        a, b = self.models()
        for index in (0, 1):
            for field, value in (("weight", 0.999), ("effect_allele", "T")):
                changed = copy.deepcopy(b)
                changed["loci"][index][field] = value
                with self.assertRaises(ValueError):
                    revision_targets(a, changed)

    def test_duplicate_model_or_duplicate_extra_call_rejected(self):
        a, b = self.models()
        b["loci"].append(b["loci"][0])
        with self.assertRaises(ValueError):
            revision_targets(a, b)
        a, b = self.models()
        targets = revision_targets(a, b)
        left, right = self.sections()
        right["calls"].append(right["calls"][0])
        with self.assertRaises(ValueError):
            compare_unchanged(left, right, *targets)
        right["calls"][-1] = {**right["calls"][0], "variant_id": "3:30:A:G"}
        with self.assertRaises(ValueError):
            compare_unchanged(left, right, *targets)

    def test_discordant_unchanged_genotypes_and_lost_QC_reported(self):
        a, b = self.models()
        left, right = self.sections()
        targets = revision_targets(a, b)
        right["calls"][0]["genotype_alleles"] = ["G", "G"]
        self.assertEqual(compare_unchanged(left, right, *targets)["both_qualified_genotype_discordant_count"], 1)
        right["calls"][0]["qc_pass"] = False
        counts = compare_unchanged(left, right, *targets)
        self.assertEqual(counts["no_longer_qualified_calls"], 1)
        self.assertEqual(counts["both_qualified_calls"], 0)

    def test_sample_or_calling_policy_change_rejected(self):
        a, b = self.models()
        left, right = self.sections()
        right["qc_policy_reference"] = "relaxed"
        with self.assertRaises(ValueError):
            compare_unchanged(left, right, *revision_targets(a, b))

    def test_hashed_section_binding_and_sample_tampering(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model = root/"model.json"
            model.write_text("{}")
            sample = root/"sample.json"
            section = self.sections()[0]
            sample.write_text(json.dumps({"sample_id": section["sample_id"],
                                         "input_kind": "deidentified_research", "pgs_test": section}))
            manifest = {"schema_version": "research-input-manifest-v1", "deidentified": True,
                        "data_kind": "deidentified_research",
                        "sample": {"path": "sample.json", "sha256": file_sha256(sample)},
                        "assets": [{"path": "model.json", "sha256": file_sha256(model)}]}
            (root/"input-manifest.json").write_text(json.dumps(manifest))
            self.assertEqual(bound_section(root, file_sha256(model), "pgs_test"), section)
            sample.write_text("{}")
            with self.assertRaises(ValueError):
                bound_section(root, file_sha256(model), "pgs_test")

    def test_bound_model_content_not_only_manifest_hash_is_verified(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model = root/"model.json"
            model.write_text("{}")
            expected = file_sha256(model)
            manifest = {"schema_version": "research-input-manifest-v1", "deidentified": True,
                        "data_kind": "deidentified_research", "assets": [{"path": "model.json", "sha256": expected}]}
            (root/"input-manifest.json").write_text(json.dumps(manifest))
            model.write_text('{"tampered":true}')
            with self.assertRaises(ValueError):
                bound_section(root, expected, "pgs_test")
