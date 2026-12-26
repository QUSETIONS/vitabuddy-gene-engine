from __future__ import annotations

import copy
import hashlib
import json
import stat
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "wgs_phase1_pipeline"))
from research_input_manifest_v1 import ResearchManifestError, load_research_input_manifest
from research_catalog_v1 import build_research_catalog_from_registry
from run_research_scores_v1 import main, run_research_scores
import test_run_research_scores_v1 as runner_fixture
import test_disease_research_adapters_v1 as adapter_fixture


class ResearchManifestTests(unittest.TestCase):
    def write_json(self, path, value):
        raw = json.dumps(value, sort_keys=True).encode()
        path.write_bytes(raw)
        return {"path": path.name, "sha256": hashlib.sha256(raw).hexdigest()}

    def manifest(self, root):
        fixture = runner_fixture.ResearchScoreRunnerTests()
        sample = fixture.sample()
        sample_binding = self.write_json(root / "sample.json", sample)
        asset = fixture.asset()
        (root / "asset.json").write_bytes(asset)
        value = {"schema_version": "research-input-manifest-v1", "data_kind": "synthetic",
                 "deidentified": True, "sample": sample_binding,
                 "assets": [{"asset_id": "generic_asset", "path": "asset.json", "sha256": hashlib.sha256(asset).hexdigest()}]}
        self.write_json(root / "manifest.json", value)
        return value, fixture

    def test_changed_sample_asset_and_duplicate_binding_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            value, _ = self.manifest(root)
            load_research_input_manifest(root / "manifest.json")
            for target in ("sample.json", "asset.json"):
                original = (root / target).read_bytes()
                (root / target).write_bytes(original + b" ")
                with self.assertRaises(ResearchManifestError):
                    load_research_input_manifest(root / "manifest.json")
                (root / target).write_bytes(original)
            value["assets"].append(value["assets"][0])
            self.write_json(root / "manifest.json", value)
            with self.assertRaises(ResearchManifestError):
                load_research_input_manifest(root / "manifest.json")

    def test_research_manifest_verifies_source_files_in_owning_environment(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            value, fixture = self.manifest(root)
            sample = fixture.sample()
            sample["input_kind"] = value["data_kind"] = "deidentified_research"
            source = {"input_key": "generic"}
            for role in ("callset", "reference"):
                raw = ("synthetic-test-" + role).encode()
                (root / role).write_bytes(raw)
                digest = hashlib.sha256(raw).hexdigest()
                sample["generic"][role + "_sha256"] = digest
                source[role] = {"path": role, "sha256": digest}
            value["sample"] = self.write_json(root / "sample.json", sample)
            self.write_json(root / "manifest.json", value)
            with self.assertRaisesRegex(ResearchManifestError, "require_source"):
                load_research_input_manifest(root / "manifest.json")
            value["sources"] = [source]
            self.write_json(root / "manifest.json", value)
            loaded, _, _ = load_research_input_manifest(root / "manifest.json")
            self.assertEqual(loaded["input_kind"], "deidentified_research")
            (root / "reference").write_bytes(b"changed")
            with self.assertRaisesRegex(ResearchManifestError, "source_file_hash"):
                load_research_input_manifest(root / "manifest.json")

    def test_cli_detail_never_leaks_into_aggregate_and_outputs_are_private(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            _, fixture = self.manifest(root)
            self.write_json(root / "catalog.json", fixture.catalog())
            args = ["--catalog", str(root / "catalog.json"), "--input-manifest", str(root / "manifest.json"),
                    "--output", str(root / "summary.json"), "--detail-output", str(root / "detail.json")]
            self.assertEqual(main(args), 0)
            summary = json.loads((root / "summary.json").read_text())
            detail = json.loads((root / "detail.json").read_text())
            self.assertIsNone(summary["results"])
            self.assertFalse(summary["case_level_data_included"])
            self.assertTrue(detail["case_level_data_included"])
            self.assertEqual(detail["results"][0]["raw_score"], 0.5)
            self.assertNotIn("SYNTHETIC", (root / "summary.json").read_text())
            self.assertNotIn("SYNTHETIC", (root / "detail.json").read_text())
            self.assertEqual(stat.S_IMODE((root / "detail.json").stat().st_mode), 0o600)
            original = (root / "sample.json").read_bytes()
            args[args.index("--output") + 1] = str(root / "sample.json")
            self.assertEqual(main(args), 2)
            self.assertEqual((root / "sample.json").read_bytes(), original)

    def test_two_generic_models_are_calculated_by_configuration_only(self):
        fixture = runner_fixture.ResearchScoreRunnerTests()
        sample = fixture.sample()
        registry = {"schema_version": "health-risk-model-registry-v2", "inventory": {}}
        policy = {"schema_version": "disease-algorithm-catalog-v1", "plugins": []}
        assets = {}
        for number, weight in ((1, 0.5), (2, -0.25)):
            name = "synthetic_condition_" + str(number)
            spec = fixture.model_spec()
            spec.update(condition_id=name, model_id="synthetic-model-" + str(number))
            spec["loci"][0].update(weight=weight, effect_allele="G" if number == 1 else "A")
            asset = json.dumps(spec, sort_keys=True).encode()
            digest = hashlib.sha256(asset).hexdigest()
            registry["inventory"][name] = {"relative_genetic_risk": {"status": "research_candidate_only", "candidate": {"model_id": spec["model_id"], "scoring_file_sha256": digest}}}
            policy["plugins"].append({"condition_id": name, "model_id": spec["model_id"], "model_version": "1", "plugin_state": "research_only", "adapter_id": "generic_additive", "asset_id": name, "input_key": name, "score_asset_sha256": digest})
            sample[name] = copy.deepcopy(sample["generic"])
            assets[name] = asset
        catalog = build_research_catalog_from_registry(registry, policy)
        result = run_research_scores(catalog, sample, assets, detail=True)
        self.assertEqual([r["raw_score"] for r in result["results"]], [0.5, -0.25])
        self.assertEqual(result["condition_count"], 2)

    def test_cli_rejects_non_object_catalog_without_writing_output(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self.manifest(root)
            self.write_json(root / "catalog.json", [])
            self.assertEqual(main(["--catalog", str(root / "catalog.json"),
                                   "--input-manifest", str(root / "manifest.json"),
                                   "--output", str(root / "summary.json")]), 2)
            self.assertFalse((root / "summary.json").exists())

    def test_actual_registry_and_ckb_asset_run_end_to_end_with_synthetic_calls(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixture = adapter_fixture.DiseaseResearchAdapterTests()
            asset, section = fixture.ckb_inputs()
            sample = {"sample_id": "SYNTHETIC", "input_kind": "synthetic", "ckb_prs4": section}
            sample_binding = self.write_json(root / "sample.json", sample)
            (root / "ckb.tsv").write_bytes(asset)
            manifest = {"schema_version": "research-input-manifest-v1", "data_kind": "synthetic", "deidentified": True,
                        "sample": sample_binding, "assets": [{"asset_id": "ckb_prs4", "path": "ckb.tsv", "sha256": hashlib.sha256(asset).hexdigest()}]}
            self.write_json(root / "manifest.json", manifest)
            config = ROOT / "wgs_phase1_pipeline/config/disease_algorithm_catalog_v1.json"
            self.assertEqual(main(["--catalog", str(config), "--input-manifest", str(root / "manifest.json"),
                                   "--output", str(root / "summary.json"), "--detail-output", str(root / "detail.json"),
                                   "--catalog-output", str(root / "generated.json")]), 0)
            summary = json.loads((root / "summary.json").read_text())
            self.assertEqual(summary["condition_count"], 35)
            self.assertEqual(summary["plugin_count"], 36)
            self.assertEqual(summary["scored_research_only_count"], 1)
            self.assertEqual(summary["not_rated_count"], 35)
            rows = json.loads((root / "detail.json").read_text())["results"]
            scored = next(row for row in rows if row["status"] == "scored_research_only")
            import ckb_prs4_breast_research as ckb
            expected = ckb.score_ckb_prs4_research(asset, section, min_gq=20, min_depth=10, qc_policy_reference="synthetic-QC")
            self.assertAlmostEqual(scored["raw_score"], expected["raw_weighted_score"])
