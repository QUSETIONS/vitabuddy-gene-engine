"""Full disease accounting guards using synthetic metadata only."""
import copy
import json
import sys
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from run_full_disease_weight_batch_v1 import assemble_inventory, model_input_key, verify_reusable_alignment
from render_full_disease_execution_v1 import render
from rescue_fixed_model_call_partitions_v1 import partition_models, merge_vcf_partitions
from test_disease_research_tiering_v1 import fixture_model, fixture_sample
from experimental_weight_grade_v1 import grade_weights_only
from audit_full_disease_execution_v1 import apply_rescues


def inventory():
    return [{"trait_id": "health_" + str(i), "template": "健康风险"} for i in range(35)] + [{"trait_id": "mono_" + str(i), "template": "遗传病"} for i in range(31)]


class FullInventoryTests(unittest.TestCase):
    def test_partition_merge_preserves_native_duplicate_evidence(self):
        header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC"
        record = "chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0/0"
        h, rows = merge_vcf_partitions([[header, record, record], [header, record.replace("chr1", "chr2")]])
        self.assertEqual(h, [header]); self.assertEqual(rows[:2], [record, record])
        self.assertEqual(len(rows), 3)

    def test_overlapping_partitions_and_different_samples_rejected(self):
        h = "#CHROM\tPOS\tSYNTHETIC"
        line = "chr1\t10\t."
        with self.assertRaises(ValueError): merge_vcf_partitions([[h, line], [h, line]])
        with self.assertRaises(ValueError): merge_vcf_partitions([[h, line], [h + "OTHER"]])

    def test_empty_partition_does_not_duplicate_header(self):
        h = "#CHROM\tPOS\tSYNTHETIC"
        headers, _ = merge_vcf_partitions([[h], [h, "chr2\t10\t."]])
        self.assertEqual(headers, [h])

    def test_rescue_applies_only_full_verified_parent_result(self):
        summary = {"results": [{"trait_id": "synthetic", "model_locus_count": 2, "status": "caller_or_preparation_failed", "experimental_weight_grade": None}]}
        outcome = {"condition_id": "synthetic", "model_locus_count": 2, "qc_pass_call_count": 2,
            "status": "experimental_weight_band_computed", "experimental_weight_grade": "medium",
            "independent_exact_sum_checked": True, "clinical_risk_fields_null": True}
        rescue = {"condition_id": "synthetic", "result": outcome, "calling_method": "partitioned", "receipts": []}
        final = apply_rescues(summary, [rescue])
        self.assertEqual(final["computed_score_band_count"], 1)
        self.assertIsNone(summary["results"][0]["experimental_weight_grade"])
        for field, value in (("model_locus_count", 1), ("independent_exact_sum_checked", False), ("clinical_risk_fields_null", False)):
            changed = copy.deepcopy(rescue); changed["result"][field] = value
            with self.assertRaises(ValueError): apply_rescues(summary, [changed])

    def test_failed_partition_rescue_does_not_invent_grade(self):
        summary = {"results": [{"trait_id": "synthetic", "status": "caller_or_preparation_failed", "experimental_weight_grade": None}]}
        final = apply_rescues(summary, [{"condition_id": "synthetic", "receipts": [{"completed": False}]}])
        self.assertEqual(final["computed_score_band_count"], 0)
        self.assertEqual(final["results"][0]["partition_failure_count"], 1)

    def test_calling_partitions_preserve_full_set_and_never_score_subsets(self):
        model = fixture_model(); original = copy.deepcopy(model)
        partitions = partition_models(model)
        self.assertEqual(len(partitions), 2)
        self.assertEqual(model, original)
        self.assertEqual(sorted(l["variant_id"] for _, part in partitions for l in part["loci"]), sorted(l["variant_id"] for l in model["loci"]))
        self.assertEqual(sorted(l["weight"] for _, part in partitions for l in part["loci"]), sorted(l["weight"] for l in model["loci"]))
        for chrom, part in partitions:
            self.assertFalse(part["evidence"]["research_use_authorized"])
            sample = fixture_sample(); sample["calls"] = [c for c in sample["calls"] if c["variant_id"].startswith(chrom + ":")]
            self.assertIsNone(grade_weights_only(part, sample)["experimental_weight_grade"])

    def rendering_summary(self):
        items = inventory()
        for item in items: item["name_cn"] = item["trait_id"]
        return {"results": assemble_inventory(items, {}, []), "real_calling_attempted_count": 0,
            "computed_score_band_count": 0, "genotypes_exported": False, "raw_scores_exported": False}

    def test_renderer_does_not_hide_missing_diseases(self):
        text = render(self.rendering_summary())
        for item in inventory(): self.assertIn("| " + item["trait_id"] + " |", text)
        self.assertIn("不能把66行清单叫作66项已完成评分", text)

    def test_renderer_rejects_patient_values_and_inconsistent_counts(self):
        summary = self.rendering_summary(); summary["results"][0]["raw_score"] = 1
        with self.assertRaises(ValueError): render(summary)
        summary = self.rendering_summary(); summary["computed_score_band_count"] = 1
        with self.assertRaises(ValueError): render(summary)

    def test_renderer_requires_verified_band_not_clinical_risk(self):
        summary = self.rendering_summary(); summary["results"][0].update(experimental_weight_grade="high", algebraic_interval_index=80)
        with self.assertRaises(ValueError): render(summary)

    def test_legacy_model_identity_without_new_metadata(self):
        self.assertEqual(model_input_key({"model_id": "PGS002294-coordinated-GRCh38-v1", "source_provenance": {}}), "pgs002294")
        self.assertEqual(model_input_key({"model_id": "PGS005163-coordinated-GRCh38-v2", "source_provenance": {"source_pgs_id": "PGS005163"}}), "pgs005163")

    def test_conflicting_or_unrecognized_model_identity_rejected(self):
        for spec in ({"model_id": "bad"}, {"model_id": "PGS002294-coordinated-GRCh38-v1", "source_provenance": {"source_pgs_id": "PGS000050"}}):
            with self.assertRaises(ValueError): model_input_key(spec)

    def test_alignment_resume_requires_all_hashes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); original = root / "original.bam"; original.write_bytes(b"synthetic")
            reference, model = root / "reference.fa", root / "model.json"
            provenance = {"source_bam": str(original), "source_bam_size": original.stat().st_size,
                "source_bam_mtime_ns": original.stat().st_mtime_ns, "source_models": [{"sha256": "model_hash"}],
                "reference_sha256": "reference_hash", "output_BAM_sha256": "bam_hash",
                "source_BAM_modified": False, "shared_reference_modified": False}
            path = root / "alignment.provenance.private.json"; path.write_text(json.dumps(provenance))
            hashes = {model: "model_hash", reference: "reference_hash", root / "targeted.altaware.bam": "bam_hash"}
            with patch("run_full_disease_weight_batch_v1.file_sha256", side_effect=lambda p: hashes[p]):
                self.assertTrue(verify_reusable_alignment(root, {"synthetic": model}, original, reference)["output_BAM_hash_verified"])
                for key in (model, reference, root / "targeted.altaware.bam"):
                    saved = hashes[key]; hashes[key] = "changed"
                    with self.assertRaises(ValueError): verify_reusable_alignment(root, {"synthetic": model}, original, reference)
                    hashes[key] = saved
            provenance["source_bam_size"] += 1; path.write_text(json.dumps(provenance))
            with self.assertRaises(ValueError): verify_reusable_alignment(root, {"synthetic": model}, original, reference)

    def test_all_missing_are_explicit_not_low(self):
        rows = assemble_inventory(inventory(), {}, [])
        self.assertEqual(len(rows), 66)
        self.assertTrue(all(row["experimental_weight_grade"] is None and row["real_calling_attempted"] is False for row in rows))
        self.assertEqual(sum(row["status"] == "monogenic_not_run_in_PGS_batch" for row in rows), 31)

    def test_success_failure_and_admission_gap_preserved(self):
        evidence = {"health_0": {"status": "experimental_weight_band_computed", "experimental_weight_grade": "medium", "real_calling_attempted": True},
                    "health_1": {"status": "caller_or_preparation_failed", "experimental_weight_grade": None, "real_calling_attempted": True}}
        admissions = [{"condition_id": "health_2", "admitted": False, "public_error": "allele_pair_mismatch"}]
        rows = assemble_inventory(inventory(), evidence, admissions)
        self.assertEqual(rows[0]["experimental_weight_grade"], "medium")
        self.assertEqual(rows[1]["status"], "caller_or_preparation_failed")
        self.assertEqual(rows[2]["admission_failure"]["public_error"], "allele_pair_mismatch")
        self.assertEqual(len(rows), 66)

    def test_no_missing_duplicate_or_wrong_category_inventory(self):
        bad = inventory(); bad[-1] = copy.deepcopy(bad[0])
        wrong = inventory(); wrong[0]["template"] = "药物指南"
        for items in (inventory()[:-1], bad, wrong):
            with self.assertRaises(ValueError): assemble_inventory(items, {}, [])

    def test_no_unknown_or_monogenic_pgs_execution(self):
        for condition in ("unknown", "mono_0"):
            with self.assertRaises(ValueError): assemble_inventory(inventory(), {condition: {}}, [])

    def test_private_values_cannot_enter_export(self):
        for field in ("sample_id", "calls", "raw_score", "raw_score_exact_decimal"):
            with self.assertRaises(ValueError): assemble_inventory(inventory(), {"health_0": {field: "private"}}, [])

    def test_failed_model_cannot_get_grade(self):
        with self.assertRaises(ValueError):
            assemble_inventory(inventory(), {"health_0": {"status": "not_computed", "experimental_weight_grade": "low"}}, [])

    def test_metadata_not_mutated(self):
        items = inventory(); original = copy.deepcopy(items)
        assemble_inventory(items, {}, [])
        self.assertEqual(items, original)


if __name__ == "__main__": unittest.main()
