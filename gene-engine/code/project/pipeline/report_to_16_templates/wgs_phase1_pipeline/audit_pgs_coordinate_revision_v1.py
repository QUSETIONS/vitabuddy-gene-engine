"""Audit a fixed-PGS coordinate revision without reusing or exporting genotypes.

An old model is read as a historical snapshot, never admitted for scoring.
Only unchanged loci are compared. Changed bindings require fresh calls.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

from compare_pgs_input_batches_v1 import compare_sections
from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write


def revision_targets(before, after):
    for field in ("condition_id", "genome_build", "input_qc_policy", "missing_policy"):
        if before[field] != after[field]:
            raise ValueError("revision_changed_model_or_QC_scope")
    for field in ("source_pgs_id", "source_score_sha256", "reference_sha256"):
        if before["source_provenance"][field] != after["source_provenance"][field]:
            raise ValueError("revision_changed_original_source_or_reference")
    def index(model):
        rows = {row["variant_id"]: row for row in model["loci"]}
        if len(rows) != len(model["loci"]):
            raise ValueError("duplicate_model_locus")
        return rows
    previous, current = index(before), index(after)
    if len(previous) != len(current):
        raise ValueError("revision_dropped_or_added_loci")
    common = previous.keys() & current.keys()
    if any(previous[key] != current[key] for key in common):
        raise ValueError("revision_changed_unchanged_locus_weight_or_direction")
    def signed_effects(rows, ids):
        return Counter((rows[k]["weight"], rows[k]["effect_allele"]) for k in ids)
    if signed_effects(previous, previous.keys()-common) != signed_effects(current, current.keys()-common):
        raise ValueError("revision_changed_revised_locus_weights_or_effect_labels")
    return set(common), set(previous)-common, set(current)-common


def compare_unchanged(before, after, unchanged, old_changed, new_changed):
    for section, allowed in ((before, unchanged | old_changed), (after, unchanged | new_changed)):
        ids = [row["variant_id"] for row in section["calls"]]
        if len(set(ids)) != len(ids) or not set(ids).issubset(allowed):
            raise ValueError("duplicate_or_extra_input_call")
    if any(before.get(key) != after.get(key) for key in
           ("sample_id", "genome_build", "reference_sha256", "qc_policy_reference")):
        raise ValueError("revision_changed_sample_reference_or_calling_policy")
    left = {**before, "calls": [c for c in before["calls"] if c["variant_id"] in unchanged]}
    right = {**after, "calls": [c for c in after["calls"] if c["variant_id"] in unchanged]}
    return compare_sections(left, right)


def bound_section(directory, expected_model_hash, key):
    manifest = json.loads((directory/"input-manifest.json").read_text())
    if (manifest.get("schema_version") != "research-input-manifest-v1"
            or manifest.get("deidentified") is not True
            or manifest.get("data_kind") != "deidentified_research"):
        raise ValueError("invalid_revision_input_manifest")
    assets = manifest["assets"]
    if len(assets) != 1 or assets[0]["sha256"] != expected_model_hash:
        raise ValueError("revision_input_not_bound_to_expected_model")
    asset_path = Path(assets[0]["path"])
    if not asset_path.is_absolute():
        asset_path = directory/asset_path
    if file_sha256(asset_path) != expected_model_hash:
        raise ValueError("revision_bound_model_hash_mismatch")
    binding = manifest["sample"]
    path = Path(binding["path"])
    if not path.is_absolute():
        path = directory/path
    if file_sha256(path) != binding["sha256"]:
        raise ValueError("revision_sample_hash_mismatch")
    sample = json.loads(path.read_text())
    if sample["input_kind"] != "deidentified_research" or sample[key]["sample_id"] != sample["sample_id"]:
        raise ValueError("revision_section_identity_mismatch")
    return sample[key]


def audit(before_batch, after_batch, before_model, after_model):
    old = json.loads(before_model.read_text())
    new = json.loads(after_model.read_text())
    unchanged, old_changed, new_changed = revision_targets(old, new)
    old_hash, new_hash = file_sha256(before_model), file_sha256(after_model)
    key = new["source_provenance"]["source_pgs_id"].lower()
    total = Counter()
    revised = {identifier: Counter() for identifier in sorted(new_changed)}
    samples = sorted(p for p in after_batch.glob("RESEARCH_*") if p.is_dir())
    if not samples or not (after_batch/"batch.summary.json").exists():
        raise ValueError("revision_batch_not_complete")
    for sample in samples:
        previous_dir, current_dir = before_batch/sample.name/key, sample/key
        previous = bound_section(previous_dir, old_hash, key)
        current = bound_section(current_dir, new_hash, key)
        if previous["sample_id"] != sample.name or current["sample_id"] != sample.name:
            raise ValueError("revision_directory_identity_mismatch")
        # Require the same physical BAM and caller, not merely the same alias.
        a, b = (json.loads((d/"commands.json").read_text()) for d in (previous_dir, current_dir))
        if a["model_sha256"] != old_hash or b["model_sha256"] != new_hash:
            raise ValueError("revision_caller_model_hash_mismatch")
        for field in ("bam_size", "bam_mtime_ns", "freebayes_binary_sha256", "qc_policy_reference"):
            if a[field] != b[field]:
                raise ValueError("revision_changed_BAM_or_caller")
        def bam_path(commands):
            matches = [c[-1] for c in commands if c[:2] == ["samtools", "quickcheck"]]
            if len(matches) != 1:
                raise ValueError("revision_missing_unique_BAM_preflight")
            return matches[0]
        if bam_path(a["commands"]) != bam_path(b["commands"]):
            raise ValueError("revision_changed_BAM_path")
        counts = compare_unchanged(previous, current, unchanged, old_changed, new_changed)
        total.update({k: v for k, v in counts.items() if type(v) is int})
        calls = {c["variant_id"]: c for c in current["calls"]}
        for identifier, counter in revised.items():
            call = calls.get(identifier)
            counter["fresh_qualified" if call is not None and call["qc_pass"]
                    else "fresh_low_QC" if call is not None else "fresh_uncalled"] += 1
    return {"schema_version": "PGS-coordinate-revision-audit-v1", "sample_count": len(samples),
            "condition_id": new["condition_id"], "before_model_sha256": old_hash,
            "after_model_sha256": new_hash, "unchanged_model_loci": len(unchanged),
            "changed_model_loci": len(new_changed), "unchanged_call_comparison_totals": dict(total),
            "unchanged_qualified_genotypes_agree": total["both_qualified_genotype_discordant_count"] == 0,
            "revised_binding_QC_totals": {k: dict(v) for k, v in revised.items()},
            "old_revised_calls_reused": False, "case_level_data_included": False,
            "sample_id_included": False, "genotypes_included": False, "raw_scores_included": False,
            "scope": "historical_snapshot_QC_comparison_not_scoring_of_revoked_model"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before-batch", "after-batch", "before-model", "after-model", "output"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError("revision_audit_output_exists")
    summary = audit(args.before_batch, args.after_batch, args.before_model, args.after_model)
    _atomic_write(args.output, summary)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
