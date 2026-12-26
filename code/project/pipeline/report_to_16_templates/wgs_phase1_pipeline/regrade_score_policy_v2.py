"""Regrade existing algebraic indices without changing scores or evidence."""
import argparse
from collections import Counter
import copy
import hashlib
import json
from pathlib import Path

from score_band_policy_v2 import DEFAULT_POLICY, band_index, display_fields, policy_metadata

INDEX_FIELDS = {"score_index": "score_band",
                "estimated_engineering_index": "estimated_engineering_band",
                "algebraic_interval_index": "experimental_weight_grade"}
WEIGHT_LABELS = {"low": "权重分数低档", "medium": "权重分数中档", "high": "权重分数高档"}


def regrade_tree(value):
    """Whitelist score semantics. Never classify a count or a null score."""
    if isinstance(value, list):
        return [regrade_tree(v) for v in value]
    if not isinstance(value, dict):
        return copy.deepcopy(value)
    result = {k: regrade_tree(v) for k, v in value.items()}
    if value.get("assessment_kind") == "candidate_SNV_signal_count":
        return result
    pairs = [(k, target) for k, target in INDEX_FIELDS.items() if value.get(k) is not None]
    if value.get("assessment_kind") and "engineering_band" in value and value.get("score") is not None:
        pairs.append(("score", "engineering_band"))
    bands = {band_index(value[k]) for k, _ in pairs}
    if len(bands) > 1:
        raise ValueError("inconsistent_duplicate_score_indices")
    if bands:
        band = bands.pop()
        for _, target in pairs:
            result[target] = band
        if "experimental_grade_label" in result:
            result["experimental_grade_label"] = WEIGHT_LABELS[band]
        result["band_policy"] = DEFAULT_POLICY
        if value.get("reference_only_not_personalized") is not True:
            result.update(display_fields(band))
    lower = value.get("score_interval_index_lower")
    upper = value.get("score_interval_index_upper")
    if lower is not None and upper is not None:
        if lower > upper:
            raise ValueError("unordered_score_interval")
        lo_band, hi_band = band_index(lower), band_index(upper)
        result["interval_proven_experimental_band"] = lo_band if lo_band == hi_band else None
        result["band_policy"] = DEFAULT_POLICY
        if result.get("status") in ("full_model_band_constant_over_unknown_genotypes", "unknown_genotypes_can_change_engineering_band"):
            result["status"] = "full_model_band_constant_over_unknown_genotypes" if lo_band == hi_band else "unknown_genotypes_can_change_engineering_band"
    return result


def regrade_bundle(bundle, source_sha256):
    result = regrade_tree(bundle)
    result["regrading"] = {"source_sha256": source_sha256,
                           "policy": policy_metadata(), "scores_and_weights_changed": False,
                           "genotype_calling_rerun": False, "production_updated": False}
    if "grade_definition" in result:
        result["grade_definition"] = "configured algebraic-index display bands: low <50; medium >=50 and <70; high >=70 and <=100; not clinically calibrated"
    rows = result.get("results", [])
    counts = Counter(r["configured_risk_band"] for r in rows if r.get("configured_risk_band"))
    result["regrading"]["top_level_configured_band_counts"] = dict(counts)
    result["regrading"]["top_level_ungraded_count"] = len(rows) - sum(counts.values())
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.output.exists() or args.input.resolve() == args.output.resolve():
        raise ValueError("output_must_be_new")
    raw = args.input.read_bytes()
    result = regrade_bundle(json.loads(raw), hashlib.sha256(raw).hexdigest())
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result["regrading"], ensure_ascii=False, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
