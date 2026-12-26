"""Bind verified genetic-only results to 16 isolated template previews.

This is a research adapter, not a production renderer. Other template domains
remain byte-identical. Legacy health-risk levels and conclusions are removed
from the preview, including diseases without a new score. Clinical fields stay
null. Private templates/results must remain in their owning environment.
"""
from __future__ import annotations

import argparse
from collections import Counter
import copy
from decimal import Decimal
import hashlib
import json
import os
from pathlib import Path

from pgs_reference_distribution_v1 import SCOPE
from run_genetic_only_round_v1 import SCHEMA
from run_research_scores_v1 import _atomic_write


PREVIEW_SCHEMA = "genetic-only-16-template-preview-v1"
BACKGROUND_FIELDS = ("age", "sex", "region", "lifestyle", "population_assignment", "anatomy")


def make_assessment(row=None):
    base = {"schema_version": PREVIEW_SCHEMA, "scope": SCOPE,
            "background_status": "deferred_by_request", "background_used_in_score": False,
            "tier": None, "absolute_risk": None, "comprehensive_research_tier": None,
            "allow_user_delivery": False, "genetic_score": None, "reference_band": None,
            "status": "not_computed", "reason": "no_genetic_only_result_for_condition",
            "display_label": "本轮未计算", "explanation": "本轮没有该病种的遗传评分结果，不沿用旧等级。"}
    if row is None:
        return base
    result = row["result"]
    if result.get("schema_version") != SCHEMA or result.get("scope") != SCOPE or result.get("allow_user_delivery") is not False:
        raise ValueError("not_a_private_genetic_only_result")
    background = result.get("background", {})
    if background.get("status") != "deferred_by_request" or background.get("used_in_score") is not False or any(background.get(k) is not None for k in BACKGROUND_FIELDS):
        raise ValueError("background_not_deferred")
    if any(result.get(k) is not None for k in ("tier", "absolute_risk", "comprehensive_research_tier", "assessment")):
        raise ValueError("clinical_or_comprehensive_fields_must_be_null")
    provenance = row.get("provenance", {})
    for field in ("manifest_sha256", "model_file_sha256"):
        value = provenance.get(field)
        if not isinstance(value, str) or len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
            raise ValueError("missing_score_provenance_binding")
    score = result["score"]
    base["provenance"] = {k: provenance[k] for k in ("manifest_sha256", "model_file_sha256", "input_key")}
    base["model_id"] = score.get("model_id")
    if score.get("status") != "scored_research_only":
        if result.get("exploratory_reference_band") is not None or score.get("raw_score") is not None:
            raise ValueError("unscored_result_cannot_have_score_or_band")
        base.update(status="not_scored", reason="full_genetic_score_unavailable",
                    display_label="暂未评分", explanation="评分所需位点或质量未全部满足；不补零，不沿用旧等级。")
        return base
    exact = score.get("raw_score_exact_decimal")
    if not isinstance(exact, str) or not Decimal(exact).is_finite():
        raise ValueError("invalid_complete_exact_score")
    base.update(status="genetic_score_only", reason="reference_band_unavailable",
                genetic_score=exact, display_label="遗传分数已计算",
                explanation="已计算完整遗传分数，暂未形成可用的参照档位；个人背景未参与。")
    band = result.get("exploratory_reference_band")
    if band is not None:
        if band not in {"low", "medium", "high"} or not result.get("comparison") or not result.get("band_policy"):
            raise ValueError("reference_band_requires_bound_comparison_and_policy")
        base.update(status="genetic_reference_band", reason="exploratory_reference_position_only",
                    reference_band=band,
                    display_label=f"遗传分数参照{dict(low='低', medium='中', high='高')[band]}档",
                    explanation="仅表示遗传分数在指定公开参照中的位置；不是当前患病概率、综合风险或诊断。个人背景未参与。")
        base["reference_sha256"] = result["comparison"]["reference_sha256"]
        base["population_label"] = result["band_policy"]["population_label"]
    return base


def build_case_preview(templates, rows, *, health_condition_ids=None):
    if len(templates) != 16:
        raise ValueError("exactly_16_templates_required")
    results = {}
    for row in rows:
        condition = row["result"]["condition_id"]
        if condition in results:
            raise ValueError("duplicate_condition_result")
        results[condition] = make_assessment(row)
    health_files = [name for name, raw in templates.items() if "health_risk" in json.loads(raw)]
    if len(health_files) != 1:
        raise ValueError("exactly_one_health_risk_template_required")
    name = health_files[0]
    health = json.loads(templates[name])
    excluded = 0
    if health_condition_ids is not None:
        allowed = set(health_condition_ids)
        if not allowed or results.keys() - allowed:
            raise ValueError("result_outside_current_disease_registry")
        original = [t["trait_id"] for c in health["health_risk"]["categories"] for t in c["traits"]]
        if allowed - set(original) or len(original) != len(set(original)):
            raise ValueError("source_health_template_missing_or_duplicate_registry_condition")
        categories = []
        for category in health["health_risk"]["categories"]:
            before = len(category["traits"])
            category["traits"] = [t for t in category["traits"] if t["trait_id"] in allowed]
            excluded += before - len(category["traits"])
            if "count" in category:
                category["count"] = len(category["traits"])
            if category["traits"]:
                categories.append(category)
        health["health_risk"]["categories"] = categories
        if "count" in health["health_risk"]:
            health["health_risk"]["count"] = len(allowed)
    seen = set()
    counts = Counter()
    for category in health["health_risk"]["categories"]:
        for trait in category["traits"]:
            condition = trait.get("trait_id")
            if not isinstance(condition, str) or not condition or condition in seen:
                raise ValueError("missing_or_duplicate_health_condition")
            seen.add(condition)
            assessment = copy.deepcopy(results.get(condition, make_assessment()))
            # These legacy fields are the actual existing template display keys.
            # They cannot retain a high/medium/low label or old risk conclusion.
            trait["level"] = None
            trait["analysis"] = assessment["explanation"]
            trait["genetic_assessment"] = assessment
            counts[assessment["status"]] += 1
    if results.keys() - seen:
        raise ValueError("scored_condition_missing_from_health_template")
    health["_genetic_preview"] = {"schema_version": PREVIEW_SCHEMA, "scope": SCOPE,
                                  "allow_user_delivery": False, "legacy_health_levels_disabled": True,
                                  "production_template_semantics_admitted": False}
    output = dict(templates)
    output[name] = json.dumps(health, ensure_ascii=False, indent=2).encode("utf-8")
    return output, {"template_count": 16, "unchanged_non_health_templates": 15,
                    "health_condition_count": len(seen), "assessment_status_counts": dict(counts),
                    "excluded_legacy_non_disease_health_items": excluded,
                    "legacy_health_levels_remaining": 0, "personal_or_comprehensive_tiers_generated": 0,
                    "background_status": "deferred_by_request", "allow_user_delivery": False}


def run_preview(round_path, bindings_path, output_directory):
    raw = round_path.read_bytes()
    bindings = json.loads(bindings_path.read_text())
    if hashlib.sha256(raw).hexdigest() != bindings["round_private_sha256"]:
        raise ValueError("round_private_hash_mismatch")
    round_data = json.loads(raw)
    if round_data.get("schema_version") != SCHEMA or round_data.get("scope") != SCOPE:
        raise ValueError("invalid_private_round")
    groups = {}
    for row in round_data["results"]:
        groups.setdefault(row["private_sample_alias"], []).append(row)
    cases = bindings["cases"]
    registry_binding = bindings.get("health_condition_registry")
    if not isinstance(registry_binding, dict):
        raise ValueError("current_health_condition_registry_binding_required")
    registry_raw = Path(registry_binding["path"]).read_bytes()
    if hashlib.sha256(registry_raw).hexdigest() != registry_binding["sha256"]:
        raise ValueError("health_condition_registry_hash_mismatch")
    registry = json.loads(registry_raw)
    if registry.get("schema_version") != "health-risk-model-registry-v2" or not isinstance(registry.get("inventory"), dict):
        raise ValueError("invalid_health_condition_registry")
    allowed_conditions = set(registry["inventory"])
    if len({c["private_sample_alias"] for c in cases}) != len(cases) or {c["private_sample_alias"] for c in cases} != set(groups):
        raise ValueError("case_bindings_must_cover_each_private_alias_once")
    # Validate all cases before creating output; no account linkage is inferred.
    prepared = []
    for case in cases:
        directory = Path(case["template_directory"]).resolve()
        trace_path = Path(case["alignment_provenance"])
        if trace_path.parent.name != case["private_sample_alias"]:
            raise ValueError("alignment_trace_alias_mismatch")
        trace_raw = trace_path.read_bytes()
        if hashlib.sha256(trace_raw).hexdigest() != case["alignment_provenance_sha256"]:
            raise ValueError("alignment_trace_hash_mismatch")
        trace = json.loads(trace_raw)
        bam = Path(trace["source_bam"]).resolve()
        # A project file-path linkage is not authenticated clinical/account ID.
        run_root = bam.parents[2]
        if directory != run_root / "final_v2" / "filled_templates":
            raise ValueError("template_directory_not_bound_to_source_run")
        stat = bam.stat()
        if stat.st_size != trace["source_bam_size"] or stat.st_mtime_ns != trace["source_bam_mtime_ns"]:
            raise ValueError("source_bam_changed_since_alignment_trace")
        rows = groups[case["private_sample_alias"]]
        for row in rows:
            manifest_raw = Path(row["provenance"]["manifest"]).read_bytes()
            if hashlib.sha256(manifest_raw).hexdigest() != row["provenance"]["manifest_sha256"]:
                raise ValueError("score_manifest_changed")
            manifest = json.loads(manifest_raw)
            sample_path = Path(manifest["sample"]["path"])
            if not sample_path.is_absolute():
                sample_path = Path(row["provenance"]["manifest"]).parent / sample_path
            sample_raw = sample_path.read_bytes()
            if hashlib.sha256(sample_raw).hexdigest() != manifest["sample"]["sha256"]:
                raise ValueError("score_sample_changed")
            if json.loads(sample_raw)["sample_id"] != case["private_sample_alias"]:
                raise ValueError("score_sample_alias_mismatch")
        templates = {p.name: p.read_bytes() for p in directory.glob("*.json")}
        previews, summary = build_case_preview(templates, rows, health_condition_ids=allowed_conditions)
        prepared.append((case, templates, previews, summary))
    os.umask(0o077)
    output_directory.mkdir(mode=0o700, parents=True, exist_ok=False)
    receipts = []
    for index, (case, templates, previews, summary) in enumerate(prepared, 1):
        directory = output_directory / f"case_{index:02d}"
        directory.mkdir(mode=0o700)
        files = []
        for name, raw in previews.items():
            with (directory / name).open("xb") as stream:
                stream.write(raw)
            files.append({"filename": name, "source_sha256": hashlib.sha256(templates[name]).hexdigest(),
                          "preview_sha256": hashlib.sha256(raw).hexdigest()})
        _atomic_write(directory / "preview.private.manifest.json", {
            "private_sample_alias": case["private_sample_alias"], "files": files,
            "alignment_provenance_sha256": case["alignment_provenance_sha256"],
            "health_condition_registry_sha256": registry_binding["sha256"],
            "file_path_linkage_only_not_verified_account_identity": True, **summary})
        receipts.append(summary)
    summary = {"schema_version": PREVIEW_SCHEMA, "scope": SCOPE, "case_count": len(receipts),
               "template_count": 16 * len(receipts),
               "unchanged_non_health_templates": 15 * len(receipts),
               "legacy_health_levels_remaining": 0, "allow_user_delivery": False,
               "background_status": "deferred_by_request", "genotypes_included": False,
               "individual_scores_or_percentiles_included": False, "sample_identifiers_included": False,
               "personal_or_comprehensive_tiers_generated": 0}
    summary["health_condition_count_per_case"] = len(allowed_conditions)
    summary["excluded_legacy_non_disease_health_items"] = sum(r["excluded_legacy_non_disease_health_items"] for r in receipts)
    summary["health_condition_registry_sha256"] = registry_binding["sha256"]
    summary["production_template_semantics_admitted"] = False
    counts = Counter()
    for receipt in receipts:
        counts.update(receipt["assessment_status_counts"])
    summary["assessment_status_counts"] = dict(counts)
    _atomic_write(output_directory / "technical.summary.json", summary)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--round-private", required=True, type=Path)
    parser.add_argument("--bindings", required=True, type=Path)
    parser.add_argument("--output-directory", required=True, type=Path)
    args = parser.parse_args(argv)
    print(json.dumps(run_preview(args.round_private, args.bindings, args.output_directory), ensure_ascii=False))


if __name__ == "__main__":
    main()
