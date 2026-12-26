#!/usr/bin/env python3
"""Create local review drafts from legacy 16-template upload bundles.

This is a safety migration, not a clinical reinterpretation. Existing packages
remain untouched; do not upload the drafts without medical and product review.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any


PIPELINE_DIR = Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"
sys.path.insert(0, str(PIPELINE_DIR))

from report_grading_v3 import ALGORITHM_VERSION, RESULT_TYPES, grade_report_item  # noqa: E402


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def safe_record_count(item: dict[str, Any]) -> int:
    trace = item.get("evidence_traceability") or {}
    return max(
        0,
        int(trace.get("key_evidence_variant_count") or 0),
        int(trace.get("supporting_evidence_available_count") or 0),
        len(item.get("detected_variants_for_user") or []),
    )


def regrade_item(item: dict[str, Any], template_name: str) -> dict[str, Any]:
    """Replace all display claims; keep only non-claim source metadata."""
    result = copy.deepcopy(item)
    old_trace = result.get("evidence_traceability") or {}
    grading = grade_report_item(template_name, observed_record_count=safe_record_count(result))
    name = str(result.get("display_trait_name") or result.get("trait_name_cn") or result.get("trait_id") or "本项目")
    level = grading["display_level"]
    summary = f"{name}：{level}。"
    reason = f"{grading['reason']} {grading['boundary']}"

    result.update({
        "current_label": grading["finding_status"],
        "level": level,
        "level_category": "",
        "level_score": None,
        "customer_summary": summary,
        "why_level": reason,
        "template_item_conclusion": summary,
        "template_item_explanation": reason,
        "reporting_boundary": grading["boundary"],
        "recommendation": grading["recommendation"],
        "associated_condition_or_tendency": f"{name}：{grading['result_type']} 项目，当前不提供个人风险等级。",
        "detected_variants_for_user": [],
        "knowledge_base_inputs": {
            "generation_input": "",
            "validation_input": "",
            "same_bundle_reused": False,
        },
        "knowledge_base_validation": {
            "verdict": "manual_review",
            "verdict_reason": "旧版数量分级已撤销；本次仅迁移展示语义，尚未完成独立临床判读。",
            "manual_review_flags": ["legacy_region_burden_is_not_personal_disease_risk"],
        },
        "evidence_traceability": {
            "source_dbs": list(old_trace.get("source_dbs") or []),
            "key_evidence_variant_count": 0,
            "key_variants_preview": [],
            "supporting_evidence_available_count": 0,
            "evidence_display_kind": "context_only",
            "legacy_observed_record_count": grading["observed_record_count"],
            "decision_summary": {
                "finding_status": grading["finding_status"],
                "personal_risk_estimated": False,
                "independent_clinical_review": False,
            },
        },
        "user_interpretation": {
            "level_display": level,
            "level_category": "",
            "level_score": None,
            "level_scale": {},
            "level_type": grading["result_type"],
            "result_semantic_type": grading["result_type"],
            "result_semantic_label": level,
            "why_this_level": reason,
            "boundary": grading["boundary"],
            "recommendation": grading["recommendation"],
            "associated_condition_or_tendency": f"{name}：当前未形成个人医学等级。",
            "detected_variants": [],
            "evidence_display": {"kind": "context_only", "key_variant_count": 0, "key_preview_count": 0},
        },
        "semantic_grading": grading,
    })
    return result


def regrade_template(payload: dict[str, Any], case_id: str) -> dict[str, Any]:
    if payload.get("case_id") != case_id:
        raise ValueError(f"Case mismatch: expected {case_id}, got {payload.get('case_id')}")
    template_name = payload.get("template_name")
    if template_name not in RESULT_TYPES:
        raise ValueError(f"Unknown template: {template_name}")
    items = payload.get("items")
    if not isinstance(items, list) or not items:
        raise ValueError(f"Empty or invalid template: {template_name}")
    result = copy.deepcopy(payload)
    result["items"] = [regrade_item(item, template_name) for item in items]
    result["output_rule"] = "Historical region-count grades removed; category-specific v3 review draft only"
    result["source_packets"] = {}
    result["knowledge_base_reused_twice"] = False
    result["knowledge_base_validation_counts"] = {"manual_review": len(items)}
    result["frontend_contract"] = {
        "version": "gene-report-semantic-v3-review-draft",
        "clinical_status": "not_for_upload",
        "scientific_level_mode": "category_specific_no_unvalidated_risk",
    }
    result["semantic_grading"] = {
        "algorithm_version": ALGORITHM_VERSION,
        "clinical_status": "not_for_upload",
        "source_is_partial_evidence_preview": True,
        "personal_risk_estimated": False,
    }
    return result


def build_drafts(input_root: Path, output_root: Path, cases: list[str]) -> dict[str, Any]:
    if output_root.exists():
        raise FileExistsError(f"Refusing to overwrite: {output_root}")
    prepared: dict[str, list[tuple[Path, dict[str, Any], str]]] = {}
    counts: dict[str, dict[str, int]] = {}
    for case in cases:
        source_dir = input_root / case / "server_upload_16_json"
        paths = sorted(source_dir.glob("template_*.json"))
        if len(paths) != 16:
            raise ValueError(f"Expected 16 templates for {case}, got {len(paths)}")
        rows: list[tuple[Path, dict[str, Any], str]] = []
        statuses: Counter[str] = Counter()
        names: set[str] = set()
        for path in paths:
            payload = json.loads(path.read_text(encoding="utf-8"))
            draft = regrade_template(payload, case)
            name = str(draft["template_name"])
            if name in names:
                raise ValueError(f"Duplicate category in {case}: {name}")
            names.add(name)
            statuses.update(item["current_label"] for item in draft["items"])
            rows.append((path, draft, sha256_file(path)))
        prepared[case] = rows
        counts[case] = dict(statuses)

    output_root.mkdir(parents=True)
    for case, rows in prepared.items():
        case_dir = output_root / case / "draft_16_json_not_for_upload"
        case_dir.mkdir(parents=True)
        source_hashes = {}
        for source_path, draft, source_hash in rows:
            (case_dir / source_path.name).write_text(
                json.dumps(draft, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
            )
            source_hashes[source_path.name] = source_hash
        (output_root / case / "manifest.json").write_text(json.dumps({
            "case_id": case,
            "algorithm_version": ALGORITHM_VERSION,
            "clinical_status": "not_for_upload",
            "source_sha256": source_hashes,
            "finding_status_counts": counts[case],
            "limitation": "Original evidence cards are partial previews; absence of a reviewed finding is not a negative result.",
        }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return {"output_root": str(output_root), "finding_status_counts": counts}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-root", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--cases", nargs="+", required=True)
    args = parser.parse_args()
    print(json.dumps(build_drafts(args.input_root, args.output_root, args.cases), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
