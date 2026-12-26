from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List

from pipeline_utils import TEXT_READ_ENCODING, ensure_dir, write_json


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Merge template fill packets into traceable template summaries. "
            "The same knowledge base path must be reused as generation input and validation input."
        )
    )
    parser.add_argument(
        "--fill-manifest",
        required=True,
        help="Path to template_fill_manifest.json",
    )
    parser.add_argument(
        "--rules-json",
        required=True,
        help="Path to report_level_rules.json",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory for merged template summaries",
    )
    return parser


def load_json(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding=TEXT_READ_ENCODING))


def choose_axis(
    trait_id: str,
    template_name: str,
    rules: Dict[str, Any],
) -> str:
    trait_axis = rules.get("trait_axis_overrides", {}).get(trait_id)
    if trait_axis:
        return str(trait_axis)
    template_axis = rules.get("template_axis_overrides", {}).get(template_name)
    if template_axis:
        return str(template_axis)
    return str(rules.get("default_axis") or "risk")


def map_item_level(
    item: Dict[str, Any],
    rules: Dict[str, Any],
) -> Dict[str, Any]:
    label = str(item.get("current_label") or "")
    mapping = rules.get("assessment_label_mapping", {}).get(label, {})
    trait_id = str(item.get("trait_id") or "")
    template_name = str(item.get("template_name") or "")
    axis = choose_axis(trait_id, template_name, rules)
    display_key = {
        "tendency": "tendency_display",
        "risk": "risk_display",
        "evidence": "evidence_display",
    }.get(axis, "evidence_display")
    return {
        "assessment_label": label,
        "level_code": mapping.get("level_code", "unknown"),
        "level_rank": int(mapping.get("level_rank", 0)),
        "display_level": mapping.get(display_key, "待人工判断"),
        "level_axis": axis,
        "level_explanation": mapping.get("explanation", "当前标签没有预置展示规则。"),
    }


def validate_knowledge_base_reuse(item: Dict[str, Any]) -> Dict[str, Any]:
    kb_inputs = item.get("knowledge_base_inputs", {})
    generation_input = kb_inputs.get("generation_input")
    validation_input = kb_inputs.get("validation_input")
    declared_same = bool(kb_inputs.get("same_bundle_reused"))
    actual_same = generation_input == validation_input and bool(generation_input)
    return {
        "declared_same_bundle_reused": declared_same,
        "actual_same_bundle_path": actual_same,
        "generation_input": generation_input,
        "validation_input": validation_input,
        "pass": declared_same and actual_same,
    }


def build_item_summary(
    item: Dict[str, Any],
    rules: Dict[str, Any],
) -> Dict[str, Any]:
    level = map_item_level(item, rules)
    kb_reuse = validate_knowledge_base_reuse(item)
    kb_validation = item.get("knowledge_base_validation", {})
    return {
        "trait_id": item.get("trait_id"),
        "trait_name_cn": item.get("trait_name_cn"),
        "trait_name_en": item.get("trait_name_en"),
        "template_name": item.get("template_name"),
        "assessment_label": level["assessment_label"],
        "display_level": level["display_level"],
        "level_code": level["level_code"],
        "level_rank": level["level_rank"],
        "level_axis": level["level_axis"],
        "level_explanation": level["level_explanation"],
        "evidence_tier": item.get("evidence_tier"),
        "evidence_score": item.get("evidence_score"),
        "evidence_quality_flags": item.get("evidence_quality_flags", []),
        "template_item_conclusion": item.get("template_item_conclusion"),
        "template_item_definition": item.get("template_item_definition"),
        "template_item_explanation": item.get("template_item_explanation"),
        "reporting_boundary": item.get("reporting_boundary"),
        "knowledge_base_reuse_check": kb_reuse,
        "knowledge_base_validation": {
            "verdict": kb_validation.get("verdict"),
            "verdict_reason": kb_validation.get("verdict_reason"),
            "summary": kb_validation.get("summary"),
            "manual_review_flags": kb_validation.get("manual_review_flags", []),
            "issues": kb_validation.get("issues", []),
        },
        "evidence_traceability": item.get("evidence_traceability", {}),
    }


def build_template_summary(
    template_name: str,
    items: List[Dict[str, Any]],
    rules: Dict[str, Any],
) -> Dict[str, Any]:
    item_summaries = [build_item_summary(item, rules) for item in items]
    item_summaries.sort(
        key=lambda row: (
            -int(row.get("level_rank") or 0),
            str(row.get("trait_id") or ""),
        )
    )
    highest_item = item_summaries[0] if item_summaries else {}
    verdict_counts = Counter(
        str(row.get("knowledge_base_validation", {}).get("verdict") or "missing")
        for row in item_summaries
    )
    level_counts = Counter(str(row.get("display_level") or "missing") for row in item_summaries)
    failed_reuse_checks = [
        row for row in item_summaries if not row.get("knowledge_base_reuse_check", {}).get("pass")
    ]
    manual_review_queue = [
        row
        for row in item_summaries
        if row.get("knowledge_base_validation", {}).get("manual_review_flags")
        or row.get("knowledge_base_validation", {}).get("verdict") != "pass"
        or not row.get("knowledge_base_reuse_check", {}).get("pass")
    ]
    return {
        "template_name": template_name,
        "item_count": len(item_summaries),
        "highest_display_level": highest_item.get("display_level"),
        "highest_level_code": highest_item.get("level_code"),
        "highest_level_rank": highest_item.get("level_rank"),
        "additive_points": sum(int(row.get("level_rank") or 0) for row in item_summaries),
        "knowledge_base_reuse_rule": (
            "Every merged item must pass the dual-use check: generation_input == validation_input."
        ),
        "knowledge_base_reuse_passed": len(failed_reuse_checks) == 0,
        "knowledge_base_validation_counts": dict(sorted(verdict_counts.items())),
        "display_level_counts": dict(sorted(level_counts.items())),
        "manual_review_queue_count": len(manual_review_queue),
        "manual_review_queue": manual_review_queue,
        "items": item_summaries,
    }


def main() -> None:
    args = build_parser().parse_args()
    fill_manifest = load_json(Path(args.fill_manifest))
    rules = load_json(Path(args.rules_json))
    output_dir = Path(args.output_dir)
    ensure_dir(output_dir)
    template_output_dir = output_dir / "templates"
    ensure_dir(template_output_dir)

    final_templates: List[Dict[str, Any]] = []
    overall_verdict_counts: Counter[str] = Counter()
    overall_display_level_counts: Counter[str] = Counter()
    global_manual_review_queue: List[Dict[str, Any]] = []

    for template_row in fill_manifest.get("templates", []):
        template_name = str(template_row["template_name"])
        packet_path = Path(template_row["template_fill_packet"])
        packet = load_json(packet_path)
        merged = build_template_summary(template_name, packet.get("items", []), rules)

        current_template_dir = template_output_dir / template_name
        ensure_dir(current_template_dir)
        merged_path = current_template_dir / "template_merged_summary.json"
        write_json(merged_path, merged)

        final_templates.append(
            {
                "template_name": template_name,
                "item_count": merged.get("item_count"),
                "highest_display_level": merged.get("highest_display_level"),
                "highest_level_rank": merged.get("highest_level_rank"),
                "additive_points": merged.get("additive_points"),
                "knowledge_base_reuse_passed": merged.get("knowledge_base_reuse_passed"),
                "manual_review_queue_count": merged.get("manual_review_queue_count"),
                "template_merged_summary": str(merged_path),
            }
        )
        overall_verdict_counts.update(merged.get("knowledge_base_validation_counts", {}))
        overall_display_level_counts.update(merged.get("display_level_counts", {}))
        global_manual_review_queue.extend(merged.get("manual_review_queue", []))

    final_templates.sort(
        key=lambda row: (
            -int(row.get("highest_level_rank") or 0),
            -int(row.get("additive_points") or 0),
            str(row.get("template_name") or ""),
        )
    )

    write_json(
        output_dir / "final_template_merge_summary.json",
        {
            "template_count": len(final_templates),
            "knowledge_base_used_twice_required": True,
            "knowledge_base_reuse_rule": (
                "The same knowledge base bundle path must be present in both generation_input and validation_input."
            ),
            "overall_knowledge_base_validation_counts": dict(sorted(overall_verdict_counts.items())),
            "overall_display_level_counts": dict(sorted(overall_display_level_counts.items())),
            "manual_review_queue_count": len(global_manual_review_queue),
            "manual_review_queue": global_manual_review_queue,
            "templates": final_templates,
        },
    )
    print(f"Merged {len(final_templates)} template summaries into {output_dir}")


if __name__ == "__main__":
    main()
