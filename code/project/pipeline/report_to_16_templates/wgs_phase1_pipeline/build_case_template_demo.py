from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path
from typing import Any, Dict, Iterable, List


PROJECT_ROOT = Path(__file__).resolve().parent.parent


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Build an interactive 10010 case demo that connects 16-template routing, template filling, and knowledge-base validation."
    )
    parser.add_argument(
        "--case-root",
        required=True,
        help="Case output root, for example /mnt/userData/10010/wgs_phase1_outputs",
    )
    parser.add_argument(
        "--knowledge-base-manifest",
        required=True,
        help="Path to knowledge_base_manifest.json",
    )
    parser.add_argument(
        "--fill-manifest",
        required=True,
        help="Path to template_fill_manifest.json",
    )
    parser.add_argument(
        "--merge-summary",
        required=True,
        help="Path to final_template_merge_summary.json",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory for the case demo html/json outputs",
    )
    parser.add_argument(
        "--case-id",
        default="10010",
        help="Human-facing case identifier shown in the demo",
    )
    return parser


def load_json(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def count_jsonl(path: Path) -> int:
    if not path.exists():
        return 0
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        return sum(1 for line in handle if line.strip())


def shorten_list(values: Iterable[Any], limit: int) -> List[Any]:
    rows = list(values)
    return rows[:limit]


def build_evidence_gate(
    item: Dict[str, Any],
    kb_inputs: Dict[str, Any] | None = None,
    kb_validation: Dict[str, Any] | None = None,
    reuse_check: Dict[str, Any] | None = None,
) -> Dict[str, Any]:
    trace = item.get("evidence_traceability", {})
    kb_input_row: Dict[str, Any] = (
        kb_inputs
        if isinstance(kb_inputs, dict)
        else item.get("knowledge_base_inputs", {})
        if isinstance(item.get("knowledge_base_inputs", {}), dict)
        else {}
    )
    kb_validation_row: Dict[str, Any] = (
        kb_validation
        if isinstance(kb_validation, dict)
        else item.get("knowledge_base_validation", {})
        if isinstance(item.get("knowledge_base_validation", {}), dict)
        else {}
    )
    reuse_row: Dict[str, Any] = (
        reuse_check
        if isinstance(reuse_check, dict)
        else item.get("knowledge_base_reuse_check", {})
        if isinstance(item.get("knowledge_base_reuse_check", {}), dict)
        else {}
    )
    raw_bridge_summary = trace.get("bridge_overlap_summary", {})
    bridge_summary = raw_bridge_summary if isinstance(raw_bridge_summary, dict) else {}

    key_variant_count = (
        trace.get("key_evidence_variant_count")
        or trace.get("key_variant_count")
        or len(trace.get("key_variants_preview", []) or [])
        or bridge_summary.get("gene_overlap_count")
        or bridge_summary.get("rsid_overlap_count")
        or 0
    )
    route_evidence_present = bool(
        key_variant_count
        or trace.get("source_dbs")
        or trace.get("key_variants_preview")
        or bridge_summary.get("gene_overlap_count")
        or bridge_summary.get("rsid_overlap_count")
    )
    generation_kb = (
        kb_input_row.get("generation_input")
        or reuse_row.get("generation_input")
        or trace.get("knowledge_base_json")
    )
    validation_kb = (
        kb_input_row.get("validation_input")
        or reuse_row.get("validation_input")
        or trace.get("knowledge_base_json")
    )
    kb_generation_present = bool(generation_kb)
    kb_validation_present = bool(validation_kb and kb_validation_row.get("verdict"))
    fillable = bool(route_evidence_present and kb_generation_present)
    three_evidence_passed = bool(fillable and kb_validation_present)

    return {
        "route_evidence_present": route_evidence_present,
        "route_evidence_label": (
            f"{key_variant_count} key variants/overlaps"
            if key_variant_count
            else "source/route evidence present"
            if route_evidence_present
            else "missing route evidence"
        ),
        "knowledge_base_generation_present": kb_generation_present,
        "generation_knowledge_base": generation_kb,
        "fillable": fillable,
        "knowledge_base_validation_present": kb_validation_present,
        "validation_knowledge_base": validation_kb,
        "validation_verdict": kb_validation_row.get("verdict"),
        "three_evidence_passed": three_evidence_passed,
    }


def summarize_evidence_gates(items: Iterable[Dict[str, Any]]) -> Dict[str, int]:
    rows = list(items)
    return {
        "total": len(rows),
        "route_evidence_present": sum(1 for item in rows if item.get("evidence_gate", {}).get("route_evidence_present")),
        "knowledge_base_generation_present": sum(
            1 for item in rows if item.get("evidence_gate", {}).get("knowledge_base_generation_present")
        ),
        "fillable": sum(1 for item in rows if item.get("evidence_gate", {}).get("fillable")),
        "knowledge_base_validation_present": sum(
            1 for item in rows if item.get("evidence_gate", {}).get("knowledge_base_validation_present")
        ),
        "three_evidence_passed": sum(1 for item in rows if item.get("evidence_gate", {}).get("three_evidence_passed")),
    }


def compact_stage5_template(row: Dict[str, Any]) -> Dict[str, Any]:
    preview_variants: List[Dict[str, Any]] = []
    for variant in row.get("variants", [])[:18]:
        preview_variants.append(
            {
                "variant_id": variant.get("variant_id"),
                "gene": variant.get("gene"),
                "rsid": variant.get("rsid"),
                "matched_terms": variant.get("matched_terms", [])[:6],
                "matched_templates": variant.get("matched_templates", []),
                "evidence_sources": variant.get("evidence_sources", []),
            }
        )
    return {
        "template_name": row.get("template_name"),
        "variant_count": row.get("variant_count", 0),
        "gene_count": row.get("gene_count", 0),
        "rsid_count": row.get("rsid_count", 0),
        "genes_preview": shorten_list(row.get("genes", []), 28),
        "rsids_preview": shorten_list(row.get("rsids", []), 36),
        "matched_topics": shorten_list(row.get("matched_topics", []), 20),
        "evidence_types": row.get("evidence_types", {}),
        "variants_preview": preview_variants,
    }


def compact_fill_item(item: Dict[str, Any]) -> Dict[str, Any]:
    kb_validation = item.get("knowledge_base_validation", {})
    kb_inputs = item.get("knowledge_base_inputs", {})
    trace = item.get("evidence_traceability", {})
    evidence_gate = build_evidence_gate(item, kb_inputs=kb_inputs, kb_validation=kb_validation)
    preview = []
    for row in trace.get("key_variants_preview", [])[:6]:
        preview.append(
            {
                "variant_id": row.get("variant_id"),
                "gene": row.get("gene"),
                "rsid": row.get("rsid"),
                "variant": row.get("variant"),
                "evidence_type": row.get("evidence_type"),
                "evidence_role": row.get("evidence_role"),
                "causality_level": row.get("causality_level"),
                "source_chain": row.get("source_chain", [])[:5],
                "why_it_matters": row.get("why_it_matters"),
            }
        )
    return {
        "trait_id": item.get("trait_id"),
        "trait_name_cn": item.get("trait_name_cn"),
        "trait_name_en": item.get("trait_name_en"),
        "current_label": item.get("current_label"),
        "fill_method": item.get("fill_method"),
        "template_item_conclusion": item.get("template_item_conclusion"),
        "template_item_definition": item.get("template_item_definition"),
        "template_item_explanation": item.get("template_item_explanation"),
        "reporting_boundary": item.get("reporting_boundary"),
        "knowledge_base_inputs": {
            "generation_input": kb_inputs.get("generation_input"),
            "validation_input": kb_inputs.get("validation_input"),
            "same_bundle_reused": kb_inputs.get("same_bundle_reused"),
        },
        "knowledge_base_validation": {
            "verdict": kb_validation.get("verdict"),
            "verdict_reason": kb_validation.get("verdict_reason"),
            "manual_review_flags": kb_validation.get("manual_review_flags", []),
            "issues": kb_validation.get("issues", []),
            "summary": kb_validation.get("summary"),
        },
        "evidence_traceability": {
            "knowledge_base_json": trace.get("knowledge_base_json"),
            "source_dbs": trace.get("source_dbs", []),
            "key_evidence_variant_count": trace.get("key_evidence_variant_count", 0),
            "key_variants_preview": preview,
            "bridge_mode": trace.get("bridge_mode"),
            "bridge_overlap_summary": trace.get("bridge_overlap_summary", {}),
        },
        "evidence_gate": evidence_gate,
    }


def compact_merge_item(item: Dict[str, Any]) -> Dict[str, Any]:
    reuse_check = item.get("knowledge_base_reuse_check", {})
    kb_validation = item.get("knowledge_base_validation", {})
    evidence_gate = build_evidence_gate(item, kb_validation=kb_validation, reuse_check=reuse_check)
    return {
        "trait_id": item.get("trait_id"),
        "trait_name_cn": item.get("trait_name_cn"),
        "assessment_label": item.get("assessment_label"),
        "display_level": item.get("display_level"),
        "level_code": item.get("level_code"),
        "level_rank": item.get("level_rank"),
        "level_axis": item.get("level_axis"),
        "level_explanation": item.get("level_explanation"),
        "template_item_conclusion": item.get("template_item_conclusion"),
        "template_item_definition": item.get("template_item_definition"),
        "template_item_explanation": item.get("template_item_explanation"),
        "reporting_boundary": item.get("reporting_boundary"),
        "knowledge_base_reuse_check": reuse_check,
        "knowledge_base_validation": kb_validation,
        "evidence_traceability": {
            "knowledge_base_json": item.get("evidence_traceability", {}).get("knowledge_base_json"),
            "key_variant_count": item.get("evidence_traceability", {}).get("key_evidence_variant_count"),
            "key_variants_preview": shorten_list(
                item.get("evidence_traceability", {}).get("key_variants_preview", []), 6
            ),
            "bridge_mode": item.get("evidence_traceability", {}).get("bridge_mode"),
            "bridge_overlap_summary": item.get("evidence_traceability", {}).get("bridge_overlap_summary", {}),
        },
        "evidence_gate": evidence_gate,
    }


def build_pipeline_summary(case_root: Path) -> Dict[str, Any]:
    stage1_stats_path = case_root / "stage1_normalized" / "variants_stats.json"
    stage2_manifest_path = case_root / "stage2_chunks" / "chunk_manifest.json"
    stage4_unmatched_path = case_root / "stage4_routed" / "unmatched_variants.jsonl"
    stage5_summary_path = case_root / "stage5_summary" / "summary_index.json"

    stage1_stats = load_json(stage1_stats_path) if stage1_stats_path.exists() else {}
    stage2_manifest = load_json(stage2_manifest_path) if stage2_manifest_path.exists() else {}
    stage5_summary = load_json(stage5_summary_path) if stage5_summary_path.exists() else {}

    return {
        "case_root": str(case_root),
        "stage1_normalized": {
            "stats_path": str(stage1_stats_path),
            "stats": stage1_stats,
        },
        "stage2_chunks": {
            "manifest_path": str(stage2_manifest_path),
            "chunk_count": len(stage2_manifest.get("chunks", [])),
            "manifest": {
                "source_file": stage2_manifest.get("source_file"),
                "total_records": stage2_manifest.get("total_records"),
                "chunk_size": stage2_manifest.get("chunk_size"),
            },
        },
        "stage4_routed": {
            "unmatched_variants_path": str(stage4_unmatched_path),
            "unmatched_variant_count": count_jsonl(stage4_unmatched_path),
        },
        "stage5_summary": {
            "summary_index_path": str(stage5_summary_path),
            "template_count": stage5_summary.get("template_count", 0),
        },
    }


def load_stage5_templates(case_root: Path) -> Dict[str, Dict[str, Any]]:
    summary_index = load_json(case_root / "stage5_summary" / "summary_index.json")
    templates: Dict[str, Dict[str, Any]] = {}
    for row in summary_index.get("templates", []):
        template_name = str(row.get("template_name"))
        templates[template_name] = compact_stage5_template(row)
    return templates


def load_fill_packets(fill_manifest_path: Path) -> Dict[str, Dict[str, Any]]:
    manifest = load_json(fill_manifest_path)
    packets: Dict[str, Dict[str, Any]] = {}
    for row in manifest.get("templates", []):
        packet_path = Path(row["template_fill_packet"])
        packet = load_json(packet_path)
        compact_items = [compact_fill_item(item) for item in packet.get("items", [])]
        packets[row["template_name"]] = {
            "item_count": row.get("item_count", 0),
            "template_fill_mode": row.get("template_fill_mode") or packet.get("template_fill_mode"),
            "template_fill_packet": str(packet_path),
            "template_validation_packet": row.get("template_validation_packet"),
            "knowledge_base_validation_counts": packet.get("knowledge_base_validation_counts", {}),
            "evidence_gate_counts": summarize_evidence_gates(compact_items),
            "items": compact_items,
        }
    return packets


def derive_coverage_status(
    fill_row: Dict[str, Any] | None,
    merge_row: Dict[str, Any] | None,
) -> str:
    if not merge_row:
        return "phase1_only"
    fill_mode = str((fill_row or {}).get("template_fill_mode") or "")
    if fill_mode == "bridge_only":
        return "knowledge_base_bridged"
    if fill_mode == "mixed":
        return "knowledge_base_mixed"
    return "knowledge_base_verified"


def derive_coverage_note(
    coverage_status: str,
    fill_row: Dict[str, Any] | None,
) -> str:
    if coverage_status == "knowledge_base_verified":
        return (
            "这个模板的每个展示条目都先同时满足路由证据和模板知识库输入，才允许填入；填入后再复用同一份模板知识库做验证。"
        )
    if coverage_status == "knowledge_base_bridged":
        return (
            "这个模板当前走知识库桥接解释: 只有一阶段路由出的 genes/rsids 与对应模板知识库发生重叠，"
            "并且后续知识库验证可追溯时，才展示边界化解释，不把桥接内容冒充为直接致病结论。"
        )
    if coverage_status == "knowledge_base_mixed":
        return (
            "这个模板同时包含直接知识库条目和桥接条目；页面会逐条展示路由证据、填充知识库输入和后验知识库验证。"
        )
    item_count = (fill_row or {}).get("item_count", 0)
    if item_count:
        return (
            "这个模板已有满足路由证据和知识库输入的填充条目，但还没有模板级 merge 输出，因此暂不生成最终合并判断。"
        )
    return (
        "这个模板目前缺少可配对的模板知识库输入，只有一阶段路由候选；因为未满足填入双证据门槛，所以不生成模板条目结论。"
    )


def load_merge_templates(merge_summary_path: Path) -> Dict[str, Dict[str, Any]]:
    summary = load_json(merge_summary_path)
    results: Dict[str, Dict[str, Any]] = {}
    for row in summary.get("templates", []):
        merged_path = Path(row["template_merged_summary"])
        merged = load_json(merged_path)
        compact_items = [compact_merge_item(item) for item in merged.get("items", [])]
        results[row["template_name"]] = {
            "item_count": merged.get("item_count", 0),
            "highest_display_level": merged.get("highest_display_level"),
            "highest_level_rank": merged.get("highest_level_rank"),
            "highest_level_code": merged.get("highest_level_code"),
            "additive_points": merged.get("additive_points", 0),
            "knowledge_base_reuse_passed": merged.get("knowledge_base_reuse_passed"),
            "knowledge_base_validation_counts": merged.get("knowledge_base_validation_counts", {}),
            "display_level_counts": merged.get("display_level_counts", {}),
            "manual_review_queue_count": merged.get("manual_review_queue_count", 0),
            "manual_review_queue_preview": [
                {
                    "trait_id": item.get("trait_id"),
                    "trait_name_cn": item.get("trait_name_cn"),
                    "display_level": item.get("display_level"),
                    "manual_review_flags": item.get("knowledge_base_validation", {}).get("manual_review_flags", []),
                    "reuse_check": item.get("knowledge_base_reuse_check", {}).get("pass"),
                }
                for item in merged.get("manual_review_queue", [])[:8]
            ],
            "evidence_gate_counts": summarize_evidence_gates(compact_items),
            "items": compact_items,
            "template_merged_summary": str(merged_path),
        }
    return results


def build_template_dataset(
    stage5_templates: Dict[str, Dict[str, Any]],
    fill_packets: Dict[str, Dict[str, Any]],
    merge_templates: Dict[str, Dict[str, Any]],
) -> List[Dict[str, Any]]:
    template_rows: List[Dict[str, Any]] = []
    for template_name in sorted(stage5_templates.keys()):
        stage5_row = stage5_templates.get(template_name, {})
        fill_row = fill_packets.get(template_name)
        merge_row = merge_templates.get(template_name)
        coverage_status = derive_coverage_status(fill_row, merge_row)
        template_rows.append(
            {
                "template_name": template_name,
                "phase1_routing": stage5_row,
                "knowledge_base_fill": fill_row,
                "knowledge_base_merge": merge_row,
                "coverage_status": coverage_status,
                "coverage_note": derive_coverage_note(coverage_status, fill_row),
            }
        )
    template_rows.sort(
        key=lambda row: (
            {
                "knowledge_base_verified": 0,
                "knowledge_base_mixed": 1,
                "knowledge_base_bridged": 2,
                "phase1_only": 3,
            }.get(row["coverage_status"], 4),
            -(row.get("phase1_routing", {}).get("variant_count") or 0),
            row["template_name"],
        )
    )
    return template_rows


def build_disease_index(template_rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    disease_map: Dict[str, Dict[str, Any]] = {}
    for row in template_rows:
        fill = row.get("knowledge_base_fill") or {}
        merge = row.get("knowledge_base_merge") or {}
        merge_by_trait = {
            item.get("trait_id"): item
            for item in merge.get("items", [])
            if item.get("trait_id")
        }
        for item in fill.get("items", []):
            trait_id = item.get("trait_id") or item.get("trait_name_cn") or item.get("trait_name_en")
            if not trait_id:
                continue
            disease_row = disease_map.setdefault(
                str(trait_id),
                {
                    "disease_id": trait_id,
                    "disease_name_cn": item.get("trait_name_cn") or item.get("trait_id"),
                    "disease_name_en": item.get("trait_name_en"),
                    "template_count": 0,
                    "templates": [],
                },
            )
            merge_item = merge_by_trait.get(trait_id, {})
            disease_row["templates"].append(
                {
                    "template_name": row.get("template_name"),
                    "coverage_status": row.get("coverage_status"),
                    "current_label": item.get("current_label"),
                    "fill_method": item.get("fill_method"),
                    "validation_verdict": item.get("knowledge_base_validation", {}).get("verdict"),
                    "validation_reason": item.get("knowledge_base_validation", {}).get("verdict_reason")
                    or item.get("knowledge_base_validation", {}).get("summary"),
                    "template_item_explanation": item.get("template_item_explanation")
                    or item.get("template_item_conclusion"),
                    "template_item_definition": item.get("template_item_definition"),
                    "reporting_boundary": item.get("reporting_boundary"),
                    "display_level": merge_item.get("display_level"),
                    "level_explanation": merge_item.get("level_explanation"),
                    "bridge_mode": item.get("evidence_traceability", {}).get("bridge_mode"),
                    "bridge_overlap_summary": item.get("evidence_traceability", {}).get("bridge_overlap_summary", {}),
                    "key_evidence_variant_count": item.get("evidence_traceability", {}).get("key_evidence_variant_count", 0),
                    "knowledge_base_json": item.get("evidence_traceability", {}).get("knowledge_base_json"),
                    "evidence_gate": item.get("evidence_gate", {}),
                }
            )
    diseases = list(disease_map.values())
    for row in diseases:
        row["template_count"] = len(row["templates"])
        row["templates"].sort(
            key=lambda item: (
                {
                    "knowledge_base_verified": 0,
                    "knowledge_base_mixed": 1,
                    "knowledge_base_bridged": 2,
                    "phase1_only": 3,
                }.get(str(item.get("coverage_status")), 4),
                str(item.get("template_name") or ""),
            )
        )
    diseases.sort(
        key=lambda row: (
            -int(row.get("template_count", 0)),
            str(row.get("disease_name_cn") or row.get("disease_id") or ""),
        )
    )
    return diseases


def build_overview(
    case_id: str,
    case_root: Path,
    pipeline_summary: Dict[str, Any],
    knowledge_base_manifest: Dict[str, Any],
    merge_summary: Dict[str, Any],
    template_rows: List[Dict[str, Any]],
) -> Dict[str, Any]:
    coverage_counter = Counter(row["coverage_status"] for row in template_rows)
    fill_gate_counts: Counter[str] = Counter()
    merge_gate_counts: Counter[str] = Counter()
    for row in template_rows:
        for key, value in ((row.get("knowledge_base_fill") or {}).get("evidence_gate_counts") or {}).items():
            fill_gate_counts[key] += int(value or 0)
        for key, value in ((row.get("knowledge_base_merge") or {}).get("evidence_gate_counts") or {}).items():
            merge_gate_counts[key] += int(value or 0)
    stage1_stats = pipeline_summary["stage1_normalized"]["stats"]
    return {
        "case_id": case_id,
        "case_root": str(case_root),
        "stage1_filtered_variant_count": stage1_stats.get("filtered_variants", stage1_stats.get("normalized_variant_count")),
        "stage1_total_variant_count": stage1_stats.get("total_variants", stage1_stats.get("detected_variant_count")),
        "stage2_chunk_count": pipeline_summary["stage2_chunks"].get("chunk_count", 0),
        "stage4_unmatched_variant_count": pipeline_summary["stage4_routed"].get("unmatched_variant_count", 0),
        "stage5_template_count": pipeline_summary["stage5_summary"].get("template_count", 0),
        "knowledge_base_trait_count": knowledge_base_manifest.get("trait_count", 0),
        "knowledge_base_template_count": knowledge_base_manifest.get("template_count", 0),
        "knowledge_base_covered_templates": [
            row["template_name"]
            for row in template_rows
            if row["coverage_status"] in {"knowledge_base_verified", "knowledge_base_mixed"}
        ],
        "knowledge_base_bridged_templates": [
            row["template_name"]
            for row in template_rows
            if row["coverage_status"] in {"knowledge_base_bridged", "knowledge_base_mixed"}
        ],
        "coverage_counts": dict(sorted(coverage_counter.items())),
        "overall_display_level_counts": merge_summary.get("overall_display_level_counts", {}),
        "overall_knowledge_base_validation_counts": merge_summary.get(
            "overall_knowledge_base_validation_counts", {}
        ),
        "overall_fill_evidence_gate_counts": dict(fill_gate_counts),
        "overall_merge_evidence_gate_counts": dict(merge_gate_counts),
        "manual_review_queue_count": merge_summary.get("manual_review_queue_count", 0),
    }


def build_dataset(args: argparse.Namespace) -> Dict[str, Any]:
    case_root = Path(args.case_root)
    knowledge_base_manifest = load_json(Path(args.knowledge_base_manifest))
    fill_manifest_path = Path(args.fill_manifest)
    merge_summary_path = Path(args.merge_summary)

    pipeline_summary = build_pipeline_summary(case_root)
    stage5_templates = load_stage5_templates(case_root)
    fill_packets = load_fill_packets(fill_manifest_path)
    merge_templates = load_merge_templates(merge_summary_path)
    merge_summary = load_json(merge_summary_path)

    templates = build_template_dataset(stage5_templates, fill_packets, merge_templates)
    overview = build_overview(
        args.case_id,
        case_root,
        pipeline_summary,
        knowledge_base_manifest,
        merge_summary,
        templates,
    )
    diseases = build_disease_index(templates)
    return {
        "overview": overview,
        "pipeline_summary": pipeline_summary,
        "templates": templates,
        "diseases": diseases,
    }


def build_html(dataset: Dict[str, Any]) -> str:
    payload_text = json.dumps(dataset, ensure_ascii=False)
    case_id = str(dataset.get("overview", {}).get("case_id") or "unknown")
    html_template = """<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>__CASE_ID__ WGS 全流程回看</title>
  <style>
    :root {
      --bg: #f6f1e8;
      --panel: rgba(255, 250, 244, 0.92);
      --ink: #193340;
      --muted: #59717c;
      --line: #d9cab7;
      --chip: #efe3d3;
      --ok: #205f57;
      --warn: #9c6420;
      --bad: #8e2f2f;
      --shadow: 0 18px 48px rgba(25, 51, 64, 0.12);
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      font-family: "Segoe UI", "PingFang SC", "Noto Sans SC", sans-serif;
      color: var(--ink);
      background:
        radial-gradient(circle at 0% 0%, rgba(177, 74, 37, 0.12), transparent 28%),
        radial-gradient(circle at 100% 10%, rgba(13, 106, 119, 0.10), transparent 26%),
        linear-gradient(180deg, #faf7f1 0%, var(--bg) 100%);
    }
    .layout { display: grid; grid-template-columns: 360px 1fr; min-height: 100vh; }
    .sidebar {
      position: sticky; top: 0; height: 100vh; overflow: auto;
      padding: 26px 22px 28px; border-right: 1px solid var(--line);
      background: rgba(255, 248, 240, 0.88); backdrop-filter: blur(10px);
    }
    .title { margin: 0 0 10px; font-size: 30px; line-height: 1.05; font-weight: 700; }
    .sub { color: var(--muted); font-size: 14px; line-height: 1.65; margin-bottom: 14px; }
    .metric-grid { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 10px; margin: 16px 0 18px; }
    .metric { border: 1px solid var(--line); border-radius: 14px; padding: 12px; background: rgba(255, 255, 255, 0.72); }
    .metric .k { display: block; font-size: 11px; letter-spacing: 0.08em; text-transform: uppercase; color: var(--muted); margin-bottom: 6px; }
    .metric .v { font-size: 22px; font-weight: 700; }
    .search { width: 100%; padding: 12px 14px; border-radius: 14px; border: 1px solid var(--line); background: rgba(255, 255, 255, 0.75); color: var(--ink); margin-bottom: 14px; }
    .template-list, .stat-list, .list { display: grid; gap: 10px; }
    .stack { display: grid; gap: 10px; }
    .template-btn {
      width: 100%; text-align: left; border: 1px solid var(--line); background: rgba(255, 255, 255, 0.76);
      border-radius: 18px; padding: 16px; cursor: pointer; transition: 160ms ease;
      display: grid; gap: 12px; min-width: 0;
    }
    .template-btn:hover, .template-btn.active { transform: translateY(-1px); box-shadow: var(--shadow); border-color: rgba(177, 74, 37, 0.45); }
    .template-btn strong { display: block; font-size: 18px; line-height: 1.35; margin: 0; word-break: break-word; }
    .template-head { display: grid; gap: 8px; min-width: 0; }
    .template-summary {
      font-size: 13px; color: var(--muted); line-height: 1.65;
      display: -webkit-box; -webkit-line-clamp: 2; -webkit-box-orient: vertical; overflow: hidden;
      word-break: break-word;
    }
    .template-meta {
      display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 8px;
      font-size: 12px; color: var(--muted);
    }
    .template-meta span {
      display: block; min-width: 0; padding: 8px 10px; border-radius: 12px;
      background: rgba(239, 227, 211, 0.42); overflow-wrap: anywhere;
    }
    .template-tags { display: flex; flex-wrap: wrap; gap: 8px; }
    .template-tag {
      display: inline-flex; align-items: center; max-width: 100%;
      padding: 6px 10px; border-radius: 999px; background: rgba(25, 51, 64, 0.08);
      font-size: 12px; color: var(--ink); overflow-wrap: anywhere;
    }
    .template-bridge {
      border-radius: 14px; padding: 10px 12px; background: rgba(255, 247, 236, 0.92);
      border: 1px dashed rgba(156, 100, 32, 0.28);
    }
    .template-bridge strong { font-size: 12px; margin: 0 0 6px; color: var(--warn); }
    .template-bridge span { display: block; font-size: 12px; color: var(--muted); line-height: 1.6; overflow-wrap: anywhere; }
    .badge { display: inline-flex; align-items: center; gap: 6px; border-radius: 999px; padding: 6px 10px; font-size: 12px; font-weight: 600; }
    .badge.ok { background: rgba(32, 95, 87, 0.12); color: var(--ok); }
    .badge.warn { background: rgba(156, 100, 32, 0.13); color: var(--warn); }
    .badge.bad { background: rgba(142, 47, 47, 0.12); color: var(--bad); }
    .content { padding: 28px; display: grid; gap: 18px; align-content: start; }
    .top-nav {
      position: sticky; top: 0; z-index: 5;
      display: flex; flex-wrap: wrap; gap: 10px; align-items: center; justify-content: space-between;
      padding: 12px; border: 1px solid var(--line); border-radius: 22px;
      background: rgba(255, 250, 244, 0.9); backdrop-filter: blur(14px); box-shadow: var(--shadow);
    }
    .nav-title { font-weight: 700; letter-spacing: 0.02em; padding: 0 8px; }
    .tabs { display: flex; flex-wrap: wrap; gap: 8px; }
    .tab-btn {
      border: 1px solid transparent; background: transparent; color: var(--muted);
      border-radius: 999px; padding: 10px 14px; cursor: pointer; font-weight: 700;
    }
    .tab-btn.active { background: var(--ink); color: rgb(255, 249, 241); }
    .screen { display: none; }
    .screen.active { display: block; }
    .screen-grid { display: grid; gap: 18px; }
    .hero, .panel { border: 1px solid var(--line); border-radius: 22px; padding: 20px; background: var(--panel); box-shadow: var(--shadow); }
    .hero h2 { margin: 0 0 8px; font-size: 30px; }
    .panel h3 { margin: 0 0 12px; font-size: 20px; }
    .hero p, .panel p { margin: 0; color: var(--muted); line-height: 1.7; }
    .chips, .keyvals { display: flex; flex-wrap: wrap; gap: 8px; margin-top: 12px; }
    .chip { padding: 8px 12px; border-radius: 999px; background: var(--chip); font-size: 12px; color: var(--ink); }
    .grid-2 { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 16px; }
    .flow { display: grid; grid-template-columns: repeat(5, minmax(0, 1fr)); gap: 12px; }
    .flow-step, .card { border: 1px solid var(--line); border-radius: 18px; padding: 14px; background: rgba(255, 255, 255, 0.72); }
    .flow-step strong, .card h4 { display: block; margin: 0 0 8px; font-size: 15px; }
    .flow-step span, .mini { display: block; font-size: 12px; color: var(--muted); line-height: 1.6; }
    .stat-row { display: flex; justify-content: space-between; gap: 12px; font-size: 14px; padding-bottom: 10px; border-bottom: 1px dashed rgba(89, 113, 124, 0.25); align-items: flex-start; }
    .stat-row:last-child { border-bottom: 0; padding-bottom: 0; }
    .stat-row span, .stat-row strong { min-width: 0; overflow-wrap: anywhere; }
    .mini { margin-top: 8px; word-break: break-word; overflow-wrap: anywhere; }
    .trace-wrap { margin-top: 12px; display: grid; gap: 8px; }
    details.trace-box { border: 1px dashed rgba(89, 113, 124, 0.35); border-radius: 14px; padding: 10px 12px; background: rgba(250, 247, 241, 0.9); }
    details.trace-box summary { cursor: pointer; font-size: 13px; font-weight: 600; color: var(--ink); }
    .trace-grid { display: grid; gap: 8px; margin-top: 10px; }
    .trace-item { border: 1px solid rgba(89, 113, 124, 0.16); border-radius: 12px; padding: 10px; background: rgba(255, 255, 255, 0.82); }
    .trace-head { display: flex; flex-wrap: wrap; gap: 8px; align-items: center; margin-bottom: 6px; }
    .trace-title { font-weight: 600; font-size: 13px; }
    .trace-list { margin: 8px 0 0; padding-left: 18px; color: var(--muted); font-size: 12px; line-height: 1.6; }
    .trace-list li { margin-bottom: 4px; }
    .evidence-gate { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 8px; margin-top: 12px; }
    .gate-step { border: 1px solid rgba(89, 113, 124, 0.18); border-radius: 14px; padding: 10px; background: rgba(255, 255, 255, 0.75); min-width: 0; }
    .gate-step.ok { border-color: rgba(32, 95, 87, 0.26); background: rgba(32, 95, 87, 0.08); }
    .gate-step.missing { border-color: rgba(142, 47, 47, 0.26); background: rgba(142, 47, 47, 0.08); }
    .gate-step strong { display: block; font-size: 12px; margin-bottom: 6px; color: var(--ink); }
    .gate-step span { display: block; font-size: 12px; line-height: 1.55; color: var(--muted); overflow-wrap: anywhere; }
    .picker { width: 100%; padding: 12px 14px; border-radius: 14px; border: 1px solid var(--line); background: rgba(255, 255, 255, 0.78); color: var(--ink); }
    .btn-row { display: flex; gap: 10px; flex-wrap: wrap; }
    .ghost-btn { border: 1px solid var(--line); background: rgba(255,255,255,0.78); color: var(--ink); border-radius: 999px; padding: 9px 14px; cursor: pointer; }
    .pager { display: flex; justify-content: space-between; align-items: center; gap: 10px; margin-top: 12px; color: var(--muted); font-size: 12px; }
    .pager-actions { display: flex; gap: 8px; }
    .pager-btn {
      border: 1px solid var(--line); background: rgba(255,255,255,0.82); color: var(--ink);
      border-radius: 999px; padding: 7px 12px; cursor: pointer; font-size: 12px;
    }
    .pager-btn:disabled { opacity: 0.45; cursor: not-allowed; }
    .section-note {
      border: 1px solid rgba(89, 113, 124, 0.18); border-radius: 18px; padding: 14px 16px;
      background: rgba(255,255,255,0.72); color: var(--muted); line-height: 1.7;
    }
    .focus-card { border: 1px solid var(--line); border-radius: 18px; padding: 14px; background: rgba(255,255,255,0.76); }
    .focus-card h4 { margin: 0 0 8px; font-size: 16px; }
    .template-link-btn { border: 0; background: rgba(32,95,87,0.12); color: var(--ok); border-radius: 999px; padding: 6px 10px; cursor: pointer; font-size: 12px; }
    code { font-family: "IBM Plex Mono", Consolas, monospace; font-size: 12px; white-space: pre-wrap; overflow-wrap: anywhere; word-break: break-word; }
    @media (max-width: 1200px) { .grid-2, .flow, .evidence-gate { grid-template-columns: 1fr; } }
    @media (max-width: 980px) {
      .layout { grid-template-columns: 1fr; }
      .sidebar { position: static; height: auto; border-right: 0; border-bottom: 1px solid var(--line); }
    }
  </style>
</head>
<body>
  <div class="layout">
    <aside class="sidebar">
      <h1 class="title">__CASE_ID__ 全流程回看</h1>
      <div class="sub">每个模板项必须同时有路由证据和对应模板知识库输入，才允许被填入；填入后再复用同一份模板知识库做验证。页面逐条展示这三段证据，不用松散推理替代证据链。</div>
      <div class="metric-grid" id="metrics"></div>
      <div class="stack" style="margin-bottom:14px;">
        <input class="search" id="diseaseSearch" placeholder="搜索项目、trait、中文名或英文名">
        <select class="picker" id="diseaseSelect" size="8"></select>
        <div class="btn-row">
          <button class="ghost-btn" id="clearDisease">清空项目选择</button>
        </div>
      </div>
      <input class="search" id="search" placeholder="搜索模板名、topic 或 trait">
      <div class="template-list" id="templateList"></div>
    </aside>
    <main class="content">
      <nav class="top-nav" aria-label="页面导航">
        <div class="nav-title">__CASE_ID__ WGS 证据工作台</div>
        <div class="tabs">
          <button class="tab-btn active" data-view="overview">总览</button>
          <button class="tab-btn" data-view="template">模板详情</button>
          <button class="tab-btn" data-view="disease">项目证据</button>
        </div>
      </nav>
      <section class="hero">
        <h2 id="heroTitle">模板详情</h2>
        <p id="heroText"></p>
        <div class="chips" id="heroChips"></div>
      </section>
      <div class="screen-grid screen active" data-screen="overview">
      <section class="panel">
        <h3>总览与判定规则</h3>
        <div class="grid-2">
          <div>
            <div class="stat-list" id="overviewStats"></div>
            <div class="keyvals" id="overviewLists" style="margin-top:12px;"></div>
          </div>
          <div>
            <div class="list" id="overviewRules"></div>
          </div>
        </div>
      </section>
      <section class="panel">
        <h3>流程视图</h3>
        <div class="flow" id="flow"></div>
      </section>
      </div>
      <div class="screen-grid screen" data-screen="disease">
      <section class="panel">
        <h3>项目视角</h3>
        <div class="section-note">选择一个疾病、饮食偏好、不耐受或生活/心理特质后，只展示它跨模板的证据、标签、验证理由和桥接边界，适合做“为什么是这个结论”的现场演示。</div>
        <div class="list" id="diseaseFocus" style="margin-top:14px;"></div>
      </section>
      </div>
      <div class="screen-grid screen" data-screen="template">
      <section class="grid-2">
        <section class="panel">
          <h3>Phase 1 路由证据</h3>
          <div class="stat-list" id="phase1Stats"></div>
          <div class="keyvals" id="phase1Topics"></div>
          <div class="list" id="phase1Variants" style="margin-top:14px;"></div>
        </section>
        <section class="panel">
          <h3>填入双证据与知识库验证</h3>
          <div class="stat-list" id="kbStats"></div>
          <div class="list" id="kbItems" style="margin-top:14px;"></div>
        </section>
      </section>
      <section class="panel">
        <h3>模板级合并判断</h3>
        <div class="stat-list" id="mergeStats"></div>
        <div class="list" id="mergeItems" style="margin-top:14px;"></div>
      </section>
      </div>
    </main>
  </div>
  <script>
    const DATA = __CASE_DATA_JSON__;
    const state = {
      view: "overview",
      query: "",
      diseaseQuery: "",
      currentDisease: "",
      templateListPage: 0,
      diseaseFocusPage: 0,
      kbPage: 0,
      mergePage: 0,
      currentTemplate: DATA.templates[0] ? DATA.templates[0].template_name : ""
    };

    function formatNum(value) {
      if (value === null || value === undefined || value === "" || Number.isNaN(Number(value))) return "0";
      return Number(value).toLocaleString("en-US");
    }

    function escapeHtml(value) {
      return String(value ?? "").replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;").replaceAll('"', "&quot;");
    }

    function badgeClass(status) {
      if (status === "knowledge_base_verified") return "ok";
      if (status === "knowledge_base_bridged") return "warn";
      if (status === "knowledge_base_mixed") return "warn";
      if (status === "phase1_only") return "warn";
      return "bad";
    }

    function badgeText(status) {
      if (status === "knowledge_base_verified") return "三证据链通过";
      if (status === "knowledge_base_bridged") return "桥接三证据链";
      if (status === "knowledge_base_mixed") return "直接+桥接三证据";
      if (status === "phase1_only") return "未满足填入双证据";
      return status || "未知";
    }

    function findTemplate() {
      return DATA.templates.find((row) => row.template_name === state.currentTemplate) || DATA.templates[0];
    }

    function findDisease() {
      return (DATA.diseases || []).find((row) => row.disease_id === state.currentDisease) || null;
    }

    function joinPreview(values, limit = 6) {
      const rows = Array.isArray(values) ? values.filter(Boolean) : [];
      if (!rows.length) return "N/A";
      const preview = rows.slice(0, limit).join(", ");
      return rows.length > limit ? `${preview} ...` : preview;
    }

    function clampPage(page, totalPages) {
      return Math.max(0, Math.min(page, Math.max(totalPages - 1, 0)));
    }

    function slicePage(items, page, pageSize) {
      const totalPages = Math.max(1, Math.ceil(items.length / pageSize));
      const safePage = clampPage(page, totalPages);
      return {
        rows: items.slice(safePage * pageSize, safePage * pageSize + pageSize),
        page: safePage,
        totalPages
      };
    }

    function renderPager(id, page, totalPages, kind) {
      if (totalPages <= 1) return "";
      return `
        <div class="pager" id="${escapeHtml(id)}">
          <span>第 ${escapeHtml(String(page + 1))} / ${escapeHtml(String(totalPages))} 页</span>
          <div class="pager-actions">
            <button class="pager-btn" data-page-kind="${escapeHtml(kind)}" data-page-dir="-1" ${page <= 0 ? "disabled" : ""}>上一页</button>
            <button class="pager-btn" data-page-kind="${escapeHtml(kind)}" data-page-dir="1" ${page >= totalPages - 1 ? "disabled" : ""}>下一页</button>
          </div>
        </div>
      `;
    }

    function bindPagers() {
      document.querySelectorAll("[data-page-kind]").forEach((btn) => {
        btn.addEventListener("click", () => {
          const kind = btn.dataset.pageKind;
          const dir = Number(btn.dataset.pageDir || 0);
          if (kind === "templateList") {
            state.templateListPage += dir;
            renderTemplateList();
          }
          if (kind === "diseaseFocus") {
            state.diseaseFocusPage += dir;
            renderDiseaseFocus();
          }
          if (kind === "kb") {
            state.kbPage += dir;
            renderKb(findTemplate());
          }
          if (kind === "merge") {
            state.mergePage += dir;
            renderMerge(findTemplate());
          }
        });
      });
    }

    function setView(view) {
      state.view = view;
      document.querySelectorAll(".tab-btn").forEach((btn) => {
        btn.classList.toggle("active", btn.dataset.view === view);
      });
      document.querySelectorAll("[data-screen]").forEach((screen) => {
        screen.classList.toggle("active", screen.dataset.screen === view);
      });
    }

    function renderEvidenceGate(item) {
      const gate = (item || {}).evidence_gate || {};
      const steps = [
        ["路由证据", gate.route_evidence_present, gate.route_evidence_label || "缺少路由证据"],
        ["填充知识库输入", gate.knowledge_base_generation_present, gate.generation_knowledge_base || "缺少模板知识库输入"],
        ["后验知识库验证", gate.knowledge_base_validation_present, `${gate.validation_verdict || "未验证"} · ${gate.validation_knowledge_base || "缺少验证知识库"}`]
      ];
      return `
        <div class="evidence-gate">
          ${steps.map(([title, ok, detail]) => `
            <div class="gate-step ${ok ? "ok" : "missing"}">
              <strong>${escapeHtml(ok ? `已具备: ${title}` : `缺失: ${title}`)}</strong>
              <span>${escapeHtml(detail)}</span>
            </div>
          `).join("")}
        </div>
      `;
    }

    function formatGateCounts(counts, totalFallback = 0) {
      const total = Number((counts || {}).total || totalFallback || 0);
      const fillable = Number((counts || {}).fillable || 0);
      const passed = Number((counts || {}).three_evidence_passed || 0);
      if (!total) return "暂无可填入 item";
      return `可填入 ${formatNum(fillable)}/${formatNum(total)}；三证据通过 ${formatNum(passed)}/${formatNum(total)}`;
    }

    function collectTemplateTraits(row, limit = 4) {
      const fill = row.knowledge_base_fill || {};
      const seen = new Set();
      const result = [];
      (fill.items || []).forEach((item) => {
        const label = item.trait_name_cn || item.trait_name_en || item.trait_id;
        if (!label || seen.has(label)) return;
        seen.add(label);
        result.push(label);
      });
      return result.slice(0, limit);
    }

    function collectBridgeAnchors(row, limit = 4) {
      const counts = new Map();
      const fill = row.knowledge_base_fill || {};
      (fill.items || []).forEach((item) => {
        const summary = ((item.evidence_traceability || {}).bridge_overlap_summary) || {};
        (summary.overlap_genes || []).forEach((gene) => {
          if (!gene) return;
          counts.set(gene, (counts.get(gene) || 0) + 1);
        });
      });
      return [...counts.entries()]
        .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]))
        .slice(0, limit);
    }

    function collectTemplateSignal(row) {
      const anchors = collectBridgeAnchors(row, 4);
      if (anchors.length) {
        return anchors.map(([gene, count]) => `${gene}(${count}项)`).join("、");
      }
      const genes = ((row.phase1_routing || {}).genes_preview || []).slice(0, 4);
      return genes.length ? genes.join("、") : "当前没有可展示锚点";
    }

    function collectTemplateDifferenceHint(row) {
      const fill = row.knowledge_base_fill || {};
      if (!fill.items || !fill.items.length) {
        return "当前模板只有 Phase 1 路由候选，还没有同时满足路由+知识库输入的填充项。";
      }
      if (fill.template_fill_mode === "bridge_only") {
        return `桥接解释由 ${collectTemplateSignal(row)} 这些重叠锚点驱动；只有路由锚点和模板知识库同时存在才进入填充。`;
      }
      if (fill.template_fill_mode === "mixed") {
        return `这个模板同时有直接知识库条目和桥接条目，逐条保留路由、填充知识库和验证证据。`;
      }
      return `这个模板以直接知识库条目为主，填入前同时校验路由证据和模板知识库输入。`;
    }

    function formatBridgeSummary(summary) {
      if (!summary || (!summary.gene_overlap_count && !summary.rsid_overlap_count)) {
        return "当前条目不是桥接复用，或没有额外重叠摘要。";
      }
      return [
        `重叠基因 ${formatNum(summary.gene_overlap_count || 0)} 个`,
        `重叠 rsID ${formatNum(summary.rsid_overlap_count || 0)} 个`,
        `代表基因: ${joinPreview(summary.overlap_genes || [], 6)}`,
        `代表 rsID: ${joinPreview(summary.overlap_rsids || [], 6)}`
      ].join(" | ");
    }

    function diseaseSearchText(row) {
      return `${row.disease_name_cn || ""} ${row.disease_name_en || ""} ${row.disease_id || ""}`.toLowerCase();
    }

    function renderSourceChain(chain) {
      const rows = Array.isArray(chain) ? chain : [];
      if (!rows.length) return '<div class="mini">来源链: N/A</div>';
      return `<ul class="trace-list">${rows.map((entry) => {
        const source = entry.source_db || "source";
        const matched = joinPreview(entry.matched_terms || [], 4);
        return `<li><strong>${escapeHtml(source)}</strong>: ${escapeHtml(matched)}</li>`;
      }).join("")}</ul>`;
    }

    function renderKeyEvidenceVariants(traceability) {
      const preview = Array.isArray((traceability || {}).key_variants_preview) ? traceability.key_variants_preview : [];
      if (!preview.length) {
        return '<div class="mini">当前条目没有下钻到关键变异预览，但知识库 bundle 和 verdict 仍保留。</div>';
      }
      return `
        <details class="trace-box">
          <summary>展开关键变异证据链 (${formatNum(preview.length)} 条预览)</summary>
          <div class="trace-grid">
            ${preview.map((variant) => `
              <div class="trace-item">
                <div class="trace-head">
                  <span class="trace-title">${escapeHtml(variant.gene || variant.rsid || variant.variant_id || "variant")}</span>
                  <span class="badge ${variant.evidence_type === "direct_annotation" ? "ok" : "warn"}">${escapeHtml(variant.evidence_type || "evidence")}</span>
                  <span class="badge ${variant.causality_level && variant.causality_level !== "trait_susceptibility_or_trait_annotation" ? "warn" : "ok"}">${escapeHtml(variant.causality_level || "N/A")}</span>
                </div>
                <div class="mini">variant_id: <code>${escapeHtml(variant.variant_id || "N/A")}</code></div>
                <div class="mini">gene: <code>${escapeHtml(variant.gene || "N/A")}</code> | rsID: <code>${escapeHtml(variant.rsid || "N/A")}</code> | 坐标: <code>${escapeHtml(variant.variant || "N/A")}</code></div>
                <div class="mini">作用角色: ${escapeHtml(variant.evidence_role || "N/A")}</div>
                <div class="mini">证据说明: ${escapeHtml(variant.why_it_matters || "N/A")}</div>
                ${renderSourceChain(variant.source_chain)}
              </div>
            `).join("")}
          </div>
        </details>
      `;
    }

    function renderBridgeOverlapDetails(traceability) {
      const summary = (traceability || {}).bridge_overlap_summary || {};
      if (!summary || (!summary.gene_overlap_count && !summary.rsid_overlap_count)) {
        return '<div class="mini">桥接重叠: 当前不是桥接条目，或没有额外桥接重叠信息。</div>';
      }
      return `
        <details class="trace-box">
          <summary>展开桥接重叠边界</summary>
          <div class="trace-grid">
            <div class="trace-item">
              <div class="mini">基因重叠数: ${escapeHtml(formatNum(summary.gene_overlap_count || 0))}</div>
              <div class="mini">rsID 重叠数: ${escapeHtml(formatNum(summary.rsid_overlap_count || 0))}</div>
              <div class="mini">重叠基因: ${escapeHtml(joinPreview(summary.overlap_genes || [], 18))}</div>
              <div class="mini">重叠 rsID: ${escapeHtml(joinPreview(summary.overlap_rsids || [], 18))}</div>
            </div>
          </div>
        </details>
      `;
    }

    function renderMetrics() {
      const overview = DATA.overview;
      const items = [
        ["过滤后变异", formatNum(overview.stage1_filtered_variant_count)],
        ["分块数", formatNum(overview.stage2_chunk_count)],
        ["16 模板", formatNum(overview.stage5_template_count)],
        ["知识库 trait", formatNum(overview.knowledge_base_trait_count)],
        ["桥接模板", formatNum((overview.knowledge_base_bridged_templates || []).length)],
        ["可选项目", formatNum((DATA.diseases || []).length)]
      ];
      document.getElementById("metrics").innerHTML = items.map(([k, v]) => `
        <div class="metric"><span class="k">${escapeHtml(k)}</span><span class="v">${escapeHtml(v)}</span></div>
      `).join("");
    }

    function renderOverview() {
      const overview = DATA.overview;
      const fillGates = overview.overall_fill_evidence_gate_counts || {};
      const stats = [
        ["直接知识库模板", formatNum((overview.knowledge_base_covered_templates || []).length)],
        ["桥接知识库模板", formatNum((overview.knowledge_base_bridged_templates || []).length)],
        ["填入双证据通过项", `${formatNum(fillGates.fillable || 0)} / ${formatNum(fillGates.total || 0)}`],
        ["三证据链通过项", `${formatNum(fillGates.three_evidence_passed || 0)} / ${formatNum(fillGates.total || 0)}`],
        ["未命中变异", formatNum(overview.stage4_unmatched_variant_count || 0)]
      ];
      const rules = [
        ["填入证据 A", "先由 Phase 1 路由证明这条 __CASE_ID__ 变异或 gene/rsid 可以进入某个模板候选范围。"],
        ["填入证据 B", "同时必须命中该模板自己的分块知识库，生成时明确使用哪份 knowledge_base.json。A+B 同时存在才允许填入模板项。"],
        ["后验验证 C", "填入后再用同一份模板知识库做辅助验证，记录 validation_input、verdict 和验证理由。"],
        ["合并判断", "模板内先全部保留证据项，再按规则合并: level 取最高，additive points 叠加；对倾向类项目只解释倾向，不硬判越高越好。"]
      ];
      const listChips = []
        .concat((overview.knowledge_base_covered_templates || []).map((name) => ({ text: `直接: ${name}`, cls: "ok" })))
        .concat((overview.knowledge_base_bridged_templates || []).map((name) => ({ text: `桥接: ${name}`, cls: "warn" })));
      document.getElementById("overviewStats").innerHTML = stats.map(([k, v]) => `<div class="stat-row"><span>${escapeHtml(k)}</span><strong>${escapeHtml(v)}</strong></div>`).join("");
      document.getElementById("overviewLists").innerHTML = listChips.map((item) => `<span class="badge ${item.cls}">${escapeHtml(item.text)}</span>`).join("");
      document.getElementById("overviewRules").innerHTML = rules.map(([title, body]) => `
        <div class="card">
          <h4>${escapeHtml(title)}</h4>
          <p>${escapeHtml(body)}</p>
        </div>
      `).join("");
    }

    function templateSearchText(row) {
      const phase1 = row.phase1_routing || {};
      const kbFill = row.knowledge_base_fill || {};
      const itemNames = (kbFill.items || []).map((item) => `${item.trait_name_cn || ""} ${item.trait_name_en || ""}`).join(" ");
      return `${row.template_name} ${(phase1.matched_topics || []).join(" ")} ${itemNames}`.toLowerCase();
    }

    function renderDiseasePicker() {
      const rows = (DATA.diseases || []).filter((row) => !state.diseaseQuery.trim() || diseaseSearchText(row).includes(state.diseaseQuery.trim().toLowerCase()));
      const select = document.getElementById("diseaseSelect");
      select.innerHTML = [`<option value="">按项目选择查看证据链</option>`]
        .concat(rows.map((row) => `<option value="${escapeHtml(row.disease_id)}" ${row.disease_id === state.currentDisease ? "selected" : ""}>${escapeHtml(row.disease_name_cn || row.disease_id)} (${formatNum(row.template_count || 0)})</option>`))
        .join("");
    }

    function renderTemplateList() {
      const query = state.query.trim().toLowerCase();
      const selectedDisease = findDisease();
      const diseaseTemplates = new Set((selectedDisease ? selectedDisease.templates : []).map((item) => item.template_name));
      const rows = DATA.templates.filter((row) => {
        if (selectedDisease && !diseaseTemplates.has(row.template_name)) return false;
        return !query || templateSearchText(row).includes(query);
      });
      const paged = slicePage(rows, state.templateListPage, 5);
      state.templateListPage = paged.page;
      document.getElementById("templateList").innerHTML = paged.rows.map((row) => {
        const phase1 = row.phase1_routing || {};
        const fill = row.knowledge_base_fill || {};
        const merge = row.knowledge_base_merge || {};
        const itemCount = merge.item_count || (row.knowledge_base_fill ? row.knowledge_base_fill.item_count : 0) || 0;
        const traitPreview = collectTemplateTraits(row, 4);
        const signal = collectTemplateSignal(row);
        const differenceHint = collectTemplateDifferenceHint(row);
        const gateSummary = formatGateCounts(fill.evidence_gate_counts || {}, itemCount);
        return `
          <button class="template-btn ${row.template_name === state.currentTemplate ? "active" : ""}" data-template="${escapeHtml(row.template_name)}">
            <div class="template-head">
              <strong>${escapeHtml(row.template_name)}</strong>
              <span class="badge ${badgeClass(row.coverage_status)}">${escapeHtml(badgeText(row.coverage_status))}</span>
              <div class="template-summary">${escapeHtml(differenceHint)}</div>
            </div>
            <div class="template-meta">
              <span>一阶段变异: ${escapeHtml(formatNum(phase1.variant_count || 0))}</span>
              <span>模板 item: ${escapeHtml(formatNum(itemCount))}</span>
            </div>
            <div class="template-tags">
              ${traitPreview.map((name) => `<span class="template-tag">${escapeHtml(name)}</span>`).join("") || '<span class="template-tag">暂无 trait 预览</span>'}
            </div>
            <div class="template-bridge">
              <strong>填入门槛</strong>
              <span>${escapeHtml(gateSummary)}</span>
              <strong style="margin-top:8px;">模板区分锚点</strong>
              <span>${escapeHtml(signal)}</span>
            </div>
          </button>
        `;
      }).join("") + renderPager("templateListPager", paged.page, paged.totalPages, "templateList") || '<div class="sub">没有匹配到模板。</div>';
      document.querySelectorAll(".template-btn").forEach((btn) => {
        btn.addEventListener("click", () => {
          state.currentTemplate = btn.dataset.template;
          state.kbPage = 0;
          state.mergePage = 0;
          setView("template");
          renderTemplateList();
          renderCurrentTemplate();
        });
      });
      bindPagers();
    }

    function renderDiseaseFocus() {
      const root = document.getElementById("diseaseFocus");
      const disease = findDisease();
      if (!disease) {
        const preview = (DATA.diseases || []).slice(0, 8);
        root.innerHTML = `
          <div class="sub">左侧先选一个项目，页面会切到“项目跨模板证据视角”，把这个项目在不同模板中的结论、验证和桥接边界一起展示。</div>
          ${preview.map((row) => `
            <div class="focus-card">
              <h4>${escapeHtml(row.disease_name_cn || row.disease_id)}</h4>
              <div class="mini">英文名: ${escapeHtml(row.disease_name_en || "N/A")}</div>
              <div class="mini">涉及模板: ${escapeHtml(formatNum(row.template_count || 0))}</div>
            </div>
          `).join("")}
        `;
        return;
      }
      const paged = slicePage(disease.templates || [], state.diseaseFocusPage, 4);
      state.diseaseFocusPage = paged.page;
      root.innerHTML = `
        <div class="focus-card">
          <h4>${escapeHtml(disease.disease_name_cn || disease.disease_id)}</h4>
          <div class="mini">trait_id: <code>${escapeHtml(disease.disease_id)}</code></div>
          <div class="mini">英文名: ${escapeHtml(disease.disease_name_en || "N/A")}</div>
          <div class="mini">关联模板数: ${escapeHtml(formatNum(disease.template_count || 0))}</div>
        </div>
        ${paged.rows.map((item) => `
          <div class="focus-card">
            <div class="btn-row" style="justify-content:space-between; align-items:center;">
              <h4>${escapeHtml(item.template_name)}</h4>
              <button class="template-link-btn" data-template-jump="${escapeHtml(item.template_name)}">查看模板详情</button>
            </div>
            <div class="keyvals">
              <span class="badge ${badgeClass(item.coverage_status)}">${escapeHtml(badgeText(item.coverage_status))}</span>
              <span class="chip">标签: ${escapeHtml(item.current_label || "N/A")}</span>
              <span class="chip">填充方式: ${escapeHtml(item.fill_method || "N/A")}</span>
              <span class="chip">验证结论: ${escapeHtml(item.validation_verdict || "N/A")}</span>
              <span class="chip">展示层级: ${escapeHtml(item.display_level || "N/A")}</span>
            </div>
            <div class="mini">结论: ${escapeHtml(item.template_item_explanation || "N/A")}</div>
            <div class="mini">层级原因: ${escapeHtml(item.level_explanation || "N/A")}</div>
            <div class="mini">报告边界: ${escapeHtml(item.reporting_boundary || "N/A")}</div>
            <div class="mini">验证说明: ${escapeHtml(item.validation_reason || "N/A")}</div>
            <div class="mini">桥接边界: ${escapeHtml(formatBridgeSummary(item.bridge_overlap_summary || {}))}</div>
            <div class="mini">关键变异数: ${escapeHtml(formatNum(item.key_evidence_variant_count || 0))}</div>
            <div class="mini">知识库包: <code>${escapeHtml(item.knowledge_base_json || "N/A")}</code></div>
            ${renderEvidenceGate(item)}
          </div>
        `).join("")}
        ${renderPager("diseaseFocusPager", paged.page, paged.totalPages, "diseaseFocus")}
      `;
      document.querySelectorAll("[data-template-jump]").forEach((btn) => {
        btn.addEventListener("click", () => {
          state.currentTemplate = btn.dataset.templateJump;
          state.kbPage = 0;
          state.mergePage = 0;
          setView("template");
          renderTemplateList();
          renderCurrentTemplate();
        });
      });
      bindPagers();
    }

    function renderHero(row) {
      const phase1 = row.phase1_routing || {};
      const fill = row.knowledge_base_fill || {};
      const merge = row.knowledge_base_merge || {};
      const chips = [
        badgeText(row.coverage_status),
        `一阶段变异: ${formatNum(phase1.variant_count || 0)}`,
        `填入门槛: ${formatGateCounts(fill.evidence_gate_counts || {}, fill.item_count || 0)}`,
        `一阶段基因: ${formatNum(phase1.gene_count || 0)}`,
        `路由后未命中: ${formatNum(DATA.overview.stage4_unmatched_variant_count || 0)}`
      ];
      if (merge.highest_display_level) chips.push(`最高层级: ${merge.highest_display_level}`);
      if (merge.additive_points) chips.push(`加和分: ${merge.additive_points}`);
      document.getElementById("heroTitle").textContent = row.template_name;
      document.getElementById("heroText").textContent = row.coverage_note;
      document.getElementById("heroChips").innerHTML = chips.map((text) => `<span class="chip">${escapeHtml(text)}</span>`).join("");
    }

    function renderFlow(row) {
      const overview = DATA.overview;
      const merge = row.knowledge_base_merge || {};
      const fill = row.knowledge_base_fill || {};
      const fillMode = (fill && fill.template_fill_mode) || "none";
      const gateSummary = formatGateCounts(fill.evidence_gate_counts || {}, fill.item_count || 0);
      const kbStep = !fill.item_count
        ? "当前模板没有同时满足路由证据和模板知识库输入的条目，因此不允许填入。"
        : fillMode === "bridge_only"
          ? `本模板使用桥接填入，共 ${formatNum(fill.item_count)} 个 item；每条都必须有路由重叠锚点和模板知识库输入。`
          : fillMode === "mixed"
            ? `本模板同时存在直接填入和桥接填入，共 ${formatNum(fill.item_count)} 个 item；${gateSummary}。`
            : `本模板直接填入 ${formatNum(fill.item_count)} 个 trait item；${gateSummary}。`;
      const steps = [
        ["输入 __CASE_ID__", `原始总变异 ${formatNum(overview.stage1_total_variant_count || 0)}，过滤后 ${formatNum(overview.stage1_filtered_variant_count || 0)}。`],
        ["标准化与分块", `按固定分块策略生成 ${formatNum(overview.stage2_chunk_count || 0)} 个 chunk。`],
        ["路由证据 A", `当前模板路由到 ${formatNum((row.phase1_routing || {}).variant_count || 0)} 条候选变异；候选只证明可进入模板范围，不等于已经填入。`],
        ["填入门槛 A+B", kbStep],
        ["验证与合并 C", merge.highest_display_level ? `填入后复用模板知识库验证；最高层级 ${merge.highest_display_level}，加和分 ${merge.additive_points || 0}。` : "当前没有模板级合并判断输出。"]
      ];
      document.getElementById("flow").innerHTML = steps.map(([title, body]) => `
        <div class="flow-step"><strong>${escapeHtml(title)}</strong><span>${escapeHtml(body)}</span></div>
      `).join("");
    }

    function renderPhase1(row) {
      const phase1 = row.phase1_routing || {};
      const evidenceSummary = Object.entries(phase1.evidence_types || {}).map(([k, v]) => `${k}:${v}`).join(", ") || "N/A";
      const stats = [
        ["候选变异数", formatNum(phase1.variant_count || 0)],
        ["候选基因数", formatNum(phase1.gene_count || 0)],
        ["候选 rsID 数", formatNum(phase1.rsid_count || 0)],
        ["证据类型", evidenceSummary]
      ];
      document.getElementById("phase1Stats").innerHTML = stats.map(([k, v]) => `<div class="stat-row"><span>${escapeHtml(k)}</span><strong>${escapeHtml(v)}</strong></div>`).join("");
      document.getElementById("phase1Topics").innerHTML = (phase1.matched_topics || []).map((topic) => `<span class="chip">${escapeHtml(topic)}</span>`).join("") || '<span class="chip">当前没有显式 topic 标签</span>';
      document.getElementById("phase1Variants").innerHTML = (phase1.variants_preview || []).map((item) => `
        <div class="card">
          <h4>${escapeHtml(item.gene || item.rsid || item.variant_id || "variant")}</h4>
          <p>rsID: <code>${escapeHtml(item.rsid || "N/A")}</code> | variant_id: <code>${escapeHtml(item.variant_id || "N/A")}</code></p>
          <div class="keyvals">${(item.matched_terms || []).map((term) => `<span class="chip">${escapeHtml(term)}</span>`).join("")}</div>
          <div class="mini">来源库: ${escapeHtml((item.evidence_sources || []).join(", ") || "N/A")}</div>
        </div>
      `).join("") || '<div class="sub">当前模板没有变异预览。</div>';
    }

    function renderKb(row) {
      const fill = row.knowledge_base_fill;
      if (!fill) {
        document.getElementById("kbStats").innerHTML = '<div class="stat-row"><span>状态</span><strong>当前无知识库填充</strong></div><div class="stat-row"><span>说明</span><strong>只展示 phase-1 路由边界</strong></div>';
        document.getElementById("kbItems").innerHTML = '<div class="sub">这个模板还没有 trait 级知识库包，所以这里不生成结论，也不伪造验证。</div>';
        return;
      }
      const fillMode = fill.template_fill_mode || "direct_only";
      const fillModeText = fillMode === "bridge_only"
        ? "只含桥接解释"
        : fillMode === "mixed"
          ? "直接填充 + 桥接解释"
          : "直接知识库填充";
      const verdictSummary = Object.entries(fill.knowledge_base_validation_counts || {}).map(([k, v]) => `${k}:${v}`).join(", ") || "N/A";
      const stats = [
        ["模板 item 数", formatNum(fill.item_count || 0)],
        ["填入门槛", formatGateCounts(fill.evidence_gate_counts || {}, fill.item_count || 0)],
        ["填充模式", fillModeText],
        ["后验验证 verdict", verdictSummary],
        ["fill packet", fill.template_fill_packet || "N/A"]
      ];
      document.getElementById("kbStats").innerHTML = stats.map(([k, v]) => `<div class="stat-row"><span>${escapeHtml(k)}</span><strong>${escapeHtml(v)}</strong></div>`).join("");
      const paged = slicePage(fill.items || [], state.kbPage, 4);
      state.kbPage = paged.page;
      document.getElementById("kbItems").innerHTML = paged.rows.map((item) => `
        <div class="card">
          <h4>${escapeHtml(item.trait_name_cn || item.trait_id)}</h4>
          <p>${escapeHtml(item.template_item_explanation || item.template_item_conclusion || "当前没有解释文本")}</p>
          <div class="keyvals">
            <span class="chip">标签: ${escapeHtml(item.current_label || "N/A")}</span>
            <span class="chip">填充方式: ${escapeHtml(item.fill_method || "N/A")}</span>
            <span class="chip">验证结论: ${escapeHtml(((item.knowledge_base_validation || {}).verdict) || "N/A")}</span>
            <span class="chip">关键变异: ${escapeHtml(formatNum(((item.evidence_traceability || {}).key_evidence_variant_count) || 0))}</span>
          </div>
          ${renderEvidenceGate(item)}
          <div class="mini">定义项: ${escapeHtml(item.template_item_definition || "N/A")}</div>
          <div class="mini">报告边界: ${escapeHtml(item.reporting_boundary || "N/A")}</div>
          <div class="mini">桥接摘要: ${escapeHtml(formatBridgeSummary(((item.evidence_traceability || {}).bridge_overlap_summary) || {}))}</div>
          <div class="mini">生成输入知识库: <code>${escapeHtml(((item.knowledge_base_inputs || {}).generation_input) || "N/A")}</code></div>
          <div class="mini">验证输入知识库: <code>${escapeHtml(((item.knowledge_base_inputs || {}).validation_input) || "N/A")}</code></div>
          <div class="mini">验证原因: ${escapeHtml(((item.knowledge_base_validation || {}).verdict_reason) || ((item.knowledge_base_validation || {}).summary) || "N/A")}</div>
          <div class="trace-wrap">
            ${renderBridgeOverlapDetails(item.evidence_traceability || {})}
            ${renderKeyEvidenceVariants(item.evidence_traceability || {})}
          </div>
        </div>
      `).join("") + renderPager("kbPager", paged.page, paged.totalPages, "kb");
      bindPagers();
    }

    function renderMerge(row) {
      const merge = row.knowledge_base_merge;
      if (!merge) {
        document.getElementById("mergeStats").innerHTML = '<div class="stat-row"><span>状态</span><strong>暂无模板级合并输出</strong></div><div class="stat-row"><span>原因</span><strong>当前没有可复用的知识库填充结果</strong></div>';
        document.getElementById("mergeItems").innerHTML = '<div class="sub">这个模板还未进入合并层，所以不会生成“高/中/低/倾向”展示结论。</div>';
        return;
      }
      const stats = [
        ["最高层级", merge.highest_display_level || "N/A"],
        ["加和分", formatNum(merge.additive_points || 0)],
        ["同库复用校验", merge.knowledge_base_reuse_passed ? "通过" : "未通过"],
        ["合并项三证据", formatGateCounts(merge.evidence_gate_counts || {}, merge.item_count || 0)],
        ["人工复核队列", formatNum(merge.manual_review_queue_count || 0)],
        ["覆盖状态", badgeText(row.coverage_status)]
      ];
      document.getElementById("mergeStats").innerHTML = stats.map(([k, v]) => `<div class="stat-row"><span>${escapeHtml(k)}</span><strong>${escapeHtml(v)}</strong></div>`).join("");
      const paged = slicePage(merge.items || [], state.mergePage, 4);
      state.mergePage = paged.page;
      document.getElementById("mergeItems").innerHTML = paged.rows.map((item) => `
        <div class="card">
          <h4>${escapeHtml(item.trait_name_cn || item.trait_id)}</h4>
          <p>${escapeHtml(item.template_item_explanation || item.template_item_conclusion || "当前没有解释文本")}</p>
          <div class="keyvals">
            <span class="chip">展示层级: ${escapeHtml(item.display_level || "N/A")}</span>
            <span class="chip">层级轴: ${escapeHtml(item.level_axis || "N/A")}</span>
            <span class="chip">层级排名: ${escapeHtml(formatNum(item.level_rank || 0))}</span>
            <span class="chip">复用校验: ${escapeHtml(((item.knowledge_base_reuse_check || {}).pass) ? "通过" : "未通过")}</span>
          </div>
          ${renderEvidenceGate(item)}
          <div class="mini">层级原因: ${escapeHtml(item.level_explanation || "N/A")}</div>
          <div class="mini">报告边界: ${escapeHtml(item.reporting_boundary || "N/A")}</div>
          <div class="mini">验证结果: ${escapeHtml(((item.knowledge_base_validation || {}).verdict) || "N/A")} | ${escapeHtml(((item.knowledge_base_validation || {}).verdict_reason) || ((item.knowledge_base_validation || {}).summary) || "")}</div>
          <div class="mini">知识库包: <code>${escapeHtml((((item.evidence_traceability || {}).knowledge_base_json) || ((item.knowledge_base_reuse_check || {}).generation_input) || "N/A"))}</code></div>
          <div class="trace-wrap">
            ${renderBridgeOverlapDetails(item.evidence_traceability || {})}
            ${renderKeyEvidenceVariants(item.evidence_traceability || {})}
          </div>
        </div>
      `).join("") + renderPager("mergePager", paged.page, paged.totalPages, "merge");
      bindPagers();
    }

    function renderCurrentTemplate() {
      const row = findTemplate();
      if (!row) return;
      renderHero(row);
      renderFlow(row);
      renderPhase1(row);
      renderKb(row);
      renderMerge(row);
    }

    document.getElementById("search").addEventListener("input", (event) => {
      state.query = event.target.value || "";
      state.templateListPage = 0;
      renderTemplateList();
    });
    document.getElementById("diseaseSearch").addEventListener("input", (event) => {
      state.diseaseQuery = event.target.value || "";
      renderDiseasePicker();
    });
    document.getElementById("diseaseSelect").addEventListener("change", (event) => {
      state.currentDisease = event.target.value || "";
      state.templateListPage = 0;
      state.diseaseFocusPage = 0;
      state.kbPage = 0;
      state.mergePage = 0;
      const disease = findDisease();
      if (disease && disease.templates && disease.templates[0]) {
        state.currentTemplate = disease.templates[0].template_name;
      }
      setView("disease");
      renderDiseasePicker();
      renderDiseaseFocus();
      renderTemplateList();
      renderCurrentTemplate();
    });
    document.getElementById("clearDisease").addEventListener("click", () => {
      state.currentDisease = "";
      state.templateListPage = 0;
      state.diseaseFocusPage = 0;
      renderDiseasePicker();
      renderDiseaseFocus();
      renderTemplateList();
      renderCurrentTemplate();
    });
    document.querySelectorAll(".tab-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        setView(btn.dataset.view || "overview");
      });
    });

    renderMetrics();
    renderOverview();
    renderDiseasePicker();
    renderDiseaseFocus();
    renderTemplateList();
    renderCurrentTemplate();
    setView("overview");
  </script>
</body>
</html>
"""
    return html_template.replace("__CASE_DATA_JSON__", payload_text).replace("__CASE_ID__", case_id)


def main() -> None:
    args = build_parser().parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    dataset = build_dataset(args)
    (output_dir / "case_template_demo_data.json").write_text(
        json.dumps(dataset, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    (output_dir / "case_template_demo.html").write_text(
        build_html(dataset),
        encoding="utf-8",
    )
    print(f"Built case template demo into {output_dir}")


if __name__ == "__main__":
    main()
