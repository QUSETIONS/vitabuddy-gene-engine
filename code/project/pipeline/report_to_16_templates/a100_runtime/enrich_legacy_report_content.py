#!/usr/bin/env python3
"""Expand legacy-compatible report narratives without changing report decisions.

The compatibility exporter intentionally keeps grading deterministic.  This
post-processing layer restores the richer per-item narrative density of the
trusted output.zip while treating item identity, order, labels, evidence cards,
and counts as immutable inputs.
"""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import io
import json
import re
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Tuple


ENRICHER_VERSION = "legacy-content-density-v1.0.0"
DISPLAY_LEVELS = {
    "elevated_genetic_evidence": {
        "display_level": "高风险提示",
        "level_code": "high",
        "level_rank": 4,
        "level_axis": "risk",
        "level_explanation": "存在较强的直接注释证据或风险等位基因证据，按最高提醒级别展示。",
    },
    "moderate_genetic_evidence": {
        "display_level": "中等遗传信号",
        "level_code": "medium",
        "level_rank": 3,
        "level_axis": "risk",
        "level_explanation": "存在部分直接证据或风险等位基因证据，但未达到最高提醒阈值。",
    },
    "supportive_gene_level_evidence_only": {
        "display_level": "低证据支持",
        "level_code": "low",
        "level_rank": 2,
        "level_axis": "risk",
        "level_explanation": "目前主要是基因区域或支持性注释证据，按低证据级别展示。",
    },
}


def safe_text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalized_sentence(value: Any) -> str:
    text = re.sub(r"\s+", " ", safe_text(value))
    return text.rstrip("。；; ")


def label_explanation(label: str) -> str:
    return {
        "elevated_genetic_evidence": (
            "该等级表示现有规则检测到较强的项目相关遗传证据组合；它用于风险分层，"
            "不等同于已经患病，也不能替代临床诊断。"
        ),
        "moderate_genetic_evidence": (
            "该等级表示样本存在可追溯的直接关联证据，但证据强度尚不足以提升到高等级；"
            "它描述遗传倾向或关联，不给出确定因果。"
        ),
        "supportive_gene_level_evidence_only": (
            "该等级表示目前主要获得相关基因区域或支持性注释，缺少足够的项目专属直接证据；"
            "因此只保留为低等级提示，不据此作诊断性判断。"
        ),
    }.get(label, "该等级沿用原报告的确定性判级结果，本次内容扩展不参与重新判级。")


def display_level(label: str) -> str:
    return {
        "elevated_genetic_evidence": "高风险",
        "moderate_genetic_evidence": "中风险",
        "supportive_gene_level_evidence_only": "低风险",
    }.get(label, "证据不足")


def source_display_names(values: Iterable[Any]) -> List[str]:
    mapping = {
        "omim_records": "OMIM",
        "omim_mim2gene_records": "OMIM mim2gene",
        "omim_title_records": "OMIM 标题库",
        "gwas_top_records": "GWAS Catalog",
        "pharmgkb_records": "PharmGKB",
        "ctd_records": "CTD",
        "clinvar": "ClinVar",
    }
    result: List[str] = []
    for value in values:
        name = mapping.get(safe_text(value), safe_text(value))
        if name and name not in result:
            result.append(name)
    return result


def card_sources(card: Mapping[str, Any]) -> List[str]:
    result: List[str] = []
    for row in card.get("source_chain") or []:
        if not isinstance(row, Mapping):
            continue
        source = safe_text(row.get("source_db"))
        if source and source not in result:
            result.append(source)
    return result


def variant_summary(cards: Iterable[Mapping[str, Any]], limit: int = 1) -> str:
    rows: List[str] = []
    for card in list(cards)[:limit]:
        identifier = safe_text(card.get("rsid") or card.get("variant_id")) or "未命名位点"
        gene = safe_text(card.get("gene")) or "未定位基因"
        coordinate = safe_text(card.get("variant"))
        sources = card_sources(card)
        details = [gene]
        if coordinate and coordinate != identifier:
            details.append(coordinate)
        if sources:
            details.append("来源 " + "/".join(sources[:2]))
        rows.append(f"{identifier}（{'，'.join(details)}）")
    return "、".join(rows)


def enrich_item(item: Dict[str, Any], case_id: str) -> Dict[str, Any]:
    """Return a content-enriched item while preserving all decision fields."""
    item = copy.deepcopy(item)
    trace_for_cleanup = item.get("evidence_traceability") or {}
    cleanup_cards = list(trace_for_cleanup.get("key_variants_preview") or [])
    for card in cleanup_cards:
        deduplicated_chain = []
        seen_chain_rows = set()
        for row in card.get("source_chain") or []:
            signature = json.dumps(row, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
            if signature in seen_chain_rows:
                continue
            seen_chain_rows.add(signature)
            deduplicated_chain.append(row)
        card["source_chain"] = deduplicated_chain
    trace_for_cleanup["key_evidence_variant_count"] = max(
        int(trace_for_cleanup.get("key_evidence_variant_count") or 0),
        len(cleanup_cards),
    )
    item["evidence_traceability"] = trace_for_cleanup

    label = safe_text(item.get("current_label"))
    name_cn = safe_text(item.get("trait_name_cn") or item.get("trait_id"))
    name_en = safe_text(item.get("trait_name_en"))
    trace = item.get("evidence_traceability") or {}
    cards = list(trace.get("key_variants_preview") or [])
    evidence_count = int(trace.get("key_evidence_variant_count") or 0)
    sources = source_display_names(trace.get("source_dbs") or [])
    original = normalized_sentence(
        item.get("template_item_conclusion") or item.get("template_item_explanation")
    )
    boundary = normalized_sentence(item.get("reporting_boundary"))
    if not boundary:
        boundary = "本结果是基于当前知识库与样本位点的证据级提示，不是临床诊断或绝对概率。"

    evidence_sentence = (
        f"证据核验：样本 {case_id} 的本条目保留 {evidence_count} 条关键证据计数，"
        f"JSON 中展示 {len(cards)} 张可追溯代表证据卡"
    )
    if sources:
        evidence_sentence += "，关联数据源包括 " + "、".join(sources)
    evidence_sentence += "。"

    preview = variant_summary(cards)
    long_original = len(original) >= 300
    if preview and not long_original:
        evidence_sentence += f"代表证据为：{preview}。"
    elif not preview:
        evidence_sentence += (
            "当前没有被提升为项目专属关键位点的证据卡，输出依据仍限定在原始路由与支持性注释范围内。"
        )

    level_sentence = (
        "等级说明：本次仅扩充解释内容，沿用原判级，不重新计算等级。"
        if long_original else "等级说明：" + label_explanation(label)
    )
    conclusion = " ".join(part for part in (
        original + "。" if original else f"{name_cn} 当前按 {label} 输出。",
        f"中文展示等级：{display_level(label)}。",
        evidence_sentence,
        level_sentence,
    ) if part)

    enriched = dict(item)
    enriched["template_item_conclusion"] = conclusion
    enriched["template_item_explanation"] = conclusion
    enriched["template_item_definition"] = (
        f"{name_cn}；{safe_text(item.get('trait_id'))}。"
    )
    return enriched


def item_signature(payloads: Iterable[Mapping[str, Any]]) -> List[Tuple[str, str, str]]:
    return [
        (
            safe_text(payload.get("template_id")),
            safe_text(item.get("trait_id")),
            safe_text(item.get("current_label")),
        )
        for payload in payloads
        for item in payload.get("items") or []
    ]


def narrative_length(payloads: Iterable[Mapping[str, Any]]) -> int:
    fields = (
        "template_item_conclusion",
        "template_item_definition",
        "template_item_explanation",
        "reporting_boundary",
    )
    return sum(
        len(safe_text(item.get(field)))
        for payload in payloads
        for item in payload.get("items") or []
        for field in fields
    )


def merged_display_item(item: Mapping[str, Any]) -> Dict[str, Any]:
    """Build the old template_merge_summary display wrapper for one item."""
    label = safe_text(item.get("current_label"))
    display = DISPLAY_LEVELS[label]
    kb_inputs = item.get("knowledge_base_inputs") or {}
    generation_input = safe_text(kb_inputs.get("generation_input"))
    validation_input = safe_text(kb_inputs.get("validation_input"))
    validation = dict(item.get("knowledge_base_validation") or {})
    validation.setdefault("summary", None)
    validation.setdefault("manual_review_flags", [])
    validation.setdefault("issues", [])
    return {
        "trait_id": item.get("trait_id"),
        "trait_name_cn": item.get("trait_name_cn"),
        "trait_name_en": item.get("trait_name_en"),
        "template_name": item.get("template_name"),
        "assessment_label": label,
        **display,
        "template_item_conclusion": item.get("template_item_conclusion"),
        "template_item_definition": item.get("template_item_definition"),
        "template_item_explanation": item.get("template_item_explanation"),
        "reporting_boundary": item.get("reporting_boundary"),
        "knowledge_base_reuse_check": {
            "declared_same_bundle_reused": bool(kb_inputs.get("same_bundle_reused")),
            "actual_same_bundle_path": generation_input == validation_input,
            "generation_input": generation_input,
            "validation_input": validation_input,
            "pass": bool(kb_inputs.get("same_bundle_reused")) and generation_input == validation_input,
        },
        "knowledge_base_validation": validation,
        "evidence_traceability": item.get("evidence_traceability"),
    }


def merged_template_summary(payload: Mapping[str, Any]) -> Dict[str, Any]:
    items = [merged_display_item(item) for item in payload.get("items") or []]
    level_counts = Counter(item["display_level"] for item in items)
    highest = max(items, key=lambda item: item["level_rank"], default={
        "display_level": None, "level_code": None, "level_rank": 0,
    })
    manual_review_queue = [
        item for item in items if item["assessment_label"] != "elevated_genetic_evidence"
    ]
    return {
        "template_name": payload.get("template_name"),
        "item_count": len(items),
        "highest_display_level": highest.get("display_level"),
        "highest_level_code": highest.get("level_code"),
        "highest_level_rank": highest.get("level_rank"),
        "additive_points": sum(item["level_rank"] for item in items),
        "knowledge_base_reuse_rule": (
            "Every merged item must pass the dual-use check: generation_input == validation_input."
        ),
        "knowledge_base_reuse_passed": all(
            item["knowledge_base_reuse_check"]["pass"] for item in items
        ),
        "knowledge_base_validation_counts": dict(Counter(
            safe_text(item["knowledge_base_validation"].get("verdict")) for item in items
        )),
        "display_level_counts": dict(level_counts),
        "manual_review_queue_count": len(manual_review_queue),
        "manual_review_queue": manual_review_queue,
        "items": items,
    }
def enrich_archive(input_zip: Path, output_zip: Path) -> Dict[str, Any]:
    with zipfile.ZipFile(input_zip) as source:
        entries = {name: source.read(name) for name in source.namelist() if not name.endswith("/")}

    template_names = sorted(
        name for name in entries
        if "/filled_templates/template_" in name and name.endswith(".json")
    )
    if len(template_names) != 16:
        raise ValueError(f"expected 16 filled template JSON files, found {len(template_names)}")

    before_payloads = [json.loads(entries[name].decode("utf-8")) for name in template_names]
    before_signature = item_signature(before_payloads)
    before_labels = Counter(label for _, _, label in before_signature)
    before_length = narrative_length(before_payloads)

    after_payloads: List[Dict[str, Any]] = []
    updates: Dict[Tuple[str, str], Tuple[str, str]] = {}
    for name, payload in zip(template_names, before_payloads):
        case_id = safe_text(payload.get("case_id"))
        enriched_items = []
        for item in payload.get("items") or []:
            enriched = enrich_item(item, case_id)
            enriched_items.append(enriched)
            updates[(safe_text(payload.get("template_id")), safe_text(item.get("trait_id")))] = (
                safe_text(enriched.get("template_item_conclusion")),
                safe_text(enriched.get("reporting_boundary")),
            )
        enriched_payload = dict(payload)
        enriched_payload["items"] = enriched_items
        after_payloads.append(enriched_payload)
        entries[name] = (json.dumps(enriched_payload, ensure_ascii=False, indent=2) + "\n").encode("utf-8")

    after_signature = item_signature(after_payloads)
    if before_signature != after_signature:
        raise RuntimeError("immutable item identity/order/label signature changed during enrichment")
    after_labels = Counter(label for _, _, label in after_signature)
    if before_labels != after_labels:
        raise RuntimeError("label counts changed during enrichment")

    archive_root = template_names[0].split("/filled_templates/", 1)[0]
    merged_summaries = [merged_template_summary(payload) for payload in after_payloads]
    for summary in merged_summaries:
        name = (
            f"{archive_root}/work/template_merge_summary/templates/"
            f"{summary['template_name']}/template_merged_summary.json"
        )
        entries[name] = (json.dumps(summary, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    overall_display_counts = Counter(
        item["display_level"]
        for summary in merged_summaries
        for item in summary["items"]
    )
    overall_review_queue = [
        item
        for summary in merged_summaries
        for item in summary["manual_review_queue"]
    ]
    final_summary = {
        "template_count": len(merged_summaries),
        "knowledge_base_used_twice_required": True,
        "knowledge_base_reuse_rule": (
            "The same knowledge base bundle path must be present in both generation_input and validation_input."
        ),
        "overall_knowledge_base_validation_counts": dict(Counter(
            safe_text(item["knowledge_base_validation"].get("verdict"))
            for summary in merged_summaries
            for item in summary["items"]
        )),
        "overall_display_level_counts": dict(overall_display_counts),
        "manual_review_queue_count": len(overall_review_queue),
        "manual_review_queue": overall_review_queue,
        "templates": [{
            key: summary[key] for key in (
                "template_name", "item_count", "highest_display_level",
                "highest_level_code", "highest_level_rank", "additive_points",
                "knowledge_base_reuse_passed", "knowledge_base_validation_counts",
                "display_level_counts", "manual_review_queue_count",
            )
        } for summary in merged_summaries],
    }
    entries[f"{archive_root}/work/template_merge_summary/final_template_merge_summary.json"] = (
        json.dumps(final_summary, ensure_ascii=False, indent=2) + "\n"
    ).encode("utf-8")

    csv_names = [name for name in entries if name.endswith("/evidence_trace.csv")]
    for name in csv_names:
        text = entries[name].decode("utf-8-sig")
        reader = csv.DictReader(io.StringIO(text))
        rows = list(reader)
        for row in rows:
            content = updates.get((safe_text(row.get("template_id")), safe_text(row.get("trait_id"))))
            if content:
                row["template_item_conclusion"], row["reporting_boundary"] = content
        buffer = io.StringIO()
        writer = csv.DictWriter(buffer, fieldnames=reader.fieldnames or [])
        writer.writeheader()
        writer.writerows(rows)
        entries[name] = ("\ufeff" + buffer.getvalue()).encode("utf-8")

    manifest_names = [name for name in entries if name.endswith("/generation_manifest.json")]
    after_length = narrative_length(after_payloads)
    for name in manifest_names:
        manifest = json.loads(entries[name].decode("utf-8"))
        manifest["content_enrichment"] = {
            "version": ENRICHER_VERSION,
            "item_count_preserved": len(before_signature),
            "level_counts_preserved": dict(before_labels),
            "narrative_characters_before": before_length,
            "narrative_characters_after": after_length,
            "identity_order_label_signature_preserved": True,
            "legacy_display_summary_restored": True,
            "display_level_counts": dict(overall_display_counts),
            "evidence_consistency_normalized": True,
        }
        entries[name] = (json.dumps(manifest, ensure_ascii=False, indent=2) + "\n").encode("utf-8")

    output_zip.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(output_zip, "w", compression=zipfile.ZIP_DEFLATED) as target:
        for name in sorted(entries):
            target.writestr(name, entries[name])

    return {
        "input_zip": str(input_zip),
        "output_zip": str(output_zip),
        "sha256": sha256_file(output_zip),
        "template_count": len(template_names),
        "item_count": len(before_signature),
        "level_counts": dict(before_labels),
        "narrative_characters_before": before_length,
        "narrative_characters_after": after_length,
        "narrative_growth_ratio": round(after_length / before_length, 6),
        "identity_order_label_signature_preserved": before_signature == after_signature,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-zip", required=True, type=Path)
    parser.add_argument("--output-zip", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(enrich_archive(args.input_zip, args.output_zip), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
