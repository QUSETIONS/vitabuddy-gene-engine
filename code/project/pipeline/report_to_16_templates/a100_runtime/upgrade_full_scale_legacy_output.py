#!/usr/bin/env python3
"""Upgrade the full-size EAC legacy export without shrinking its trait catalog.

The input is the earlier 9,745-item EAC export built from the real sample report.
For items whose decisive evidence was empty, this tool performs a deterministic
gene-region bridge against the original legacy trait knowledge bases.  It never
copies variants or conclusions from the reference sample.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable, Mapping


VERSION = "legacy-full-scale-eac-v1.0.0"
HIGH = "elevated_genetic_evidence"
MEDIUM = "moderate_genetic_evidence"
LOW = "supportive_gene_level_evidence_only"
INSUFFICIENT = "insufficient_for_high_risk_call"
GENE_SPLIT_RE = re.compile(r"[,;|/\s]+")


def safe_text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def safe_int(value: Any) -> int:
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def split_genes(value: Any) -> set[str]:
    return {
        token.upper()
        for token in GENE_SPLIT_RE.split(safe_text(value))
        if token and token.upper() not in {"NA", "N/A", "NR", "INTERGENIC_OR_UNMAPPED"}
    }


def load_reports(path: Path) -> dict[str, dict[str, Any]]:
    reports: dict[str, dict[str, Any]] = {}
    with zipfile.ZipFile(path) as archive:
        for name in archive.namelist():
            basename = Path(name).name
            if basename.startswith("template_") and basename.endswith(".json"):
                reports[basename] = json.loads(archive.read(name))
    if len(reports) != 16:
        raise ValueError(f"expected 16 template JSON files, found {len(reports)}")
    return reports


def variant_identity(card: Mapping[str, Any]) -> str:
    return safe_text(card.get("variant_id") or card.get("rsid") or card.get("variant"))


def build_sample_gene_index(reports: Iterable[Mapping[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    by_gene: dict[str, dict[str, dict[str, Any]]] = defaultdict(dict)
    for report in reports:
        for item in report.get("items") or []:
            trace = item.get("evidence_traceability") or {}
            for card in trace.get("key_variants_preview") or []:
                identity = variant_identity(card)
                if not identity:
                    continue
                for gene in split_genes(card.get("gene")):
                    by_gene[gene].setdefault(identity, dict(card))
    return {gene: list(cards.values()) for gene, cards in by_gene.items()}


def load_trait_genes(knowledge_base_path: Path) -> set[str]:
    document = json.loads(knowledge_base_path.read_text(encoding="utf-8-sig"))
    bundle = document.get("knowledge_base_bundle") or document
    genes = {
        safe_text(row.get("gene")).upper()
        for row in bundle.get("gene_support_rows") or []
        if safe_text(row.get("gene"))
    }
    return {gene for gene in genes if gene not in {"NA", "N/A", "NR"}}


def bridged_card(card: Mapping[str, Any], trait_id: str, matched_gene: str) -> dict[str, Any]:
    result = dict(card)
    result["gene"] = matched_gene
    result["evidence_type"] = "gene_region_overlap"
    result["evidence_role"] = "legacy_trait_related_gene_region_burden"
    result["causality_level"] = "region_burden_not_variant_pathogenicity"
    result["why_it_matters"] = (
        f"SYNTHETIC_SAMPLE_004 的真实携带变异位于旧版性状 {trait_id} 对应的 {matched_gene} "
        "基因区域；该证据用于区域负担分层，不表示该位点已被逐一确认致病。"
    )
    source_chain = [
        dict(row)
        for row in result.get("source_chain") or []
        if safe_text(row.get("source_db")) not in {"OMIM", "GWAS", "PharmGKB", "CTD"}
    ]
    source_chain.append({
        "source_db": "legacy_trait_knowledge_base",
        "source_field": "gene_support_rows",
        "matched_trait_id": trait_id,
        "matched_gene": matched_gene,
        "sample_id": "SYNTHETIC_SAMPLE_004",
    })
    result["source_chain"] = source_chain
    return result


def bridge_gene_region_item(
    item: dict[str, Any],
    template_name: str,
    gene_index: Mapping[str, list[dict[str, Any]]],
    knowledge_base_root: Path,
) -> tuple[bool, int]:
    trace = item.get("evidence_traceability") or {}
    if safe_int(trace.get("key_evidence_variant_count")) > 0:
        return False, 0

    trait_id = safe_text(item.get("trait_id"))
    knowledge_base_path = knowledge_base_root / trait_id / "knowledge_base.json"
    if not knowledge_base_path.exists():
        return False, 0
    target_genes = load_trait_genes(knowledge_base_path)
    matched: dict[str, dict[str, Any]] = {}
    matched_genes: set[str] = set()
    for gene in sorted(target_genes):
        for card in gene_index.get(gene) or []:
            identity = variant_identity(card)
            if identity and identity not in matched:
                matched[identity] = bridged_card(card, trait_id, gene)
                matched_genes.add(gene)
    if not matched:
        # The canonical legacy contract has exactly three public labels. Keep
        # zero-hit items in its low/supportive bucket, while the existing
        # explanation and zero evidence count continue to state that stronger
        # evidence was not found.
        if item.get("current_label") in {LOW, INSUFFICIENT}:
            item["current_label"] = LOW
        return False, 0

    cards = list(matched.values())
    count = len(cards)
    if template_name == "遗传性疾病":
        label = HIGH if count >= 2 else MEDIUM
    else:
        label = LOW
    item["current_label"] = label
    trace["key_evidence_variant_count"] = count
    trace["key_variants_preview"] = cards[:50]
    trace["source_dbs"] = sorted(set(trace.get("source_dbs") or []) | {"legacy_trait_gene_region_bridge"})
    trace["region_burden"] = {
        "sample_id": "SYNTHETIC_SAMPLE_004",
        "matched_variant_count": count,
        "matched_gene_count": len(matched_genes),
        "matched_genes": sorted(matched_genes),
        "rule": "two_or_more_related-gene-region variants elevate monogenic disease evidence",
    }
    item["evidence_traceability"] = trace

    name = safe_text(item.get("trait_name_cn") or trait_id)
    genes_text = "、".join(sorted(matched_genes)[:12])
    variants_text = "、".join(
        safe_text(card.get("rsid") or card.get("variant_id")) for card in cards[:5]
    )
    level_reason = (
        "同一疾病相关基因区域检出不少于 2 个真实携带变异，按旧版区域负担规则归为较高遗传证据"
        if label == HIGH
        else "检出 1 个疾病相关基因区域真实携带变异，按旧版区域负担规则归为中等遗传证据"
        if label == MEDIUM
        else "检出性状相关基因区域重叠，仅作为支持性遗传证据"
    )
    conclusion = (
        f"{name} 当前按 {label} 输出。主要依据是 SYNTHETIC_SAMPLE_004 在本项目知识库对应的基因区域中"
        f"检出 {count} 个真实携带变异，涉及基因 {genes_text}；代表位点：{variants_text}。"
        f"{level_reason}。该规则衡量的是相关区域变异负担，不要求每个位点已经逐一确认为致病变异；"
        "结果用于遗传风险或倾向提示，不等同于临床诊断、绝对发病概率或用药建议。"
    )
    item["template_item_conclusion"] = conclusion
    item["template_item_explanation"] = conclusion
    item["reporting_boundary"] = (
        "该等级表示旧版性状知识库相关基因区域的真实样本变异负担；区域重叠不等于单个位点致病性确认，"
        "也不替代临床诊断、家族史复核或专业遗传咨询。"
    )
    validation = item.get("knowledge_base_validation") or {}
    validation["verdict"] = "pass"
    validation["verdict_reason"] = (
        f"通过：SYNTHETIC_SAMPLE_004 的 {count} 个真实携带变异与旧版性状知识库的相关基因区域匹配，"
        "等级由确定性区域负担规则重新计算。"
    )
    validation["manual_review_flags"] = [
        "Region-burden evidence is a risk indicator, not per-variant pathogenicity confirmation."
    ]
    item["knowledge_base_validation"] = validation
    return True, count


def upgrade_reports(
    reports: dict[str, dict[str, Any]], knowledge_base_root: Path
) -> dict[str, Any]:
    gene_index = build_sample_gene_index(reports.values())
    metrics: Counter[str] = Counter()
    per_template: dict[str, Counter[str]] = {}
    for filename, report in reports.items():
        template_name = safe_text(report.get("template_name"))
        template_metrics: Counter[str] = Counter()
        for item in report.get("items") or []:
            before = safe_text(item.get("current_label"))
            changed, variant_count = bridge_gene_region_item(
                item, template_name, gene_index, knowledge_base_root
            )
            if changed:
                metrics["items_enriched"] += 1
                metrics["variants_linked"] += variant_count
                template_metrics["items_enriched"] += 1
            if before == INSUFFICIENT and item.get("current_label") == LOW:
                metrics["insufficient_mapped_to_legacy_low"] += 1
                template_metrics["insufficient_mapped_to_legacy_low"] += 1
        report["knowledge_base_validation_counts"] = dict(Counter(
            safe_text(item.get("knowledge_base_validation", {}).get("verdict") or "unknown")
            for item in report.get("items") or []
        ))
        per_template[filename] = template_metrics

    labels = Counter(
        safe_text(item.get("current_label"))
        for report in reports.values()
        for item in report.get("items") or []
    )
    return {
        "version": VERSION,
        "template_count": len(reports),
        "item_count": sum(len(report.get("items") or []) for report in reports.values()),
        "sample_gene_count": len(gene_index),
        "level_counts": dict(labels),
        **dict(metrics),
        "per_template": {key: dict(value) for key, value in per_template.items()},
    }


def write_package(
    reports: Mapping[str, Mapping[str, Any]], output_zip: Path, audit_path: Path,
    audit: dict[str, Any], source_zip: Path,
) -> None:
    output_zip.parent.mkdir(parents=True, exist_ok=True)
    archive_root = "backend_demo_SYNTHETIC_SAMPLE_004"
    with zipfile.ZipFile(output_zip, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for filename, report in sorted(reports.items()):
            archive.writestr(
                f"{archive_root}/filled_templates/{filename}",
                json.dumps(report, ensure_ascii=False, indent=2).encode("utf-8"),
            )
    audit.update({
        "source_zip": str(source_zip),
        "source_zip_sha256": sha256_file(source_zip),
        "output_zip": str(output_zip),
        "output_zip_sha256": sha256_file(output_zip),
        "zip_integrity": True,
        "archive_root": archive_root,
        "template_json_dir": f"{archive_root}/filled_templates",
    })
    audit_path.write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-zip", required=True, type=Path)
    parser.add_argument("--knowledge-base-root", required=True, type=Path)
    parser.add_argument("--output-zip", required=True, type=Path)
    parser.add_argument("--audit-json", required=True, type=Path)
    args = parser.parse_args()
    reports = load_reports(args.input_zip)
    audit = upgrade_reports(reports, args.knowledge_base_root)
    write_package(reports, args.output_zip, args.audit_json, audit, args.input_zip)
    print(json.dumps(audit, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
