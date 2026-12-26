from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple, cast

from knowledge_base_bundle import build_source_previews

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_INPUT_DIRS = [
    PROJECT_ROOT / "outputs" / "trait_evidence_all_expanded",
    PROJECT_ROOT / "outputs" / "trait_evidence_all_full_sources",
    PROJECT_ROOT / "outputs" / "trait_evidence_all",
    PROJECT_ROOT / "outputs" / "trait_evidence",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave2",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave3",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave4",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave5",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave6",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave7",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave8",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave9",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave10",
    PROJECT_ROOT / "outputs" / "trait_evidence_wave11",
]
DEFAULT_KNOWLEDGE_BASE_DIR = PROJECT_ROOT / "outputs" / "knowledge_bases_all_expanded"
DEFAULT_GWAS_TSV = PROJECT_ROOT / "data" / "gwas-catalog-download-associations-alt-full.tsv"

LABEL_MAP = {
    "elevated_genetic_evidence": "高遗传证据",
    "moderate_genetic_evidence": "中等遗传证据",
    "supportive_gene_level_evidence_only": "仅基因层支持",
    "insufficient_for_high_risk_call": "不足以支持高风险提示",
}

LABEL_TONE = {
    "elevated_genetic_evidence": "elevated",
    "moderate_genetic_evidence": "moderate",
    "supportive_gene_level_evidence_only": "supportive",
    "insufficient_for_high_risk_call": "low",
}

LABEL_DEFINITION_CN = {
    "elevated_genetic_evidence": "样本中至少存在 2 条可直接对应项目定义的 OMIM 权威注释，或 1 条 OMIM 直接注释加至少 1 条 GWAS 风险/倾向等位基因命中。",
    "moderate_genetic_evidence": "样本中至少存在 1 条 OMIM 直接注释，或至少 1 条 GWAS 风险等位基因命中，但强度尚未达到高遗传证据阈值。",
    "supportive_gene_level_evidence_only": "样本中出现了与该项目相关的基因支持，但未发现直接的 OMIM 项目注释，也未确认 GWAS 风险/倾向等位基因命中。",
    "insufficient_for_high_risk_call": "当前样本证据不足以支持该项目的高或中等遗传证据提示。",
}

SOURCE_PREVIEW_LIMITS = {
    "gwas_top_records": 3,
    "omim_records": 4,
    "omim_mim2gene_records": 4,
    "omim_title_records": 4,
    "hpo_records": 3,
    "ctd_records": 3,
}

SOURCE_PREVIEW_FIELDS = {
    "gwas_top_records": [
        "source_db",
        "DISEASE/TRAIT",
        "MAPPED_TRAIT",
        "MAPPED_GENE",
        "SNPS",
        "SNP_ID_CURRENT",
        "STRONGEST SNP-RISK ALLELE",
        "P-VALUE",
        "OR or BETA",
        "PUBMEDID",
        "LINK",
    ],
    "omim_records": ["source_db", "mim_number", "phenotype", "gene", "inheritance"],
    "omim_mim2gene_records": ["source_db", "mim_number", "gene", "type"],
    "omim_title_records": ["source_db", "mim_number", "title"],
    "hpo_records": ["source_db", "hpo_id", "hpo_name", "gene"],
    "ctd_records": ["source_db", "disease", "gene", "direct_evidence"],
}


def label_display(label: str) -> str:
    return LABEL_MAP.get(label, label)


def build_why_this_label_cn(
    trait_name_cn: str | None,
    direct_hit_count: Any,
    gwas_hit_count: Any,
    label: str,
) -> str:
    trait_name = trait_name_cn or "当前项目"
    if label == "elevated_genetic_evidence":
        return (
            f"该样本在“{trait_name}”上检测到 {direct_hit_count} 条 OMIM 直接项目注释命中，"
            f"以及 {gwas_hit_count} 条 GWAS 风险/倾向等位基因命中，已达到高遗传证据阈值。"
        )
    if label == "moderate_genetic_evidence":
        return (
            f"该样本在“{trait_name}”上已出现直接项目注释或 GWAS 风险/倾向等位基因命中，"
            f"当前直接命中 {direct_hit_count} 条、GWAS 命中 {gwas_hit_count} 条，"
            "因此判为中等遗传证据。"
        )
    if label == "supportive_gene_level_evidence_only":
        return (
            f"该样本在“{trait_name}”上目前主要体现为基因层支持，"
            f"尚无足够的 OMIM 直接命中或 GWAS 风险等位基因命中。"
        )
    return (
        f"该样本在“{trait_name}”上当前未形成足够强的直接项目证据，"
        "因此暂不支持更高等级的遗传证据提示。"
    )


def build_rule_boundary_cn(trait_name_cn: str | None) -> str:
    trait_name = trait_name_cn or "该项目"
    return (
        f"只有当样本携带可直接对应“{trait_name}”定义的权威注释，"
        "或命中经过整理的 GWAS 风险等位基因位点时，才允许上调到更高等级。"
        "单纯基因相关、CTD 共现、药物反应注释或不确定 ClinVar 标签，不能单独抬高风险。"
    )


def build_clinical_boundary_cn() -> str:
    return (
        "这里展示的是用于报告模板的遗传证据支持等级；疾病项目不等于临床确诊，生活/饮食项目不等于行为建议。"
        "GWAS 命中代表易感性、倾向或关联性证据，不应被当作单个位点致病性或确定行为结论的直接证明。"
    )


def build_non_escalating_evidence_cn() -> List[str]:
    return [
        "仅有 CTD 疾病共现记录，不足以单独抬高风险等级。",
        "仅有 PharmGKB 表型或药物反应注释，不足以单独抬高风险等级。",
        "ClinVar 中的良性或意义未明标签，不能单独证明疾病风险。",
    ]


def safe_int(value: Any) -> int:
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


def count_source_records(source_records: Dict[str, Any] | None) -> int:
    if not source_records:
        return 0
    count = 0
    for rows in source_records.values():
        if isinstance(rows, list):
            count += len(rows)
    return count


def build_knowledge_coverage(
    payload: Dict[str, Any],
    knowledge_base_payload: Dict[str, Any],
    knowledge_base_bundle: Dict[str, Any],
) -> Dict[str, Any]:
    assessment = payload.get("assessment", {})
    summary = payload.get("summary", {})
    validation = payload.get("knowledge_base_validation", {})
    source_records = knowledge_base_bundle.get("source_records") or {}
    source_record_count = count_source_records(source_records)
    direct_count = safe_int(assessment.get("authoritative_direct_hit_count"))
    gwas_count = safe_int(assessment.get("gwas_risk_allele_match_count"))
    gene_count = safe_int(summary.get("gene_level_support_count"))
    key_variant_count = safe_int(summary.get("key_evidence_variant_count"))
    has_kb_file = bool(knowledge_base_payload.get("_knowledge_base_json_path"))
    has_kb_sources = has_kb_file and source_record_count > 0
    has_direct = direct_count > 0
    has_gwas = gwas_count > 0
    has_direct_or_gwas = has_direct or has_gwas
    has_gene_support = gene_count > 0
    validation_verdict = validation.get("verdict") or "missing"

    if not has_kb_sources:
        status = "route_only_no_kb"
        label = "仅传统路由（知识库未覆盖）"
        tone = "route-only"
        explanation = (
            "该项目目前只有传统字段/模板路由或样本侧证据，现有分块知识库没有可用来源记录；"
            "可以展示为待补知识库项目，但不能作为知识库支持结论抬高。"
        )
        route_label = "传统字段或模板路由"
        knowledge_label = "未找到可用知识库来源"
    elif has_direct:
        status = "kb_direct_supported"
        label = "知识库直接命中"
        tone = "strong"
        explanation = (
            "填入模板时同时具备路由证据、样本直接注释命中和分块知识库来源；"
            "后续验证继续复用同一个项目知识库检查来源链和规则边界。"
        )
        route_label = "项目路由 + OMIM/权威直接注释"
        knowledge_label = f"知识库来源记录 {source_record_count} 条"
    elif has_gwas:
        status = "kb_gwas_sample_match"
        label = "知识库+GWAS精确命中"
        tone = "moderate"
        explanation = (
            "填入模板时 GWAS trait 路由、知识库来源记录和 10010 样本 rsID/风险等位基因匹配同时成立；"
            "结论只能表述为易感性、倾向或关联支持，不表述为单个位点致病。"
        )
        route_label = "项目路由 + GWAS trait 精确匹配"
        knowledge_label = f"GWAS/项目知识库来源记录 {source_record_count} 条"
    elif has_gene_support:
        status = "kb_gene_level_only"
        label = "知识库弱支持"
        tone = "weak"
        explanation = (
            "现有知识库有来源记录，且 10010 样本出现相关基因层支持；"
            "但没有直接权威命中或 GWAS 风险等位基因精确命中，因此只能作为弱支持或传统路由解释，不抬高风险等级。"
        )
        route_label = "传统字段/基因名路由"
        knowledge_label = f"知识库来源记录 {source_record_count} 条，但缺少直接或风险等位基因命中"
    else:
        status = "kb_no_sample_hit"
        label = "知识库有记录但样本未命中"
        tone = "weak"
        explanation = (
            "知识库里存在该项目来源，但 10010 当前没有形成直接、GWAS 或基因层样本命中；"
            "保留为可追溯参考，不作为个体化结论。"
        )
        route_label = "未形成样本命中路由"
        knowledge_label = f"知识库来源记录 {source_record_count} 条"

    fill_gate = (
        "模板填入门槛：路由证据和知识库输入必须同时存在；填入后还要用同一项目知识库做验证。"
        "若只有传统路由而知识库未覆盖，页面会明确标记为待补知识库，不允许冒充循证命中。"
    )
    validation_label = f"验证结论：{validation_verdict}"
    if validation.get("verdict_reason"):
        validation_label = f"{validation_label}；{validation.get('verdict_reason')}"

    return {
        "status": status,
        "label": label,
        "tone": tone,
        "has_knowledge_base_file": has_kb_file,
        "has_knowledge_base_sources": has_kb_sources,
        "source_record_count": source_record_count,
        "has_direct_or_gwas_evidence": has_direct_or_gwas,
        "has_direct_annotation": has_direct,
        "has_gwas_risk_match": has_gwas,
        "has_gene_level_support": has_gene_support,
        "key_evidence_variant_count": key_variant_count,
        "route_evidence_label": route_label,
        "knowledge_input_label": knowledge_label,
        "validation_label": validation_label,
        "fill_gate_cn": fill_gate,
        "explanation_cn": explanation,
        "no_kb_warning_cn": (
            "当前知识库未覆盖该项目；如要升级为循证填入，需要补充分块知识库来源并重新验证。"
            if status == "route_only_no_kb"
            else None
        ),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build a self-contained HTML demo for trait evidence packets.")
    parser.add_argument(
        "--inputs",
        nargs="+",
        default=[str(path) for path in DEFAULT_INPUT_DIRS],
        help="Directories that contain *_evidence.json files.",
    )
    parser.add_argument(
        "--output-dir",
        default=str(PROJECT_ROOT / "outputs" / "demo"),
        help="Directory to write the demo HTML and compact JSON.",
    )
    parser.add_argument(
        "--default-trait",
        default="hypertension",
        help="Trait id selected by default when the demo loads.",
    )
    parser.add_argument(
        "--knowledge-base-dir",
        default=str(DEFAULT_KNOWLEDGE_BASE_DIR),
        help="Optional trait knowledge-base package directory used to enrich the demo.",
    )
    parser.add_argument(
        "--gwas-tsv",
        default=str(DEFAULT_GWAS_TSV),
        help="Optional raw GWAS Catalog TSV used to build the reference-only trait catalog.",
    )
    return parser


def compact_source_chain(chain: List[Dict[str, Any]] | None) -> List[Dict[str, Any]]:
    if not chain:
        return []
    fields = [
        "source_db",
        "source_field",
        "matched_trait",
        "risk_allele",
        "matched_rsid",
        "sample_variant_id",
        "observed_alt",
        "pubmed_id",
    ]
    return [
        {field: item.get(field) for field in fields if item.get(field) not in (None, "")}
        for item in chain[:3]
        if isinstance(item, dict)
    ]


def compact_variant(row: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "gene": row.get("gene"),
        "rsid": row.get("rsid"),
        "variant_id": row.get("variant_id"),
        "coord": {
            "chrom": row.get("chrom"),
            "pos": row.get("pos"),
            "ref": row.get("ref"),
            "alt": row.get("alt"),
        },
        "evidence_type": row.get("evidence_type"),
        "evidence_role": row.get("evidence_role"),
        "causality_level": row.get("causality_level"),
        "clinvar_significance": row.get("clinvar_significance"),
        "trait": row.get("trait"),
        "risk_allele": row.get("risk_allele"),
        "observed_alt": row.get("observed_alt"),
        "p_value": row.get("p_value"),
        "effect_size": row.get("effect_size"),
        "pubmed_id": row.get("pubmed_id"),
        "why_it_matters": row.get("why_it_matters"),
        "matched_sources": row.get("matched_sources"),
        "source_chain": compact_source_chain(row.get("source_chain")),
    }


def compact_source_record(source_name: str, record: Dict[str, Any]) -> Dict[str, Any]:
    fields = SOURCE_PREVIEW_FIELDS.get(source_name)
    if not fields:
        return record
    compacted = {field: record.get(field) for field in fields if record.get(field) not in (None, "")}
    if "source_db" not in compacted:
        compacted["source_db"] = record.get("source_db") or source_name
    return compacted


def compact_source_previews(source_records: Dict[str, List[Dict[str, Any]]]) -> Dict[str, List[Dict[str, Any]]]:
    previews = build_source_previews(source_records, SOURCE_PREVIEW_LIMITS)
    return {
        source_name: [compact_source_record(source_name, row) for row in rows]
        for source_name, rows in previews.items()
    }


def load_knowledge_base_index(knowledge_base_dir: Path | None) -> Dict[str, Dict[str, Any]]:
    if not knowledge_base_dir or not knowledge_base_dir.exists():
        return {}
    manifest_path = knowledge_base_dir / "knowledge_base_manifest.json"
    if not manifest_path.exists():
        return {}
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    trait_index: Dict[str, Dict[str, Any]] = {}
    for row in manifest.get("traits", []):
        kb_json = Path(row["knowledge_base_json"])
        if kb_json.exists():
            trait_payload = json.loads(kb_json.read_text(encoding="utf-8"))
            trait_payload["_knowledge_base_json_path"] = str(kb_json)
            trait_index[row["trait_id"]] = trait_payload
    return trait_index


def compact_payload(
    payload: Dict[str, Any],
    source_path: Path,
    knowledge_base_payload: Dict[str, Any] | None,
) -> Dict[str, Any]:
    assessment = payload["assessment"]
    trait_def = payload["trait_definition"]
    evidence_chain = payload.get("evidence_chain", {})
    label = assessment["assessment_label"]
    knowledge_base_payload = knowledge_base_payload or {}
    knowledge_base_bundle = knowledge_base_payload.get("knowledge_base_bundle", {})
    trait_name_cn = trait_def.get("trait_name_cn")
    direct_hit_count = assessment.get("authoritative_direct_hit_count", 0)
    gwas_hit_count = assessment.get("gwas_risk_allele_match_count", 0)
    risk_definition = evidence_chain.get("risk_definition", {})
    assessment_explanation = evidence_chain.get("assessment_explanation", {})
    source_records = knowledge_base_bundle.get("source_records") or payload.get("source_records", {})
    source_previews = compact_source_previews(source_records)
    knowledge_coverage = build_knowledge_coverage(payload, knowledge_base_payload, knowledge_base_bundle)
    return {
        "trait_id": payload["trait_id"],
        "trait_name_cn": trait_name_cn,
        "trait_name_en": trait_def.get("trait_name_en"),
        "candidate_templates": trait_def.get("candidate_templates", []),
        "target_scope": trait_def.get("target_scope"),
        "assessment": assessment,
        "knowledge_base_validation": payload.get("knowledge_base_validation", {}),
        "knowledge_base_role": knowledge_base_payload.get("knowledge_base_role", {}),
        "knowledge_base_json_path": knowledge_base_payload.get("_knowledge_base_json_path"),
        "knowledge_coverage": knowledge_coverage,
        "label_display": label_display(label),
        "label_tone": LABEL_TONE.get(label, "low"),
        "summary": payload.get("summary", {}),
        "risk_definition": {
            **risk_definition,
            "label_definition_cn": LABEL_DEFINITION_CN,
            "rule_boundary_cn": build_rule_boundary_cn(trait_name_cn),
            "clinical_boundary_cn": build_clinical_boundary_cn(),
            "non_escalating_evidence_cn": build_non_escalating_evidence_cn(),
        },
        "assessment_explanation": {
            "why_this_label": assessment_explanation.get("why_this_label"),
            "why_this_label_cn": build_why_this_label_cn(
                trait_name_cn,
                direct_hit_count,
                gwas_hit_count,
                label,
            ),
            "authoritative_direct_hits_used_for_call": [
                compact_variant(row)
                for row in assessment_explanation.get("authoritative_direct_hits_used_for_call", [])[:5]
            ],
            "gwas_risk_matches_used_for_call": [
                compact_variant(row)
                for row in assessment_explanation.get("gwas_risk_matches_used_for_call", [])[:3]
            ],
        },
        "key_evidence_variants": [compact_variant(row) for row in payload.get("key_evidence_variants", [])[:3]],
        "direct_annotation_hits": [],
        "gwas_sample_hits": [],
        "gene_support_rows": payload.get("gene_support_rows", [])[:6],
        "source_previews": source_previews,
        "source_json_path": str(source_path),
    }


def build_index_row(detail: Dict[str, Any]) -> Dict[str, Any]:
    genes: set[str] = set()
    for row in detail.get("key_evidence_variants", []):
        if isinstance(row, dict) and row.get("gene"):
            genes.add(str(row["gene"]))
    for row in detail.get("gene_support_rows", []):
        if isinstance(row, dict) and row.get("gene"):
            genes.add(str(row["gene"]))
    source_traits: set[str] = set()
    for rows in (detail.get("source_previews") or {}).values():
        for row in rows:
            if not isinstance(row, dict):
                continue
            for key in ("DISEASE/TRAIT", "MAPPED_TRAIT", "disease", "phenotype", "hpo_name"):
                value = row.get(key)
                if value:
                    source_traits.add(str(value))
    search_text = " ".join(
        str(value)
        for value in [
            detail.get("trait_id"),
            detail.get("trait_name_cn"),
            detail.get("trait_name_en"),
            " ".join(detail.get("candidate_templates") or []),
            " ".join(sorted(genes)),
            " ".join(sorted(source_traits)[:20]),
        ]
        if value
    )
    assessment = detail.get("assessment", {})
    summary = detail.get("summary", {})
    knowledge_coverage = detail.get("knowledge_coverage", {})
    trait_id = detail["trait_id"]
    search_text = " ".join(
        [
            search_text,
            str((knowledge_coverage or {}).get("label") or ""),
            str((knowledge_coverage or {}).get("status") or ""),
        ]
    ).strip()
    return {
        "trait_id": trait_id,
        "trait_name_cn": detail.get("trait_name_cn"),
        "trait_name_en": detail.get("trait_name_en"),
        "candidate_templates": detail.get("candidate_templates", []),
        "target_scope": detail.get("target_scope"),
        "label_display": detail.get("label_display"),
        "label_tone": detail.get("label_tone"),
        "knowledge_coverage": {
            "status": knowledge_coverage.get("status"),
            "label": knowledge_coverage.get("label"),
            "tone": knowledge_coverage.get("tone"),
            "has_knowledge_base_sources": knowledge_coverage.get("has_knowledge_base_sources"),
            "has_direct_or_gwas_evidence": knowledge_coverage.get("has_direct_or_gwas_evidence"),
        },
        "assessment": {
            "assessment_label": assessment.get("assessment_label"),
            "authoritative_direct_hit_count": assessment.get("authoritative_direct_hit_count", 0),
            "gwas_risk_allele_match_count": assessment.get("gwas_risk_allele_match_count", 0),
        },
        "summary": {
            "key_evidence_variant_count": summary.get("key_evidence_variant_count", 0),
            "gene_level_support_count": summary.get("gene_level_support_count", 0),
            "unique_gene_count": summary.get("unique_gene_count", 0),
            "unique_rsid_count": summary.get("unique_rsid_count", 0),
        },
        "top_genes": sorted(genes)[:8],
        "detail_path": f"trait_details/{trait_id}.json",
        "search_text": search_text,
    }


def split_compact_values(value: Any, limit: int) -> List[str]:
    if value in (None, ""):
        return []
    parts = re.split(r"[,;]|\s-\s", str(value))
    seen: set[str] = set()
    values: List[str] = []
    for part in parts:
        item = part.strip()
        if not item or item in seen or item.upper() in {"NR", "NA", "N/A"}:
            continue
        seen.add(item)
        values.append(item)
        if len(values) >= limit:
            break
    return values


def extract_rsids(value: Any, limit: int) -> List[str]:
    if value in (None, ""):
        return []
    seen: set[str] = set()
    rsids: List[str] = []
    for match in re.findall(r"rs\d+", str(value), flags=re.IGNORECASE):
        rsid = match.lower()
        if rsid in seen:
            continue
        seen.add(rsid)
        rsids.append(rsid)
        if len(rsids) >= limit:
            break
    return rsids


def append_unique_item(item: Dict[str, Any], key: str, value: str, limit: int) -> None:
    values = cast(List[str], item.setdefault(key, []))
    if value not in values and len(values) < limit:
        values.append(value)


def infer_reference_templates(text: str) -> List[str]:
    term = text.lower()
    templates: List[str] = []
    if any(
        keyword in term
        for keyword in (
            "disease",
            "syndrome",
            "cancer",
            "carcinoma",
            "tumor",
            "diabetes",
            "hypertension",
            "asthma",
            "stroke",
            "cardio",
            "arthritis",
            "infection",
            "allergy",
            "obesity",
            "kidney",
            "liver",
            "lung",
            "breast",
            "prostate",
        )
    ):
        templates.append("健康风险")
    if any(
        keyword in term
        for keyword in (
            "drug",
            "pharmac",
            "warfarin",
            "statin",
            "clopidogrel",
            "metformin",
            "response",
            "adverse",
        )
    ):
        templates.append("药物指南")
    if any(
        keyword in term
        for keyword in (
            "milk",
            "lactose",
            "coffee",
            "caffeine",
            "alcohol",
            "taste",
            "diet",
            "food",
            "vitamin",
            "lemon",
            "intolerance",
            "metabolite",
        )
    ):
        templates.append("饮食偏好")
    if any(
        keyword in term
        for keyword in (
            "depression",
            "anxiety",
            "sleep",
            "neuroticism",
            "cognitive",
            "intelligence",
            "educational",
            "behavior",
            "behaviour",
            "psychiatric",
        )
    ):
        templates.append("心理特质")
    if any(keyword in term for keyword in ("exercise", "physical", "smoking", "sleep", "lifestyle")):
        templates.append("生活指导")
    if not templates:
        templates.append("研究项目")
    if "遗传倾向" not in templates and any(
        keyword in term for keyword in ("height", "bmi", "body mass", "hair", "eye color", "pigmentation")
    ):
        templates.insert(0, "遗传倾向")
    return templates[:3]


def build_gwas_reference_catalog(gwas_tsv: Path | None, index_rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    if not gwas_tsv or not gwas_tsv.exists():
        return {
            "meta": {
                "source_path": str(gwas_tsv) if gwas_tsv else "",
                "raw_gwas_row_count": 0,
                "raw_gwas_trait_count": 0,
                "sample_matched_reference_count": 0,
                "status": "missing_source",
            },
            "items": [],
        }

    matched_by_name = {
        str(row.get("trait_name_en") or "").strip().lower(): row
        for row in index_rows
        if row.get("trait_name_en")
    }
    by_trait: dict[str, dict[str, Any]] = {}
    raw_rows = 0
    with gwas_tsv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            raw_rows += 1
            trait = (row.get("DISEASE/TRAIT") or "").strip()
            if not trait:
                continue
            item = by_trait.get(trait)
            if item is None:
                templates = infer_reference_templates(trait)
                matched = matched_by_name.get(trait.lower())
                item = {
                    "trait_name": trait,
                    "templates": templates,
                    "row_count": 0,
                    "genes": [],
                    "rsids": [],
                    "pubmed_ids": [],
                    "personalized_status": "sample_matched" if matched else "reference_only",
                    "matched_trait_id": matched.get("trait_id") if matched else "",
                    "matched_label_display": matched.get("label_display") if matched else "",
                    "matched_detail_path": matched.get("detail_path") if matched else "",
                }
                by_trait[trait] = item
            row_count = item.get("row_count")
            item["row_count"] = (row_count if isinstance(row_count, int) else 0) + 1
            for gene in split_compact_values(row.get("MAPPED_GENE") or row.get("REPORTED GENE(S)"), 8):
                append_unique_item(item, "genes", gene, 8)
            for rsid in extract_rsids(row.get("SNPS"), 8):
                append_unique_item(item, "rsids", rsid, 8)
            pubmed_id = str(row.get("PUBMEDID") or "").strip()
            if pubmed_id:
                append_unique_item(item, "pubmed_ids", pubmed_id, 4)

    template_counts: dict[str, int] = defaultdict(int)
    items = list(by_trait.values())
    for item in items:
        for template in item["templates"]:
            template_counts[template] += 1
        item["search_text"] = " ".join(
            [
                item["trait_name"],
                " ".join(item["templates"]),
                " ".join(item["genes"]),
                " ".join(item["rsids"]),
                " ".join(item["pubmed_ids"]),
            ]
        )
    items.sort(
        key=lambda row: (
            0 if row["personalized_status"] == "sample_matched" else 1,
            -int(row["row_count"]),
            str(row["trait_name"]).lower(),
        )
    )
    return {
        "meta": {
            "source_path": str(gwas_tsv),
            "raw_gwas_row_count": raw_rows,
            "raw_gwas_trait_count": len(items),
            "sample_matched_reference_count": sum(1 for row in items if row["personalized_status"] == "sample_matched"),
            "template_counts": dict(sorted(template_counts.items())),
            "status": "ready",
        },
        "items": items,
    }


def pick_latest_files(input_dirs: List[Path]) -> Dict[str, Path]:
    picked: Dict[str, Tuple[float, Path]] = {}
    for directory in input_dirs:
        if not directory.exists():
            continue
        for path in directory.glob("*_evidence.json"):
            name = path.name
            trait_id = name[:-14] if name.endswith("_evidence.json") else name
            mtime = path.stat().st_mtime
            current = picked.get(trait_id)
            if current is None or mtime > current[0]:
                picked[trait_id] = (mtime, path)
    return {trait_id: info[1] for trait_id, info in picked.items()}


def build_demo_dataset(
    input_dirs: List[Path],
    default_trait: str,
    knowledge_base_dir: Path | None,
    gwas_tsv: Path | None,
) -> Dict[str, Any]:
    picked = pick_latest_files(input_dirs)
    knowledge_base_index = load_knowledge_base_index(knowledge_base_dir)
    details: Dict[str, Dict[str, Any]] = {}
    index_rows: List[Dict[str, Any]] = []
    for trait_id, path in sorted(picked.items()):
        payload = json.loads(path.read_text(encoding="utf-8"))
        detail = compact_payload(payload, path, knowledge_base_index.get(trait_id))
        details[trait_id] = detail
        index_rows.append(build_index_row(detail))
    default_trait_id = (
        default_trait
        if any(row["trait_id"] == default_trait for row in index_rows)
        else (index_rows[0]["trait_id"] if index_rows else "")
    )
    gwas_reference = build_gwas_reference_catalog(gwas_tsv, index_rows)
    coverage_counts: Dict[str, int] = defaultdict(int)
    for row in index_rows:
        status = ((row.get("knowledge_coverage") or {}).get("status") or "unknown")
        coverage_counts[status] += 1
    return {
        "index": {
            "default_trait_id": default_trait_id,
            "trait_count": len(index_rows),
            "coverage_counts": dict(sorted(coverage_counts.items())),
            "traits": index_rows,
            "reference_catalog": {
                "path": "gwas_reference_catalog.json",
                **gwas_reference["meta"],
            },
        },
        "details": details,
        "gwas_reference": gwas_reference,
    }


def build_html() -> str:
    return f"""<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>遗传项目循证演示</title>
  <style>
    :root {{
      --bg: #f6f2ea;
      --panel: #fffdf7;
      --ink: #19313a;
      --muted: #627780;
      --line: #dfd4c5;
      --accent: #8f4b2f;
      --accent-2: #1a6670;
      --chip: #f0e6d7;
      --soft: #fbf7ee;
      --elevated: #9f3f24;
      --moderate: #b97e19;
      --supportive: #2f6f67;
      --low: #5b6770;
      --shadow: 0 12px 32px rgba(23, 49, 62, 0.09);
      --shadow-soft: 0 5px 18px rgba(23, 49, 62, 0.06);
      --mono: "IBM Plex Mono", "SFMono-Regular", Consolas, monospace;
      --serif: "Source Han Serif SC", "Noto Serif SC", Georgia, serif;
      --sans: "Source Han Sans SC", "Noto Sans SC", "Segoe UI", sans-serif;
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      background:
        linear-gradient(90deg, rgba(25,49,58,0.045) 1px, transparent 1px),
        linear-gradient(180deg, rgba(25,49,58,0.035) 1px, transparent 1px),
        radial-gradient(circle at top left, rgba(143,75,47,0.08), transparent 26%),
        linear-gradient(180deg, #faf6ee 0%, var(--bg) 100%);
      background-size: 28px 28px, 28px 28px, auto, auto;
      color: var(--ink);
      font-family: var(--sans);
    }}
    .layout {{
      display: grid;
      grid-template-columns: 340px minmax(0, 1fr);
      min-height: 100vh;
    }}
    .sidebar {{
      border-right: 1px solid var(--line);
      padding: 22px 18px;
      background: rgba(255,253,247,0.88);
      backdrop-filter: blur(14px);
      position: sticky;
      top: 0;
      height: 100vh;
      overflow: auto;
    }}
    .brand {{
      font-family: var(--serif);
      font-size: 24px;
      line-height: 1.1;
      margin: 0 0 10px;
    }}
    .sub {{
      color: var(--muted);
      font-size: 13px;
      line-height: 1.55;
      margin-bottom: 14px;
    }}
    .search {{
      width: 100%;
      padding: 11px 13px;
      border-radius: 12px;
      border: 1px solid var(--line);
      background: rgba(255,255,255,0.7);
      color: var(--ink);
    }}
    .trait-list {{
      margin-top: 18px;
      display: grid;
      gap: 7px;
    }}
    .list-tools {{
      display: grid;
      gap: 10px;
      margin-top: 14px;
      color: var(--muted);
      font-size: 12px;
    }}
    .pager {{
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 8px;
    }}
    .pager button {{
      border: 1px solid var(--line);
      background: rgba(255,255,255,0.72);
      border-radius: 999px;
      padding: 7px 11px;
      color: var(--ink);
      cursor: pointer;
    }}
    .pager button:disabled {{
      opacity: 0.42;
      cursor: not-allowed;
    }}
    .filter-row {{
      display: flex;
      flex-wrap: wrap;
      gap: 7px;
      margin-top: 12px;
    }}
    .filter-chip {{
      border: 1px solid var(--line);
      background: rgba(255,255,255,0.68);
      border-radius: 999px;
      padding: 7px 10px;
      color: var(--ink);
      cursor: pointer;
      font-size: 12px;
    }}
    .filter-chip.active {{
      background: var(--ink);
      color: var(--panel);
      border-color: var(--ink);
    }}
    .trait-btn {{
      width: 100%;
      text-align: left;
      border: 1px solid var(--line);
      background: rgba(255,255,255,0.72);
      border-radius: 12px;
      padding: 10px 11px;
      cursor: pointer;
      transition: border-color 160ms ease, background 160ms ease, box-shadow 160ms ease;
    }}
    .trait-btn:hover, .trait-btn.active {{
      box-shadow: var(--shadow-soft);
      border-color: rgba(143,75,47,0.45);
      background: #fffdf7;
    }}
    .trait-btn strong {{
      display: block;
      font-size: 14px;
      margin-bottom: 4px;
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }}
    .trait-btn span {{
      display: block;
      color: var(--muted);
      font-size: 11px;
      line-height: 1.35;
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }}
    .coverage-mini {{
      display: inline-flex !important;
      width: fit-content;
      max-width: 100%;
      margin: 5px 0 4px;
      padding: 4px 8px;
      border-radius: 999px;
      font-weight: 700;
      color: var(--ink) !important;
      background: rgba(240,230,215,0.92);
    }}
    .coverage-mini.strong {{ background: rgba(47,111,103,0.14); color: #245c56 !important; }}
    .coverage-mini.moderate {{ background: rgba(185,126,25,0.14); color: #8b5f13 !important; }}
    .coverage-mini.weak {{ background: rgba(91,103,112,0.13); color: #4f5a61 !important; }}
    .coverage-mini.route-only {{ background: rgba(159,63,36,0.12); color: #8e3b24 !important; }}
    main {{
      padding: 24px;
      min-width: 0;
    }}
    .category-board {{
      display: grid;
      gap: 14px;
      margin-bottom: 16px;
    }}
    .board-head {{
      display: grid;
      grid-template-columns: minmax(0, 1fr) auto;
      gap: 16px;
      align-items: end;
    }}
    .board-head h2 {{
      margin: 0;
      font-family: var(--serif);
      font-size: clamp(24px, 3vw, 34px);
    }}
    .board-head p {{
      margin: 6px 0 0;
      color: var(--muted);
      line-height: 1.55;
      max-width: 820px;
    }}
    .board-count {{
      border: 1px solid var(--line);
      border-radius: 18px;
      background: rgba(255,253,247,0.82);
      padding: 12px 15px;
      min-width: 150px;
      text-align: right;
    }}
    .board-count b {{
      display: block;
      font-family: var(--serif);
      font-size: 26px;
    }}
    .board-count span {{
      color: var(--muted);
      font-size: 12px;
    }}
    .category-grid {{
      display: grid;
      grid-template-columns: repeat(4, minmax(0, 1fr));
      gap: 10px;
    }}
    .category-card {{
      border: 1px solid var(--line);
      background: rgba(255,253,247,0.9);
      border-radius: 18px;
      padding: 14px;
      text-align: left;
      color: var(--ink);
      box-shadow: var(--shadow-soft);
      cursor: pointer;
      min-height: 168px;
      transition: transform 160ms ease, border-color 160ms ease, box-shadow 160ms ease;
    }}
    .category-card:hover, .category-card.active {{
      transform: translateY(-2px);
      border-color: rgba(26,102,112,0.42);
      box-shadow: var(--shadow);
    }}
    .category-card.active {{
      background: linear-gradient(180deg, #fffdf7 0%, #f7eee1 100%);
    }}
    .category-card small {{
      display: block;
      color: var(--accent-2);
      font-weight: 800;
      letter-spacing: 0.08em;
      margin-bottom: 8px;
    }}
    .category-card strong {{
      display: block;
      font-family: var(--serif);
      font-size: 20px;
      margin-bottom: 7px;
    }}
    .category-card p {{
      margin: 0;
      color: var(--muted);
      font-size: 12px;
      line-height: 1.5;
    }}
    .category-metrics {{
      display: flex;
      flex-wrap: wrap;
      gap: 6px;
      margin-top: 12px;
    }}
    .category-metrics span {{
      border: 1px solid rgba(215,201,184,0.8);
      border-radius: 999px;
      background: rgba(255,255,255,0.62);
      padding: 5px 7px;
      font-size: 11px;
      color: var(--ink);
    }}
    .category-examples {{
      display: grid;
      gap: 3px;
      margin-top: 10px;
      color: var(--muted);
      font-size: 11px;
    }}
    .category-examples span {{
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }}
    .reference-dock {{
      margin: 0 0 16px;
      border: 1px solid rgba(26,102,112,0.24);
      border-radius: 24px;
      background:
        linear-gradient(135deg, rgba(255,253,247,0.96), rgba(243,238,226,0.92)),
        radial-gradient(circle at 100% 0%, rgba(26,102,112,0.14), transparent 34%);
      box-shadow: var(--shadow-soft);
      overflow: hidden;
    }}
    .reference-summary {{
      list-style: none;
      cursor: pointer;
      display: grid;
      grid-template-columns: minmax(0, 1fr) auto;
      gap: 16px;
      align-items: center;
      padding: 17px 18px;
    }}
    .reference-summary::-webkit-details-marker {{
      display: none;
    }}
    .reference-title {{
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      gap: 10px;
    }}
    .reference-title strong {{
      font-family: var(--serif);
      font-size: 22px;
    }}
    .reference-title span {{
      color: var(--muted);
      font-size: 13px;
      line-height: 1.5;
    }}
    .reference-metrics {{
      display: flex;
      flex-wrap: wrap;
      gap: 8px;
      justify-content: flex-end;
    }}
    .reference-metrics span, .status-pill {{
      border: 1px solid rgba(215,201,184,0.82);
      border-radius: 999px;
      background: rgba(255,255,255,0.68);
      padding: 6px 9px;
      color: var(--ink);
      font-size: 12px;
      white-space: nowrap;
    }}
    .status-pill.matched {{
      color: #1d6a55;
      border-color: rgba(29,106,85,0.28);
      background: rgba(29,106,85,0.1);
    }}
    .status-pill.reference {{
      color: var(--muted);
    }}
    .reference-body {{
      border-top: 1px solid rgba(215,201,184,0.72);
      padding: 16px 18px 18px;
      display: grid;
      gap: 12px;
    }}
    .reference-note {{
      border-left: 4px solid var(--accent-2);
      padding: 9px 12px;
      background: rgba(26,102,112,0.07);
      color: var(--muted);
      border-radius: 0 14px 14px 0;
      line-height: 1.6;
      font-size: 13px;
    }}
    .reference-actions {{
      display: grid;
      grid-template-columns: minmax(0, 1fr) 170px auto;
      gap: 10px;
      align-items: center;
    }}
    .reference-actions input, .reference-actions select {{
      width: 100%;
      border: 1px solid var(--line);
      border-radius: 14px;
      background: rgba(255,255,255,0.75);
      color: var(--ink);
      padding: 10px 12px;
    }}
    .solid-btn {{
      border: 0;
      border-radius: 999px;
      padding: 10px 14px;
      background: var(--ink);
      color: #fffaf0;
      cursor: pointer;
      font-weight: 800;
      white-space: nowrap;
    }}
    .ghost-btn {{
      border: 1px solid var(--line);
      border-radius: 999px;
      padding: 9px 12px;
      background: rgba(255,255,255,0.72);
      color: var(--ink);
      cursor: pointer;
      white-space: nowrap;
    }}
    .reference-list {{
      display: grid;
      grid-template-columns: repeat(3, minmax(0, 1fr));
      gap: 9px;
    }}
    .reference-item {{
      border: 1px solid rgba(215,201,184,0.8);
      border-radius: 16px;
      background: rgba(255,255,255,0.64);
      padding: 12px;
      min-width: 0;
      display: grid;
      gap: 8px;
    }}
    .reference-item h3 {{
      margin: 0;
      font-size: 14px;
      line-height: 1.35;
      overflow: hidden;
      display: -webkit-box;
      -webkit-line-clamp: 2;
      -webkit-box-orient: vertical;
    }}
    .reference-tags {{
      display: flex;
      flex-wrap: wrap;
      gap: 5px;
    }}
    .reference-tags span {{
      padding: 4px 6px;
      border-radius: 999px;
      background: var(--chip);
      color: var(--ink);
      font-size: 11px;
    }}
    .reference-foot {{
      color: var(--muted);
      font-size: 11px;
      line-height: 1.45;
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }}
    .reference-pager {{
      display: flex;
      justify-content: space-between;
      gap: 10px;
      align-items: center;
      color: var(--muted);
      font-size: 12px;
    }}
    .hero {{
      display: grid;
      gap: 14px;
      margin-bottom: 16px;
    }}
    .hero-card {{
      background: rgba(255,253,247,0.92);
      border: 1px solid rgba(215,201,184,0.9);
      border-radius: 22px;
      box-shadow: var(--shadow);
      padding: 22px;
      position: relative;
      overflow: hidden;
    }}
    .hero-card::after {{
      content: "";
      position: absolute;
      width: 240px;
      height: 240px;
      border-radius: 999px;
      right: -100px;
      top: -110px;
      background: radial-gradient(circle, rgba(13,107,120,0.18), transparent 70%);
    }}
    .hero-top {{
      display: grid;
      grid-template-columns: minmax(0, 1fr) auto;
      gap: 18px;
      align-items: start;
      position: relative;
      z-index: 1;
    }}
    .eyebrow {{
      color: var(--accent-2);
      font-size: 12px;
      font-weight: 800;
      letter-spacing: 0.08em;
      margin-bottom: 8px;
    }}
    h1 {{
      margin: 0 0 10px;
      font-family: var(--serif);
      font-size: clamp(26px, 3.2vw, 38px);
      line-height: 1.08;
    }}
    .hero-text {{
      max-width: 820px;
      color: var(--muted);
      line-height: 1.62;
      font-size: 15px;
    }}
    .focus-card {{
      min-width: 220px;
      border: 1px solid var(--line);
      border-radius: 18px;
      background: rgba(255,255,255,0.62);
      padding: 14px;
    }}
    .focus-card b {{
      display: block;
      font-family: var(--serif);
      font-size: 24px;
      margin-bottom: 3px;
    }}
    .focus-card span {{
      display: block;
      color: var(--muted);
      font-size: 12px;
    }}
    .chips {{
      display: flex;
      flex-wrap: wrap;
      gap: 8px;
      margin-top: 14px;
      position: relative;
      z-index: 1;
    }}
    .chip {{
      display: inline-flex;
      gap: 8px;
      align-items: center;
      padding: 8px 11px;
      border-radius: 999px;
      background: var(--chip);
      font-size: 12px;
    }}
    .coverage-strip {{
      display: grid;
      grid-template-columns: repeat(3, minmax(0, 1fr));
      gap: 10px;
      margin-top: 14px;
      position: relative;
      z-index: 1;
    }}
    .coverage-step {{
      border: 1px solid rgba(215,201,184,0.85);
      background: rgba(255,255,255,0.62);
      border-radius: 16px;
      padding: 12px;
      min-width: 0;
    }}
    .coverage-step small {{
      display: block;
      color: var(--muted);
      font-weight: 700;
      letter-spacing: 0.03em;
      margin-bottom: 5px;
    }}
    .coverage-step b {{
      display: block;
      overflow-wrap: anywhere;
    }}
    .coverage-alert {{
      border: 1px solid rgba(159,63,36,0.26);
      background: rgba(159,63,36,0.08);
      border-radius: 16px;
      padding: 12px 14px;
      margin-top: 12px;
    }}
    .coverage-strong {{ color: #245c56; }}
    .coverage-moderate {{ color: #8b5f13; }}
    .coverage-weak {{ color: #4f5a61; }}
    .coverage-route-only {{ color: #8e3b24; }}
    .tone-elevated {{ color: var(--elevated); }}
    .tone-moderate {{ color: var(--moderate); }}
    .tone-supportive {{ color: var(--supportive); }}
    .tone-low {{ color: var(--low); }}
    .grid {{
      display: grid;
      grid-template-columns: repeat(12, 1fr);
      gap: 18px;
    }}
    .panel {{
      grid-column: span 12;
      background: rgba(255,253,247,0.92);
      border: 1px solid rgba(215,201,184,0.9);
      border-radius: 20px;
      box-shadow: var(--shadow-soft);
      padding: 18px;
    }}
    .panel.half {{
      grid-column: span 6;
    }}
    .panel h2 {{
      margin: 0 0 14px;
      font-family: var(--serif);
      font-size: 20px;
    }}
    .view-nav {{
      display: flex;
      flex-wrap: wrap;
      gap: 8px;
      background: rgba(255,253,247,0.7);
      border: 1px solid var(--line);
      border-radius: 999px;
      padding: 6px;
      width: fit-content;
    }}
    .view-tab {{
      border: 0;
      background: transparent;
      border-radius: 999px;
      padding: 9px 13px;
      color: var(--ink);
      cursor: pointer;
      transition: 160ms ease;
    }}
    .view-tab.active {{
      background: var(--ink);
      color: #fffaf0;
      border-color: var(--ink);
      box-shadow: 0 12px 26px rgba(23,49,62,0.15);
    }}
    .view-tab small {{
      color: inherit;
      opacity: 0.72;
      margin-left: 5px;
    }}
    .view-panel[hidden] {{
      display: none;
    }}
    .detail-status {{
      border: 1px dashed var(--line);
      border-radius: 18px;
      padding: 14px;
      color: var(--muted);
      background: rgba(255,255,255,0.58);
    }}
    .path-chip {{
      max-width: 100%;
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }}
    .compact-grid {{
      display: grid;
      grid-template-columns: repeat(3, minmax(0, 1fr));
      gap: 12px;
      margin-top: 14px;
    }}
    .mini-card {{
      border: 1px solid var(--line);
      background: rgba(255,255,255,0.62);
      border-radius: 18px;
      padding: 14px;
    }}
    .mini-card b {{
      display: block;
      margin-bottom: 6px;
    }}
    details.dense {{
      border: 1px solid rgba(215,201,184,0.78);
      border-radius: 18px;
      padding: 12px 14px;
      background: rgba(255,255,255,0.58);
      margin-top: 12px;
    }}
    details.dense summary {{
      cursor: pointer;
      font-weight: 700;
    }}
    .panel p, .panel li {{
      line-height: 1.7;
      color: var(--ink);
    }}
    .stats {{
      display: grid;
      grid-template-columns: repeat(4, minmax(0, 1fr));
      gap: 9px;
      margin-top: 14px;
      position: relative;
      z-index: 1;
    }}
    .stat {{
      background: rgba(255,255,255,0.65);
      border: 1px solid var(--line);
      border-radius: 14px;
      padding: 11px 12px;
    }}
    .stat b {{
      display: block;
      font-size: 23px;
      margin-bottom: 3px;
      font-family: var(--serif);
    }}
    .stat span {{
      color: var(--muted);
      font-size: 12px;
    }}
    .callout {{
      border-left: 4px solid var(--accent);
      padding-left: 14px;
      margin: 10px 0 0;
    }}
    table {{
      width: 100%;
      border-collapse: collapse;
      font-size: 12px;
    }}
    th, td {{
      text-align: left;
      padding: 10px 8px;
      border-bottom: 1px solid rgba(215,201,184,0.7);
      vertical-align: top;
    }}
    td {{
      overflow-wrap: anywhere;
    }}
    th {{
      color: var(--muted);
      font-weight: 600;
    }}
    code {{
      font-family: var(--mono);
      font-size: 12px;
    }}
    .muted {{
      color: var(--muted);
    }}
    .source-tabs {{
      display: flex;
      flex-wrap: wrap;
      gap: 8px;
      margin-bottom: 14px;
    }}
    .tab {{
      border: 1px solid var(--line);
      background: rgba(255,255,255,0.72);
      padding: 8px 12px;
      border-radius: 999px;
      cursor: pointer;
    }}
    .tab.active {{
      background: var(--accent-2);
      color: white;
      border-color: var(--accent-2);
    }}
    .source-list {{
      display: grid;
      gap: 10px;
    }}
    .source-item {{
      border: 1px solid rgba(215,201,184,0.8);
      background: rgba(255,255,255,0.66);
      border-radius: 14px;
      padding: 12px;
    }}
    .foot {{
      color: var(--muted);
      font-size: 12px;
      margin-top: 14px;
    }}
    .empty-state {{
      border: 1px dashed var(--line);
      border-radius: 14px;
      padding: 14px;
      background: rgba(255,255,255,0.58);
      color: var(--muted);
    }}
    @media (max-width: 1100px) {{
      .layout {{ grid-template-columns: 1fr; }}
      .sidebar {{ position: static; height: auto; border-right: 0; border-bottom: 1px solid var(--line); }}
      .panel.half {{ grid-column: span 12; }}
      .stats {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
      .category-grid {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
      .board-head {{ grid-template-columns: 1fr; }}
      .board-count {{ text-align: left; }}
      .reference-list {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
    }}
    @media (max-width: 720px) {{
      main {{ padding: 18px; }}
      .hero-card, .panel {{ padding: 18px; border-radius: 20px; }}
      .stats {{ grid-template-columns: 1fr; }}
      .compact-grid {{ grid-template-columns: 1fr; }}
      .category-grid {{ grid-template-columns: 1fr; }}
      .hero-top {{ grid-template-columns: 1fr; }}
      .focus-card {{ min-width: 0; }}
      .reference-summary, .reference-actions {{ grid-template-columns: 1fr; }}
      .reference-list {{ grid-template-columns: 1fr; }}
      .reference-metrics {{ justify-content: flex-start; }}
    }}
  </style>
</head>
<body>
  <div class="layout">
    <aside class="sidebar">
      <h1 class="brand">遗传项目循证演示</h1>
      <div class="sub">页面内容直接来自已生成的项目证据包和对应知识库包。疾病、饮食偏好、不耐受、生活/心理特质共用同一套证据链；界面不额外注入脱离原始证据的自由推断。</div>
      <input id="search" class="search" placeholder="搜索项目编号、中文名、英文名、模板或基因..." />
      <div class="filter-row" id="templateFilters"></div>
      <div class="list-tools">
        <div id="traitListMeta"></div>
        <div class="pager">
          <button id="prevPage" type="button">上一页</button>
          <span id="pageInfo"></span>
          <button id="nextPage" type="button">下一页</button>
        </div>
      </div>
      <div id="traitList" class="trait-list"></div>
    </aside>
    <main>
      <section class="category-board">
        <div class="board-head">
          <div>
            <div class="eyebrow">项目分区</div>
            <h2>先选方向，再看证据链</h2>
            <p>所有项目都按同一套“路由证据 + 知识库输入 + 知识库验证”进入模板。这里先把疾病风险、饮食偏好、心理特质、药物指南等入口分开，减少在长列表里盲找。</p>
          </div>
          <div class="board-count">
            <b id="boardTraitCount">0</b>
            <span>可解释项目</span>
          </div>
        </div>
        <div class="category-grid" id="categoryBoard"></div>
      </section>
      <details class="reference-dock" id="referenceDock">
        <summary class="reference-summary">
          <div>
            <div class="eyebrow">GWAS 参考库</div>
            <div class="reference-title">
              <strong>把更多可检索项目放进来，但不伪装成样本命中</strong>
              <span>这里来自原始 GWAS Catalog TSV；只有标记为“样本已命中”的项目才进入 10010 个体证据链。</span>
            </div>
          </div>
          <div class="reference-metrics">
            <span><b id="referenceTraitCount">0</b> 个 GWAS trait</span>
            <span><b id="referenceMatchedCount">0</b> 个已连到样本证据</span>
          </div>
        </summary>
        <div class="reference-body">
          <div class="reference-note">这个参考库用于“还能查什么、后续还能匹配什么”。它不是临床结论，也不是自动填入模板的个体化证据；个体化填入仍必须同时具备路由证据、模板知识库输入和后续知识库验证。</div>
          <div class="reference-actions">
            <input id="referenceSearch" placeholder="搜索 GWAS trait、基因、rsID 或 PubMed ID..." />
            <select id="referenceTemplateFilter"></select>
            <button class="solid-btn" id="loadReference" type="button">加载参考库</button>
          </div>
          <div id="referenceStatus" class="muted">参考库默认不随首屏加载，避免页面变慢。</div>
          <div id="referenceList" class="reference-list"></div>
          <div class="reference-pager">
            <button class="ghost-btn" id="referencePrev" type="button">上一页</button>
            <span id="referencePageInfo">未加载</span>
            <button class="ghost-btn" id="referenceNext" type="button">下一页</button>
          </div>
        </div>
      </details>
      <section class="hero">
        <div class="hero-card">
          <div id="hero"></div>
        </div>
        <div class="view-nav" id="viewNav"></div>
      </section>
      <section class="grid">
        <div class="panel half view-panel" data-view="overview">
          <h2>风险定义</h2>
          <div id="riskDefinition"></div>
        </div>
        <div class="panel half view-panel" data-view="overview">
          <h2>为什么会得到这个结论</h2>
          <div id="assessmentExplain"></div>
        </div>
        <div class="panel view-panel" data-view="validation">
          <h2>知识库验证</h2>
          <div id="knowledgeValidation"></div>
        </div>
        <div class="panel view-panel" data-view="evidence">
          <h2>关键证据突变</h2>
          <div id="variantTable"></div>
        </div>
        <div class="panel view-panel" data-view="sources">
          <h2>知识库来源预览</h2>
          <div class="source-tabs" id="sourceTabs"></div>
          <div id="sourcePreview" class="source-list"></div>
        </div>
        <div class="panel half view-panel" data-view="evidence">
          <h2>基因层支持</h2>
          <div id="geneSupport"></div>
        </div>
        <div class="panel half view-panel" data-view="validation">
          <h2>结论边界</h2>
          <div id="claimBoundary"></div>
        </div>
      </section>
    </main>
  </div>
  <script>
    const state = {{
      data: {{ default_trait_id: "", trait_count: 0, traits: [] }},
      detailCache: {{}},
      currentTrait: null,
      currentTraitId: "",
      currentSourceKey: "omim_records",
      search: "",
      searchTimer: null,
      templateFilter: "all",
      page: 1,
      pageSize: 18,
      view: "overview",
      reference: {{ meta: {{}}, items: [] }},
      referenceLoaded: false,
      referenceLoading: false,
      referenceSearch: "",
      referenceSearchTimer: null,
      referenceTemplateFilter: "all",
      referencePage: 1,
      referencePageSize: 18
    }};

    const views = [
      ["overview", "结论概览", "先看结论"],
      ["validation", "判定验证", "看三重证据"],
      ["evidence", "突变证据", "看位点"],
      ["sources", "来源记录", "看原始库"]
    ];

    const templateFilters = [
      ["all", "全部"],
      ["健康风险", "健康风险"],
      ["遗传倾向", "遗传倾向"],
      ["药物指南", "药物指南"],
      ["饮食偏好", "饮食偏好"],
      ["心理特质", "心理特质"],
      ["生活指导", "生活指导"],
      ["研究项目", "研究项目"]
    ];

    const categoryCards = [
      ["健康风险", "疾病与健康风险", "疾病、综合征、肿瘤和常见健康风险，优先看是否需要提醒。"],
      ["遗传倾向", "遗传倾向", "遗传背景相关倾向，适合看个人差异和长期管理提示。"],
      ["药物指南", "药物指南", "药物反应和用药相关证据，重点看基因和药物解释边界。"],
      ["饮食偏好", "饮食偏好与不耐受", "牛奶、柠檬、咖啡等不一定是疾病，默认解释为倾向或敏感性。"],
      ["心理特质", "心理特质", "心理和行为相关特质，强调倾向解释，不做诊断式结论。"],
      ["生活指导", "生活指导", "运动、作息和生活方式相关项目，适合做建议型展示。"],
      ["研究项目", "研究项目", "保留探索性或研究型关联，必须依赖证据链而不是自由发挥。"],
      ["all", "全部证据库", "回到完整 10010 证据视图，适合搜索具体基因、rsID 或项目名。"]
    ];

    const sourceLabels = {{
      omim_records: "OMIM",
      omim_mim2gene_records: "OMIM MIM2GENE 映射",
      omim_title_records: "OMIM 标题",
      gwas_top_records: "GWAS",
      hpo_records: "HPO",
      ctd_records: "CTD"
    }};

    function formatCoord(coord) {{
      if (!coord || !coord.chrom || !coord.pos) return "无基因组坐标";
      const ref = coord.ref || "?";
      const alt = coord.alt || "?";
      return `${{coord.chrom}}:${{coord.pos}} ${{ref}}>${{alt}}`;
    }}

    function traitMatches(trait, search) {{
      const matchesText = !search || (trait.search_text || "").toLowerCase().includes(search.toLowerCase());
      const matchesTemplate = state.templateFilter === "all" || (trait.candidate_templates || []).includes(state.templateFilter);
      return matchesText && matchesTemplate;
    }}

    function traitsForTemplate(templateKey) {{
      if (templateKey === "all") return state.data.traits;
      return state.data.traits.filter(trait => (trait.candidate_templates || []).includes(templateKey));
    }}

    function categoryStats(templateKey) {{
      const rows = traitsForTemplate(templateKey);
      const elevated = rows.filter(row => row.label_tone === "elevated").length;
      const direct = rows.reduce((sum, row) => sum + (row.assessment.authoritative_direct_hit_count || 0), 0);
      const gwas = rows.reduce((sum, row) => sum + (row.assessment.gwas_risk_allele_match_count || 0), 0);
      const weak = rows.filter(row => ((row.knowledge_coverage || {{}}).tone || "") === "weak").length;
      const noKb = rows.filter(row => ((row.knowledge_coverage || {{}}).status || "") === "route_only_no_kb").length;
      const examples = rows.slice(0, 3).map(row => row.trait_name_cn || row.trait_id);
      return {{ rows, elevated, direct, gwas, weak, noKb, examples }};
    }}

    function formatNumber(value) {{
      return Number(value || 0).toLocaleString("zh-CN");
    }}

    function escapeHtml(value) {{
      return String(value ?? "").replace(/[&<>"']/g, char => ({{
        "&": "&amp;",
        "<": "&lt;",
        ">": "&gt;",
        '"': "&quot;",
        "'": "&#39;"
      }}[char]));
    }}

    function renderReferenceTemplateFilter() {{
      const root = document.getElementById("referenceTemplateFilter");
      root.innerHTML = "";
      templateFilters.forEach(([key, label]) => {{
        const option = document.createElement("option");
        option.value = key;
        option.textContent = key === "all" ? "全部参考项目" : label;
        root.appendChild(option);
      }});
      root.value = state.referenceTemplateFilter;
    }}

    function renderReferenceMeta() {{
      const meta = state.data.reference_catalog || state.reference.meta || {{}};
      document.getElementById("referenceTraitCount").textContent = formatNumber(meta.raw_gwas_trait_count || 0);
      document.getElementById("referenceMatchedCount").textContent = formatNumber(meta.sample_matched_reference_count || 0);
    }}

    function referenceMatches(row) {{
      const search = state.referenceSearch.toLowerCase();
      const matchesText = !search || (row.search_text || "").toLowerCase().includes(search);
      const matchesTemplate = state.referenceTemplateFilter === "all" || (row.templates || []).includes(state.referenceTemplateFilter);
      return matchesText && matchesTemplate;
    }}

    function renderReferenceCatalog() {{
      renderReferenceMeta();
      renderReferenceTemplateFilter();
      const list = document.getElementById("referenceList");
      const status = document.getElementById("referenceStatus");
      const prev = document.getElementById("referencePrev");
      const next = document.getElementById("referenceNext");
      if (!state.referenceLoaded) {{
        list.innerHTML = "";
        status.textContent = state.referenceLoading ? "正在加载 GWAS 参考库..." : "参考库默认不随首屏加载，避免页面变慢。点击“加载参考库”后可搜索全部 GWAS trait。";
        document.getElementById("referencePageInfo").textContent = "未加载";
        prev.disabled = true;
        next.disabled = true;
        return;
      }}
      const filtered = state.reference.items.filter(referenceMatches);
      const pageCount = Math.max(1, Math.ceil(filtered.length / state.referencePageSize));
      state.referencePage = Math.min(Math.max(1, state.referencePage), pageCount);
      const start = (state.referencePage - 1) * state.referencePageSize;
      const visible = filtered.slice(start, start + state.referencePageSize);
      status.textContent = `已加载 ${{formatNumber(state.reference.items.length)}} 个 GWAS 参考项目，当前筛选 ${{formatNumber(filtered.length)}} 个。`;
      document.getElementById("referencePageInfo").textContent = `${{state.referencePage}} / ${{pageCount}}`;
      prev.disabled = state.referencePage <= 1;
      next.disabled = state.referencePage >= pageCount;
      if (visible.length === 0) {{
        list.innerHTML = '<div class="empty-state">没有找到匹配的 GWAS 参考项目。</div>';
        return;
      }}
      list.innerHTML = visible.map(row => {{
        const matched = row.personalized_status === "sample_matched";
        const genes = (row.genes || []).slice(0, 5).join(", ") || "无基因摘要";
        const rsids = (row.rsids || []).slice(0, 5).join(", ") || "无 rsID 摘要";
        const templates = (row.templates || []).map(item => `<span>${{escapeHtml(item)}}</span>`).join("");
        const action = matched
          ? `<button class="ghost-btn" type="button" data-reference-trait="${{escapeHtml(row.matched_trait_id)}}">打开样本证据</button>`
          : "";
        return `
          <article class="reference-item">
            <div class="status-pill ${{matched ? "matched" : "reference"}}">${{matched ? "样本已命中" : "参考库，未作为 10010 命中"}}</div>
            <h3>${{escapeHtml(row.trait_name)}}</h3>
            <div class="reference-tags">${{templates}}</div>
            <div class="reference-foot">GWAS 记录=${{formatNumber(row.row_count)}} · genes=${{escapeHtml(genes)}}</div>
            <div class="reference-foot">rsID=${{escapeHtml(rsids)}}</div>
            ${{action}}
          </article>
        `;
      }}).join("");
      list.querySelectorAll("[data-reference-trait]").forEach(button => {{
        button.addEventListener("click", async event => {{
          const traitId = event.currentTarget.getAttribute("data-reference-trait");
          if (traitId) await selectTrait(traitId);
        }});
      }});
    }}

    async function loadReferenceCatalog() {{
      if (state.referenceLoaded || state.referenceLoading) return;
      const meta = state.data.reference_catalog || {{}};
      state.referenceLoading = true;
      renderReferenceCatalog();
      const response = await fetch(meta.path || "gwas_reference_catalog.json");
      if (!response.ok) {{
        throw new Error(`加载 GWAS 参考库失败：${{response.status}}`);
      }}
      state.reference = await response.json();
      state.referenceLoaded = true;
      state.referenceLoading = false;
      state.referencePage = 1;
      renderReferenceCatalog();
    }}

    async function chooseTemplate(templateKey, selectFirst = true) {{
      state.templateFilter = templateKey;
      state.page = 1;
      renderTemplateFilters();
      renderCategoryBoard();
      renderTraitList();
      if (!selectFirst) return;
      const first = state.data.traits.find(row => traitMatches(row, state.search));
      if (first) await selectTrait(first.trait_id);
    }}

    function getCurrentTraitSummary() {{
      return state.data.traits.find(row => row.trait_id === state.currentTraitId) || state.data.traits[0];
    }}

    async function loadTraitDetail(traitId) {{
      if (state.detailCache[traitId]) return state.detailCache[traitId];
      const summary = state.data.traits.find(row => row.trait_id === traitId);
      if (!summary) throw new Error(`未找到项目：${{traitId}}`);
      const response = await fetch(summary.detail_path);
      if (!response.ok) {{
        throw new Error(`加载项目详情失败：${{summary.detail_path}} (${{response.status}})`);
      }}
      const detail = await response.json();
      state.detailCache[traitId] = detail;
      return detail;
    }}

    function pickFirstSourceKey(trait) {{
      const available = Object.keys(trait.source_previews || {{}}).filter(key => (trait.source_previews[key] || []).length > 0);
      return available[0] || "omim_records";
    }}

    function renderTraitList() {{
      const root = document.getElementById("traitList");
      root.innerHTML = "";
      const filtered = state.data.traits.filter(row => traitMatches(row, state.search));
      const pageCount = Math.max(1, Math.ceil(filtered.length / state.pageSize));
      state.page = Math.min(Math.max(1, state.page), pageCount);
      const start = (state.page - 1) * state.pageSize;
      const visible = filtered.slice(start, start + state.pageSize);
      document.getElementById("traitListMeta").textContent = `共 ${{state.data.trait_count}} 个项目，当前筛选 ${{filtered.length}} 个`;
      document.getElementById("pageInfo").textContent = `${{state.page}} / ${{pageCount}}`;
      document.getElementById("prevPage").disabled = state.page <= 1;
      document.getElementById("nextPage").disabled = state.page >= pageCount;
      if (visible.length === 0) {{
        root.innerHTML = '<div class="empty-state">没有找到匹配项目。可以切回“全部”或减少搜索词。</div>';
        return;
      }}
      visible.forEach(trait => {{
        const btn = document.createElement("button");
        btn.className = `trait-btn${{trait.trait_id === state.currentTraitId ? " active" : ""}}`;
        const coverage = trait.knowledge_coverage || {{}};
        btn.innerHTML = `
          <strong>${{trait.trait_name_cn || trait.trait_id}}</strong>
          <span class="coverage-mini ${{coverage.tone || "weak"}}">${{coverage.label || "知识库状态未标注"}}</span>
          <span>${{trait.label_display}} · ${{(trait.candidate_templates || []).join(" / ") || "未归类"}}</span>
          <span>${{trait.trait_id}} · 直接=${{trait.assessment.authoritative_direct_hit_count}} · GWAS=${{trait.assessment.gwas_risk_allele_match_count}}</span>
        `;
        btn.onclick = async () => {{
          await selectTrait(trait.trait_id);
        }};
        root.appendChild(btn);
      }});
    }}

    function renderTemplateFilters() {{
      const root = document.getElementById("templateFilters");
      root.innerHTML = "";
      const counts = new Map();
      counts.set("all", state.data.traits.length);
      state.data.traits.forEach(trait => {{
        (trait.candidate_templates || []).forEach(template => {{
          counts.set(template, (counts.get(template) || 0) + 1);
        }});
      }});
      templateFilters.forEach(([key, label]) => {{
        const button = document.createElement("button");
        button.type = "button";
        button.className = `filter-chip${{state.templateFilter === key ? " active" : ""}}`;
        button.textContent = `${{label}} ${{formatNumber(counts.get(key) || 0)}}`;
        button.onclick = () => {{
          chooseTemplate(key);
        }};
        root.appendChild(button);
      }});
    }}

    function renderCategoryBoard() {{
      document.getElementById("boardTraitCount").textContent = formatNumber(state.data.trait_count || state.data.traits.length);
      const root = document.getElementById("categoryBoard");
      root.innerHTML = "";
      categoryCards.forEach(([key, title, description]) => {{
        const stats = categoryStats(key);
        const button = document.createElement("button");
        button.type = "button";
        button.className = `category-card${{state.templateFilter === key ? " active" : ""}}`;
        const examples = stats.examples.length ? stats.examples : ["暂无可展示项目"];
        button.innerHTML = `
          <small>${{key === "all" ? "FULL INDEX" : "TEMPLATE"}}</small>
          <strong>${{title}}</strong>
          <p>${{description}}</p>
          <div class="category-metrics">
            <span>${{formatNumber(stats.rows.length)}} 项</span>
            <span>高证据 ${{formatNumber(stats.elevated)}}</span>
            <span>直接 ${{formatNumber(stats.direct)}}</span>
            <span>GWAS ${{formatNumber(stats.gwas)}}</span>
            <span>弱支持 ${{formatNumber(stats.weak)}}</span>
            <span>待补知识库 ${{formatNumber(stats.noKb)}}</span>
          </div>
          <div class="category-examples">
            ${{examples.map(item => `<span>${{item}}</span>`).join("")}}
          </div>
        `;
        button.onclick = () => {{
          chooseTemplate(key);
        }};
        root.appendChild(button);
      }});
    }}

    function renderHero(trait) {{
      const toneClass = `tone-${{trait.label_tone}}`;
      const coverage = trait.knowledge_coverage || {{}};
      document.getElementById("hero").innerHTML = `
        <div class="hero-top">
          <div>
            <div class="eyebrow">当前项目</div>
            <h1>${{trait.trait_name_cn || trait.trait_id}}</h1>
            <div class="hero-text">${{(trait.assessment_explanation || {{}}).why_this_label_cn || trait.assessment.why_this_label}}</div>
          </div>
          <div class="focus-card">
            <b>${{trait.assessment.authoritative_direct_hit_count + trait.assessment.gwas_risk_allele_match_count}}</b>
            <span>直接证据 + GWAS 风险位点</span>
          </div>
        </div>
        <div class="chips">
          <div class="chip ${{toneClass}}"><strong>${{trait.label_display}}</strong></div>
          <div class="chip coverage-${{coverage.tone || "weak"}}"><strong>${{coverage.label || "知识库状态未标注"}}</strong></div>
          <div class="chip">项目编号: <code>${{trait.trait_id}}</code></div>
          <div class="chip">关联模板: <code>${{(trait.candidate_templates || []).join("、") || "无"}}</code></div>
        </div>
        <div class="coverage-strip">
          <div class="coverage-step">
            <small>1. 路由证据</small>
            <b>${{coverage.route_evidence_label || "未标注"}}</b>
          </div>
          <div class="coverage-step">
            <small>2. 知识库输入</small>
            <b>${{coverage.knowledge_input_label || "未标注"}}</b>
          </div>
          <div class="coverage-step">
            <small>3. 知识库验证</small>
            <b>${{coverage.validation_label || "未标注"}}</b>
          </div>
        </div>
        ${{coverage.no_kb_warning_cn ? `<div class="coverage-alert">${{coverage.no_kb_warning_cn}}</div>` : ""}}
        <div class="stats">
          <div class="stat"><b>${{trait.assessment.authoritative_direct_hit_count}}</b><span>OMIM 直接命中</span></div>
          <div class="stat"><b>${{trait.assessment.gwas_risk_allele_match_count}}</b><span>GWAS 风险等位基因命中</span></div>
          <div class="stat"><b>${{trait.summary.key_evidence_variant_count || trait.key_evidence_variants.length}}</b><span>关键证据突变</span></div>
          <div class="stat"><b>${{trait.summary.gene_level_support_count || trait.gene_support_rows.length}}</b><span>基因层支持记录</span></div>
        </div>
        <details class="dense">
          <summary>查看原始证据文件位置</summary>
          <p class="path-chip"><strong>证据 JSON:</strong> <code>${{trait.source_json_path}}</code></p>
          <p class="path-chip"><strong>知识库:</strong> <code>${{trait.knowledge_base_json_path || "未链接"}}</code></p>
        </details>
      `;
    }}

    function renderRiskDefinition(trait) {{
      const risk = trait.risk_definition || {{}};
      const defs = risk.label_definition_cn || {{}};
      document.getElementById("riskDefinition").innerHTML = `
        <p><strong>当前标签:</strong> ${{trait.label_display}}</p>
        <div class="callout">
          <p><strong>判定规则说明:</strong> ${{risk.rule_boundary_cn || risk.rule_boundary || trait.assessment.decision_rule}}</p>
        </div>
        <details class="dense">
          <summary>展开等级阈值和边界说明</summary>
          <p><strong>高遗传证据:</strong> ${{defs.elevated_genetic_evidence || "无"}}</p>
          <p><strong>中等遗传证据:</strong> ${{defs.moderate_genetic_evidence || "无"}}</p>
          <p><strong>仅基因层支持:</strong> ${{defs.supportive_gene_level_evidence_only || "无"}}</p>
          <p><strong>临床边界:</strong> ${{risk.clinical_boundary_cn || risk.clinical_boundary || "无"}}</p>
        </details>
      `;
    }}

    function renderAssessment(trait) {{
      const explain = trait.assessment_explanation || {{}};
      const direct = (explain.authoritative_direct_hits_used_for_call || []).slice(0, 5);
      const gwas = (explain.gwas_risk_matches_used_for_call || []).slice(0, 5);
      document.getElementById("assessmentExplain").innerHTML = `
        <p>${{explain.why_this_label_cn || explain.why_this_label || trait.assessment.why_this_label}}</p>
        <details class="dense">
          <summary>展开判定示例</summary>
          <p><strong>直接判定示例:</strong> ${{direct.map(row => `${{row.gene || "?"}}/${{row.rsid || "NA"}} (${{
            formatCoord(row)
          }})`).join("; ") || "无"}}</p>
          <p><strong>GWAS 示例:</strong> ${{gwas.map(row => `${{row.gene || "?"}}/${{row.rsid || "NA"}} risk=${{row.risk_allele || "?"}} alt=${{row.observed_alt || "?"}}`).join("; ") || "无"}}</p>
        </details>
      `;
    }}

    function renderKnowledgeValidation(trait) {{
      const validation = trait.knowledge_base_validation || {{}};
      const coverage = trait.knowledge_coverage || {{}};
      const sourceChecks = validation.source_checks || {{}};
      const reviewFlags = validation.manual_review_flags || [];
      const traceability = validation.traceability || {{}};
      const ruleChecks = validation.rule_checks || {{}};
      const sourceRows = Object.entries(sourceChecks).map(([key, value]) => `
        <tr>
          <td><code>${{key}}</code></td>
          <td>${{value.status || "N/A"}}</td>
          <td>${{value.matched_record_count ?? "-"}}</td>
          <td>${{value.direct_risk_variant_count ?? value.risk_allele_match_count ?? value.sample_rsid_hit_count ?? "-"}}</td>
        </tr>
      `).join("");
      document.getElementById("knowledgeValidation").innerHTML = `
        <div class="callout">
          <p><strong>填入门槛:</strong> ${{coverage.fill_gate_cn || "路由证据、知识库输入和知识库验证需要同时保留。"}}</p>
          <p><strong>当前知识库覆盖:</strong> ${{coverage.explanation_cn || "未标注"}}</p>
        </div>
        <p><strong>验证结论:</strong> <code>${{validation.verdict || "缺失"}}</code></p>
        <p><strong>结论原因:</strong> ${{validation.verdict_reason || "无"}}</p>
        <p><strong>可追溯性:</strong> ${{traceability.key_evidence_with_source_chain_count || 0}} / ${{traceability.key_evidence_variant_count || 0}} 条关键证据突变携带来源链。</p>
        <p><strong>规则检查:</strong> 直接命中=${{ruleChecks.authoritative_direct_hit_count || 0}}；GWAS命中=${{ruleChecks.gwas_risk_allele_match_count || 0}}；基因支持=${{ruleChecks.gene_level_support_count || 0}}</p>
        <details class="dense">
          <summary>展开知识库输入和来源检查</summary>
          <p><strong>生成输入:</strong> ${{(trait.knowledge_base_role || {{}}).generation_input || "无"}}</p>
          <p><strong>验证输入:</strong> ${{(trait.knowledge_base_role || {{}}).validation_input || "无"}}</p>
          <p><strong>覆盖状态:</strong> ${{coverage.label || "未标注"}}；来源记录=${{coverage.source_record_count || 0}}；直接/GWAS证据=${{coverage.has_direct_or_gwas_evidence ? "有" : "无"}}</p>
          <table>
            <thead>
              <tr>
                <th>来源</th>
                <th>状态</th>
                <th>命中记录数</th>
                <th>关键支持数</th>
              </tr>
            </thead>
            <tbody>${{sourceRows || '<tr><td colspan="4">无验证记录</td></tr>'}}</tbody>
          </table>
        </details>
        <div class="callout">
          <p><strong>人工复核标记:</strong> ${{reviewFlags.join("；") || "无"}}</p>
        </div>
      `;
    }}

    function renderVariantTable(trait) {{
      const rows = (trait.key_evidence_variants || []).slice(0, 12);
      const tableRows = rows.map(row => `
        <tr>
          <td><code>${{row.gene || "NA"}}</code></td>
          <td><code>${{row.rsid || "NA"}}</code></td>
          <td><code>${{formatCoord(row.coord)}}</code></td>
          <td>${{row.evidence_type || "NA"}}</td>
          <td>${{row.causality_level || "NA"}}</td>
          <td>${{row.why_it_matters || "NA"}}</td>
        </tr>
      `).join("");
      document.getElementById("variantTable").innerHTML = `
        <table>
          <thead>
            <tr>
              <th>基因</th>
              <th>rsID</th>
              <th>坐标</th>
              <th>证据类型</th>
              <th>边界类型</th>
              <th>证据说明</th>
            </tr>
          </thead>
          <tbody>${{tableRows || '<tr><td colspan="6">无记录</td></tr>'}}</tbody>
        </table>
      `;
    }}

    function renderSourceTabs(trait) {{
      const root = document.getElementById("sourceTabs");
      root.innerHTML = "";
      Object.entries(sourceLabels).filter(([key]) => (trait.source_previews[key] || []).length > 0).forEach(([key, label]) => {{
        const btn = document.createElement("button");
        btn.className = `tab${{state.currentSourceKey === key ? " active" : ""}}`;
        btn.textContent = `${{label}} (${{(trait.source_previews[key] || []).length}})`;
        btn.onclick = () => {{
          state.currentSourceKey = key;
          renderSourcePreview(trait);
          renderSourceTabs(trait);
        }};
        root.appendChild(btn);
      }});
    }}

    function recordSummary(record) {{
      if (record.phenotype) return record.phenotype;
      if (record["DISEASE/TRAIT"]) return record["DISEASE/TRAIT"];
      if (record.disease) return record.disease;
      if (record.hpo_name) return record.hpo_name;
      return JSON.stringify(record);
    }}

    function renderSourcePreview(trait) {{
      const rows = trait.source_previews[state.currentSourceKey] || [];
      document.getElementById("sourcePreview").innerHTML = rows.map(row => `
        <div class="source-item">
          <div><strong>${{row.source_db || sourceLabels[state.currentSourceKey]}}</strong></div>
          <div class="muted">${{recordSummary(row)}}</div>
          <details class="dense">
            <summary>查看原始记录</summary>
            <div class="foot"><code>${{JSON.stringify(row)}}</code></div>
          </details>
        </div>
      `).join("") || '<div class="empty-state">暂无来源预览记录。</div>';
    }}

    function renderGeneSupport(trait) {{
      const rows = trait.gene_support_rows || [];
      document.getElementById("geneSupport").innerHTML = rows.slice(0, 12).map(row => `
        <p><strong>${{row.gene}}</strong><br><span class="muted">来源=${{(row.support_sources || []).join(", ")}} · rsids=${{(row.sample_rsids || []).join(", ") || "NA"}}</span></p>
      `).join("") || "<p>暂无基因支持记录。</p>";
    }}

    function renderBoundary(trait) {{
      const risk = trait.risk_definition || {{}};
      const items = [
        ...(risk.non_escalating_evidence_cn || risk.non_escalating_evidence || []),
        risk.clinical_boundary_cn || risk.clinical_boundary || "",
      ].filter(Boolean);
      document.getElementById("claimBoundary").innerHTML = items.map(text => `<p>${{text}}</p>`).join("");
    }}

    function renderViewNav() {{
      const root = document.getElementById("viewNav");
      root.innerHTML = "";
      views.forEach(([key, label, hint]) => {{
        const button = document.createElement("button");
        button.className = `view-tab${{state.view === key ? " active" : ""}}`;
        button.type = "button";
        button.innerHTML = `${{label}}<small>${{hint}}</small>`;
        button.onclick = () => {{
          state.view = key;
          render();
        }};
        root.appendChild(button);
      }});
    }}

    function renderViewPanels() {{
      document.querySelectorAll(".view-panel").forEach(panel => {{
        panel.hidden = panel.getAttribute("data-view") !== state.view;
      }});
    }}

    function render() {{
      const trait = state.currentTrait;
      if (!trait) return;
      renderTraitList();
      renderViewNav();
      renderViewPanels();
      renderHero(trait);
      if (state.view === "overview") {{
        renderRiskDefinition(trait);
        renderAssessment(trait);
      }}
      if (state.view === "validation") {{
        renderKnowledgeValidation(trait);
        renderBoundary(trait);
      }}
      if (state.view === "evidence") {{
        renderVariantTable(trait);
        renderGeneSupport(trait);
      }}
      if (state.view === "sources") {{
        renderSourceTabs(trait);
        renderSourcePreview(trait);
      }}
    }}

    async function selectTrait(traitId) {{
      state.currentTraitId = traitId;
      const summary = getCurrentTraitSummary();
      document.getElementById("hero").innerHTML = `
        <h1>${{summary?.trait_name_cn || summary?.trait_id || "正在加载"}}</h1>
        <div class="detail-status">正在加载该项目的完整证据链...</div>
      `;
      renderTraitList();
      renderViewNav();
      renderViewPanels();
      const detail = await loadTraitDetail(traitId);
      state.currentTrait = detail;
      state.currentSourceKey = pickFirstSourceKey(detail);
      render();
    }}

    document.getElementById("search").addEventListener("input", event => {{
      window.clearTimeout(state.searchTimer);
      const value = event.target.value.trim();
      state.searchTimer = window.setTimeout(() => {{
        state.search = value;
        state.page = 1;
        renderTraitList();
      }}, 120);
    }});

    document.getElementById("prevPage").addEventListener("click", () => {{
      state.page = Math.max(1, state.page - 1);
      renderTraitList();
    }});

    document.getElementById("nextPage").addEventListener("click", () => {{
      state.page += 1;
      renderTraitList();
    }});

    document.getElementById("loadReference").addEventListener("click", () => {{
      loadReferenceCatalog().catch(error => {{
        state.referenceLoading = false;
        document.getElementById("referenceStatus").textContent = error.message;
      }});
    }});

    document.getElementById("referenceSearch").addEventListener("input", event => {{
      window.clearTimeout(state.referenceSearchTimer);
      const value = event.target.value.trim();
      state.referenceSearchTimer = window.setTimeout(() => {{
        state.referenceSearch = value;
        state.referencePage = 1;
        renderReferenceCatalog();
      }}, 120);
    }});

    document.getElementById("referenceTemplateFilter").addEventListener("change", event => {{
      state.referenceTemplateFilter = event.target.value;
      state.referencePage = 1;
      renderReferenceCatalog();
    }});

    document.getElementById("referencePrev").addEventListener("click", () => {{
      state.referencePage = Math.max(1, state.referencePage - 1);
      renderReferenceCatalog();
    }});

    document.getElementById("referenceNext").addEventListener("click", () => {{
      state.referencePage += 1;
      renderReferenceCatalog();
    }});

    async function bootstrap() {{
      document.getElementById("hero").innerHTML = "<p class=\\"hero-text\\">正在加载项目证据包，请稍等...</p>";
      const response = await fetch("trait_evidence_demo_index.json");
      if (!response.ok) {{
        throw new Error(`加载 trait_evidence_demo_index.json 失败：${{response.status}}`);
      }}
      state.data = await response.json();
      state.currentTraitId = state.data.default_trait_id;
      renderReferenceMeta();
      renderReferenceTemplateFilter();
      renderReferenceCatalog();
      renderCategoryBoard();
      renderTemplateFilters();
      renderTraitList();
      renderViewNav();
      renderViewPanels();
      await selectTrait(state.currentTraitId);
    }}

    bootstrap().catch(error => {{
      document.getElementById("hero").innerHTML = `<h1>加载失败</h1><div class="hero-text">${{error.message}}</div>`;
    }});
  </script>
</body>
</html>
"""


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    input_dirs = [Path(value) for value in args.inputs]
    knowledge_base_dir = Path(args.knowledge_base_dir) if args.knowledge_base_dir else None
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    gwas_tsv = Path(args.gwas_tsv) if args.gwas_tsv else None
    data = build_demo_dataset(input_dirs, args.default_trait, knowledge_base_dir, gwas_tsv)
    index_json_path = output_dir / "trait_evidence_demo_index.json"
    gwas_reference_path = output_dir / "gwas_reference_catalog.json"
    old_json_path = output_dir / "trait_evidence_demo_data.json"
    detail_dir = output_dir / "trait_details"
    html_path = output_dir / "trait_evidence_demo.html"

    detail_dir.mkdir(parents=True, exist_ok=True)
    for stale_detail in detail_dir.glob("*.json"):
        stale_detail.unlink()
    index_json_path.write_text(json.dumps(data["index"], ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    gwas_reference_path.write_text(
        json.dumps(data["gwas_reference"], ensure_ascii=False, separators=(",", ":")),
        encoding="utf-8",
    )
    for trait_id, detail in data["details"].items():
        (detail_dir / f"{trait_id}.json").write_text(
            json.dumps(detail, ensure_ascii=False, separators=(",", ":")),
            encoding="utf-8",
        )
    if old_json_path.exists():
        old_json_path.unlink()
    html_path.write_text(build_html(), encoding="utf-8")

    print(f"Wrote {index_json_path}")
    print(f"Wrote {gwas_reference_path}")
    print(f"Wrote {detail_dir}")
    print(f"Wrote {html_path}")


if __name__ == "__main__":
    main()
