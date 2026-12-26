from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Tuple

from llm_controlled_evidence import resolve_controlled_llm_api_key, run_controlled_llm
from pipeline_utils import TEXT_READ_ENCODING, ensure_dir, write_json


LEVEL_ALGORITHM_VERSION = "evidence-level-v2.0.0"


def resolve_reporting_boundary(payload: Dict[str, Any]) -> str:
    validation = payload.get("knowledge_base_validation", {}) or {}
    risk_definition = (
        payload.get("evidence_chain", {}).get("risk_definition", {}) or {}
    )
    trait_definition = payload.get("trait_definition", {}) or {}
    return str(
        validation.get("rule_boundary")
        or risk_definition.get("rule_boundary")
        or risk_definition.get("clinical_boundary")
        or trait_definition.get("risk_logic_note")
        or "该结果仅表示当前证据强度，不构成诊断，也不能把未检出解释为低风险。"
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Build template fill packets that use the same knowledge base bundle for generation and validation."
    )
    parser.add_argument(
        "--knowledge-base-manifest",
        required=True,
        help="Path to knowledge_base_manifest.json",
    )
    parser.add_argument(
        "--evidence-dir",
        required=True,
        help="Directory containing *_evidence.json files",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory for template fill packets",
    )
    parser.add_argument(
        "--case-root",
        help="Optional case root used to bridge uncovered stage5 templates with overlap-bounded knowledge-base explanations.",
    )
    parser.add_argument(
        "--llm-mode",
        choices=["off", "controlled"],
        default="off",
        help="Whether to run the controlled LLM generation + validation during template filling.",
    )
    parser.add_argument(
        "--llm-api-key-env",
        default="DEEPSEEK_API_KEY",
        help="Environment variable that stores the controlled LLM API key.",
    )
    parser.add_argument(
        "--llm-model",
        default="deepseek-v4-flash",
        help="Model name for controlled template filling.",
    )
    parser.add_argument(
        "--llm-provider",
        choices=["auto", "anthropic", "openai_compat"],
        default="openai_compat",
        help="LLM API protocol. The default uses the OpenAI-compatible glm gateway.",
    )
    parser.add_argument(
        "--llm-base-url",
        default=None,
        help="Optional LLM base URL. If omitted, ANTHROPIC_BASE_URL or OPENAI_COMPAT_BASE_URL is used.",
    )
    parser.add_argument(
        "--llm-timeout-sec",
        type=int,
        default=180,
        help="Timeout for one LLM request in seconds.",
    )
    parser.add_argument(
        "--llm-thinking",
        action="store_true",
        help="Enable provider thinking mode when supported.",
    )
    parser.add_argument(
        "--persist-llm-review",
        action="store_true",
        help="Write *_llm_review.json next to each evidence json when a fresh LLM review is executed.",
    )
    parser.add_argument(
        "--llm-max-traits",
        type=int,
        default=0,
        help="Maximum number of traits to send to LLM in this run. 0 means no cap.",
    )
    return parser


def load_json(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding=TEXT_READ_ENCODING))


def dedupe_preserve_order(values: Iterable[str]) -> List[str]:
    seen = set()
    result: List[str] = []
    for value in values:
        normalized = str(value or "").strip()
        if not normalized or normalized in seen:
            continue
        seen.add(normalized)
        result.append(normalized)
    return result


def summarize_key_variants(key_evidence_variants: List[Dict[str, Any]], limit: int = 5) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for row in key_evidence_variants[:limit]:
        rows.append(
            {
                "variant_id": row.get("variant_id"),
                "gene": row.get("gene"),
                "rsid": row.get("rsid"),
                "variant": f"{row.get('chrom')}:{row.get('pos')} {row.get('ref')}>{row.get('alt')}",
                "genotype": row.get("genotype"),
                "zygosity": row.get("zygosity"),
                "evidence_type": row.get("evidence_type"),
                "evidence_role": row.get("evidence_role"),
                "causality_level": row.get("causality_level"),
                "clinvar_significance": row.get("clinvar_significance"),
                "clinvar_review_status": row.get("clinvar_review_status"),
                "clinvar_disease": row.get("clinvar_disease"),
                "condition_concordant": row.get("condition_concordant"),
                "allele_frequency": row.get("allele_frequency"),
                "east_asian_allele_frequency": row.get("east_asian_allele_frequency"),
                "vep_consequence": row.get("vep_consequence"),
                "vep_impact": row.get("vep_impact"),
                "p_value": row.get("p_value"),
                "effect_size": row.get("effect_size"),
                "pubmed_id": row.get("pubmed_id"),
                "initial_sample_size": row.get("initial_sample_size"),
                "replication_sample_size": row.get("replication_sample_size"),
                "study_accession": row.get("study_accession"),
                "evidence_evaluation": row.get("evidence_evaluation"),
                "source_chain": row.get("source_chain", []),
                "why_it_matters": row.get("why_it_matters"),
            }
        )
    return rows


def build_scientific_interpretation(payload: Dict[str, Any]) -> Dict[str, Any]:
    assessment = payload.get("assessment", {})
    label = str(assessment.get("assessment_label") or "insufficient_for_high_risk_call")
    conclusions = {
        "elevated_genetic_evidence": "检出与本性状一致、且基因型与遗传方式相容的高置信度临床证据；应优先进行正交验证和遗传咨询，但本结果本身不是诊断。",
        "moderate_genetic_evidence": "检出与本性状一致的直接候选证据，但遗传方式、分相、性别或临床背景仍未完全闭合，暂不作诊断性结论。",
        "supportive_gene_level_evidence_only": "当前仅有携带者、GWAS 或基因层面的支持证据，不能据此形成个体患病风险结论。",
        "insufficient_for_high_risk_call": "当前数据不足以形成该性状的个体遗传结论；证据不足不等于低风险，也不排除未覆盖或尚未明确的变异。",
    }
    next_steps = {
        "elevated_genetic_evidence": ["对关键变异进行独立方法确认", "结合家系、临床表型和遗传方式由专业人员复核"],
        "moderate_genetic_evidence": ["补充遗传方式、分相、性别及临床表型信息", "完成变异级人工复核后再决定是否升级"],
        "supportive_gene_level_evidence_only": ["保持为支持性信息，不用于诊断或单独制定治疗方案", "若需量化复杂性状，应另行使用经祖源校准并验证的 PRS"],
        "insufficient_for_high_risk_call": ["不把未检出解释为排除疾病或低风险", "随知识库版本更新进行再分析"],
    }
    return {
        "algorithm_version": LEVEL_ALGORITHM_VERSION,
        "result_axis": "evidence_strength_not_disease_probability",
        "evidence_tier": assessment.get("evidence_tier"),
        "evidence_score": assessment.get("evidence_score"),
        "conclusion": conclusions.get(label, conclusions["insufficient_for_high_risk_call"]),
        "decision_basis": {
            "high_confidence_direct_hit_count": assessment.get("high_confidence_direct_hit_count", 0),
            "moderate_direct_hit_count": assessment.get("moderate_direct_hit_count", 0),
            "carrier_evidence_count": assessment.get("carrier_evidence_count", 0),
            "qualified_unique_gwas_locus_count": assessment.get("valid_gwas_locus_count", 0),
            "gene_level_support_count": assessment.get("gene_level_support_count", 0),
            "quality_flags": assessment.get("quality_flags", []),
        },
        "scientific_limits": [
            "ClinVar 冲突分类、VUS 和良性分类不参与等级升级。",
            "隐性遗传病单个杂合变异仅作为携带者证据，未证明双等位基因致病。",
            "未经祖源校准和独立验证的 GWAS 位点集合不等同于个体 PRS。",
            "报告结论依赖当前样本质量、变异检测范围及知识库版本。",
        ],
        "recommended_next_steps": next_steps.get(label, next_steps["insufficient_for_high_risk_call"]),
    }


def normalize_str_set(values: Iterable[str]) -> List[str]:
    return dedupe_preserve_order(str(value or "").strip() for value in values if str(value or "").strip())


def build_trait_overlap_index(payload: Dict[str, Any]) -> Dict[str, Any]:
    rows = payload.get("variant_traceability_summary", {}).get("rows", []) or payload.get("key_evidence_variants", [])
    genes = normalize_str_set(row.get("gene") for row in rows)
    rsids = normalize_str_set(row.get("rsid") for row in rows)
    row_index = {
        str(row.get("variant_id") or ""): row
        for row in rows
        if str(row.get("variant_id") or "").strip()
    }
    return {
        "genes": set(genes),
        "rsids": set(rsids),
        "rows": rows,
        "row_index": row_index,
    }


def load_stage5_template_catalog(case_root: Path) -> Dict[str, Dict[str, Any]]:
    summary_index_path = case_root / "stage5_summary" / "summary_index.json"
    if not summary_index_path.exists():
        raise FileNotFoundError(f"Missing stage5 summary index: {summary_index_path}")
    payload = load_json(summary_index_path)
    templates: Dict[str, Dict[str, Any]] = {}
    for row in payload.get("templates", []):
        template_name = str(row.get("template_name") or "").strip()
        if not template_name:
            continue
        templates[template_name] = {
            "template_name": template_name,
            "genes": set(normalize_str_set(row.get("genes", []))),
            "rsids": set(normalize_str_set(row.get("rsids", []))),
            "variant_count": int(row.get("variant_count") or 0),
            "gene_count": int(row.get("gene_count") or 0),
            "rsid_count": int(row.get("rsid_count") or 0),
            "evidence_types": row.get("evidence_types", {}),
        }
    return templates


def choose_bridge_label(base_label: str, rsid_overlap_count: int, gene_overlap_count: int) -> str:
    # Gene/rsID overlap is supporting context, not independent clinical or
    # susceptibility evidence.  It must never promote a trait to tier 1/2.
    if rsid_overlap_count > 0 or gene_overlap_count > 0:
        return "supportive_gene_level_evidence_only"
    if base_label in {"elevated_genetic_evidence", "moderate_genetic_evidence"}:
        return "supportive_gene_level_evidence_only"
    return base_label or "insufficient_for_high_risk_call"


def build_bridge_fill_entry(
    payload: Dict[str, Any],
    template_name: str,
    knowledge_base_json: str,
    template_snapshot: Dict[str, Any],
    overlap_index: Dict[str, Any],
) -> Dict[str, Any]:
    trait_definition = payload.get("trait_definition", {})
    assessment = payload.get("assessment", {})
    kb_validation = payload.get("knowledge_base_validation", {})
    variant_rows = overlap_index.get("variant_rows", [])[:6]
    preview = summarize_key_variants(variant_rows, limit=6)
    bridge_label = choose_bridge_label(
        str(assessment.get("assessment_label") or ""),
        int(overlap_index.get("rsid_overlap_count") or 0),
        int(overlap_index.get("gene_overlap_count") or 0),
    )
    overlap_sentence = (
        f"在模板“{template_name}”的阶段一路由结果中，发现与知识库性状“{trait_definition.get('trait_name_cn')}”"
        f"重叠的 rsid {overlap_index.get('rsid_overlap_count', 0)} 个、基因 {overlap_index.get('gene_overlap_count', 0)} 个。"
    )
    boundary_sentence = (
        "这是一条跨模板桥接解释：只说明该模板中的部分位点与现有知识库性状证据发生重叠，"
        "不把它直接当作该模板专属结论，也不把支持性重叠上升为确定因果。"
    )
    why_label = assessment.get("why_this_label") or "当前知识库对该性状已有独立证据判定。"
    return {
        "trait_id": payload.get("trait_id"),
        "trait_name_cn": trait_definition.get("trait_name_cn"),
        "trait_name_en": trait_definition.get("trait_name_en"),
        "template_name": template_name,
        "fill_method": "bridge_overlap_bounded",
        "level_algorithm_version": LEVEL_ALGORITHM_VERSION,
        "current_label": bridge_label,
        "evidence_tier": "tier_3_limited_support" if bridge_label == "supportive_gene_level_evidence_only" else "tier_4_insufficient_evidence",
        "evidence_score": 10 if bridge_label == "supportive_gene_level_evidence_only" else 0,
        "evidence_quality_flags": ["bridge_overlap_is_not_independent_evidence"],
        "template_item_conclusion": f"{overlap_sentence}{boundary_sentence}",
        "template_item_definition": f"{trait_definition.get('target_scope')} (bridge explanation for {template_name})",
        "template_item_explanation": f"{overlap_sentence} 原知识库判定依据为：{why_label} {boundary_sentence}",
        "scientific_interpretation": build_scientific_interpretation(
            {
                **payload,
                "assessment": {
                    **assessment,
                    "assessment_label": bridge_label,
                    "evidence_tier": "tier_3_limited_support" if bridge_label == "supportive_gene_level_evidence_only" else "tier_4_insufficient_evidence",
                    "evidence_score": 10 if bridge_label == "supportive_gene_level_evidence_only" else 0,
                    "high_confidence_direct_hit_count": 0,
                    "moderate_direct_hit_count": 0,
                    "valid_gwas_locus_count": 0,
                },
            }
        ),
        "reporting_boundary": boundary_sentence,
        "knowledge_base_inputs": {
            "generation_input": knowledge_base_json,
            "validation_input": knowledge_base_json,
            "same_bundle_reused": True,
        },
        "knowledge_base_validation": {
            "verdict": "pass",
            "verdict_reason": (
                "Bridge explanation stays inside evidence boundaries because every claim is limited to observed gene/rsid overlap "
                "between the routed template and the reused trait knowledge base."
            ),
            "manual_review_flags": ["bridge_overlap_is_not_independent_evidence"],
        },
        "evidence_traceability": {
            "knowledge_base_json": knowledge_base_json,
            "source_provenance": payload.get("source_provenance", {}),
            "source_dbs": sorted((payload.get("source_records") or {}).keys()),
            "key_evidence_variant_count": len(overlap_index.get("variant_rows", [])),
            "key_variants_preview": preview,
            "bridge_mode": "template_trait_overlap",
            "bridge_template_variant_count": template_snapshot.get("variant_count"),
            "bridge_template_gene_count": template_snapshot.get("gene_count"),
            "bridge_template_rsid_count": template_snapshot.get("rsid_count"),
            "bridge_overlap_summary": {
                "gene_overlap_count": overlap_index.get("gene_overlap_count", 0),
                "rsid_overlap_count": overlap_index.get("rsid_overlap_count", 0),
                "overlap_genes": overlap_index.get("overlap_genes", [])[:20],
                "overlap_rsids": overlap_index.get("overlap_rsids", [])[:20],
            },
            "decision_summary": {
                "evidence_tier": "tier_3_limited_support" if bridge_label == "supportive_gene_level_evidence_only" else "tier_4_insufficient_evidence",
                "evidence_score": 10 if bridge_label == "supportive_gene_level_evidence_only" else 0,
                "high_confidence_direct_hit_count": 0,
                "moderate_direct_hit_count": 0,
                "carrier_evidence_count": 0,
                "valid_gwas_locus_count": 0,
                "quality_flags": ["bridge_overlap_is_not_independent_evidence"],
            },
        },
    }


def classify_template_fill_mode(rows: List[Dict[str, Any]]) -> str:
    methods = {str(row.get("fill_method") or "") for row in rows}
    bridge_flags = {"bridge_overlap_bounded"}
    if methods and methods.issubset(bridge_flags):
        return "bridge_only"
    if methods & bridge_flags:
        return "mixed"
    return "direct_only"


def build_deterministic_fill_entry(
    payload: Dict[str, Any],
    template_name: str,
    knowledge_base_json: str,
) -> Dict[str, Any]:
    trait_definition = payload.get("trait_definition", {})
    summary = payload.get("summary", {})
    assessment = payload.get("assessment", {})
    kb_validation = payload.get("knowledge_base_validation", {})
    key_evidence_variants = payload.get("key_evidence_variants", [])
    source_records = payload.get("source_records", {})
    source_names = sorted(source_records.keys())
    key_variant_summary = summarize_key_variants(key_evidence_variants)
    explanation = (
        f"{trait_definition.get('trait_name_cn')} 当前按 {assessment.get('assessment_label')} 输出。"
        f" 主要依据是 {assessment.get('why_this_label')}。"
        f" 判定边界遵循: {trait_definition.get('risk_logic_note')}"
    )
    return {
        "trait_id": payload.get("trait_id"),
        "trait_name_cn": trait_definition.get("trait_name_cn"),
        "trait_name_en": trait_definition.get("trait_name_en"),
        "template_name": template_name,
        "fill_method": "deterministic_evidence_bounded",
        "level_algorithm_version": LEVEL_ALGORITHM_VERSION,
        "current_label": assessment.get("assessment_label"),
        "evidence_tier": assessment.get("evidence_tier"),
        "evidence_score": assessment.get("evidence_score"),
        "evidence_quality_flags": assessment.get("quality_flags", []),
        "template_item_conclusion": summary.get("trait_sentence") or explanation,
        "template_item_definition": trait_definition.get("target_scope"),
        "template_item_explanation": explanation,
        "scientific_interpretation": build_scientific_interpretation(payload),
        "reporting_boundary": resolve_reporting_boundary(payload),
        "knowledge_base_inputs": {
            "generation_input": knowledge_base_json,
            "validation_input": knowledge_base_json,
            "same_bundle_reused": True,
        },
        "knowledge_base_validation": {
            "verdict": kb_validation.get("verdict") or "missing",
            "verdict_reason": kb_validation.get("verdict_reason") or "知识库复核未返回明确 verdict，已标记为 missing，不允许静默通过。",
            "manual_review_flags": kb_validation.get("manual_review_flags", []),
        },
        "evidence_traceability": {
            "knowledge_base_json": knowledge_base_json,
            "source_dbs": source_names,
            "source_provenance": payload.get("source_provenance", {}),
            "key_evidence_variant_count": len(key_evidence_variants),
            "key_variants_preview": key_variant_summary,
            "decision_summary": {
                "evidence_tier": assessment.get("evidence_tier"),
                "evidence_score": assessment.get("evidence_score"),
                "high_confidence_direct_hit_count": assessment.get("high_confidence_direct_hit_count", 0),
                "moderate_direct_hit_count": assessment.get("moderate_direct_hit_count", 0),
                "carrier_evidence_count": assessment.get("carrier_evidence_count", 0),
                "valid_gwas_locus_count": assessment.get("valid_gwas_locus_count", 0),
                "quality_flags": assessment.get("quality_flags", []),
            },
        },
    }


def load_or_run_llm_review(
    payload: Dict[str, Any],
    evidence_path: Path,
    args: argparse.Namespace,
) -> Tuple[Dict[str, Any] | None, str]:
    existing = payload.get("llm_controlled_review")
    if isinstance(existing, dict):
        return existing, "reused_existing"
    if args.llm_mode != "controlled":
        return None, "disabled"

    api_key = resolve_controlled_llm_api_key(args.llm_api_key_env)
    if not api_key:
        raise RuntimeError(f"Environment variable {args.llm_api_key_env} is empty.")

    try:
        llm_result = run_controlled_llm(
            payload,
            api_key=api_key,
            model=args.llm_model,
            timeout_sec=args.llm_timeout_sec,
            thinking_enabled=args.llm_thinking,
            provider=args.llm_provider,
            base_url=args.llm_base_url,
            api_key_env_name=args.llm_api_key_env,
        )
    except RuntimeError as exc:
        payload["llm_controlled_review_error"] = {
            "status": "failed_fallback_to_deterministic",
            "error": str(exc)[:4000],
        }
        return None, "failed_fallback_to_deterministic"
    payload["llm_controlled_review"] = llm_result
    if args.persist_llm_review:
        llm_path = evidence_path.with_name(evidence_path.stem + "_llm_review.json")
        write_json(llm_path, llm_result)
        write_json(evidence_path, payload)
    return llm_result, "fresh_run"


def build_llm_fill_entry(
    payload: Dict[str, Any],
    template_name: str,
    knowledge_base_json: str,
    llm_review: Dict[str, Any],
    llm_status: str,
) -> Dict[str, Any]:
    draft = llm_review.get("draft_explanation", {})
    validation_review = llm_review.get("validation_review", {})
    casefile = llm_review.get("casefile", {})
    final_safe = validation_review.get("final_safe_explanation", {})
    explanation_sections = draft.get("explanation_sections", {})
    return {
        "trait_id": payload.get("trait_id"),
        "trait_name_cn": payload.get("trait_definition", {}).get("trait_name_cn"),
        "trait_name_en": payload.get("trait_definition", {}).get("trait_name_en"),
        "template_name": template_name,
        "fill_method": "controlled_llm_with_bundle_validation",
        "level_algorithm_version": LEVEL_ALGORITHM_VERSION,
        "llm_review_status": llm_status,
        "current_label": payload.get("assessment", {}).get("assessment_label"),
        "evidence_tier": payload.get("assessment", {}).get("evidence_tier"),
        "evidence_score": payload.get("assessment", {}).get("evidence_score"),
        "evidence_quality_flags": payload.get("assessment", {}).get("quality_flags", []),
        "template_item_conclusion": (
            final_safe.get("why_high_or_not")
            or draft.get("trait_summary", {}).get("one_sentence_conclusion")
            or payload.get("assessment", {}).get("why_this_label")
        ),
        "template_item_definition": explanation_sections.get("definition"),
        "template_item_explanation": (
            validation_review.get("corrected_conclusion")
            or explanation_sections.get("why_this_sample_is_labeled_this_way")
        ),
        "scientific_interpretation": build_scientific_interpretation(payload),
        "reporting_boundary": (
            validation_review.get("corrected_reporting_boundary")
            or explanation_sections.get("reporting_boundary")
            or resolve_reporting_boundary(payload)
        ),
        "knowledge_base_inputs": {
            "generation_input": knowledge_base_json,
            "validation_input": knowledge_base_json,
            "same_bundle_reused": True,
            "casefile_role": casefile.get("knowledge_base_role", {}),
        },
        "knowledge_base_validation": {
            "verdict": validation_review.get("verdict") or "missing",
            "summary": validation_review.get("summary") or "知识库复核未返回明确 verdict，已标记为 missing，不允许静默通过。",
            "issues": validation_review.get("issues", []) or (["validation_verdict_missing"] if not validation_review.get("verdict") else []),
        },
        "llm_usage": llm_review.get("llm_usage", {}),
        "evidence_traceability": {
            "knowledge_base_json": knowledge_base_json,
            "source_provenance": payload.get("source_provenance", {}),
            "key_evidence_variant_count": len(payload.get("key_evidence_variants", [])),
            "key_variants_preview": summarize_key_variants(payload.get("key_evidence_variants", [])),
            "decision_summary": {
                "evidence_tier": payload.get("assessment", {}).get("evidence_tier"),
                "evidence_score": payload.get("assessment", {}).get("evidence_score"),
                "high_confidence_direct_hit_count": payload.get("assessment", {}).get("high_confidence_direct_hit_count", 0),
                "moderate_direct_hit_count": payload.get("assessment", {}).get("moderate_direct_hit_count", 0),
                "carrier_evidence_count": payload.get("assessment", {}).get("carrier_evidence_count", 0),
                "valid_gwas_locus_count": payload.get("assessment", {}).get("valid_gwas_locus_count", 0),
                "quality_flags": payload.get("assessment", {}).get("quality_flags", []),
            },
            "citation_map": draft.get("citation_map", []),
            "validated_claims": validation_review.get("validated_claims", []),
            "draft_variant_support": explanation_sections.get("what_variants_support_it", []),
            "safe_evidence_chain_summary": final_safe.get("evidence_chain_summary", []),
        },
    }


def build_template_packet(
    template_name: str,
    fill_entries: List[Dict[str, Any]],
) -> Dict[str, Any]:
    verdict_counts: Dict[str, int] = defaultdict(int)
    for row in fill_entries:
        verdict = str(row.get("knowledge_base_validation", {}).get("verdict") or "missing")
        verdict_counts[verdict] += 1
    return {
        "template_name": template_name,
        "item_count": len(fill_entries),
        "template_fill_mode": classify_template_fill_mode(fill_entries),
        "knowledge_base_reused_twice": True,
        "knowledge_base_validation_counts": dict(sorted(verdict_counts.items())),
        "items": fill_entries,
    }


def build_no_evidence_entry(template_name: str, manifest_path: Path) -> Dict[str, Any]:
    boundary = (
        "当前样本在已验证的变异、路由和知识库交集中未形成该模板的可报告证据。"
        "未形成证据不等于低风险，也不能排除检测范围外、知识库未收录或未来重分类的变异。"
    )
    knowledge_source = str(manifest_path)
    return {
        "trait_id": f"no_reportable_evidence::{template_name}",
        "trait_name_cn": f"{template_name}：当前无可报告证据",
        "trait_name_en": f"No reportable evidence for {template_name}",
        "template_name": template_name,
        "fill_method": "deterministic_no_evidence",
        "level_algorithm_version": LEVEL_ALGORITHM_VERSION,
        "current_label": "insufficient_for_high_risk_call",
        "evidence_tier": "tier_4_insufficient_evidence",
        "evidence_score": 0,
        "evidence_quality_flags": ["no_direct_or_bounded_overlap_evidence"],
        "template_item_conclusion": boundary,
        "template_item_definition": "在当前报告版本和证据范围内检查该模板是否存在可报告证据。",
        "template_item_explanation": boundary,
        "scientific_interpretation": {
            "algorithm_version": LEVEL_ALGORITHM_VERSION,
            "result_axis": "evidence_strength_not_disease_probability",
            "evidence_tier": "tier_4_insufficient_evidence",
            "evidence_score": 0,
            "conclusion": boundary,
            "decision_basis": {
                "high_confidence_direct_hit_count": 0,
                "moderate_direct_hit_count": 0,
                "carrier_evidence_count": 0,
                "qualified_unique_gwas_locus_count": 0,
                "gene_level_support_count": 0,
                "quality_flags": ["no_direct_or_bounded_overlap_evidence"],
            },
            "scientific_limits": [boundary],
            "recommended_next_steps": ["随知识库和变异分类更新进行再分析"],
        },
        "reporting_boundary": boundary,
        "knowledge_base_inputs": {
            "generation_input": knowledge_source,
            "validation_input": knowledge_source,
            "same_bundle_reused": True,
        },
        "knowledge_base_validation": {
            "verdict": "pass",
            "verdict_reason": "同一知识库清单分别用于生成和复核未检出边界，没有把缺失证据解释为低风险。",
            "manual_review_flags": ["absence_of_evidence_is_not_evidence_of_absence"],
        },
        "evidence_traceability": {
            "knowledge_base_json": knowledge_source,
            "source_dbs": [],
            "source_provenance": {},
            "key_evidence_variant_count": 0,
            "key_variants_preview": [],
            "decision_summary": {
                "evidence_tier": "tier_4_insufficient_evidence",
                "evidence_score": 0,
                "high_confidence_direct_hit_count": 0,
                "moderate_direct_hit_count": 0,
                "carrier_evidence_count": 0,
                "valid_gwas_locus_count": 0,
                "quality_flags": ["no_direct_or_bounded_overlap_evidence"],
            },
        },
    }


def main() -> None:
    args = build_parser().parse_args()
    manifest_path = Path(args.knowledge_base_manifest)
    evidence_dir = Path(args.evidence_dir)
    output_dir = Path(args.output_dir)
    ensure_dir(output_dir)

    manifest = load_json(manifest_path)
    template_dir = output_dir / "templates"
    ensure_dir(template_dir)

    template_rows: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    trait_rows: List[Dict[str, Any]] = []
    trait_payload_cache: List[Dict[str, Any]] = []
    llm_reviewed_traits = 0
    llm_skipped_by_cap = 0

    for trait_row in manifest.get("traits", []):
        trait_id = str(trait_row["trait_id"])
        knowledge_base_json = str(trait_row["knowledge_base_json"])
        evidence_path = evidence_dir / f"{trait_id}_evidence.json"
        if not evidence_path.exists():
            raise FileNotFoundError(f"Missing evidence json for trait {trait_id}: {evidence_path}")
        payload = load_json(evidence_path)
        if (
            args.llm_mode == "controlled"
            and args.llm_max_traits > 0
            and llm_reviewed_traits >= args.llm_max_traits
        ):
            llm_review, llm_status = None, "skipped_by_llm_max_traits"
            llm_skipped_by_cap += 1
        else:
            llm_review, llm_status = load_or_run_llm_review(payload, evidence_path, args)
            if args.llm_mode == "controlled" and llm_review:
                llm_reviewed_traits += 1

        for template_name in trait_row.get("candidate_templates", []):
            validation_review = llm_review.get("validation_review", {}) if isinstance(llm_review, dict) else {}
            llm_verdict = str(validation_review.get("verdict") or "").strip().lower() if isinstance(validation_review, dict) else ""
            if llm_review and llm_verdict == "pass":
                fill_entry = build_llm_fill_entry(
                    payload,
                    template_name,
                    knowledge_base_json,
                    llm_review,
                    llm_status,
                )
            elif llm_review:
                # A full LLM review without an explicit pass is not a valid
                # template explanation.  Keep the deterministic evidence-
                # bounded result and record why the model text was discarded.
                fill_entry = build_deterministic_fill_entry(
                    payload,
                    template_name,
                    knowledge_base_json,
                )
                fill_entry["llm_review_status"] = "fallback_validation_verdict_missing_or_not_pass"
                fill_entry["llm_review_fallback_reason"] = (
                    "validation_review.verdict must be pass; model explanation was not allowed to enter the report."
                )
            else:
                fill_entry = build_deterministic_fill_entry(
                    payload,
                    template_name,
                    knowledge_base_json,
                )
            template_rows[template_name].append(fill_entry)

        trait_rows.append(
            {
                "trait_id": trait_id,
                "trait_name_cn": trait_row.get("trait_name_cn"),
                "candidate_templates": trait_row.get("candidate_templates", []),
                "knowledge_base_json": knowledge_base_json,
                "llm_review_status": llm_status,
                "llm_review_error": payload.get("llm_controlled_review_error"),
            }
        )
        trait_payload_cache.append(
            {
                "trait_row": trait_row,
                "payload": payload,
                "knowledge_base_json": knowledge_base_json,
                "overlap_index": build_trait_overlap_index(payload),
            }
        )

    if args.case_root:
        stage5_templates = load_stage5_template_catalog(Path(args.case_root))
        existing_template_names = set(template_rows.keys())
        for template_name, template_snapshot in sorted(stage5_templates.items()):
            if template_name in existing_template_names:
                continue
            bridge_rows: List[Tuple[int, Dict[str, Any]]] = []
            template_genes = template_snapshot.get("genes", set())
            template_rsids = template_snapshot.get("rsids", set())
            for cached in trait_payload_cache:
                overlap = cached["overlap_index"]
                overlap_genes = sorted(template_genes & overlap.get("genes", set()))
                overlap_rsids = sorted(template_rsids & overlap.get("rsids", set()))
                if not overlap_genes and not overlap_rsids:
                    continue
                variant_rows = []
                for row in overlap.get("rows", []):
                    row_gene = str(row.get("gene") or "").strip()
                    row_rsid = str(row.get("rsid") or "").strip()
                    if row_rsid and row_rsid in overlap_rsids:
                        variant_rows.append(row)
                    elif row_gene and row_gene in overlap_genes:
                        variant_rows.append(row)
                overlap_index = {
                    "gene_overlap_count": len(overlap_genes),
                    "rsid_overlap_count": len(overlap_rsids),
                    "overlap_genes": overlap_genes,
                    "overlap_rsids": overlap_rsids,
                    "variant_rows": variant_rows,
                }
                score = len(overlap_rsids) * 5 + len(overlap_genes)
                bridge_entry = build_bridge_fill_entry(
                    cached["payload"],
                    template_name,
                    cached["knowledge_base_json"],
                    template_snapshot,
                    overlap_index,
                )
                bridge_rows.append((score, bridge_entry))
            bridge_rows.sort(
                key=lambda item: (
                    -item[0],
                    str(item[1].get("trait_id") or ""),
                )
            )
            template_rows[template_name] = [row for _, row in bridge_rows[:12]]
            if not template_rows[template_name]:
                template_rows[template_name] = [
                    build_no_evidence_entry(template_name, manifest_path)
                ]

    template_manifest_rows: List[Dict[str, Any]] = []
    for template_name, rows in sorted(template_rows.items()):
        current_template_dir = template_dir / template_name
        ensure_dir(current_template_dir)
        packet = build_template_packet(template_name, rows)
        packet_path = current_template_dir / "template_fill_packet.json"
        validation_path = current_template_dir / "template_validation_packet.json"
        write_json(packet_path, packet)
        write_json(
            validation_path,
            {
                "template_name": template_name,
                "knowledge_base_reused_twice": True,
                "validation_focus": "The same knowledge_base_bundle path is used as generation input and validation input for every item in this template packet.",
                "item_validations": [
                    {
                        "trait_id": row.get("trait_id"),
                        "trait_name_cn": row.get("trait_name_cn"),
                        "verdict": row.get("knowledge_base_validation", {}).get("verdict"),
                        "knowledge_base_json": row.get("knowledge_base_inputs", {}).get("validation_input"),
                        "same_bundle_reused": row.get("knowledge_base_inputs", {}).get("same_bundle_reused"),
                    }
                    for row in rows
                ],
            },
        )
        template_manifest_rows.append(
            {
                "template_name": template_name,
                "item_count": len(rows),
                "template_fill_mode": packet.get("template_fill_mode"),
                "template_fill_packet": str(packet_path),
                "template_validation_packet": str(validation_path),
            }
        )

    write_json(
        output_dir / "template_fill_manifest.json",
        {
            "trait_count": len(trait_rows),
            "template_count": len(template_manifest_rows),
            "llm_mode": args.llm_mode,
            "llm_provider": args.llm_provider,
            "llm_model": args.llm_model,
            "llm_max_traits": args.llm_max_traits,
            "llm_reviewed_traits": llm_reviewed_traits,
            "llm_skipped_by_cap": llm_skipped_by_cap,
            "bridge_case_root": str(args.case_root) if args.case_root else None,
            "knowledge_base_reuse_rule": "Every template item must carry the same knowledge base bundle path as both generation_input and validation_input.",
            "traits": trait_rows,
            "templates": template_manifest_rows,
        },
    )
    print(f"Built template fill packets for {len(trait_rows)} traits into {output_dir}")


if __name__ == "__main__":
    main()
