from __future__ import annotations

from typing import Any, Dict, List


DEFAULT_SOURCE_LIMITS = {
    "gwas_top_records": 10,
    "omim_records": 10,
    "omim_mim2gene_records": 10,
    "omim_title_records": 10,
    "hpo_records": 8,
    "ctd_records": 8,
}


def compact_source_preview(
    rows: List[Dict[str, Any]],
    limit: int,
) -> List[Dict[str, Any]]:
    return rows[:limit]


def build_source_previews(
    source_records: Dict[str, List[Dict[str, Any]]],
    source_limits: Dict[str, int] | None = None,
) -> Dict[str, List[Dict[str, Any]]]:
    limits = source_limits or DEFAULT_SOURCE_LIMITS
    preview: Dict[str, List[Dict[str, Any]]] = {}
    for source_name, limit in limits.items():
        preview[source_name] = compact_source_preview(source_records.get(source_name, []), limit)
    return preview


def build_knowledge_base_bundle(payload: Dict[str, Any]) -> Dict[str, Any]:
    trait_definition = payload.get("trait_definition", {})
    source_records = payload.get("source_records", {})
    return {
        "trait_id": payload.get("trait_id"),
        "trait_definition": {
            "trait_name_cn": trait_definition.get("trait_name_cn"),
            "trait_name_en": trait_definition.get("trait_name_en"),
            "target_scope": trait_definition.get("target_scope"),
            "candidate_templates": trait_definition.get("candidate_templates", []),
            "risk_logic_note": trait_definition.get("risk_logic_note"),
            "include_terms": trait_definition.get("include_terms", []),
            "exclude_terms": trait_definition.get("exclude_terms", []),
        },
        "summary": payload.get("summary", {}),
        "assessment": payload.get("assessment", {}),
        "knowledge_base_validation": payload.get("knowledge_base_validation", {}),
        "evidence_chain": payload.get("evidence_chain", {}),
        "key_evidence_variants": payload.get("key_evidence_variants", [])[:12],
        "direct_annotation_hits": payload.get("direct_annotation_hits", [])[:12],
        "gwas_sample_hits": payload.get("gwas_sample_hits", [])[:12],
        "gene_support_rows": payload.get("gene_support_rows", [])[:12],
        "source_records": build_source_previews(source_records),
    }
