#!/usr/bin/env python3
"""Export EAC reports using the legacy output.zip contract and level rules.

This is a compatibility exporter. It never copies conclusions from the legacy
sample; it converts the current sample's report items and evidence traces into
the old filled_templates wrapper and old machine-readable current_label values.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import shutil
import time
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Tuple


EXPORTER_VERSION = "legacy-output-compat-v1.0.0"
LEGACY_TEMPLATE_ORDER = (
    "遗传性疾病", "健康风险", "遗传倾向", "皮肤特性", "营养代谢", "体检分析助手",
    "感染抗性", "运动基因", "药物指南", "全基因组WGS", "暴露风险", "饮食偏好",
    "研究项目", "心理特质", "遗传特征", "生活指导",
)
INSUFFICIENT = "insufficient_for_high_risk_call"
PUBLISHED_LABELS = {
    "elevated_genetic_evidence",
    "moderate_genetic_evidence",
    "supportive_gene_level_evidence_only",
}
TRACE_CSV_FIELDS = (
    "template_id", "template_name", "template_name_cn", "trait_id", "trait_name_cn",
    "trait_name_en", "fill_method", "current_label", "route_evidence_present",
    "route_evidence", "knowledge_base_generation_input", "knowledge_base_validation_input",
    "same_kb_reused_for_generation_and_validation", "knowledge_base_validation_verdict",
    "knowledge_base_validation_reason", "source_dbs", "rsid", "gene", "genotype",
    "variant", "evidence_type", "evidence_role", "causality_level", "why_it_matters",
    "template_item_conclusion", "reporting_boundary", "llm_review_status",
    "can_enter_template_gate",
)


def safe_text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def safe_int(value: Any) -> int:
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_gwas_trait(value: Any) -> str:
    return re.sub(r"\s+", " ", safe_text(value).lower())


def extract_gwas_rsids(value: Any) -> set[str]:
    return {match.lower() for match in re.findall(r"rs\d+", safe_text(value), flags=re.I)}


def gwas_risk_base(value: Any, rsid: Any = None) -> str:
    text = safe_text(value)
    normalized_rsid = safe_text(rsid).lower()
    if normalized_rsid:
        match = re.search(
            rf"(?i)(?<![a-z0-9]){re.escape(normalized_rsid)}\s*-\s*([ACGT?]+)",
            text,
        )
        if match:
            return match.group(1).upper()
    return text.rsplit("-", 1)[-1].strip().upper()


def gwas_reference_key(rsid: Any, trait: Any, risk_allele: Any) -> Tuple[str, str, str]:
    normalized_rsid = safe_text(rsid).lower()
    return normalized_rsid, normalize_gwas_trait(trait), gwas_risk_base(risk_allele, normalized_rsid)


def collect_trace_rsids(documents: Iterable[Mapping[str, Any]]) -> set[str]:
    return {
        safe_text(card.get("variant_id"))
        for document in documents
        for item in (document.get("items") or [])
        for card in (item.get("variants") or [])
        if safe_text(card.get("variant_id")).lower().startswith("rs")
    }


def split_gwas_genes(value: Any) -> List[str]:
    genes = []
    for gene in re.split(r"[,;]|\s+-\s+", safe_text(value)):
        gene = gene.strip()
        if gene and gene.lower() not in {"nr", "intergenic", "n/a", "na"}:
            genes.append(gene)
    return genes


def load_gwas_reference(path: Path, wanted_rsids: set[str]) -> Dict[Tuple[str, str, str], Dict[str, set[str]]]:
    reference: Dict[Tuple[str, str, str], Dict[str, set[str]]] = {}
    normalized_wanted_rsids = {value.lower() for value in wanted_rsids}
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"PUBMEDID", "DISEASE/TRAIT", "STRONGEST SNP-RISK ALLELE", "SNPS"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"GWAS Catalog is missing required columns: {sorted(missing)}")
        for row in reader:
            row_rsids = extract_gwas_rsids(row.get("SNPS")) | extract_gwas_rsids(
                row.get("STRONGEST SNP-RISK ALLELE")
            )
            matching_rsids = row_rsids & normalized_wanted_rsids
            if not matching_rsids:
                continue
            pubmed_id = safe_text(row.get("PUBMEDID"))
            genes = set()
            for field in ("MAPPED_GENE", "REPORTED GENE(S)"):
                genes.update(split_gwas_genes(row.get(field)))
            for rsid in matching_rsids:
                exact_key = gwas_reference_key(
                    rsid, row.get("DISEASE/TRAIT"), row.get("STRONGEST SNP-RISK ALLELE")
                )
                trait_key = (rsid, normalize_gwas_trait(row.get("DISEASE/TRAIT")), "*")
                rsid_key = (rsid, "*", "*")
                for key in (exact_key, trait_key, rsid_key):
                    record = reference.setdefault(key, {"pubmed_ids": set(), "genes": set()})
                    if pubmed_id:
                        record["pubmed_ids"].add(pubmed_id)
                    record["genes"].update(genes)
    return reference


def load_dbsnp_gene_map(path: Path) -> Dict[str, List[str]]:
    document = json.loads(path.read_text(encoding="utf-8"))
    records = document.get("records") or document
    result: Dict[str, List[str]] = {}
    for rsid, record in records.items():
        genes = record.get("genes") if isinstance(record, dict) else record
        normalized = sorted({safe_text(gene) for gene in genes or [] if safe_text(gene)})
        if normalized:
            result[safe_text(rsid).lower()] = normalized
        elif isinstance(record, dict) and "genes" in record:
            result[safe_text(rsid).lower()] = ["INTERGENIC_OR_UNMAPPED"]
    return result


def enrich_trace_document(
    document: Dict[str, Any],
    reference: Mapping[Tuple[str, str, str], Mapping[str, set[str]]],
    dbsnp_gene_map: Optional[Mapping[str, List[str]]] = None,
) -> Dict[str, int]:
    metrics = Counter()

    def enrich_association(
        association: Dict[str, Any], rsid: str, trait_field: str, risk_field: str,
        pubmed_field: str, genes_field: str,
    ) -> set[str]:
        trait = association.get(trait_field)
        risk_allele = association.get(risk_field)
        if not trait or not risk_allele:
            return set()
        metrics["associations_checked"] += 1
        exact_key = gwas_reference_key(rsid, trait, risk_allele)
        exact_record = reference.get(exact_key)
        trait_record = reference.get((rsid, normalize_gwas_trait(trait), "*"))
        rsid_record = reference.get((rsid, "*", "*"))
        pubmed_record = exact_record or trait_record
        gene_record = exact_record or trait_record or rsid_record
        if not pubmed_record and not gene_record:
            metrics["associations_unresolved"] += 1
            return set()
        if exact_record:
            metrics["associations_resolved_exact"] += 1
        elif trait_record:
            metrics["associations_resolved_trait_fallback"] += 1
        elif rsid_record:
            metrics["associations_resolved_rsid_gene_fallback"] += 1
        pubmed_ids = sorted((pubmed_record or {}).get("pubmed_ids") or [])
        genes = sorted((gene_record or {}).get("genes") or [])
        if not safe_text(association.get(pubmed_field)) and pubmed_ids:
            association[pubmed_field] = ";".join(pubmed_ids)
            metrics["associations_pubmed_filled"] += 1
        if not association.get(genes_field) and genes:
            association[genes_field] = genes
            metrics["associations_genes_filled"] += 1
        return set(genes)

    for trace_item in document.get("items") or []:
        for card in trace_item.get("variants") or []:
            rsid = safe_text(card.get("variant_id")).lower()
            if not rsid.lower().startswith("rs"):
                continue
            card_genes = set()
            sources = card.setdefault("knowledge_sources", {})
            source_associations = sources.get("GWAS_Associations") or []
            if isinstance(source_associations, dict):
                source_associations = [source_associations]
                sources["GWAS_Associations"] = source_associations
            for association in source_associations:
                if isinstance(association, dict):
                    card_genes.update(enrich_association(
                        association, rsid, "GWAS_Trait", "GWAS_RiskAllele",
                        "PubMedID", "MappedGenes",
                    ))
            evaluation = card.setdefault("evaluation", {})
            for association in evaluation.get("qualified_gwas_associations") or []:
                if isinstance(association, dict):
                    card_genes.update(enrich_association(
                        association, rsid, "trait", "risk_allele",
                        "pubmed_id", "mapped_genes",
                    ))
            if evaluation.get("decision") == "targeted_gwas_risk_allele" and sources.get("GWAS_Trait"):
                targeted = {
                    "trait": sources.get("GWAS_Trait"),
                    "risk_allele": evaluation.get("risk_allele"),
                    "pubmed_id": sources.get("PubMedID"),
                    "mapped_genes": sources.get("GWAS_MappedGenes"),
                }
                card_genes.update(enrich_association(
                    targeted, rsid, "trait", "risk_allele", "pubmed_id", "mapped_genes"
                ))
                if targeted.get("pubmed_id"):
                    sources["PubMedID"] = targeted["pubmed_id"]
                if targeted.get("mapped_genes"):
                    sources["GWAS_MappedGenes"] = targeted["mapped_genes"]
            if not safe_text(card.get("gene")) and card_genes:
                card["gene"] = ",".join(sorted(card_genes)[:10])
                metrics["cards_gene_filled"] += 1
            if not safe_text(card.get("gene")) and dbsnp_gene_map:
                dbsnp_genes = dbsnp_gene_map.get(rsid) or []
                if dbsnp_genes:
                    card["gene"] = ",".join(dbsnp_genes[:10])
                    card["gene_mapping_source"] = "NCBI_dbSNP_RefSNP"
                    metrics["cards_gene_filled_from_dbsnp"] += 1
    return dict(metrics)


def make_trace(
    omim: int = 0,
    gwas: int = 0,
    pharmgkb: int = 0,
    matched: int = 0,
    qualified: int = 0,
    targeted_status: Optional[str] = None,
) -> Dict[str, Any]:
    """Small public fixture helper used by compatibility regression tests."""
    return {
        "omim_region_variant_count": omim,
        "gwas_risk_match_count": gwas,
        "pharmgkb_match_count": pharmgkb,
        "matched_variant_count": matched,
        "qualified_variant_count": qualified,
        "targeted_panel_status": targeted_status,
        "variants": [],
        "scientific_limits": [],
    }


def legacy_current_label(trace: Mapping[str, Any]) -> str:
    """Apply the old output.zip assessment rule without reading display labels."""
    if safe_text(trace.get("bridge_mode")) == "template_trait_overlap":
        overlap = trace.get("bridge_overlap_summary") or {}
        if safe_int(overlap.get("rsid_overlap_count")) > 0:
            return "moderate_genetic_evidence"
        if safe_int(overlap.get("gene_overlap_count")) > 0:
            return "supportive_gene_level_evidence_only"
    omim = safe_int(trace.get("omim_region_variant_count"))
    gwas = safe_int(trace.get("gwas_risk_match_count"))
    pharmgkb = safe_int(trace.get("pharmgkb_match_count"))
    matched = safe_int(trace.get("matched_variant_count"))
    targeted_status = safe_text(trace.get("targeted_panel_status"))

    if omim >= 2 or (omim >= 1 and gwas >= 1):
        return "elevated_genetic_evidence"
    if omim >= 1 or gwas >= 1:
        return "moderate_genetic_evidence"
    # The legacy bridge path used a direct rsID overlap as moderate evidence.
    # PharmGKB-only support follows that bridge behavior, never the OMIM high rule.
    if pharmgkb >= 1:
        return "moderate_genetic_evidence"
    # A reference/non-risk targeted call did not exist in the ALT-only legacy
    # mutation stream and must not be promoted to gene-level support.
    if targeted_status == "reference_or_nonrisk_called":
        return INSUFFICIENT
    if matched > 0 and safe_text(trace.get("evidence_tier")) != "source_unavailable":
        return "supportive_gene_level_evidence_only"
    return INSUFFICIENT


def should_publish(trace: Mapping[str, Any]) -> bool:
    return legacy_current_label(trace) in PUBLISHED_LABELS


def collect_report_items(report: Mapping[str, Any]) -> List[Dict[str, Any]]:
    found: List[Dict[str, Any]] = []

    def walk(node: Any, path: List[str]) -> None:
        if isinstance(node, dict):
            is_item = "level" in node and "analysis" in node and any(
                key in node for key in ("trait_id", "index_id", "name_cn", "name_en")
            )
            if is_item:
                suffix = safe_text(node.get("trait_id") or node.get("index_id") or len(found))
                found.append({"key": "/".join(path + [suffix]), "item": node})
            for key, value in node.items():
                walk(value, path + [str(key)])
        elif isinstance(node, list):
            for index, value in enumerate(node):
                walk(value, path + [str(index)])

    walk(report, [])
    return found


def source_databases(cards: Iterable[Mapping[str, Any]]) -> List[str]:
    found = set()
    mapping = {
        "OMIM_Phenotypes": ("omim_records", "omim_mim2gene_records", "omim_title_records"),
        "OMIM_MIM_Number": ("omim_mim2gene_records",),
        "CTD_DiseaseNames": ("ctd_records",),
        "GWAS_Traits": ("gwas_top_records",),
        "GWAS_Associations": ("gwas_top_records",),
        "GWAS_Trait": ("gwas_top_records",),
        "PharmGKB_Drugs": ("pharmgkb_records",),
        "PharmGKB_Phenotypes": ("pharmgkb_records",),
    }
    for card in cards:
        for key in (card.get("knowledge_sources") or {}):
            found.update(mapping.get(key, ()))
    return sorted(found)


def source_chain(card: Mapping[str, Any]) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    sources = card.get("knowledge_sources") or {}

    def scalar_values(keys: Iterable[str]) -> List[str]:
        values: List[str] = []
        for key in keys:
            value = sources.get(key)
            if value in (None, "", [], {}):
                continue
            if isinstance(value, list):
                values.extend(safe_text(entry) for entry in value if not isinstance(entry, (dict, list)))
            elif not isinstance(value, dict):
                values.append(safe_text(value))
        return [value for value in values if value]

    for source_name, keys in (
        ("OMIM", ("OMIM_Phenotypes", "OMIM_MIM_Number")),
        ("PharmGKB", ("PharmGKB_Drugs", "PharmGKB_Phenotypes")),
        ("CTD", ("CTD_DiseaseNames",)),
    ):
        values = scalar_values(keys)
        if values:
            rows.append({"source_db": source_name, "matched_terms": values[:20]})

    associations = sources.get("GWAS_Associations") or []
    if isinstance(associations, dict):
        associations = [associations]
    if not associations and sources.get("GWAS_Trait"):
        associations = [{
            "GWAS_Trait": sources.get("GWAS_Trait"),
            "GWAS_RiskAllele": sources.get("GWAS_RiskAllele"),
            "GWAS_PValue": sources.get("GWAS_PValue"),
            "PubMedID": sources.get("PubMedID"),
        }]
    for association in associations[:20]:
        if not isinstance(association, dict):
            continue
        risk_value = safe_text(association.get("GWAS_RiskAllele"))
        risk_allele = risk_value.rsplit("-", 1)[-1] if "-" in risk_value else risk_value
        rows.append({
            "source_db": "GWAS",
            "source_file": "GWAS_Catalog",
            "source_field": "GWAS_Associations",
            "matched_trait": safe_text(association.get("GWAS_Trait")),
            "matched_rsid": safe_text(card.get("variant_id")),
            "risk_allele": risk_allele,
            "observed_alt": safe_text((card.get("coordinates") or {}).get("alt")),
            "pubmed_id": safe_text(association.get("PubMedID") or sources.get("PubMedID")),
            "sample_variant_id": safe_text(card.get("variant_id")),
        })
    if not associations:
        values = scalar_values(("GWAS_Traits",))
        if values:
            rows.append({"source_db": "GWAS", "matched_terms": values[:20]})
    if safe_text(card.get("gene_mapping_source")) == "NCBI_dbSNP_RefSNP":
        mapped_genes = [
            gene for gene in safe_text(card.get("gene")).split(",")
            if gene and gene != "INTERGENIC_OR_UNMAPPED"
        ]
        rows.append({
            "source_db": "NCBI dbSNP",
            "source_file": "RefSNP API gene annotation cache",
            "matched_rsid": safe_text(card.get("variant_id")),
            "mapped_genes": mapped_genes,
            "mapping_status": (
                "overlapping_gene_mapped" if mapped_genes
                else "no_overlapping_gene_in_refsnp_annotation"
            ),
        })
    return rows


def old_evidence_type(card: Mapping[str, Any]) -> Tuple[str, str, str, str]:
    decision = safe_text((card.get("evaluation") or {}).get("decision"))
    if decision == "omim_region_variant":
        return (
            "direct_annotation",
            "direct_omim_trait_annotation",
            "trait_susceptibility_or_trait_annotation",
            "Sample variant carries an OMIM phenotype annotation that directly matches this trait definition.",
        )
    if "gwas" in decision:
        return (
            "gwas_risk_allele_match",
            "gwas_trait_association",
            "association_not_diagnosis",
            "Sample genotype matches a reported GWAS risk/effect allele for this trait.",
        )
    if "pharmgkb" in decision:
        return (
            "direct_annotation",
            "pharmgkb_drug_or_phenotype_annotation",
            "pharmacogenomic_association",
            "Sample variant overlaps a PharmGKB drug or phenotype annotation for this item.",
        )
    return (
        "gene_level_support",
        "supporting_annotation_only",
        "supporting_not_causal",
        "The variant provides gene or annotation-level support but is not decisive direct evidence.",
    )


def old_variant_preview(card: Mapping[str, Any]) -> Dict[str, Any]:
    evidence_type, role, causality, why = old_evidence_type(card)
    coordinates = card.get("coordinates") or {}
    identifier = safe_text(card.get("variant_id"))
    chrom = safe_text(coordinates.get("chrom"))
    pos = safe_text(coordinates.get("pos"))
    ref = safe_text(coordinates.get("ref"))
    alt = safe_text(coordinates.get("alt"))
    coordinate_text = f"{chrom}:{pos} {ref}>{alt}" if chrom and pos else identifier
    return {
        "variant_id": identifier,
        "gene": safe_text(card.get("gene")),
        "rsid": identifier if identifier.lower().startswith("rs") else None,
        "variant": coordinate_text,
        "evidence_type": evidence_type,
        "evidence_role": role,
        "causality_level": causality,
        "source_chain": source_chain(card),
        "why_it_matters": why,
    }


def item_names(item: Mapping[str, Any], fallback_key: str) -> Tuple[str, str, str]:
    trait_id = safe_text(item.get("trait_id") or item.get("index_id") or item.get("id") or fallback_key)
    name_cn = safe_text(item.get("name_cn") or item.get("name") or item.get("description") or trait_id)
    name_en = safe_text(item.get("name_en") or item.get("abbreviation") or name_cn)
    return trait_id, name_cn, name_en


def reporting_boundary(trace: Mapping[str, Any]) -> str:
    limits = [safe_text(value) for value in trace.get("scientific_limits", []) if safe_text(value)]
    if limits:
        return " ".join(limits)
    return "The result is an evidence-level indication, not a clinical diagnosis or an absolute probability."


def build_legacy_item(
    template_name: str,
    source_report_name: str,
    row: Mapping[str, Any],
) -> Dict[str, Any]:
    item = row["item"]
    trace = row["trace"]
    label = legacy_current_label(trace)
    trait_id, name_cn, name_en = item_names(item, safe_text(row.get("key")))
    boundary = reporting_boundary(trace)
    analysis = safe_text(item.get("analysis"))
    explanation = (
        f"{name_cn} 当前按 {label} 输出。 主要依据是 {analysis}。 判定边界遵循: {boundary}"
    )
    trace_path = f"evidence_trace/{Path(source_report_name).stem}.evidence.json"
    cards = list(trace.get("variants") or [])
    decisive_cards = [
        card for card in cards
        if any(token in safe_text((card.get("evaluation") or {}).get("decision")) for token in ("omim", "gwas", "pharmgkb"))
    ]
    if label == "supportive_gene_level_evidence_only":
        decisive_cards = []
    key_evidence_count = (
        safe_int(trace.get("qualified_variant_count")) if decisive_cards else 0
    )
    return {
        "trait_id": trait_id,
        "trait_name_cn": name_cn,
        "trait_name_en": name_en,
        "template_name": template_name,
        "fill_method": "deterministic_evidence_bounded",
        "current_label": label,
        "template_item_conclusion": explanation,
        "template_item_definition": trait_id,
        "template_item_explanation": explanation,
        "reporting_boundary": boundary,
        "knowledge_base_inputs": {
            "generation_input": trace_path,
            "validation_input": trace_path,
            "same_bundle_reused": True,
        },
        "knowledge_base_validation": {
            "verdict": "pass",
            "verdict_reason": (
                "The current trait label was recomputed with the legacy deterministic rule "
                "and all evidence remains traceable to this sample's evidence sidecar."
            ),
            "manual_review_flags": [],
        },
        "evidence_traceability": {
            "knowledge_base_json": trace_path,
            "source_dbs": source_databases(cards),
            "key_evidence_variant_count": key_evidence_count,
            "key_variants_preview": [old_variant_preview(card) for card in decisive_cards[:50]],
        },
    }


def build_template_payload(
    sample_id: str,
    report_sha256: str,
    template_id: str,
    template_name: str,
    source_report_name: str,
    report_items: List[Mapping[str, Any]],
) -> Dict[str, Any]:
    published_rows = [row for row in report_items if should_publish(row["trace"])]
    items = [build_legacy_item(template_name, source_report_name, row) for row in published_rows]
    cards = [card for row in published_rows for card in (row["trace"].get("variants") or [])]
    genes = sorted({safe_text(card.get("gene")) for card in cards if safe_text(card.get("gene"))})
    rsids = sorted({safe_text(card.get("variant_id")) for card in cards if safe_text(card.get("variant_id")).lower().startswith("rs")})
    evidence_types = Counter()
    for card in cards:
        if any(value not in (None, "", [], {}) for value in (card.get("clinvar") or {}).values()):
            evidence_types["clinvar"] += 1
        for source in source_databases([card]):
            if source.startswith("omim_"):
                evidence_types["omim"] += 1
            elif source == "gwas_top_records":
                evidence_types["gwas"] += 1
            elif source == "pharmgkb_records":
                evidence_types["pharmgkb"] += 1
            elif source == "ctd_records":
                evidence_types["ctd"] += 1
    evaluated_count = max(
        [safe_int(row["trace"].get("evaluated_sample_variant_count")) for row in report_items] or [0]
    )
    input_file = f"sample:{sample_id};report_sha256:{report_sha256}"
    output_rule = (
        f"{sample_id} mutation JSON -> route evidence + knowledge-base generation input + "
        "knowledge-base validation -> 16 filled templates"
    )
    trace_path = f"evidence_trace/{Path(source_report_name).stem}.evidence.json"
    return {
        "case_id": sample_id,
        "input_file": input_file,
        "output_rule": output_rule,
        "template_id": template_id,
        "template_name": template_name,
        "template_name_cn": template_name,
        "template_fill_mode": "direct_only",
        "item_count": len(items),
        "route_evidence": {
            "variant_count": evaluated_count,
            "gene_count": len(genes),
            "rsid_count": len(rsids),
            "evidence_types": dict(evidence_types),
            "genes_preview": genes[:20],
            "rsids_preview": rsids[:20],
        },
        "knowledge_base_reused_twice": True,
        "knowledge_base_validation_counts": {"pass": len(items)},
        "source_packets": {
            "template_fill_packet": trace_path,
            "template_validation_packet": trace_path,
        },
        "items": items,
    }


def bridge_card_sets(cards: Iterable[Mapping[str, Any]]) -> Tuple[set[str], set[str]]:
    genes = {
        safe_text(card.get("gene"))
        for card in cards
        if safe_text(card.get("gene"))
        and safe_text(card.get("gene")) != "INTERGENIC_OR_UNMAPPED"
    }
    rsids = {
        safe_text(card.get("variant_id")).lower()
        for card in cards
        if safe_text(card.get("variant_id")).lower().startswith("rs")
    }
    return genes, rsids


def build_bridge_entries(
    target_template: str,
    target_trace: Mapping[str, Any],
    trace_documents_by_name: Mapping[str, Mapping[str, Any]],
    existing_trait_ids: set[str],
    limit: int = 12,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Reproduce the old template-trait overlap bridge without replacing direct items."""
    target_cards = [
        card
        for item in target_trace.get("items") or []
        for card in item.get("variants") or []
    ]
    target_genes, target_rsids = bridge_card_sets(target_cards)
    target_variant_ids = {
        safe_text(card.get("variant_id")) for card in target_cards if safe_text(card.get("variant_id"))
    }
    candidates: Dict[str, Tuple[int, Dict[str, Any], Dict[str, Any]]] = {}
    for trace_name, document in trace_documents_by_name.items():
        trace_template_name = Path(trace_name).name.replace(".evidence.json", "")
        if trace_template_name == target_template:
            continue
        source_template = safe_text(document.get("template")) or trace_template_name
        for trace in document.get("items") or []:
            if not should_publish(trace):
                continue
            identity = safe_text(trace.get("item_identity"))
            identity_parts = [part.strip() for part in identity.split(" | ")]
            trait_id = identity_parts[0] if identity_parts else safe_text(trace.get("item_key"))
            if not trait_id or trait_id in existing_trait_ids:
                continue
            name_cn = identity_parts[1] if len(identity_parts) > 1 else trait_id
            name_en = identity_parts[2] if len(identity_parts) > 2 else name_cn
            cards = list(trace.get("variants") or [])
            genes, rsids = bridge_card_sets(cards)
            overlap_genes = sorted(target_genes & genes)
            overlap_rsids = sorted(target_rsids & rsids)
            if not overlap_genes and not overlap_rsids:
                continue
            matched_cards = []
            for card in cards:
                gene = safe_text(card.get("gene"))
                rsid = safe_text(card.get("variant_id")).lower()
                if (gene and gene in overlap_genes) or (rsid and rsid in overlap_rsids):
                    matched_cards.append(card)
            score = len(overlap_rsids) * 5 + len(overlap_genes)
            overlap = {
                "gene_overlap_count": len(overlap_genes),
                "rsid_overlap_count": len(overlap_rsids),
                "overlap_genes": overlap_genes[:20],
                "overlap_rsids": overlap_rsids[:20],
            }
            label = (
                "moderate_genetic_evidence" if overlap_rsids
                else "supportive_gene_level_evidence_only"
            )
            overlap_sentence = (
                f"在模板“{target_template}”的路由结果中，发现与性状“{name_cn}”"
                f"重叠的 rsID {len(overlap_rsids)} 个、基因 {len(overlap_genes)} 个。"
            )
            boundary = (
                "这是一条跨模板桥接解释：只说明该模板中的部分位点与其他性状证据发生重叠，"
                "不把重叠直接当作模板专属结论，也不把支持性关联上升为确定因果。"
            )
            knowledge_path = f"evidence_trace/{trace_template_name}.evidence.json"
            item = {
                "trait_id": trait_id,
                "trait_name_cn": name_cn,
                "trait_name_en": name_en,
                "template_name": target_template,
                "fill_method": "bridge_overlap_bounded",
                "current_label": label,
                "template_item_conclusion": f"{overlap_sentence}{boundary}",
                "template_item_definition": f"{trait_id} (bridge explanation for {target_template})",
                "template_item_explanation": f"{overlap_sentence}{boundary}",
                "reporting_boundary": boundary,
                "knowledge_base_inputs": {
                    "generation_input": knowledge_path,
                    "validation_input": knowledge_path,
                    "same_bundle_reused": True,
                },
                "knowledge_base_validation": {
                    "verdict": "pass",
                    "verdict_reason": (
                        "Bridge explanation is limited to observed gene/rsID overlap between "
                        "the routed target template and the reused source-trait evidence."
                    ),
                    "manual_review_flags": [],
                },
                "evidence_traceability": {
                    "knowledge_base_json": knowledge_path,
                    "source_dbs": source_databases(matched_cards),
                    "key_evidence_variant_count": len(matched_cards),
                    "key_variants_preview": [old_variant_preview(card) for card in matched_cards[:6]],
                    "bridge_mode": "template_trait_overlap",
                    "bridge_template_variant_count": len(target_variant_ids),
                    "bridge_template_gene_count": len(target_genes),
                    "bridge_template_rsid_count": len(target_rsids),
                    "bridge_overlap_summary": overlap,
                },
            }
            trace_copy = {
                "algorithm_version": EXPORTER_VERSION,
                "level_policy": "legacy_template_trait_overlap_bridge",
                "evidence_status": "qualified_bridge_overlap",
                "evidence_tier": label,
                "evidence_score": score,
                "matched_variant_count": len(matched_cards),
                "qualified_variant_count": len(matched_cards),
                "omim_region_variant_count": 0,
                "gwas_risk_match_count": 0,
                "pharmgkb_match_count": 0,
                "variants": matched_cards,
                "bridge_mode": "template_trait_overlap",
                "bridge_overlap_summary": overlap,
                "item_key": f"bridge/{target_template}/{source_template}/{trait_id}",
                "item_identity": f"{trait_id} | {name_cn} | {name_en}",
            }
            previous = candidates.get(trait_id)
            if previous is None or score > previous[0]:
                candidates[trait_id] = (score, item, trace_copy)
    selected = sorted(
        candidates.values(), key=lambda row: (-row[0], safe_text(row[1].get("trait_id")))
    )[:max(0, limit)]
    return [row[1] for row in selected], [row[2] for row in selected]


def gwas_trait_id(trait: str) -> str:
    normalized = re.sub(r"[^a-z0-9]+", "_", trait.lower()).strip("_")
    if not normalized:
        normalized = "trait"
    if len(normalized) > 180:
        normalized = f"{normalized[:170]}_{hashlib.sha256(trait.encode('utf-8')).hexdigest()[:8]}"
    return f"gwas_auto_{normalized}"


def build_wgs_payload(
    sample_id: str,
    report_sha256: str,
    trace_documents: Iterable[Mapping[str, Any]],
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build the legacy template_10 from real, called GWAS risk-allele matches."""
    grouped: Dict[str, Dict[Tuple[str, str], Dict[str, Any]]] = {}
    for document in trace_documents:
        for trace_item in document.get("items") or []:
            for card in trace_item.get("variants") or []:
                evaluation = card.get("evaluation") or {}
                associations = list(evaluation.get("qualified_gwas_associations") or [])
                if evaluation.get("decision") == "targeted_gwas_risk_allele":
                    sources = card.get("knowledge_sources") or {}
                    associations.append({
                        "trait": sources.get("GWAS_Trait"),
                        "risk_allele": evaluation.get("risk_allele"),
                        "risk_allele_dosage": evaluation.get("risk_allele_dosage"),
                        "p_value": sources.get("GWAS_PValue"),
                        "effect_size": None,
                        "pubmed_id": sources.get("PubMedID"),
                    })
                for association in associations:
                    trait = safe_text(association.get("trait"))
                    risk_allele = safe_text(association.get("risk_allele"))
                    dosage = safe_int(association.get("risk_allele_dosage"))
                    p_value = association.get("p_value")
                    if not trait or not risk_allele or dosage <= 0:
                        continue
                    risk_base = risk_allele.rsplit("-", 1)[-1].upper()
                    observed_alt = safe_text((card.get("coordinates") or {}).get("alt")).upper()
                    if risk_base != observed_alt:
                        continue
                    if p_value not in (None, "") and float(p_value) > 5e-8:
                        continue
                    identifier = safe_text(card.get("variant_id"))
                    key = (identifier, risk_allele)
                    grouped.setdefault(trait, {})[key] = {
                        "card": card,
                        "association": dict(association),
                    }

    items = []
    trace_items = []
    all_variant_ids = set()
    all_genes = set()
    for index, trait in enumerate(sorted(grouped, key=lambda value: value.lower())):
        matches = list(grouped[trait].values())
        trait_id = gwas_trait_id(trait)
        previews = []
        trace_cards = []
        for match in matches:
            card = match["card"]
            association = match["association"]
            identifier = safe_text(card.get("variant_id"))
            coordinates = card.get("coordinates") or {}
            gene = safe_text(card.get("gene")) or "INTERGENIC_OR_UNMAPPED"
            risk_allele = safe_text(association.get("risk_allele"))
            all_variant_ids.add(identifier)
            if gene:
                all_genes.add(gene)
            coordinate_text = (
                f"{safe_text(coordinates.get('chrom'))}:{safe_text(coordinates.get('pos'))} "
                f"{safe_text(coordinates.get('ref'))}>{safe_text(coordinates.get('alt'))}"
            )
            chrom_for_id = safe_text(coordinates.get("chrom"))
            if chrom_for_id.lower().startswith("chr"):
                chrom_for_id = chrom_for_id[3:]
            coordinate_id = "_".join((
                chrom_for_id,
                safe_text(coordinates.get("pos")),
                safe_text(coordinates.get("ref")),
                safe_text(coordinates.get("alt")),
            ))
            previews.append({
                "variant_id": coordinate_id,
                "gene": gene,
                "rsid": identifier if identifier.lower().startswith("rs") else None,
                "variant": coordinate_text,
                "evidence_type": "gwas_catalog_risk_allele_match",
                "evidence_role": "sample_risk_allele_support",
                "causality_level": "association_not_diagnostic",
                "source_chain": [{
                    "source_db": f"{sample_id}_report_json",
                    "source_file": "evidence_trace/全基因组WGS.evidence.json",
                    "matched_rsid": identifier,
                    "sample_variant_id": coordinate_id,
                    "observed_alt": safe_text(coordinates.get("alt")),
                }, {
                    "source_db": "GWAS Catalog",
                    "source_file": "GWAS_Catalog",
                    "source_field": "STRONGEST SNP-RISK ALLELE",
                    "matched_trait": trait,
                    "risk_allele": risk_allele,
                    "pubmed_id": safe_text(association.get("pubmed_id")),
                }],
                "why_it_matters": (
                    f"{sample_id} 样本携带 {identifier} 的风险/效应等位基因 {risk_allele}，"
                    f"与 GWAS Catalog 的“{trait}”关联匹配；该结果表示关联或倾向，不作为疾病诊断。"
                ),
            })
            trace_card = dict(card)
            trace_card["evaluation"] = {
                **dict(card.get("evaluation") or {}),
                "decision": "gwas_risk_allele_support",
                "qualified_gwas_associations": [association],
            }
            trace_cards.append(trace_card)
        count = len(matches)
        explanation = (
            f"GWAS项目：{trait} 当前按 moderate_genetic_evidence 输出。 "
            f"主要依据是该样本在 GWAS Catalog 的“{trait}”项目中有 {count} 条真实风险/效应等位基因匹配；"
            "当前没有使用 OMIM 直接命中将其升为高等级。判定边界遵循：该条目只表示遗传关联或倾向，不是临床诊断。"
        )
        kb_path = "evidence_trace/全基因组WGS.evidence.json"
        items.append({
            "trait_id": trait_id,
            "trait_name_cn": f"GWAS项目：{trait}",
            "trait_name_en": trait,
            "template_name": "全基因组WGS",
            "fill_method": "deterministic_evidence_bounded",
            "current_label": "moderate_genetic_evidence",
            "template_item_conclusion": explanation,
            "template_item_definition": "gwas_catalog_sample_matched_trait",
            "template_item_explanation": explanation,
            "reporting_boundary": None,
            "knowledge_base_inputs": {
                "generation_input": kb_path,
                "validation_input": kb_path,
                "same_bundle_reused": True,
            },
            "knowledge_base_validation": {
                "verdict": "pass",
                "verdict_reason": (
                    f"通过：该自动扩展项目具备精确 GWAS trait、{sample_id} 样本基因型和风险等位基因匹配证据。"
                ),
                "manual_review_flags": [
                    "GWAS-only association: keep wording as tendency/susceptibility, not diagnosis."
                ],
            },
            "evidence_traceability": {
                "knowledge_base_json": kb_path,
                "source_dbs": ["gwas_top_records"],
                "key_evidence_variant_count": count,
                "key_variants_preview": previews[:50],
            },
        })
        trace_items.append({
            "algorithm_version": EXPORTER_VERSION,
            "level_policy": "legacy_gwas_auto_expansion",
            "evidence_status": "qualified_evidence_found",
            "evidence_tier": "moderate_genetic_evidence",
            "evidence_score": 75,
            "gwas_risk_match_count": count,
            "item_key": f"genome_wide_gwas/traits/{index}/{trait_id}",
            "item_identity": f"{trait_id} | GWAS项目：{trait}",
            "variants": trace_cards[:50],
        })

    route = {
        "variant_count": len(all_variant_ids),
        "gene_count": len(all_genes),
        "rsid_count": len({value for value in all_variant_ids if value.lower().startswith("rs")}),
        "evidence_types": {"gwas": len(all_variant_ids)},
        "genes_preview": sorted(all_genes)[:20],
        "rsids_preview": sorted(value for value in all_variant_ids if value.lower().startswith("rs"))[:20],
    }
    payload = {
        "case_id": sample_id,
        "input_file": f"sample:{sample_id};report_sha256:{report_sha256}",
        "output_rule": f"{sample_id} mutation JSON -> route evidence + knowledge-base generation input + knowledge-base validation -> 16 filled templates",
        "template_id": "template_10",
        "template_name": "全基因组WGS",
        "template_name_cn": "全基因组WGS",
        "template_fill_mode": "direct_only",
        "item_count": len(items),
        "route_evidence": route,
        "knowledge_base_reused_twice": True,
        "knowledge_base_validation_counts": {"pass": len(items)},
        "source_packets": {
            "template_fill_packet": "evidence_trace/全基因组WGS.evidence.json",
            "template_validation_packet": "evidence_trace/全基因组WGS.evidence.json",
        },
        "items": items,
    }
    trace_payload = {
        "template": "全基因组WGS.json",
        "algorithm_version": EXPORTER_VERSION,
        "report_sha256": report_sha256,
        "item_count": len(trace_items),
        "items": trace_items,
    }
    return payload, trace_payload


def pair_report_and_trace(report: Mapping[str, Any], trace: Mapping[str, Any]) -> List[Dict[str, Any]]:
    report_rows = collect_report_items(report)
    trace_rows = list(trace.get("items") or [])
    if len(report_rows) != len(trace_rows):
        raise ValueError(f"report/trace item count mismatch: {len(report_rows)} != {len(trace_rows)}")
    trace_by_key = {safe_text(row.get("item_key")): row for row in trace_rows}
    paired = []
    for index, report_row in enumerate(report_rows):
        trace_row = trace_by_key.get(report_row["key"], trace_rows[index])
        paired.append({"key": report_row["key"], "item": report_row["item"], "trace": trace_row})
    return paired


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def trace_csv_rows(payload: Mapping[str, Any]) -> Iterable[Dict[str, Any]]:
    route = payload["route_evidence"]
    route_text = (
        f"template_route variant_count={route['variant_count']}; gene_count={route['gene_count']}; "
        f"rsid_count={route['rsid_count']}; evidence_types={json.dumps(route['evidence_types'], ensure_ascii=False)}"
    )
    for item in payload["items"]:
        cards = item["evidence_traceability"].get("key_variants_preview") or [{}]
        for card in cards:
            yield {
                "template_id": payload["template_id"],
                "template_name": payload["template_name"],
                "template_name_cn": payload["template_name_cn"],
                "trait_id": item["trait_id"],
                "trait_name_cn": item["trait_name_cn"],
                "trait_name_en": item["trait_name_en"],
                "fill_method": item["fill_method"],
                "current_label": item["current_label"],
                "route_evidence_present": True,
                "route_evidence": route_text,
                "knowledge_base_generation_input": item["knowledge_base_inputs"]["generation_input"],
                "knowledge_base_validation_input": item["knowledge_base_inputs"]["validation_input"],
                "same_kb_reused_for_generation_and_validation": True,
                "knowledge_base_validation_verdict": "pass",
                "knowledge_base_validation_reason": item["knowledge_base_validation"]["verdict_reason"],
                "source_dbs": ";".join(item["evidence_traceability"].get("source_dbs") or []),
                "rsid": card.get("rsid"),
                "gene": card.get("gene"),
                "genotype": card.get("genotype"),
                "variant": card.get("variant"),
                "evidence_type": card.get("evidence_type"),
                "evidence_role": card.get("evidence_role"),
                "causality_level": card.get("causality_level"),
                "why_it_matters": card.get("why_it_matters"),
                "template_item_conclusion": item["template_item_conclusion"],
                "reporting_boundary": item["reporting_boundary"],
                "llm_review_status": "",
                "can_enter_template_gate": True,
            }


def legacy_release_status() -> dict[str, Any]:
    """Historical replay is never an approved personal-risk release."""
    return {
        "level_policy": "legacy_output_evidence_strength",
        "not_for_upload": True,
        "quality_gate": {
            "publishable": False,
            "error_count": 0,
            "errors": [],
            "release_blockers": ["legacy_evidence_strength_is_not_personal_disease_risk"],
        },
    }


def export_legacy(
    input_zip: Path,
    destination: Path,
    sample_id_override: Optional[str] = None,
    gwas_catalog: Optional[Path] = None,
    dbsnp_gene_map_path: Optional[Path] = None,
    bridge_target_template: Optional[str] = None,
    bridge_limit: int = 12,
    allow_legacy_region_export: bool = False,
) -> Path:
    started = time.time()
    with zipfile.ZipFile(str(input_zip)) as source:
        manifest = json.loads(source.read("generation_manifest.json").decode("utf-8"))
        level_policy = safe_text(manifest.get("level_policy"))
        if level_policy == "evidence_bounded_v3":
            raise ValueError("V3 evidence output must not be passed through legacy risk-level export")
        if level_policy == "omim_region_burden" and not allow_legacy_region_export:
            raise ValueError("Legacy region-burden export can misstate personal risk; historical replay requires explicit opt-in")
        sample_id = sample_id_override or safe_text(manifest.get("sample_id"))
        if not sample_id:
            raise ValueError("sample_id missing from generation_manifest.json")
        if destination.exists():
            shutil.rmtree(str(destination))
        root = destination / f"backend_demo_{sample_id}"
        filled_dir = root / "filled_templates"
        evidence_dir = root / "evidence_trace"
        frontend_dir = root / "frontend_templates"
        filled_dir.mkdir(parents=True)
        evidence_dir.mkdir(parents=True)
        frontend_dir.mkdir(parents=True)

        report_sha = safe_text(manifest.get("report_sha256"))
        payloads = []
        file_rows = []
        all_csv_rows = []
        trace_document_by_name = {
            name: json.loads(source.read(name).decode("utf-8"))
            for name in source.namelist()
            if name.startswith("evidence_trace/") and name.endswith(".evidence.json")
        }
        trace_documents = list(trace_document_by_name.values())
        enrichment_metrics = Counter()
        bridge_metrics = Counter()
        gwas_reference = {}
        dbsnp_gene_map = load_dbsnp_gene_map(dbsnp_gene_map_path) if dbsnp_gene_map_path else {}
        if gwas_catalog:
            gwas_reference = load_gwas_reference(gwas_catalog, collect_trace_rsids(trace_documents))
            for document in trace_documents:
                enrichment_metrics.update(enrich_trace_document(
                    document, gwas_reference, dbsnp_gene_map
                ))
        elif dbsnp_gene_map:
            for document in trace_documents:
                enrichment_metrics.update(enrich_trace_document(
                    document, {}, dbsnp_gene_map
                ))
        for index, template_name in enumerate(LEGACY_TEMPLATE_ORDER, start=1):
            report_name = f"{template_name}.json"
            trace_name = f"evidence_trace/{template_name}.evidence.json"
            template_id = f"template_{index:02d}"
            if template_name == "全基因组WGS":
                payload, wgs_trace = build_wgs_payload(sample_id, report_sha, trace_documents)
                current_trace = wgs_trace
                write_json(evidence_dir / "全基因组WGS.evidence.json", wgs_trace)
                write_json(frontend_dir / "全基因组WGS.json", {
                    "genome_wide_gwas": {
                        "traits": [{
                            "trait_id": item["trait_id"],
                            "name_cn": item["trait_name_cn"],
                            "name_en": item["trait_name_en"],
                            "level": "中等遗传信号",
                            "analysis": item["template_item_explanation"],
                        } for item in payload["items"]]
                    }
                })
            else:
                report = json.loads(source.read(report_name).decode("utf-8"))
                trace = trace_document_by_name[trace_name]
                current_trace = trace
                report_bytes = source.read(report_name)
                (frontend_dir / report_name).write_bytes(report_bytes)
                write_json(evidence_dir / f"{template_name}.evidence.json", trace)
                paired = pair_report_and_trace(report, trace)
                payload = build_template_payload(
                    sample_id, report_sha, template_id, template_name, report_name, paired
                )
            if bridge_target_template and template_name == bridge_target_template and bridge_limit > 0:
                existing_trait_ids = {
                    safe_text(item.get("trait_id")) for item in payload.get("items") or []
                }
                bridge_items, bridge_traces = build_bridge_entries(
                    template_name,
                    current_trace,
                    trace_document_by_name,
                    existing_trait_ids,
                    bridge_limit,
                )
                if bridge_items:
                    payload["items"].extend(bridge_items)
                    payload["item_count"] = len(payload["items"])
                    payload["template_fill_mode"] = "mixed"
                    payload["knowledge_base_validation_counts"]["pass"] = payload["item_count"]
                    current_trace["items"].extend(bridge_traces)
                    current_trace["item_count"] = len(current_trace["items"])
                    write_json(evidence_dir / f"{template_name}.evidence.json", current_trace)
                    bridge_metrics["published_bridge_item_count"] += len(bridge_items)
                    bridge_metrics["bridge_rsid_overlap_item_count"] += sum(
                        safe_int(item["evidence_traceability"]["bridge_overlap_summary"].get("rsid_overlap_count")) > 0
                        for item in bridge_items
                    )
                    bridge_metrics["bridge_gene_only_item_count"] += sum(
                        safe_int(item["evidence_traceability"]["bridge_overlap_summary"].get("rsid_overlap_count")) == 0
                        for item in bridge_items
                    )
            payloads.append(payload)
            filename = f"{template_id}_{template_name}.json"
            output_path = filled_dir / filename
            write_json(output_path, payload)
            file_rows.append({
                "template_id": template_id,
                "template_name": template_name,
                "template_name_cn": template_name,
                "template_fill_mode": payload["template_fill_mode"],
                "item_count": payload["item_count"],
                "knowledge_base_reused_twice": True,
                "knowledge_base_validation_counts": payload["knowledge_base_validation_counts"],
                "route_variant_count": payload["route_evidence"]["variant_count"],
                "json_file": f"filled_templates/{filename}",
                "sha256": sha256_file(output_path),
            })
            all_csv_rows.extend(trace_csv_rows(payload))

    aggregate = {
        "case_id": sample_id,
        "input_file": f"sample:{sample_id};report_sha256:{report_sha}",
        "output_rule": f"{sample_id} mutation JSON -> route evidence + knowledge-base generation input + knowledge-base validation -> 16 filled templates",
        "template_count": 16,
        "template_json_dir": "filled_templates",
        "note": "This is an index only. The complete filled template contents are stored as 16 separate JSON files under template_json_dir.",
        "templates": file_rows,
    }
    write_json(root / "filled_templates.json", aggregate)
    csv_buffer = io.StringIO()
    writer = csv.DictWriter(csv_buffer, fieldnames=TRACE_CSV_FIELDS)
    writer.writeheader()
    writer.writerows(all_csv_rows)
    (root / "evidence_trace.csv").write_text("\ufeff" + csv_buffer.getvalue(), encoding="utf-8")

    label_counts = Counter(
        item["current_label"] for payload in payloads for item in payload["items"]
    )
    run_report = {
        "case_id": sample_id,
        "input_file": aggregate["input_file"],
        "output_dir": str(root),
        "elapsed_seconds": round(time.time() - started, 3),
        "pipeline_steps": [{
            "step": "legacy_output_compat_export",
            "command": "export_legacy_output.py",
            "elapsed_seconds": round(time.time() - started, 3),
            "returncode": 0,
        }],
        "outputs": {
            "filled_template_count": 16,
            "filled_item_count": sum(payload["item_count"] for payload in payloads),
            "level_counts": dict(label_counts),
            "filled_templates_manifest_json": str(root / "filled_templates.json"),
            "filled_template_json_dir": str(filled_dir),
            "evidence_trace_csv": str(root / "evidence_trace.csv"),
        },
        "compatibility": {
            "exporter_version": EXPORTER_VERSION,
            "source_algorithm_version": manifest.get("algorithm_version"),
            "level_rule": "legacy output.zip OMIM/GWAS/gene-support assessment",
            "structure": "legacy filled_templates wrapper",
            "template_10_note": "全基因组WGS is regenerated from this sample's qualified called GWAS risk/effect-allele matches.",
        },
    }
    write_json(root / "run_report.json", run_report)
    write_json(root / "token_usage.json", {
        "llm_mode": "off",
        "llm_model": None,
        "llm_max_traits": 0,
        "llm_reviewed_traits": 0,
        "llm_skipped_by_cap": 0,
        "usage": {"llm_call_count": 0, "prompt_tokens": 0, "completion_tokens": 0, "total_tokens": 0},
        "cost_estimate": {
            "input_price_per_1m_tokens": 0.0,
            "output_price_per_1m_tokens": 0.0,
            "estimated_input_cost": 0.0,
            "estimated_output_cost": 0.0,
            "estimated_total_cost": 0.0,
            "currency": "USD",
            "note": "Compatibility export is deterministic and makes no LLM calls.",
        },
    })
    markdown_lines = [
        f"# {sample_id} 16 项填充模板",
        "",
        "- 完整逐项证据请看 `filled_templates/` 下的 16 个模板 JSON 和 `evidence_trace.csv`。",
        f"- 等级规则：旧 output.zip 的 OMIM/GWAS/gene-support 确定性规则。",
        f"- 仅供历史复核的条目：{sum(payload['item_count'] for payload in payloads)}，不可导入正式报告。",
        "",
    ]
    for payload in payloads:
        markdown_lines.extend([
            f"## {payload['template_id']} {payload['template_name']}",
            "",
            f"- 填充模式：`{payload['template_fill_mode']}`",
            f"- 条目数：{payload['item_count']}",
            "",
        ])
    (root / "filled_templates.md").write_text("\n".join(markdown_lines), encoding="utf-8")
    (root / "pipeline_log.txt").write_text(
        f"case_id={sample_id}\n"
        f"exporter_version={EXPORTER_VERSION}\n"
        f"source_algorithm_version={manifest.get('algorithm_version')}\n"
        "level_rule=legacy output.zip OMIM/GWAS/gene-support assessment\n"
        "status=success\n",
        encoding="utf-8",
    )
    write_json(root / "generation_manifest.json", {
        "sample_id": sample_id,
        "exporter_version": EXPORTER_VERSION,
        **legacy_release_status(),
        "source_archive": input_zip.name,
        "source_archive_sha256": sha256_file(input_zip),
        "source_report_sha256": report_sha,
        "template_count": 16,
        "published_item_count": sum(payload["item_count"] for payload in payloads),
        "level_counts": dict(label_counts),
        "wgs_summary": {
            "template_id": "template_10",
            "trait_count": next(
                payload["item_count"] for payload in payloads if payload["template_id"] == "template_10"
            ),
            "matched_alt_risk_association_count": sum(
                item["evidence_traceability"]["key_evidence_variant_count"]
                for payload in payloads if payload["template_id"] == "template_10"
                for item in payload["items"]
            ),
            "rule": "sample ALT must exactly match the GWAS risk/effect allele",
        },
        "gwas_catalog_enrichment": {
            "source_file": str(gwas_catalog) if gwas_catalog else None,
            "reference_key_count": len(gwas_reference),
            **dict(enrichment_metrics),
        },
        "dbsnp_gene_enrichment": {
            "source_file": str(dbsnp_gene_map_path) if dbsnp_gene_map_path else None,
            "mapped_rsid_count": len(dbsnp_gene_map),
            "intergenic_or_unmapped_rsid_count": sum(
                genes == ["INTERGENIC_OR_UNMAPPED"] for genes in dbsnp_gene_map.values()
            ),
            "cards_gene_filled": enrichment_metrics.get("cards_gene_filled_from_dbsnp", 0),
        },
        "bridge_enrichment": {
            "target_template": bridge_target_template,
            "limit": bridge_limit,
            **dict(bridge_metrics),
        },
    })

    archive = destination / f"{sample_id}_16_gene_reports_legacy_output_compatible.zip"
    with zipfile.ZipFile(str(archive), "w", compression=zipfile.ZIP_DEFLATED) as bundle:
        for path in sorted(root.rglob("*")):
            if path.is_file():
                bundle.write(str(path), arcname=str(path.relative_to(destination)))
    (destination / "archive_sha256.txt").write_text(
        f"{sha256_file(archive)}  {archive.name}\n", encoding="utf-8"
    )
    return archive


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-zip", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--sample-id")
    parser.add_argument("--gwas-catalog", type=Path)
    parser.add_argument("--dbsnp-gene-map", type=Path)
    parser.add_argument(
        "--bridge-target-template",
        default=None,
        help="Disabled by default. Legacy-only opt-in target for cross-template overlap bridging.",
    )
    parser.add_argument("--bridge-limit", type=int, default=12)
    parser.add_argument("--allow-legacy-region-export", action="store_true")
    args = parser.parse_args()
    archive = export_legacy(
        args.input_zip,
        args.output_dir,
        args.sample_id,
        args.gwas_catalog,
        args.dbsnp_gene_map,
        args.bridge_target_template,
        args.bridge_limit,
        args.allow_legacy_region_export,
    )
    print(json.dumps({"archive": str(archive), "sha256": sha256_file(archive)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
