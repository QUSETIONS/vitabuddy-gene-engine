#!/usr/bin/env python3
"""Generate 16 detailed JSON reports with deterministic evidence grading.

The LLM may only propose item-to-variant mappings. All levels, evidence cards,
boundaries, and publication checks are generated and validated by code.
"""

from __future__ import annotations

import argparse
import asyncio
import copy
import functools
import hashlib
import json
import os
import re
import sys
import time
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any


ALGORITHM_VERSION = "a100-evidence-json-v2.1.0"
PIPELINE_DIR = Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"
if PIPELINE_DIR.exists():
    sys.path.insert(0, str(PIPELINE_DIR))
else:
    server_pipeline = Path(__file__).resolve().parent / "pipeline/report-to-templates/wgs_phase1_pipeline"
    sys.path.insert(0, str(server_pipeline))

from evidence_level import (  # noqa: E402
    BENIGN,
    CONFLICTING,
    LIKELY_PATHOGENIC,
    PATHOGENIC,
    RISK_FACTOR,
    VUS,
    classify_clinvar_significance,
    clinvar_review_strength,
    parse_alt_dosage,
    parse_inheritance,
    safe_text,
)
from report_grading_v3 import (  # noqa: E402
    ALGORITHM_VERSION as GRADING_ALGORITHM_VERSION,
    RISK_LABELS,
    classify_calibrated_risk,
    grade_report_item,
)
from report_grading_v5 import GradeInputError, grade_disease_risk  # noqa: E402
from risk_model_v4 import RiskInputError, compute_absolute_risk, validate_registry  # noqa: E402

RISK_MODEL_REGISTRY_PATH = PIPELINE_DIR / "config" / "health_risk_model_registry.json"


EVIDENCE_FIELDS = (
    "CHROM", "POS", "REF", "ALT", "ID", "Genotype", "Zygosity", "GeneSymbol",
    "Filter", "CallQuality", "ReadDepth", "PopulationFrequencySource",
    "ClinVar_Disease", "ClinVar_Significance", "ClinVar_ReviewStatus", "AF", "AF_eas",
    "VEP_Consequence", "VEP_Impact", "VEP_HGVSc", "VEP_HGVSp", "VEP_SIFT",
    "VEP_PolyPhen", "OMIM_Phenotypes", "OMIM_MIM_Number", "CTD_DiseaseNames",
    "TUMOUR_TYPES_SOMATIC", "ROLE_IN_CANCER", "GWAS_Traits", "PharmGKB_Drugs",
    "PharmGKB_Phenotypes", "GWAS_Associations", "GWAS_RiskAlleles", "GWAS_PValues",
    "GWAS_EffectSizes",
)
STOP_WORDS = {
    "and", "or", "the", "of", "to", "in", "with", "related", "risk", "disease",
    "disorder", "syndrome", "trait", "level", "tendency", "analysis", "genetic",
    "autosomal", "dominant", "recessive", "x", "linked", "familial", "hereditary",
    "congenital", "type", "spectrum", "condition", "conditions", "associated",
    "susceptibility", "other",
}
TOKEN_SYNONYMS = {
    "deafness": "hearing",
    "deaf": "hearing",
    "hypothyroidism": "thyroid",
    "cardiomyopathy": "cardiac",
    "tb": "tuberculosis",
    "tumor": "cancer",
    "tumour": "cancer",
    "carcinoma": "cancer",
    "neoplasm": "cancer",
    "neoplasms": "cancer",
}
TEXT_ALIASES = {
    "dmd": "duchenne muscular dystrophy",
    "sma": "spinal muscular atrophy",
    "scid": "severe combined immunodeficiency",
    "pkd": "polycystic kidney disease",
    "als": "amyotrophic lateral sclerosis",
    "ocd": "obsessive compulsive disorder",
    "huntingtons": "huntington",
    "mcc2d": "3 methylcrotonyl coa carboxylase deficiency",
    "hpv": "human papillomavirus",
    "hsv": "herpes simplex virus",
    "rsv": "respiratory syncytial virus",
}
EXPOSURE_OR_INTERACTION_TERMS = {
    "noise", "light", "blue", "screen", "exposure", "smoke", "alcohol", "diet",
    "exercise", "training", "pollution", "radiation", "pesticide", "caffeine",
}
TENDENCY_TEMPLATES = {
    "遗传倾向", "遗传特征", "心理特质", "皮肤特性", "营养代谢",
    "运动基因", "饮食偏好", "生活指导",
}
MAPPING_PROMPT = """你是基因证据路由器，不负责写报告和判断等级。
只能把输入中真实存在的 variant_id 映射到语义确实对应的 item_key。
不得补造变异、不得按常识猜测、不得输出风险等级。ClinVar 疾病名与项目不一致时不要映射。
只返回 JSON：{"matches":[{"item_key":"...","variant_ids":["..."],"reason":"简短对应依据"}]}。
没有可靠对应时返回空 matches。"""


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


@functools.lru_cache(maxsize=500_000)
def normalize(value: Any) -> str:
    text = safe_text(value).lower()
    for source, target in TEXT_ALIASES.items():
        text = re.sub(rf"(?<![a-z0-9]){re.escape(source)}(?![a-z0-9])", target, text)
    return re.sub(r"[^a-z0-9]+", "_", text).strip("_")


@functools.lru_cache(maxsize=500_000)
def tokens(value: Any) -> frozenset[str]:
    normalized = {TOKEN_SYNONYMS.get(part, part) for part in normalize(value).split("_")}
    return frozenset(
        part for part in normalized
        if (len(part) >= 3 or any(char.isdigit() for char in part)) and part not in STOP_WORDS
    )


def item_identity(item: dict[str, Any]) -> str:
    return " | ".join(
        safe_text(item.get(key))
        for key in ("trait_id", "index_id", "name_en", "name_cn", "abbreviation")
        if item.get(key)
    )


def identity_alternatives(item: dict[str, Any]) -> list[str]:
    own = item_identity(item)
    contexts = [safe_text(value) for value in item.get("_context_identities", []) if safe_text(value)]
    alternatives = [own, *contexts]
    alternatives.extend(f"{context} | {own}" for context in contexts if own)
    return list(dict.fromkeys(value for value in alternatives if value))


def evidence_identity(variant: dict[str, Any]) -> str:
    return " | ".join(
        safe_text(variant.get(key))
        for key in (
            "ClinVar_Disease", "OMIM_Phenotypes", "CTD_DiseaseNames", "GWAS_Traits",
            "PharmGKB_Drugs", "PharmGKB_Phenotypes",
        )
        if variant.get(key)
    )


def concordance_score(item: dict[str, Any], variant: dict[str, Any]) -> float:
    right = normalize(evidence_identity(variant))
    right_tokens = tokens(right)
    return max(
        (
            concordance_score_cached(item, left, tokens(left), right, right_tokens)
            for left in map(normalize, identity_alternatives(item))
        ),
        default=0.0,
    )


def concordance_score_cached(
    item: dict[str, Any],
    left: str,
    left_tokens: frozenset[str] | set[str],
    right: str,
    right_tokens: frozenset[str] | set[str],
) -> float:
    if not left or not right:
        return 0.0
    trait_id = normalize(item.get("trait_id"))
    if trait_id and re.search(rf"(^|_){re.escape(trait_id)}($|_)", right):
        return 1.0
    overlap = left_tokens & right_tokens
    if "cancer" in left_tokens and "cancer" in right_tokens:
        left_sites = left_tokens - {"cancer"}
        right_sites = right_tokens - {"cancer"}
        if left_sites and right_sites and left_sites.isdisjoint(right_sites):
            return 0.0
    if left_tokens and left_tokens.issubset(right_tokens):
        return 1.0
    token_score = len(overlap) / max(1, len(left_tokens))
    return round(token_score, 3)


def clinvar_condition_concordance(item: dict[str, Any], variant: dict[str, Any]) -> float:
    clinical_only = dict(variant)
    for key in ("OMIM_Phenotypes", "CTD_DiseaseNames", "GWAS_Traits", "PharmGKB_Phenotypes"):
        clinical_only[key] = None
    return concordance_score(item, clinical_only)


def omim_condition_concordance(item: dict[str, Any], variant: dict[str, Any]) -> float:
    omim_only = {"OMIM_Phenotypes": variant.get("OMIM_Phenotypes")}
    return concordance_score(item, omim_only)


def pharmgkb_condition_concordance(item: dict[str, Any], variant: dict[str, Any]) -> float:
    pharm_only = {
        "PharmGKB_Drugs": variant.get("PharmGKB_Drugs"),
        "PharmGKB_Phenotypes": variant.get("PharmGKB_Phenotypes"),
    }
    return concordance_score(item, pharm_only)


def numbered_entity_mismatch(item: dict[str, Any], variant: dict[str, Any]) -> bool:
    item_text = normalize(item_identity(item))
    evidence_text = normalize(evidence_identity(variant))
    item_components = set(re.findall(r"(?:^|_)c(\d+)(?:_|$)", item_text))
    evidence_components = set(re.findall(r"complement_component_(\d+)", evidence_text))
    gene = normalize(variant.get("GeneSymbol"))
    if re.fullmatch(r"c\d+", gene):
        evidence_components.add(gene[1:])
    return bool(item_components and evidence_components and item_components.isdisjoint(evidence_components))


def variant_id(variant: dict[str, Any]) -> str:
    return safe_text(variant.get("ID")) or f"{variant.get('CHROM')}:{variant.get('POS')}:{variant.get('REF')}:{variant.get('ALT')}"


def collect_items(template: dict[str, Any]) -> list[dict[str, Any]]:
    found: list[dict[str, Any]] = []

    def walk(node: Any, path: list[str], inherited_identity: list[str]) -> None:
        if isinstance(node, dict):
            is_item = "level" in node and "analysis" in node and any(
                key in node for key in ("trait_id", "index_id", "name_cn", "name_en")
            )
            if is_item:
                key = "/".join(path + [safe_text(node.get("trait_id") or node.get("index_id") or len(found))])
                match_item = dict(node)
                if inherited_identity:
                    match_item["_context_identities"] = list(inherited_identity)
                found.append({"key": key, "item": node, "match_item": match_item})
            local_identity = list(inherited_identity)
            if not is_item:
                current_identity = " | ".join(
                    safe_text(node.get(identity_key))
                    for identity_key in ("trait_id", "index_id", "name_en", "name_cn", "abbreviation")
                    if node.get(identity_key)
                )
                if current_identity and current_identity not in local_identity:
                    local_identity.append(current_identity)
            for key, value in node.items():
                walk(value, path + [str(key)], local_identity)
        elif isinstance(node, list):
            for index, value in enumerate(node):
                walk(value, path + [str(index)], inherited_identity)

    walk(template, [], [])
    return found


def stable_template_item_id(name_en: str, name_cn: str, context: list[str]) -> str:
    base = re.sub(r"[^a-z0-9]+", "_", safe_text(name_en).lower()).strip("_")
    if not base:
        digest = hashlib.sha256("|".join(context + [safe_text(name_cn)]).encode("utf-8")).hexdigest()[:12]
        base = f"item_{digest}"
    return f"research_{base}"


def normalize_template_definition(template: dict[str, Any]) -> dict[str, Any]:
    """Make source templates safe and reproducible before matching any sample."""
    stats = {"assigned_item_ids": 0, "cleared_prefilled_items": 0}
    seen_ids: set[str] = set()

    def walk(node: Any, context: list[str]) -> None:
        if isinstance(node, dict):
            is_item = "level" in node and "analysis" in node
            current_context = context + [safe_text(node.get("trait_id") or node.get("index_id") or node.get("name_en") or node.get("name_cn"))]
            if is_item:
                if node.get("level") not in (None, "") or node.get("analysis") not in (None, ""):
                    stats["cleared_prefilled_items"] += 1
                node["level"] = ""
                node["analysis"] = ""
                item_id = safe_text(node.get("trait_id") or node.get("index_id"))
                if not item_id:
                    item_id = stable_template_item_id(
                        safe_text(node.get("name_en")), safe_text(node.get("name_cn")), current_context
                    )
                    candidate = item_id
                    duplicate_index = 2
                    while candidate in seen_ids:
                        candidate = f"{item_id}_{duplicate_index}"
                        duplicate_index += 1
                    item_id = candidate
                    node["trait_id"] = item_id
                    stats["assigned_item_ids"] += 1
                if item_id in seen_ids:
                    raise ValueError(f"duplicate item ID inside template: {item_id}")
                seen_ids.add(item_id)
            for value in node.values():
                walk(value, current_context)
        elif isinstance(node, list):
            for value in node:
                walk(value, context)

    walk(template, [])
    stats["item_count"] = len(seen_ids)
    stats["all_items_have_ids"] = True
    return stats


def compact_variant(variant: dict[str, Any]) -> dict[str, Any]:
    row = {key: variant.get(key) for key in EVIDENCE_FIELDS if variant.get(key) not in (None, "", [], {})}
    row["variant_id"] = variant_id(variant)
    return row


def build_evidence_token_index(variants: list[dict[str, Any]]) -> dict[str, set[int]]:
    token_index: dict[str, set[int]] = {}
    for index, variant in enumerate(variants):
        for token in tokens(evidence_identity(variant)):
            token_index.setdefault(token, set()).add(index)
    return token_index


def deterministic_matches(
    items: list[dict[str, Any]],
    variants: list[dict[str, Any]],
    token_index: dict[str, set[int]] | None = None,
    normalized_evidence: list[str] | None = None,
    evidence_tokens: list[set[str]] | None = None,
) -> dict[str, set[str]]:
    token_index = token_index or build_evidence_token_index(variants)
    normalized_evidence = normalized_evidence or [normalize(evidence_identity(row)) for row in variants]
    evidence_tokens = evidence_tokens or [tokens(value) for value in normalized_evidence]
    result: dict[str, set[str]] = {}
    for entry in items:
        candidate_indexes: set[int] = set()
        match_item = entry.get("match_item", entry["item"])
        left_alternatives = [normalize(value) for value in identity_alternatives(match_item)]
        left_token_sets = [tokens(value) for value in left_alternatives]
        for left_tokens in left_token_sets:
            postings = [token_index[token] for token in left_tokens if token in token_index]
            if postings:
                # Concordance requires most item tokens to agree. Starting from the
                # rarest token preserves valid matches while avoiding broad terms
                # such as "metabolism" or "risk" exploding the candidate set.
                candidate_indexes.update(min(postings, key=len))
        for index in candidate_indexes:
            variant = variants[index]
            score = max(
                (
                    concordance_score_cached(
                        match_item, left, left_tokens, normalized_evidence[index], evidence_tokens[index]
                    )
                    for left, left_tokens in zip(left_alternatives, left_token_sets)
                ),
                default=0.0,
            )
            if score >= 0.72:
                result.setdefault(entry["key"], set()).add(variant_id(variant))
    return result


def called_allele_dosage(variant: dict[str, Any], allele: str) -> int:
    allele = safe_text(allele).strip().upper()
    if not allele or allele == "?":
        return 0
    sequence_alleles = [safe_text(variant.get("REF")).upper()] + [
        part.strip().upper() for part in safe_text(variant.get("ALT")).split(",")
    ]
    genotype_indexes = [int(value) for value in re.findall(r"\d+", safe_text(variant.get("Genotype")))]
    return sum(1 for index in genotype_indexes if index < len(sequence_alleles) and sequence_alleles[index] == allele)


def qualified_gwas_associations(item: dict[str, Any], variant: dict[str, Any]) -> list[dict[str, Any]]:
    qualified: list[dict[str, Any]] = []
    for association in variant.get("GWAS_Associations") or []:
        if not isinstance(association, dict):
            continue
        trait = association.get("GWAS_Trait")
        if concordance_score(item, {"GWAS_Traits": [trait]}) < 0.72:
            continue
        try:
            p_value = float(association.get("GWAS_PValue"))
        except (TypeError, ValueError):
            continue
        if p_value > 5e-8:
            continue
        risk_text = safe_text(association.get("GWAS_RiskAllele"))
        risk_allele = risk_text.rsplit("-", 1)[-1].replace("?", "").strip()
        dosage = called_allele_dosage(variant, risk_allele)
        if dosage <= 0:
            continue
        qualified.append({
            "trait": trait,
            "risk_allele": risk_allele,
            "risk_allele_dosage": dosage,
            "p_value": p_value,
            "effect_size": association.get("GWAS_EffectSize"),
        })
    return qualified


def classify_match(item: dict[str, Any], variant: dict[str, Any], mapping_method: str) -> dict[str, Any]:
    significance = classify_clinvar_significance(variant.get("ClinVar_Significance"))
    review = clinvar_review_strength(variant.get("ClinVar_ReviewStatus"))
    dosage = parse_alt_dosage(variant.get("Genotype"))
    inheritance = parse_inheritance(variant.get("ClinVar_Disease"))
    if inheritance == "unknown":
        inheritance = parse_inheritance(variant.get("OMIM_Phenotypes"))
    concordance = concordance_score(item, variant)
    clinical_concordance = clinvar_condition_concordance(item, variant)
    try:
        population_af = float(variant.get("AF_eas") if variant.get("AF_eas") not in (None, "") else variant.get("AF"))
    except (TypeError, ValueError):
        population_af = None
    item_tokens = tokens(item_identity(item))
    evidence_tokens = tokens(evidence_identity(variant))
    gwas_associations = qualified_gwas_associations(item, variant)
    flags: list[str] = []
    decision, tier, score = "non_decisive", "tier_4_insufficient_evidence", 0

    if numbered_entity_mismatch(item, variant):
        flags.append("numbered_gene_or_component_mismatch")
    elif item_tokens & EXPOSURE_OR_INTERACTION_TERMS and not (item_tokens & EXPOSURE_OR_INTERACTION_TERMS & evidence_tokens):
        flags.append("exposure_or_interaction_term_not_supported_by_evidence")
    elif concordance < 0.45:
        flags.append("condition_concordance_too_low")
    elif gwas_associations:
        decision, tier, score = "gwas_risk_allele_support", "tier_3_limited_support", 20
        flags.append("single_locus_gwas_evidence_not_a_prs")
    elif significance in {CONFLICTING, VUS, BENIGN}:
        flags.append(f"clinvar_{significance}_not_actionable")
    elif significance in {PATHOGENIC, LIKELY_PATHOGENIC}:
        if clinical_concordance < 0.72:
            flags.append("clinvar_condition_not_directly_concordant")
        elif population_af is not None and population_af > 0.05:
            flags.append("population_frequency_incompatible_with_rare_pathogenic_call")
        elif dosage is None:
            flags.append("genotype_missing")
        elif dosage == 0:
            flags.append("alternate_allele_not_called")
        elif inheritance == "autosomal_recessive" and dosage == 1:
            decision, tier, score = "carrier_evidence", "tier_3_limited_support", 40
            flags.append("single_recessive_allele_carrier_only")
        elif mapping_method == "llm_semantic" and concordance < 0.72 and review >= 1:
            decision, tier, score = "semantic_candidate", "tier_3_limited_support", 25
            flags.append("semantic_mapping_requires_manual_review")
        elif inheritance in {"autosomal_dominant", "autosomal_recessive"} and review >= 2:
            decision, tier, score = "clinical_priority_evidence", "tier_1_clinical_priority", 90
        elif review >= 1:
            decision, tier, score = "review_candidate", "tier_2_review_required", 55
            flags.append("inheritance_or_review_context_incomplete")
        else:
            flags.append("clinvar_review_strength_insufficient")
    elif significance == RISK_FACTOR and clinical_concordance >= 0.72 and dosage and review >= 1:
        decision, tier, score = "susceptibility_candidate", "tier_2_review_required", 50
    elif variant.get("PharmGKB_Drugs") or variant.get("PharmGKB_Phenotypes"):
        decision, tier, score = "pharmacogenomic_context_only", "tier_3_limited_support", 15
        flags.append("pharmgkb_requires_guideline_level_review")

    return {
        "decision": decision,
        "evidence_tier": tier,
        "evidence_score": score,
        "condition_concordance_score": concordance,
        "clinvar_condition_concordance_score": clinical_concordance,
        "pharmgkb_condition_concordance_score": pharmgkb_condition_concordance(item, variant),
        "population_af_used": population_af,
        "mapping_method": mapping_method,
        "significance_class": significance,
        "clinvar_review_strength": review,
        "inheritance": inheritance,
        "alt_dosage": dosage,
        "qualified_gwas_associations": gwas_associations[:10],
        "quality_flags": flags,
    }


def classify_region_burden_match(item: dict[str, Any], variant: dict[str, Any], mapping_method: str) -> dict[str, Any]:
    dosage = parse_alt_dosage(variant.get("Genotype"))
    # Parent context may route a variant into a nested item, but it must not
    # qualify or raise that child. Qualification always uses the leaf identity.
    direct_item = {key: value for key, value in item.items() if key != "_context_identities"}
    omim_concordance = omim_condition_concordance(direct_item, variant)
    pharmgkb_concordance = pharmgkb_condition_concordance(direct_item, variant)
    gwas_associations = qualified_gwas_associations(direct_item, variant)
    region_match = bool(dosage and omim_concordance >= 0.72)
    if region_match:
        decision, tier, score = "omim_region_variant", "region_candidate", 30
    elif dosage and pharmgkb_concordance >= 0.72:
        decision, tier, score = "pharmgkb_drug_support", "region_pharmgkb_candidate", 25
    elif gwas_associations:
        decision, tier, score = "gwas_risk_allele_support", "region_gwas_candidate", 20
    else:
        decision, tier, score = "gene_or_annotation_support", "region_support_candidate", 10
    return {
        "decision": decision,
        "evidence_tier": tier,
        "evidence_score": score,
        "condition_concordance_score": concordance_score(direct_item, variant),
        "clinvar_condition_concordance_score": clinvar_condition_concordance(direct_item, variant),
        "omim_condition_concordance_score": omim_concordance,
        "pharmgkb_condition_concordance_score": pharmgkb_concordance,
        "population_af_used": variant.get("AF_eas") if variant.get("AF_eas") not in (None, "") else variant.get("AF"),
        "mapping_method": mapping_method,
        "significance_class": classify_clinvar_significance(variant.get("ClinVar_Significance")),
        "clinvar_review_strength": clinvar_review_strength(variant.get("ClinVar_ReviewStatus")),
        "inheritance": parse_inheritance(variant.get("OMIM_Phenotypes")),
        "alt_dosage": dosage,
        "qualified_gwas_associations": gwas_associations[:10],
        "quality_flags": [] if region_match else ["not_a_direct_omim_region_match"],
    }


def evidence_card(variant: dict[str, Any], evaluation: dict[str, Any]) -> dict[str, Any]:
    return {
        "variant_id": variant_id(variant),
        "coordinates": {key.lower(): variant.get(key) for key in ("CHROM", "POS", "REF", "ALT")},
        "gene": variant.get("GeneSymbol"),
        "genotype": variant.get("Genotype"),
        "zygosity": variant.get("Zygosity"),
        "call_quality": {
            "vcf_filter": variant.get("Filter"),
            "variant_quality": variant.get("CallQuality"),
            "read_depth": variant.get("ReadDepth"),
        },
        "clinvar": {
            "disease": variant.get("ClinVar_Disease"),
            "significance": variant.get("ClinVar_Significance"),
            "review_status": variant.get("ClinVar_ReviewStatus"),
        },
        "population_frequency": {
            "global_af": variant.get("AF"),
            "east_asian_af": variant.get("AF_eas"),
            "source": variant.get("PopulationFrequencySource"),
        },
        "functional_annotation": {
            "consequence": variant.get("VEP_Consequence"), "impact": variant.get("VEP_Impact"),
            "hgvsc": variant.get("VEP_HGVSc"), "hgvsp": variant.get("VEP_HGVSp"),
            "sift": variant.get("VEP_SIFT"), "polyphen": variant.get("VEP_PolyPhen"),
        },
        "knowledge_sources": {
            key: variant.get(key) for key in (
                "OMIM_Phenotypes", "OMIM_MIM_Number", "CTD_DiseaseNames", "GWAS_Traits",
                "GWAS_Associations", "PharmGKB_Drugs", "PharmGKB_Phenotypes", "ROLE_IN_CANCER", "TUMOUR_TYPES_SOMATIC",
            ) if variant.get(key) not in (None, "", [], {})
        },
        "evaluation": evaluation,
    }


def apply_item_result(item: dict[str, Any], cards: list[dict[str, Any]], evaluated_count: int) -> dict[str, Any]:
    cards.sort(key=lambda row: row["evaluation"]["evidence_score"], reverse=True)
    decisive = [row for row in cards if row["evaluation"]["evidence_score"] > 0]
    best = decisive[0] if decisive else None
    trace = {
        "algorithm_version": ALGORITHM_VERSION,
        "evidence_status": "qualified_evidence_found" if best else "no_qualified_evidence",
        "evidence_tier": best["evaluation"]["evidence_tier"] if best else "tier_4_insufficient_evidence",
        "evidence_score": best["evaluation"]["evidence_score"] if best else 0,
        "evaluated_sample_variant_count": evaluated_count,
        "matched_variant_count": len(cards),
        "qualified_variant_count": len(decisive),
        "variants": cards[:10],
        "decision_rule": "Level is deterministic; LLM can route IDs but cannot set or raise a level.",
        "scientific_limits": [
            "报告等级表示证据强度，不等于疾病概率或临床诊断。",
            "VUS、冲突分类和良性分类不升级等级。",
            "隐性遗传病单个杂合位点仅作为携带者证据。",
            "无祖源校准 PRS 时，GWAS 位点不形成个体风险等级。",
            "未检出或证据不足不等于低风险。",
        ],
    }
    if not best:
        item["level"] = ""
        item["analysis"] = ""
        trace["reason"] = "未找到与本项目条件一致且达到最低质量要求的真实变异证据。"
        return trace
    labels = {
        "tier_1_clinical_priority": "临床优先证据（需确认）",
        "tier_2_review_required": "候选证据（需复核）",
        "tier_3_limited_support": "有限支持证据",
    }
    item["level"] = labels[best["evaluation"]["evidence_tier"]]
    variant = best
    coord = variant["coordinates"]
    evaluation = best["evaluation"]
    if evaluation["decision"] == "gwas_risk_allele_support":
        association = evaluation["qualified_gwas_associations"][0]
        effect = association.get("effect_size")
        item["analysis"] = (
            f"样本检出 {variant.get('variant_id')}（{coord.get('chrom')}:{coord.get('pos')}，"
            f"基因型 {variant.get('genotype') or '缺失'}），携带 GWAS 风险/效应等位基因 "
            f"{association.get('risk_allele')} 共 {association.get('risk_allele_dosage')} 个。"
            f"GWAS Catalog 对应表型为 {association.get('trait')}，P={association.get('p_value'):.3g}"
            f"，效应值={effect if effect not in (None, '') else '未提供'}。"
            "本项仅表示达到全基因组显著性的单个位点倾向证据；未构建并校准 PRS，"
            "因此不能换算成个人疾病概率，也不能作为诊断。"
        )
    elif evaluation["decision"] == "pharmacogenomic_context_only":
        drugs = variant.get("knowledge_sources", {}).get("PharmGKB_Drugs") or []
        phenotypes = variant.get("knowledge_sources", {}).get("PharmGKB_Phenotypes") or []
        drugs = drugs if isinstance(drugs, list) else [drugs]
        phenotypes = phenotypes if isinstance(phenotypes, list) else [phenotypes]
        item["analysis"] = (
            f"样本检出 {variant.get('variant_id')}（基因型 {variant.get('genotype') or '缺失'}）。"
            f"PharmGKB 关联药物：{', '.join(map(str, drugs)) or '未提供'}；"
            f"关联表型：{', '.join(map(str, phenotypes)) or '未提供'}。"
            "当前仅作为药物基因组背景证据，处方调整前必须核对 CPIC/DPWG 指南、"
            "具体等位基因功能及临床情况。"
        )
    else:
        item["analysis"] = (
            f"检出 {variant.get('variant_id')}（{coord.get('chrom')}:{coord.get('pos')} "
            f"{coord.get('ref')}>{coord.get('alt')}，基因 {variant.get('gene') or '未注释'}，"
            f"基因型 {variant.get('genotype') or '缺失'}，合子状态 {variant.get('zygosity') or '缺失'}）。"
            f"ClinVar：{variant['clinvar'].get('significance') or '无'}；审核状态："
            f"{variant['clinvar'].get('review_status') or '无'}；对应疾病：{variant['clinvar'].get('disease') or '无'}。"
            f"本项判定为“{item['level']}”，原因是 {evaluation['decision']}；"
            "该结论需结合临床表型、遗传方式及独立方法确认，不能单独作为诊断。"
        )
    return trace


def apply_region_burden_result(
    item: dict[str, Any],
    cards: list[dict[str, Any]],
    evaluated_count: int,
    axis: str,
    evidence_profile: str = "disease_region",
) -> dict[str, Any]:
    region_cards = [
        card for card in cards
        if card.get("evaluation", {}).get("decision") == "omim_region_variant"
        and (card.get("evaluation", {}).get("alt_dosage") or 0) > 0
    ]
    gwas_cards = [
        card for card in cards
        if card.get("evaluation", {}).get("decision") == "gwas_risk_allele_support"
    ]
    pharmgkb_cards = [
        card for card in cards
        if card.get("evaluation", {}).get("decision") == "pharmgkb_drug_support"
        and (card.get("evaluation", {}).get("alt_dosage") or 0) > 0
    ]
    region_cards.sort(key=lambda card: safe_text(card.get("variant_id")))
    unique_region_cards = list({card["variant_id"]: card for card in region_cards}.values())
    region_count = len(unique_region_cards)
    if evidence_profile == "ancestry":
        tier, rank = "source_unavailable", 0
    elif evidence_profile == "pharmacogenomic" and len(pharmgkb_cards) >= 2:
        tier, rank = "region_high", 4
    elif evidence_profile == "pharmacogenomic" and len(pharmgkb_cards) == 1:
        tier, rank = "region_medium", 3
    elif evidence_profile == "disease_region" and region_count >= 2:
        tier, rank = "region_high", 4
    elif evidence_profile == "disease_region" and (region_count == 1 or gwas_cards):
        tier, rank = "region_medium", 3
    elif evidence_profile == "multisource" and gwas_cards:
        tier, rank = "region_medium", 3
    elif cards:
        tier, rank = "region_low", 2
    else:
        tier, rank = "region_insufficient", 1

    labels = {
        "risk": {
            "region_high": "高风险提示", "region_medium": "中等遗传信号",
            "region_low": "低证据支持", "region_insufficient": "证据不足",
            "source_unavailable": "未计算",
        },
        "tendency": {
            "region_high": "高倾向", "region_medium": "中等倾向",
            "region_low": "轻度倾向", "region_insufficient": "证据不足",
            "source_unavailable": "未计算",
        },
    }
    item["level"] = labels[axis][tier]
    preview = unique_region_cards[:5]
    genes = sorted({safe_text(card.get("gene")) for card in unique_region_cards if card.get("gene")})
    variant_text = "、".join(
        f"{card.get('variant_id')}({card.get('genotype') or '基因型缺失'})" for card in preview
    )
    if tier == "source_unavailable":
        item["analysis"] = "当前流程未加载祖源参考人群、祖源标记位点和混合比例计算结果，因此本项标记为“未计算”，不使用 OMIM 或 GWAS 疾病证据代填。"
    elif evidence_profile == "pharmacogenomic" and tier in {"region_high", "region_medium"}:
        preview_pharm = pharmgkb_cards[:5]
        variant_text = "、".join(
            f"{card.get('variant_id')}({card.get('genotype') or '基因型缺失'})" for card in preview_pharm
        )
        item["analysis"] = (
            f"样本检出 {len(pharmgkb_cards)} 个与本药物直接对应的 PharmGKB 注释变异：{variant_text}，"
            f"因此判定为“{item['level']}”。该结果用于提示药物基因组关注，实际用药仍需结合具体等位基因功能和临床指南。"
        )
    elif tier == "region_high":
        item["analysis"] = (
            f"在与本项目直接对应的 OMIM 疾病相关基因区域中，样本检出 {region_count} 个真实携带的变异，"
            f"涉及基因 {', '.join(genes) or '未注释'}；代表位点：{variant_text}。"
            f"按区域变异负担规则（同一项目相关区域检出不少于2个变异）判定为“{item['level']}”。"
            "该等级表示相关区域变异负担较高，不要求每个位点均被判为致病，也不等同于临床确诊。"
        )
    elif tier == "region_medium":
        if region_count == 1:
            item["analysis"] = (
                f"在与本项目直接对应的 OMIM 疾病相关基因区域中检出1个真实携带变异：{variant_text}。"
                f"按区域变异负担规则判定为“{item['level']}”；当前未达到多个区域变异的高等级阈值。"
            )
        else:
            association = gwas_cards[0]["evaluation"]["qualified_gwas_associations"][0]
            item["analysis"] = (
                f"样本携带与本项目对应的 GWAS 风险/效应等位基因 {association.get('risk_allele')}，"
                f"P={association.get('p_value'):.3g}，因此判定为“{item['level']}”。"
                "当前未检出达到高等级阈值的多个 OMIM 相关区域变异。"
            )
    elif tier == "region_low":
        item["analysis"] = (
            f"发现 {len(cards)} 条基因或知识库背景关联，但没有检出直接对应本项目的 OMIM 相关区域变异，"
            f"因此判定为“{item['level']}”。该结果仅表示弱关联背景。"
        )
    else:
        item["analysis"] = (
            "当前样本中未找到与本项目直接对应的 OMIM 疾病相关区域变异或合格 GWAS 风险等位基因，"
            "因此标记为“证据不足”；这不等同于零风险。"
        )

    return {
        "algorithm_version": ALGORITHM_VERSION,
        "level_policy": "omim_region_burden",
        "evidence_status": "qualified_evidence_found" if rank > 1 else "no_qualified_evidence",
        "evidence_tier": tier,
        "evidence_score": rank * 25,
        "evaluated_sample_variant_count": evaluated_count,
        "matched_variant_count": len(cards),
        "qualified_variant_count": region_count + len(gwas_cards) + len(pharmgkb_cards),
        "omim_region_variant_count": region_count,
        "gwas_risk_match_count": len(gwas_cards),
        "pharmgkb_match_count": len(pharmgkb_cards),
        "variants": (unique_region_cards + pharmgkb_cards + gwas_cards + cards)[:10],
        "decision_rule": "Two or more called variants in a directly concordant OMIM disease-gene region produce the high region-burden level.",
        "scientific_limits": [
            "该等级表示疾病相关基因区域的变异负担，不要求每个位点均为致病变异。",
            "区域负担风险不等同于临床诊断或绝对发病概率。",
        ],
    }


def apply_v3_result(
    item: dict[str, Any], cards: list[dict[str, Any]], evaluated_count: int,
    template_name: str,
    risk_assessment: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Produce a disease-risk tier only from a matched calibrated-model handoff."""
    grading = grade_report_item(
        template_name, observed_record_count=len(cards), evidence_cards=cards,
        condition_id=safe_text(item.get("trait_id")), risk_assessment=risk_assessment,
    )
    item["level"] = grading["display_level"]
    item["analysis"] = f"{grading['reason']} {grading['boundary']}"
    review_cards = []
    for card in cards[:10]:
        review_card = copy.deepcopy(card)
        source_screen = review_card.get("evaluation") or {}
        review_card["evaluation"] = {
            "decision": "database_annotation_only",
            "evidence_tier": "not_clinically_interpreted",
            "evidence_score": 0,
            "interpretation_scope": "review_only_not_clinical",
            "mapping_method": source_screen.get("mapping_method"),
            "condition_concordance_score": source_screen.get("condition_concordance_score"),
            "clinvar_condition_concordance_score": source_screen.get("clinvar_condition_concordance_score"),
            "pharmgkb_condition_concordance_score": source_screen.get("pharmgkb_condition_concordance_score"),
            "quality_flags": source_screen.get("quality_flags") or [],
        }
        review_cards.append(review_card)
    return {
        **grading,
        "level_policy": "evidence_bounded_v3",
        "evidence_tier": grading["finding_status"],
        "evidence_score": 0,
        "evaluated_sample_variant_count": evaluated_count,
        "matched_variant_count": len(cards),
        "qualified_variant_count": 0,
        "variants": review_cards,
        "source_callset_qc_attested": False,
        "decision_rule": "Only a condition-matched, externally validated and calibrated absolute-risk model with a documented threshold policy can create a risk tier; variant counts cannot.",
        "scientific_limits": [grading["boundary"], "缺少有效模型结果不等于低风险；当前输出不作阴性判读。"],
    }


def apply_v5_result(
    item: dict[str, Any], cards: list[dict[str, Any]], evaluated_count: int,
    model: dict[str, Any], prediction: dict[str, Any],
) -> dict[str, Any]:
    """Use V5 only when its complete release and sample-binding contract passes."""
    rejection: str | None = None
    try:
        grading = grade_disease_risk(model, prediction)
    except GradeInputError as exc:
        rejection = str(exc)
        grading = None

    if grading is None:
        # Keep the normal neutral/review-only display, but preserve the exact
        # reason V5 refused to make a personal risk claim in the trace.
        trace = apply_v3_result(item, cards, evaluated_count, "健康风险", None)
        trace.update({
            "grading_algorithm": "report_grading_v5",
            "grading_rejected": rejection,
            "v5_model_id": model.get("model_id"),
        })
        return trace

    labels = {"low": "低风险", "medium": "中风险", "high": "高风险"}
    display_level = labels[grading["grade"]]
    display_analysis = grading["reason"] + "该分级基于疾病专属阈值及不确定范围。"
    trace = apply_v3_result(item, cards, evaluated_count, "健康风险", None)
    item["level"] = display_level
    item["analysis"] = display_analysis
    trace.update({
        "grading_algorithm": "report_grading_v5",
        "display_level": display_level,
        "evidence_tier": grading["grade"],
        "finding_status": "validated_personal_risk",
        "result_type": "common_disease_risk",
        "personal_risk_estimated": True,
        "risk_grade": grading["grade"],
        "risk_assessment": {
            "condition_id": prediction["condition_id"],
            "tier": grading["grade"],
            "absolute_risk": grading["estimate"],
            "risk_ci_lower": grading["interval"][0],
            "risk_ci_upper": grading["interval"][1],
            "model_id": grading["model_id"],
            "model_version": grading["model_version"],
        },
        "v5_model_id": grading["model_id"],
    })
    return trace


def apply_targeted_gwas_panel_result(
    item: dict[str, Any],
    trace: dict[str, Any],
    panel_item: dict[str, Any] | None,
    axis: str,
) -> dict[str, Any]:
    if not panel_item or panel_item.get("status") == "not_callable":
        return trace
    risk_carried = panel_item.get("status") == "risk_allele_carried"
    tier = "region_medium" if risk_carried else "region_low"
    labels = {
        "risk": {"region_medium": "中等遗传信号", "region_low": "低证据支持"},
        "tendency": {"region_medium": "中等倾向", "region_low": "轻度倾向"},
    }
    evidence = [row for row in panel_item.get("evidence", []) if row.get("callable")]
    decisive = [row for row in evidence if row.get("risk_allele_dosage", 0) > 0]
    preview = (decisive or evidence)[:5]
    cards = [
        {
            "variant_id": row.get("variant_id"),
            "coordinates": {
                "chrom": row.get("chrom"), "pos": row.get("pos"),
                "ref": row.get("ref"), "alt": row.get("alt"),
            },
            "genotype": row.get("genotype"),
            "knowledge_sources": {
                "GWAS_Trait": row.get("gwas_trait"),
                "GWAS_RiskAllele": row.get("risk_allele"),
                "GWAS_PValue": row.get("p_value"),
                "PubMedID": row.get("pubmed_id"),
                "ReadDepth": row.get("depth"),
            },
            "evaluation": {
                "decision": "targeted_gwas_risk_allele" if row.get("risk_allele_dosage", 0) > 0 else "targeted_gwas_nonrisk_call",
                "mapping_method": "targeted_bam_genotype",
                "risk_allele": row.get("risk_allele"),
                "risk_allele_dosage": row.get("risk_allele_dosage", 0),
                "alt_dosage": parse_alt_dosage(row.get("genotype")),
                "qualified_gwas_associations": [],
            },
        }
        for row in preview
    ]
    item["level"] = labels[axis][tier]
    if risk_carried:
        examples = "、".join(
            f"{row.get('variant_id')}({row.get('genotype')}，风险/效应等位基因 {row.get('risk_allele')})"
            for row in preview
        )
        item["analysis"] = (
            f"通过 BAM 定点复核，样本在 {panel_item.get('callable_association_count', 0)} 条可判读 GWAS 关联中，"
            f"携带 {panel_item.get('risk_allele_match_count', 0)} 条风险/效应等位基因：{examples}。"
            f"因此判定为“{item['level']}”；该结果属于关联性倾向证据，不等同于诊断。"
        )
    else:
        item["analysis"] = (
            f"通过 BAM 定点复核，{panel_item.get('callable_association_count', 0)} 条项目相关 GWAS 位点达到读取深度要求，"
            "未检出对应风险/效应等位基因，因此按当前候选面板标记为“"
            f"{item['level']}”。该结论仅覆盖已纳入面板的位点。"
        )
    trace.update({
        "evidence_status": "qualified_evidence_found",
        "evidence_tier": tier,
        "evidence_score": 75 if risk_carried else 50,
        "matched_variant_count": panel_item.get("callable_association_count", 0),
        "qualified_variant_count": panel_item.get("risk_allele_match_count", 0),
        "gwas_risk_match_count": panel_item.get("risk_allele_match_count", 0),
        "targeted_reference_call_count": (
            panel_item.get("callable_association_count", 0) - panel_item.get("risk_allele_match_count", 0)
        ),
        "targeted_panel_status": panel_item.get("status"),
        "variants": cards,
        "decision_rule": "GWAS candidate loci absent from the ALT-only report are genotyped directly from the aligned BAM at DP>=8.",
    })
    return trace


async def llm_matches(client: Any, model: str, semaphore: asyncio.Semaphore, items: list[dict[str, Any]], variants: list[dict[str, Any]]) -> tuple[dict[str, set[str]], dict[str, Any]]:
    prompt_items = [
        {
            "item_key": row["key"],
            "identity": item_identity(row.get("match_item", row["item"])),
            "trait_id": row["item"].get("trait_id"),
            "name_cn": row["item"].get("name_cn"),
            "name_en": row["item"].get("name_en"),
        }
        for row in items
    ]
    prompt = json.dumps({"items": prompt_items, "variants": variants}, ensure_ascii=False, separators=(",", ":"))
    started = time.time()
    async with semaphore:
        response = await client.chat.completions.create(
            model=model,
            messages=[{"role": "system", "content": MAPPING_PROMPT}, {"role": "user", "content": prompt}],
            temperature=0,
            timeout=600,
            extra_body={"thinking": {"type": "disabled"}},
        )
    content = (response.choices[0].message.content or "").strip().removeprefix("```json").removeprefix("```").removesuffix("```").strip()
    payload = json.loads(content)
    valid_items = {row["key"] for row in items}
    valid_variants = {row["variant_id"] for row in variants}
    result: dict[str, set[str]] = {}
    for row in payload.get("matches", []):
        key = safe_text(row.get("item_key"))
        if key not in valid_items:
            continue
        ids = {safe_text(value) for value in row.get("variant_ids", [])} & valid_variants
        if ids:
            result.setdefault(key, set()).update(ids)
    usage = getattr(response, "usage", None)
    return result, {
        "wall_seconds": round(time.time() - started, 3),
        "prompt_tokens": getattr(usage, "prompt_tokens", None),
        "completion_tokens": getattr(usage, "completion_tokens", None),
        "total_tokens": getattr(usage, "total_tokens", None),
    }


def contract_snapshot(node: Any, field_name: str = "") -> Any:
    if field_name in {"level", "analysis"}:
        return "__FILLABLE_VALUE__"
    if isinstance(node, dict):
        return {key: contract_snapshot(value, key) for key, value in node.items()}
    if isinstance(node, list):
        return [contract_snapshot(value) for value in node]
    return node


def audit_output(
    template: dict[str, Any],
    report_variant_ids: set[str],
    traces: dict[str, dict[str, Any]],
    expected_contract: Any,
    level_policy: str = "clinical_strict",
) -> list[str]:
    errors: list[str] = []
    if contract_snapshot(template) != expected_contract:
        errors.append("template_contract_changed")
    for entry in collect_items(template):
        item = entry["item"]
        trace = traces.get(entry["key"])
        if not trace:
            errors.append(f"{entry['key']}:missing_evidence_trace")
            continue
        if "低风险" in safe_text(item.get("level")) and level_policy != "evidence_bounded_v3":
            errors.append(f"{entry['key']}:forbidden_low_risk")
        cards = trace.get("variants", [])
        for card in cards:
            mapping_method = card.get("evaluation", {}).get("mapping_method")
            if safe_text(card.get("variant_id")) not in report_variant_ids and mapping_method != "targeted_bam_genotype":
                errors.append(f"{entry['key']}:unknown_variant:{card.get('variant_id')}")
        if item.get("level") and not cards and level_policy != "evidence_bounded_v3":
            if level_policy != "omim_region_burden" or trace.get("evidence_tier") not in {
                "region_insufficient", "source_unavailable",
            }:
                errors.append(f"{entry['key']}:level_without_evidence")
        tier = safe_text(trace.get("evidence_tier"))
        if level_policy == "evidence_bounded_v3":
            if not item.get("level") or not item.get("analysis"):
                errors.append(f"{entry['key']}:v3_requires_complete_display")
            if trace.get("grading_algorithm") == "report_grading_v5":
                if trace.get("grading_rejected"):
                    if trace.get("personal_risk_estimated") is not False or any(
                        term in safe_text(item.get("level"))
                        for term in ("高风险", "中风险", "低风险")
                    ):
                        errors.append(f"{entry['key']}:v5_rejection_must_not_emit_risk_tier")
                else:
                    risk = trace.get("risk_assessment") or {}
                    if (
                        trace.get("personal_risk_estimated") is not True
                        or safe_text(item.get("level")) != RISK_LABELS.get(risk.get("tier"))
                        or trace.get("risk_grade") != risk.get("tier")
                    ):
                        errors.append(f"{entry['key']}:v5_grade_output_mismatch")
                continue
            risk = trace.get("risk_assessment")
            if risk:
                checked = classify_calibrated_risk(risk, condition_id=safe_text(item.get("trait_id")))
                if (
                    safe_text(trace.get("result_type")) != "common_disease_risk"
                    or not checked or checked["tier"] != risk.get("tier")
                    or safe_text(item.get("level")) != RISK_LABELS.get(risk.get("tier"))
                    or trace.get("personal_risk_estimated") is not True
                ):
                    errors.append(f"{entry['key']}:v3_invalid_calibrated_risk_tier")
            elif trace.get("personal_risk_estimated") is not False or any(
                term in safe_text(item.get("level")) for term in ("高风险", "中风险", "低风险")
            ):
                errors.append(f"{entry['key']}:v3_forbids_unvalidated_risk_tier")
            continue
        if level_policy == "omim_region_burden":
            region_count = int(trace.get("omim_region_variant_count") or 0)
            if not item.get("level") or not item.get("analysis"):
                errors.append(f"{entry['key']}:region_policy_requires_complete_display")
            pharm_count = int(trace.get("pharmgkb_match_count") or 0)
            if tier == "region_high" and region_count < 2 and pharm_count < 2:
                errors.append(f"{entry['key']}:region_high_requires_two_variants")
            if (
                tier == "region_medium" and region_count == 0
                and not trace.get("gwas_risk_match_count") and not pharm_count
            ):
                errors.append(f"{entry['key']}:region_medium_requires_one_variant_or_gwas")
            for card in cards:
                if card.get("evaluation", {}).get("decision") == "omim_region_variant" and (
                    card.get("evaluation", {}).get("alt_dosage") or 0
                ) <= 0:
                    errors.append(f"{entry['key']}:region_variant_not_called")
            continue
        if tier in {"tier_1_clinical_priority", "tier_2_review_required"}:
            if not cards:
                continue
            evaluation = cards[0].get("evaluation") or {}
            prefix = f"{entry['key']}:{tier}"
            if (evaluation.get("alt_dosage") or 0) <= 0:
                errors.append(f"{prefix}:alternate_allele_not_called")
            if (evaluation.get("clinvar_condition_concordance_score") or 0) < 0.72:
                errors.append(f"{prefix}:clinvar_condition_not_directly_concordant")
            population_af = evaluation.get("population_af_used")
            if population_af is not None and population_af > 0.05:
                errors.append(f"{prefix}:population_frequency_too_high")
            if evaluation.get("significance_class") not in {PATHOGENIC, LIKELY_PATHOGENIC, RISK_FACTOR}:
                errors.append(f"{prefix}:non_actionable_clinvar_significance")
        if tier == "tier_1_clinical_priority":
            evaluation = cards[0].get("evaluation") or {}
            prefix = f"{entry['key']}:{tier}"
            if evaluation.get("decision") != "clinical_priority_evidence":
                errors.append(f"{prefix}:invalid_decision")
            if (evaluation.get("clinvar_review_strength") or 0) < 2:
                errors.append(f"{prefix}:clinvar_review_strength_insufficient")
            if evaluation.get("inheritance") == "autosomal_recessive" and (evaluation.get("alt_dosage") or 0) < 2:
                errors.append(f"{prefix}:single_recessive_allele_cannot_be_tier_1")
        if tier == "tier_3_limited_support" and cards:
            evaluation = cards[0].get("evaluation") or {}
            if evaluation.get("decision") == "gwas_risk_allele_support":
                associations = evaluation.get("qualified_gwas_associations") or []
                if not associations:
                    errors.append(f"{entry['key']}:{tier}:missing_qualified_gwas_association")
                for association in associations:
                    if (association.get("risk_allele_dosage") or 0) <= 0:
                        errors.append(f"{entry['key']}:{tier}:gwas_risk_allele_not_called")
                    if association.get("p_value") is None or association["p_value"] > 5e-8:
                        errors.append(f"{entry['key']}:{tier}:gwas_p_value_not_significant")
    return errors


def publication_gate(level_policy: str, structural_errors: list[str]) -> dict[str, Any]:
    """Keep structurally valid but unreviewed drafts separate from clinical release."""
    release_blockers = ["source_callset_qc_coverage_and_independent_clinical_review_not_attested"]
    if level_policy == "omim_region_burden":
        release_blockers.append("legacy_region_burden_is_not_a_personal_risk_model")
    return {
        "publishable": not structural_errors and not release_blockers,
        "structural_valid": not structural_errors,
        "error_count": len(structural_errors),
        "errors": structural_errors[:200],
        "release_blockers": release_blockers,
    }


async def run(args: argparse.Namespace) -> None:
    try:
        import tomllib
    except ImportError:
        import tomli as tomllib

    if args.level_policy == "omim_region_burden" and not args.allow_legacy_region_policy:
        raise ValueError("The legacy region-burden policy is unsafe for personal risk reporting; historical replay requires --allow-legacy-region-policy")
    report_path, template_dir, output_dir = Path(args.report), Path(args.templates), Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)
    trace_dir = output_dir.parent / "evidence_trace"
    trace_dir.mkdir(parents=True, exist_ok=True)
    report = json.loads(report_path.read_text(encoding="utf-8"))
    report_digest = sha256(report_path)
    risk_assessments: dict[tuple[str, str], dict[str, Any]] = {}
    risk_models: dict[tuple[str, str], dict[str, Any]] = {}
    if getattr(args, "calibrated_risk_json", None):
        raise ValueError("self-attested calibrated-risk JSON is retired; use --risk-input-json with a registered model")
    risk_path_arg = getattr(args, "risk_input_json", None)
    risk_input: dict[str, Any] | None = None
    source_callset_digest: str | None = None
    risk_rejections: dict[str, str] = {}
    if risk_path_arg:
        if args.level_policy != "evidence_bounded_v3":
            raise ValueError("risk-model input requires evidence_bounded_v3")
        risk_input = json.loads(Path(risk_path_arg).read_text(encoding="utf-8"))
        if not isinstance(risk_input, dict) or (
            risk_input.get("sample_id") != report.get("metadata", {}).get("user_id")
            or risk_input.get("report_sha256") != report_digest
        ):
            raise ValueError("risk-model input does not match sample/report")
        source_callset = getattr(args, "source_callset", None)
        source_callset_digest = sha256(Path(source_callset)) if source_callset else None
        if not source_callset_digest or risk_input.get("callset_sha256") != source_callset_digest:
            raise ValueError("risk-model input does not match source callset")
    stale_archive = output_dir.parent / f"{report.get('metadata', {}).get('user_id')}_16_gene_reports.zip"
    if stale_archive.exists():
        raise ValueError(f"existing archive would be misleading for a review-only run: {stale_archive}")
    targeted_panel_payload: dict[str, Any] = {}
    targeted_panel_items: dict[str, Any] = {}
    if args.reference_genotype_panel:
        targeted_panel_payload = json.loads(
            Path(args.reference_genotype_panel).read_text(encoding="utf-8")
        )
        targeted_panel_items = targeted_panel_payload.get("items", {})
    variants = [compact_variant(row) for row in report.get("variants", [])]
    variant_index = {row["variant_id"]: row for row in variants}
    templates = sorted(template_dir.glob("*.json"))
    if args.only_template:
        templates = [template_dir / args.only_template]
    if len(templates) != (1 if args.only_template else 16):
        raise SystemExit(f"unexpected template count: {len(templates)}")

    with Path(args.config).open("rb") as handle:
        config = tomllib.load(handle)["llm"]
    if args.credentials_json:
        config.update({key: value for key, value in json.loads(Path(args.credentials_json).read_text()).items() if value})
    api_key = os.environ.get("WGS_LLM_API_KEY") or config.get("api_key")
    base_url = os.environ.get("WGS_LLM_BASE_URL") or config.get("base_url")
    model = args.model or os.environ.get("WGS_LLM_MODEL") or config.get("model")
    if api_key:
        from openai import AsyncOpenAI
        client = AsyncOpenAI(api_key=api_key, base_url=base_url)
    else:
        client = None
    semaphore = asyncio.Semaphore(args.concurrency)
    calls, quality_errors = [], []
    started = time.time()

    contexts = []
    evidence_token_index = build_evidence_token_index(variants)
    normalized_evidence = [normalize(evidence_identity(row)) for row in variants]
    evidence_token_sets = [tokens(value) for value in normalized_evidence]
    for template_path in templates:
        source_template_sha256 = sha256(template_path)
        template = json.loads(template_path.read_text(encoding="utf-8"))
        normalization = normalize_template_definition(template)
        items = collect_items(template)
        matches = deterministic_matches(
            items, variants, evidence_token_index, normalized_evidence, evidence_token_sets
        )
        mapping_methods = {(key, value): "deterministic_lexical" for key, values in matches.items() for value in values}
        contexts.append({
            "path": template_path,
            "template": template,
            "items": items,
            "matches": matches,
            "mapping_methods": mapping_methods,
            "expected_contract": contract_snapshot(template),
            "source_template_sha256": source_template_sha256,
            "normalized_template_sha256": hashlib.sha256(
                json.dumps(template, ensure_ascii=False, sort_keys=True).encode("utf-8")
            ).hexdigest(),
            "template_normalization": normalization,
        })
    known_risk_items = {
        (context["path"].stem, entry["key"]): safe_text(entry["item"].get("trait_id"))
        for context in contexts if context["path"].stem == "健康风险"
        for entry in context["items"]
    }
    if risk_input is not None:
        registry = json.loads(RISK_MODEL_REGISTRY_PATH.read_text(encoding="utf-8"))
        validate_registry(registry, set(known_risk_items.values()))
        if registry["relative_genetic_models"]:
            raise RiskInputError(
                "approved relative-genetic models are not yet integrated into the report result contract"
            )
        for key, condition_id in known_risk_items.items():
            model = registry["absolute_risk_models"].get(condition_id)
            if model is None:
                continue
            try:
                risk_assessments[key] = compute_absolute_risk(model, risk_input, condition_id=condition_id)
                risk_models[key] = model
            except RiskInputError as exc:
                risk_rejections[condition_id] = str(exc)

    if client is not None:
        async def route(context: dict[str, Any]) -> tuple[dict[str, set[str]], dict[str, Any]]:
            try:
                proposed, usage = await llm_matches(client, model, semaphore, context["items"], variants)
                usage["status"] = "ok"
                return proposed, usage
            except Exception as exc:
                return {}, {"status": "failed_deterministic_fallback", "error": f"{type(exc).__name__}: {exc}"}

        routed = await asyncio.gather(*(route(context) for context in contexts))
    else:
        routed = [({}, {"status": "deterministic_only"}) for _ in contexts]

    level_counts: Counter[str] = Counter()
    for context, (proposed, usage) in zip(contexts, routed):
        template_path = context["path"]
        template = context["template"]
        items = context["items"]
        matches = context["matches"]
        mapping_methods = context["mapping_methods"]
        for key, ids in proposed.items():
            for value in ids:
                matches.setdefault(key, set()).add(value)
                mapping_methods.setdefault((key, value), "llm_semantic")

        traces: dict[str, dict[str, Any]] = {}
        template_name = template_path.stem
        axis = "tendency" if template_name in TENDENCY_TEMPLATES else "risk"
        evidence_profile = (
            "ancestry" if template_name == "祖源分析"
            else "pharmacogenomic" if template_name == "药物指南"
            else "disease_region" if template_name in {
                "健康风险", "遗传性疾病", "遗传倾向", "感染抗性",
            }
            else "multisource"
        )
        for entry in items:
            match_item = entry.get("match_item", entry["item"])
            cards = []
            for value in sorted(matches.get(entry["key"], set())):
                variant = variant_index[value]
                if args.level_policy == "omim_region_burden":
                    evaluation = classify_region_burden_match(
                        match_item, variant, mapping_methods[(entry["key"], value)]
                    )
                else:
                    evaluation = classify_match(match_item, variant, mapping_methods[(entry["key"], value)])
                cards.append(evidence_card(variant, evaluation))
            if args.level_policy == "omim_region_burden":
                trace = apply_region_burden_result(
                    entry["item"], cards, len(variants), axis, evidence_profile
                )
                if trace.get("evidence_tier") == "region_insufficient":
                    trace = apply_targeted_gwas_panel_result(
                        entry["item"], trace, targeted_panel_items.get(entry["key"]), axis
                    )
            elif args.level_policy == "evidence_bounded_v3":
                risk_key = (template_name, entry["key"])
                assessment = risk_assessments.get(risk_key)
                model_config = risk_models.get(risk_key)
                if model_config and model_config.get("grading_algorithm") == "report_grading_v5":
                    # The WGS input's sample_id/report/callset match proves file
                    # consistency, not that the sample belongs to this app user.
                    # No verified account-to-sample attestation exists in this
                    # pipeline today, so V5 must fail closed on identity binding.
                    prediction = {
                        "condition_id": assessment.get("condition_id"),
                        "sample_id": risk_input.get("sample_id"),
                        "callset_sha256": risk_input.get("callset_sha256"),
                        "report_sha256": risk_input.get("report_sha256"),
                        "qc_review_reference": risk_input.get("qc_review_reference"),
                        "input_qc_pass": assessment.get("input_qc_pass"),
                        "identity_binding_verified": False,
                        "external_validation_pass": assessment.get("external_validation_pass"),
                        "calibration_pass": assessment.get("calibration_pass"),
                        "population_applicability_confirmed": assessment.get("population_applicability_confirmed"),
                        "population_label": assessment.get("population_label"),
                        "outcome": assessment.get("outcome"),
                        "horizon": assessment.get("horizon"),
                        "estimate": assessment.get("absolute_risk"),
                        "interval_lower": assessment.get("risk_ci_lower"),
                        "interval_upper": assessment.get("risk_ci_upper"),
                    }
                    trace = apply_v5_result(
                        entry["item"], cards, len(variants), model_config, prediction,
                    )
                else:
                    trace = apply_v3_result(
                        entry["item"], cards, len(variants), template_name, assessment,
                    )
            else:
                trace = apply_item_result(entry["item"], cards, len(variants))
            trace["item_key"] = entry["key"]
            trace["item_identity"] = item_identity(match_item)
            traces[entry["key"]] = trace
            level_counts[trace["evidence_tier"]] += 1

        errors = audit_output(
            template, set(variant_index), traces, context["expected_contract"], args.level_policy
        )
        quality_errors.extend(f"{template_path.name}:{error}" for error in errors)
        output_path = output_dir / template_path.name
        output_path.write_text(json.dumps(template, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        trace_path = trace_dir / f"{template_path.stem}.evidence.json"
        trace_payload = {
            "template": template_path.name,
            "algorithm_version": "evidence-bounded-v5.0.0" if any(
                trace.get("grading_algorithm") == "report_grading_v5" for trace in traces.values()
            ) else GRADING_ALGORITHM_VERSION if args.level_policy == "evidence_bounded_v3" else ALGORITHM_VERSION,
            "report_sha256": sha256(report_path),
            "item_count": len(items),
            "items": list(traces.values()),
        }
        trace_path.write_text(json.dumps(trace_payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        calls.append({
            "template": template_path.name,
            "algorithm_version": trace_payload["algorithm_version"],
            "item_count": len(items),
            "mapped_item_count": len(matches),
            "quality_error_count": len(errors),
            "sha256": sha256(output_path),
            "evidence_trace_file": str(trace_path),
            "evidence_trace_sha256": sha256(trace_path),
            "source_template_sha256": context["source_template_sha256"],
            "normalized_template_sha256": context["normalized_template_sha256"],
            "template_normalization": context["template_normalization"],
            **usage,
        })
    template_bundle_material = "\n".join(
        f"{context['path'].name}:{context['normalized_template_sha256']}" for context in contexts
    )
    manifest = {
        "sample_id": report.get("metadata", {}).get("user_id"),
        "algorithm_version": "evidence-bounded-v5.0.0" if any(
            call.get("algorithm_version") == "evidence-bounded-v5.0.0" for call in calls
        ) else GRADING_ALGORITHM_VERSION if args.level_policy == "evidence_bounded_v3" else ALGORITHM_VERSION,
        "level_policy": args.level_policy,
        "model_role": "semantic routing only; deterministic code owns levels and evidence text",
        "model": model if client else None,
        "report_sha256": sha256(report_path),
        "risk_input_sha256": sha256(Path(risk_path_arg)) if risk_path_arg else None,
        "source_callset_sha256": source_callset_digest,
        "risk_model_registry_sha256": sha256(RISK_MODEL_REGISTRY_PATH) if risk_path_arg else None,
        "calibrated_risk_item_count": len(risk_assessments),
        "risk_model_rejections": risk_rejections,
        "template_count": len(templates),
        "template_bundle_sha256": hashlib.sha256(template_bundle_material.encode("utf-8")).hexdigest(),
        "template_normalization": {
            "assigned_item_ids": sum(c["template_normalization"]["assigned_item_ids"] for c in contexts),
            "cleared_prefilled_items": sum(c["template_normalization"]["cleared_prefilled_items"] for c in contexts),
            "all_items_have_ids": all(c["template_normalization"]["all_items_have_ids"] for c in contexts),
        },
        "report_variant_count": len(variants),
        "reference_genotype_panel": args.reference_genotype_panel,
        "reference_genotype_panel_status_counts": targeted_panel_payload.get("status_counts", {}),
        "level_counts": dict(level_counts),
        "report_contract": "Exact input template structure; only level and analysis values may change.",
        "quality_gate": publication_gate(args.level_policy, quality_errors),
        "wall_seconds": round(time.time() - started, 3),
        "calls": calls,
    }
    manifest_path = output_dir.parent / "generation_manifest.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    if quality_errors:
        raise SystemExit(f"quality gate failed with {len(quality_errors)} error(s)")
    if not args.only_template and manifest["quality_gate"]["publishable"]:
        archive = output_dir.parent / f"{manifest['sample_id']}_16_gene_reports.zip"
        with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as bundle:
            for path in sorted(output_dir.glob("*.json")):
                bundle.write(path, arcname=path.name)
            for path in sorted(trace_dir.glob("*.json")):
                bundle.write(path, arcname=f"evidence_trace/{path.name}")
            bundle.write(manifest_path, arcname=manifest_path.name)
        (output_dir.parent / "archive_sha256.txt").write_text(f"{sha256(archive)}  {archive.name}\n", encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--report", required=True)
    parser.add_argument("--templates", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--credentials-json")
    parser.add_argument("--reference-genotype-panel")
    parser.add_argument("--calibrated-risk-json", help="retired unsafe self-attested handoff; rejected")
    parser.add_argument("--risk-input-json", help="review-only, sample/report-bound QC genotype calls and profile")
    parser.add_argument("--source-callset", help="original callset whose SHA-256 must match risk input")
    parser.add_argument("--model")
    parser.add_argument("--concurrency", type=int, default=4)
    parser.add_argument("--only-template")
    parser.add_argument(
        "--level-policy",
        choices=("evidence_bounded_v3", "clinical_strict", "omim_region_burden"),
        default="evidence_bounded_v3",
    )
    parser.add_argument("--allow-legacy-region-policy", action="store_true")
    asyncio.run(run(parser.parse_args()))


if __name__ == "__main__":
    main()
