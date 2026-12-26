"""Deterministic, evidence-bounded level classification for WGS reports.

The classifier deliberately separates evidence strength from clinical risk.  It
never interprets an absence of reportable variants as low risk and it never lets
an LLM decide the level.
"""

from __future__ import annotations

import math
import re
from typing import Any, Iterable, Mapping


PATHOGENIC = "pathogenic"
LIKELY_PATHOGENIC = "likely_pathogenic"
RISK_FACTOR = "risk_factor"
CONFLICTING = "conflicting"
VUS = "uncertain_significance"
BENIGN = "benign"
OTHER = "other"


def safe_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, list):
        return " | ".join(safe_text(item) for item in value if item not in (None, ""))
    return str(value).strip()


def normalized_token(value: Any) -> str:
    text = safe_text(value).lower()
    return re.sub(r"[^a-z0-9]+", "_", text).strip("_")


def classify_clinvar_significance(value: Any) -> str:
    """Only single, exact P/LP labels can enter an automated P/LP branch."""
    token = normalized_token(value)
    if not token:
        return OTHER
    if "conflict" in token:
        return CONFLICTING
    if "protective" in token and ("pathogenic" in token or "risk_factor" in token):
        return CONFLICTING
    if "uncertain" in token or token == "vus" or "variant_of_unknown" in token:
        return VUS
    if "benign" in token and "pathogenic" in token:
        return CONFLICTING
    if "benign" in token:
        return BENIGN
    if token == "likely_pathogenic":
        return LIKELY_PATHOGENIC
    if token == "pathogenic":
        return PATHOGENIC
    if token == "risk_factor":
        return RISK_FACTOR
    return OTHER


def clinvar_review_strength(value: Any) -> int:
    """Return a conservative 0-4 review strength resembling ClinVar stars."""
    token = normalized_token(value)
    if not token or "no_assertion" in token or "no_interpretation" in token:
        return 0
    if "practice_guideline" in token:
        return 4
    if "expert_panel" in token:
        return 3
    if "multiple_submitters" in token and "no_conflicts" in token:
        return 2
    if "criteria_provided" in token and "conflict" not in token:
        return 1
    return 0


def parse_alt_dosage(genotype: Any) -> int | None:
    text = safe_text(genotype).split(":", 1)[0]
    if not text or text in {".", "./.", ".|."}:
        return None
    alleles = re.split(r"[/|]", text)
    if not alleles or any(not allele.isdigit() for allele in alleles):
        return None
    return sum(1 for allele in alleles if int(allele) > 0)


def called_alt_alleles(ref: Any, alt: Any, genotype: Any) -> set[str]:
    alts = [part.strip().upper() for part in safe_text(alt).split(",") if part.strip()]
    text = safe_text(genotype).split(":", 1)[0]
    if not text or text in {".", "./.", ".|."}:
        return set()
    result: set[str] = set()
    for allele in re.split(r"[/|]", text):
        if not allele.isdigit():
            continue
        index = int(allele)
        if index > 0 and index <= len(alts):
            result.add(alts[index - 1])
    return result


def parse_inheritance(values: Any) -> str:
    token = normalized_token(values)
    if "autosomal_recessive" in token:
        return "autosomal_recessive"
    if "autosomal_dominant" in token:
        return "autosomal_dominant"
    if "x_linked_recessive" in token:
        return "x_linked_recessive"
    if "x_linked_dominant" in token:
        return "x_linked_dominant"
    if "mitochondrial" in token or "maternal" in token:
        return "mitochondrial"
    return "unknown"


def finite_float(value: Any) -> float | None:
    try:
        parsed = float(safe_text(value))
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def evaluate_direct_hit(hit: Mapping[str, Any]) -> dict[str, Any]:
    significance = classify_clinvar_significance(hit.get("clinvar_significance"))
    review_strength = clinvar_review_strength(hit.get("clinvar_review_status"))
    genotype = hit.get("genotype")
    dosage = parse_alt_dosage(genotype)
    inheritance = parse_inheritance(
        list((hit.get("matched_sources") or {}).get("OMIM", []))
        + [hit.get("inheritance")]
    )
    has_direct_trait_match = bool((hit.get("matched_sources") or {}).get("OMIM"))
    condition_concordant = bool(hit.get("condition_concordant"))
    allele_frequency = finite_float(hit.get("east_asian_allele_frequency"))
    if allele_frequency is None:
        allele_frequency = finite_float(hit.get("allele_frequency"))
    flags: list[str] = []
    decision = "non_decisive"
    score = 0

    if significance == CONFLICTING:
        flags.append("clinvar_conflicting_classification")
    elif significance == VUS:
        flags.append("clinvar_vus_not_actionable")
    elif significance == BENIGN:
        flags.append("clinvar_benign_not_actionable")
    elif significance in {PATHOGENIC, LIKELY_PATHOGENIC}:
        if not has_direct_trait_match:
            flags.append("pathogenic_classification_not_linked_to_trait_by_omim")
        elif not condition_concordant:
            flags.append("clinvar_condition_not_concordant_with_report_trait")
            decision, score = "manual_review_candidate", 30
        elif allele_frequency is not None and allele_frequency > 0.05:
            flags.append("allele_frequency_incompatible_with_rare_pathogenic_call")
            decision, score = "manual_review_candidate", 25
        elif dosage is None:
            flags.append("genotype_missing")
            decision, score = "manual_review_candidate", 35
        elif dosage == 0:
            flags.append("alternate_allele_not_called")
        elif inheritance == "autosomal_recessive" and dosage == 1:
            flags.append("single_recessive_allele_carrier_only")
            decision, score = "carrier_evidence", 40
        elif inheritance in {"x_linked_recessive", "x_linked_dominant", "mitochondrial"}:
            flags.append("sex_or_heteroplasmy_context_required")
            decision, score = "manual_review_candidate", 45
        elif inheritance == "unknown" and review_strength >= 2:
            flags.append("inheritance_unknown")
            decision, score = "moderate_direct_evidence", 55
        elif inheritance == "unknown":
            flags.extend(["inheritance_unknown", "clinvar_review_strength_low"])
            decision, score = "manual_review_candidate", 35
        elif review_strength >= 2:
            decision, score = "high_confidence_direct_evidence", 90
        elif review_strength >= 1:
            flags.append("clinvar_review_strength_low")
            decision, score = "moderate_direct_evidence", 55
        else:
            flags.append("clinvar_review_strength_missing")
            decision, score = "manual_review_candidate", 30
    elif significance == RISK_FACTOR:
        if not condition_concordant:
            flags.append("clinvar_condition_not_concordant_with_report_trait")
        elif dosage and review_strength >= 1:
            decision, score = "moderate_susceptibility_evidence", 55
        else:
            flags.append("risk_factor_missing_genotype_or_review")

    return {
        "decision": decision,
        "score": score,
        "significance_class": significance,
        "clinvar_review_strength": review_strength,
        "inheritance": inheritance,
        "alt_dosage": dosage,
        "quality_flags": flags,
    }


def evaluate_gwas_hit(hit: Mapping[str, Any]) -> dict[str, Any]:
    p_value = finite_float(hit.get("p_value"))
    effect_size = finite_float(hit.get("effect_size"))
    pubmed_id = safe_text(hit.get("pubmed_id"))
    sample_size = safe_text(hit.get("initial_sample_size"))
    exact_allele_match = bool(hit.get("risk_allele_match"))
    flags: list[str] = []
    if not exact_allele_match:
        flags.append("effect_allele_not_confirmed_in_genotype")
    if p_value is None or p_value > 5e-8:
        flags.append("not_genome_wide_significant")
    if effect_size is None:
        flags.append("effect_size_missing")
    elif effect_size == 0:
        flags.append("effect_size_zero")
    if not pubmed_id:
        flags.append("pubmed_id_missing")
    if not sample_size:
        flags.append("initial_sample_size_missing")
    eligible = not flags
    return {
        "eligible": eligible,
        "score": 20 if eligible else 0,
        "p_value": p_value,
        "effect_size": effect_size,
        "quality_flags": flags,
    }


def summarize_level(
    direct_hits: Iterable[Mapping[str, Any]],
    gwas_hits: Iterable[Mapping[str, Any]],
    gene_support_count: int,
) -> dict[str, Any]:
    direct_hit_rows = list(direct_hits)
    gwas_hit_rows = list(gwas_hits)
    direct_evaluations = [evaluate_direct_hit(hit) for hit in direct_hit_rows]
    gwas_evaluations = [evaluate_gwas_hit(hit) for hit in gwas_hit_rows]
    high_direct = sum(row["decision"] == "high_confidence_direct_evidence" for row in direct_evaluations)
    moderate_direct = sum(
        row["decision"] in {"moderate_direct_evidence", "moderate_susceptibility_evidence"}
        for row in direct_evaluations
    )
    carrier = sum(row["decision"] == "carrier_evidence" for row in direct_evaluations)
    valid_gwas_loci = {
        safe_text(hit.get("rsid")) or safe_text(hit.get("variant_id"))
        for hit, evaluation in zip(gwas_hit_rows, gwas_evaluations)
        if evaluation["eligible"]
    }
    valid_gwas = len(valid_gwas_loci)
    flags = sorted({flag for row in direct_evaluations + gwas_evaluations for flag in row["quality_flags"]})

    if high_direct:
        label = "elevated_genetic_evidence"
        tier = "tier_1_clinical_priority"
        score = max(row["score"] for row in direct_evaluations)
    elif moderate_direct:
        label = "moderate_genetic_evidence"
        tier = "tier_2_review_or_polygenic_signal"
        score = max(row["score"] for row in direct_evaluations)
    elif carrier or valid_gwas or gene_support_count:
        label = "supportive_gene_level_evidence_only"
        tier = "tier_3_limited_support"
        score = max(40 if carrier else 0, 20 if valid_gwas else 0, 10 if gene_support_count else 0)
    else:
        label = "insufficient_for_high_risk_call"
        tier = "tier_4_insufficient_evidence"
        score = 0

    return {
        "assessment_label": label,
        "evidence_tier": tier,
        "evidence_score": score,
        "high_confidence_direct_hit_count": high_direct,
        "moderate_direct_hit_count": moderate_direct,
        "carrier_evidence_count": carrier,
        "valid_gwas_locus_count": valid_gwas,
        "gene_level_support_count": gene_support_count,
        "quality_flags": flags,
        "direct_evaluations": direct_evaluations,
        "gwas_evaluations": gwas_evaluations,
    }
