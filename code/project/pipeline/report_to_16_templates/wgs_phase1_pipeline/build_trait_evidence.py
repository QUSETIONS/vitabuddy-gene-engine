from __future__ import annotations

import argparse
import csv
import json
import re
from datetime import datetime, timezone
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

import pandas as pd

from evidence_level import (
    called_alt_alleles,
    classify_clinvar_significance,
    evaluate_direct_hit,
    evaluate_gwas_hit,
    summarize_level,
)
from llm_controlled_evidence import (
    attach_llm_results,
    resolve_controlled_llm_api_key,
    run_controlled_llm,
)
from pipeline_utils import (
    TEXT_READ_ENCODING,
    ensure_dir,
    flatten_to_text,
    is_called_alt_variant,
    normalize_variant,
    stream_variants,
    write_json,
)


GENE_SPLIT_RE = re.compile(r"[,;/|]")
VALUE_SPLIT_RE = re.compile(r"\s+\|\s+|;")
GWAS_FIELDS = [
    "PUBMEDID",
    "DISEASE/TRAIT",
    "REPORTED GENE(S)",
    "MAPPED_GENE",
    "STRONGEST SNP-RISK ALLELE",
    "SNPS",
    "P-VALUE",
    "OR or BETA",
    "95% CI (TEXT)",
    "INITIAL SAMPLE SIZE",
    "REPLICATION SAMPLE SIZE",
    "STUDY ACCESSION",
]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build an evidence chain packet for one trait.")
    parser.add_argument("--trait-id", required=True, help="Trait id in config/trait_definitions.json")
    parser.add_argument("--trait-config", required=True, help="Path to trait_definitions.json")
    parser.add_argument("--report-json", required=True, help="Path to 10010_report.json")
    parser.add_argument("--gwas-tsv", required=True, help="Path to GWAS catalog TSV")
    parser.add_argument("--genemap2", required=True, help="Path to OMIM genemap2.txt")
    parser.add_argument("--morbidmap", required=True, help="Path to OMIM morbidmap.txt")
    parser.add_argument("--mim2gene", default="", help="Path to OMIM mim2gene.txt")
    parser.add_argument("--mim-titles", default="", help="Path to OMIM mimTitles.txt")
    parser.add_argument("--phenotype-to-genes", required=True, help="Path to phenotype_to_genes.txt")
    parser.add_argument("--ctd-parquet", required=True, help="Path to CTD human_gene_disease.parquet")
    parser.add_argument("--output-dir", required=True, help="Directory for evidence outputs")
    parser.add_argument(
        "--llm-mode",
        choices=["off", "controlled"],
        default="off",
        help="Whether to run the controlled LLM generation and validation pass.",
    )
    parser.add_argument(
        "--llm-api-key-env",
        default="DEEPSEEK_API_KEY",
        help="Environment variable name that stores the controlled LLM API key.",
    )
    parser.add_argument(
        "--llm-model",
        default="deepseek-v4-flash",
        help="Model name to use for controlled evidence review.",
    )
    parser.add_argument(
        "--llm-provider",
        choices=["auto", "anthropic", "openai_compat"],
        default="anthropic",
        help="LLM API protocol. The default uses the Anthropic-compatible glm gateway.",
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
        help="Enable provider thinking mode when supported for the controlled review.",
    )
    return parser


def load_trait_definition(path: Path, trait_id: str) -> Dict[str, Any]:
    payload = json.loads(path.read_text(encoding=TEXT_READ_ENCODING))
    if trait_id not in payload:
        raise KeyError(f"Trait id '{trait_id}' not found in {path}")
    return payload[trait_id]


def source_file_provenance(path: Path | None) -> Dict[str, Any]:
    """Record reproducible source identity without re-hashing multi-GB files per trait."""
    if path is None or not path.exists():
        return {"path": str(path or ""), "available": False}
    stat = path.stat()
    return {
        "path": str(path.resolve()),
        "available": True,
        "size_bytes": stat.st_size,
        "modified_at_utc": datetime.fromtimestamp(stat.st_mtime, tz=timezone.utc).isoformat(),
        "identity_note": "Release checksum must be verified once by the resource manifest before analysis.",
    }


def normalize_text(value: Any) -> str:
    return flatten_to_text(value).lower()


def matches_trait(text: str, include_terms: Iterable[str], exclude_terms: Iterable[str]) -> bool:
    if not text:
        return False
    lowered = text.lower()
    if any(term.lower() in lowered for term in exclude_terms):
        return False
    return any(term.lower() in lowered for term in include_terms)


def split_trait_values(raw_text: Any) -> List[str]:
    text = flatten_to_text(raw_text)
    if not text:
        return []
    return [part.strip() for part in VALUE_SPLIT_RE.split(text) if part.strip()]


def find_matching_trait_values(raw_text: Any, include_terms: Iterable[str], exclude_terms: Iterable[str]) -> List[str]:
    values = split_trait_values(raw_text)
    matched: List[str] = []
    include_lower = [term.lower() for term in include_terms]
    exclude_lower = [term.lower() for term in exclude_terms]
    for value in values:
        lowered = value.lower()
        if any(term in lowered for term in exclude_lower):
            continue
        if any(term in lowered for term in include_lower):
            matched.append(value)
    return matched


def is_priority_gwas_trait(raw_text: Any, trait_def: Dict[str, Any]) -> bool:
    value = flatten_to_text(raw_text).strip()
    if not value:
        return False
    lowered = value.lower()
    if any(term.lower() in lowered for term in trait_def["exclude_terms"]):
        return False
    if any(term.lower() in lowered for term in trait_def.get("gwas_exclude_terms", [])):
        return False
    return any(term.lower() == lowered for term in trait_def.get("gwas_priority_terms", []))


def has_authoritative_clinvar_label(value: Any) -> bool:
    return classify_clinvar_significance(value) in {"pathogenic", "likely_pathogenic", "risk_factor"}


def split_genes(raw: str) -> List[str]:
    if not raw:
        return []
    genes: List[str] = []
    for chunk in GENE_SPLIT_RE.split(raw):
        token = chunk.strip()
        if not token or token.upper() in {"NR", "N/A", "NA"}:
            continue
        if token.startswith("ENSG"):
            continue
        genes.append(token)
    deduped: List[str] = []
    seen: Set[str] = set()
    for gene in genes:
        upper = gene.upper()
        if upper not in seen:
            seen.add(upper)
            deduped.append(gene)
    return deduped


def parse_risk_allele(value: str) -> Optional[str]:
    if not value or "-" not in value:
        return None
    allele = value.rsplit("-", 1)[-1].strip().upper()
    if allele in {"?", ""}:
        return None
    return allele


def load_mim2gene_index(path: Optional[Path]) -> Dict[str, Dict[str, Any]]:
    if path is None or not path.exists():
        return {}
    rows: Dict[str, Dict[str, Any]] = {}
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            mim_number = parts[0].strip()
            if not mim_number:
                continue
            rows[mim_number] = {
                "mim_number": mim_number,
                "entry_type": parts[1].strip(),
                "entrez_gene_id": parts[2].strip(),
                "approved_gene_symbol": parts[3].strip(),
                "ensembl_gene_id": parts[4].strip(),
            }
    return rows


def load_mim_title_index(path: Optional[Path]) -> Dict[str, Dict[str, Any]]:
    if path is None or not path.exists():
        return {}
    rows: Dict[str, Dict[str, Any]] = {}
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            mim_number = parts[1].strip()
            if not mim_number:
                continue
            rows[mim_number] = {
                "mim_number": mim_number,
                "title_prefix": parts[0].strip(),
                "preferred_title": parts[2].strip(),
                "alternative_titles": parts[3].strip(),
                "included_titles": parts[4].strip(),
            }
    return rows


def build_omim_reference_record(
    mim_number: str,
    mim2gene_index: Dict[str, Dict[str, Any]],
    mim_title_index: Dict[str, Dict[str, Any]],
) -> Dict[str, Any]:
    mim2gene_row = dict(mim2gene_index.get(mim_number, {}))
    mim_title_row = dict(mim_title_index.get(mim_number, {}))
    return {
        "mim2gene": mim2gene_row,
        "mim_title": mim_title_row,
    }


def variant_coordinates(variant: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "variant_id": variant.get("variant_id"),
        "chrom": variant.get("chrom"),
        "pos": variant.get("pos"),
        "ref": variant.get("ref"),
        "alt": variant.get("alt"),
    }


def annotation_source_chain(matched_sources: Dict[str, List[str]]) -> List[Dict[str, Any]]:
    priority = {"OMIM": 0, "GWAS": 1, "PharmGKB": 2, "CTD": 3}
    rows: List[Dict[str, Any]] = []
    for source_name in sorted(matched_sources, key=lambda value: priority.get(value, 99)):
        rows.append(
            {
                "source_db": source_name,
                "matched_terms": matched_sources[source_name],
            }
        )
    return rows


def build_risk_definition(trait_def: Dict[str, Any], assessment: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "current_label": assessment["assessment_label"],
        "evidence_tier": assessment.get("evidence_tier"),
        "evidence_score": assessment.get("evidence_score"),
        "label_definition": {
            "elevated_genetic_evidence": "At least one reviewed pathogenic/likely-pathogenic clinical hit whose called genotype is compatible with the documented inheritance model. This is a clinical-priority evidence flag, not a diagnosis.",
            "moderate_genetic_evidence": "A trait-concordant review-level direct clinical candidate that still needs inheritance, phase, sex, or other clinical context resolved.",
            "supportive_gene_level_evidence_only": "Carrier-only evidence, qualified GWAS loci without an ancestry-calibrated polygenic score, or cross-source gene support without a decisive clinical call.",
            "insufficient_for_high_risk_call": "Current evidence is insufficient for a reportable individual-level genetic conclusion; this must not be displayed as low risk.",
        },
        "current_call_reason": assessment["why_this_label"],
        "rule_boundary": trait_def["risk_logic_note"],
        "clinical_boundary": "This is an evidence-backed genetic support label for the report template, not a clinical diagnosis. GWAS hits are susceptibility evidence rather than single-variant proof of disease causality.",
        "allowed_high_risk_evidence": [
            "ClinVar pathogenic/likely-pathogenic classification with adequate review strength",
            "An observed genotype compatible with a documented OMIM inheritance model",
            "A direct phenotype match after exclusion-term filtering",
        ],
        "non_escalating_evidence": [
            "Conflicting ClinVar classifications and VUS never escalate the level",
            "A single heterozygous variant in an autosomal-recessive condition is carrier evidence only",
            "GWAS loci without a validated ancestry-calibrated polygenic score never produce an individual-level elevated or moderate label",
            "CTD disease co-mentions alone do not raise the risk label",
            "PharmGKB phenotype or drug-response annotations alone do not raise the risk label",
            "Benign or uncertain ClinVar labels do not independently prove disease risk",
        ],
    }


def build_assessment_explanation(
    assessment: Dict[str, Any],
    direct_hits: List[Dict[str, Any]],
    gwas_sample_hits: List[Dict[str, Any]],
    gene_support_rows: List[Dict[str, Any]],
) -> Dict[str, Any]:
    authoritative_direct_hits = [hit for hit in direct_hits if hit.get("supports_risk_call")]
    gwas_risk_matches = [
        hit for hit in gwas_sample_hits
        if (hit.get("evidence_evaluation") or evaluate_gwas_hit(hit)).get("eligible")
    ]
    top_direct = authoritative_direct_hits[:5]
    top_gwas = gwas_risk_matches[:5]
    return {
        "why_this_label": assessment["why_this_label"],
        "authoritative_direct_hits_used_for_call": [
            {
                "gene": hit.get("gene"),
                "rsid": hit.get("rsid"),
                **variant_coordinates(hit),
                "matched_omim_terms": hit.get("matched_sources", {}).get("OMIM", []),
            }
            for hit in top_direct
        ],
        "gwas_risk_matches_used_for_call": [
            {
                "gene": hit.get("gene"),
                "rsid": hit.get("rsid"),
                **variant_coordinates(hit),
                "trait": hit.get("trait"),
                "risk_allele": hit.get("risk_allele"),
                "observed_alt": hit.get("observed_alt"),
                "p_value": hit.get("p_value"),
                "pubmed_id": hit.get("pubmed_id"),
            }
            for hit in top_gwas
        ],
        "supporting_gene_count": len(gene_support_rows),
        "supporting_gene_examples": [row.get("gene") for row in gene_support_rows[:10]],
    }


def build_knowledge_base_validation(
    trait_def: Dict[str, Any],
    assessment: Dict[str, Any],
    key_evidence_variants: List[Dict[str, Any]],
    direct_hits: List[Dict[str, Any]],
    gwas_sample_hits: List[Dict[str, Any]],
    gene_support_rows: List[Dict[str, Any]],
    omim_records: List[Dict[str, Any]],
    hpo_records: List[Dict[str, Any]],
    ctd_records: List[Dict[str, Any]],
    gwas_records: List[Dict[str, Any]],
) -> Dict[str, Any]:
    authoritative_direct_hits = [hit for hit in direct_hits if hit.get("supports_risk_call")]
    moderate_direct_hits = [hit for hit in direct_hits if hit.get("supports_moderate_call")]
    gwas_risk_matches = [
        hit for hit in gwas_sample_hits
        if (hit.get("evidence_evaluation") or evaluate_gwas_hit(hit)).get("eligible")
    ]
    key_with_source_chain = [row for row in key_evidence_variants if row.get("source_chain")]
    key_without_source_chain = [
        {
            "gene": row.get("gene"),
            "rsid": row.get("rsid"),
            "variant_id": row.get("variant_id"),
            "evidence_type": row.get("evidence_type"),
        }
        for row in key_evidence_variants
        if not row.get("source_chain")
    ]

    source_checks = {
        "omim": {
            "matched_record_count": len(omim_records),
            "direct_risk_variant_count": len(authoritative_direct_hits),
            "moderate_direct_variant_count": len(moderate_direct_hits),
            "status": (
                "supports_direct_trait_call" if authoritative_direct_hits
                else "supports_review_level_call" if moderate_direct_hits
                else "matched_gene_only" if omim_records else "no_match"
            ),
            "example_genes": sorted({str(row.get("gene")) for row in omim_records if row.get("gene")})[:10],
        },
        "gwas": {
            "matched_record_count": len(gwas_records),
            "sample_rsid_hit_count": len(gwas_sample_hits),
            "risk_allele_match_count": len(gwas_risk_matches),
            "status": "supports_susceptibility_call" if gwas_risk_matches else ("matched_catalog_only" if gwas_records else "no_match"),
            "example_rsids": sorted({str(row.get("rsid")) for row in gwas_sample_hits if row.get("rsid")})[:10],
        },
        "hpo": {
            "matched_record_count": len(hpo_records),
            "status": "supports_gene_context" if hpo_records else "no_match",
            "example_genes": sorted({str(row.get("gene")) for row in hpo_records if row.get("gene")})[:10],
        },
        "ctd": {
            "matched_record_count": len(ctd_records),
            "status": "supports_gene_context" if ctd_records else "no_match",
            "example_genes": sorted({str(row.get("gene")) for row in ctd_records if row.get("gene")})[:10],
        },
    }

    manual_review_flags: List[str] = []
    label = assessment["assessment_label"]
    if label == "elevated_genetic_evidence":
        if not authoritative_direct_hits:
            manual_review_flags.append("Elevated label lacks a genotype/inheritance-compatible reviewed clinical hit.")
    elif label == "moderate_genetic_evidence":
        if not moderate_direct_hits:
            manual_review_flags.append("Moderate label lacks a review-level direct clinical hit.")
    elif label == "supportive_gene_level_evidence_only":
        if not gene_support_rows:
            manual_review_flags.append("Supportive gene-level label is missing cross-source supporting genes.")
        if authoritative_direct_hits or moderate_direct_hits:
            manual_review_flags.append("Supportive gene-level label should be escalated because decisive evidence exists.")
    elif label == "insufficient_for_high_risk_call":
        if authoritative_direct_hits or moderate_direct_hits or gwas_risk_matches:
            manual_review_flags.append("Insufficient label conflicts with decisive OMIM or GWAS evidence.")

    manual_review_flags.extend(
        f"Evidence quality: {flag}"
        for flag in assessment.get("quality_flags", [])
        if flag in {
            "clinvar_conflicting_classification",
            "genotype_missing",
            "inheritance_unknown",
            "effect_allele_not_confirmed_in_genotype",
        }
    )

    if key_without_source_chain:
        manual_review_flags.append("Some key evidence variants are missing source_chain and need manual traceability review.")

    if not gwas_records and not omim_records and not hpo_records and not ctd_records:
        manual_review_flags.append("No knowledge-base records were matched for this trait.")

    verdict = "pass"
    if manual_review_flags:
        verdict = "manual_review"
    elif label in {"elevated_genetic_evidence", "moderate_genetic_evidence"} and not key_with_source_chain:
        verdict = "warning"
    elif label == "insufficient_for_high_risk_call" and gene_support_rows:
        verdict = "warning"

    if verdict == "pass":
        verdict_reason = "The current trait label is consistent with the configured rule and all decisive evidence remains traceable to knowledge-base sources."
    elif verdict == "warning":
        verdict_reason = "The current trait label is usable, but the knowledge-base support is partial or only supportive rather than decisive."
    else:
        verdict_reason = "The current trait label needs manual review because at least one validation rule or traceability check failed."

    return {
        "trait_id": trait_def.get("trait_id"),
        "candidate_templates": trait_def.get("candidate_templates", []),
        "target_scope": trait_def.get("target_scope"),
        "assessment_label": label,
        "verdict": verdict,
        "verdict_reason": verdict_reason,
        "rule_boundary": trait_def.get("risk_logic_note"),
        "source_checks": source_checks,
        "traceability": {
            "key_evidence_variant_count": len(key_evidence_variants),
            "key_evidence_with_source_chain_count": len(key_with_source_chain),
            "key_evidence_without_source_chain": key_without_source_chain[:20],
        },
        "rule_checks": {
            "authoritative_direct_hit_count": len(authoritative_direct_hits),
            "moderate_direct_hit_count": len(moderate_direct_hits),
            "gwas_risk_allele_match_count": len(gwas_risk_matches),
            "gene_level_support_count": len(gene_support_rows),
            "passes_elevated_rule": bool(authoritative_direct_hits),
            "passes_moderate_rule": bool(moderate_direct_hits),
        },
        "manual_review_flags": manual_review_flags,
    }


def load_sample_variants(path: Path, trait_def: Dict[str, Any]) -> Tuple[List[Dict[str, Any]], Dict[str, List[Dict[str, Any]]], Dict[str, Dict[str, Any]]]:
    include_terms = trait_def["include_terms"]
    exclude_terms = trait_def["exclude_terms"]
    variants: List[Dict[str, Any]] = []
    gene_index: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    rsid_index: Dict[str, Dict[str, Any]] = {}
    for raw_index, raw_variant in enumerate(stream_variants(path)):
        variant = normalize_variant(raw_variant, raw_index)
        if not is_called_alt_variant(variant):
            continue
        variant["annotation_text"] = " | ".join(
            normalize_text(variant.get(field))
            for field in ("clinvar_significance", "gwas_traits", "ctd_disease_names", "omim_phenotypes", "pharmgkb")
        )
        variant["trait_relevant_annotation"] = matches_trait(variant["annotation_text"], include_terms, exclude_terms)
        variants.append(variant)
        gene = str(variant.get("gene") or "").upper()
        rsid = str(variant.get("rsid") or "").strip()
        if gene:
            gene_index[gene].append(variant)
        if rsid:
            rsid_index[rsid] = variant
    return variants, gene_index, rsid_index


def collect_gwas_evidence(path: Path, trait_def: Dict[str, Any], rsid_index: Dict[str, Dict[str, Any]]) -> Tuple[List[Dict[str, Any]], Set[str], List[Dict[str, Any]]]:
    include_terms = trait_def["include_terms"]
    exclude_terms = trait_def["exclude_terms"]
    evidence_records: List[Dict[str, Any]] = []
    evidence_genes: Set[str] = set()
    sample_hits: List[Dict[str, Any]] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            disease_trait = (row.get("DISEASE/TRAIT", "") or "").strip()
            mapped_trait = (row.get("MAPPED_TRAIT", "") or "").strip()
            trait_blob = f"{disease_trait} | {mapped_trait}"
            if not matches_trait(trait_blob, include_terms, exclude_terms):
                continue
            is_priority = is_priority_gwas_trait(disease_trait, trait_def)
            record = {field: row.get(field) for field in GWAS_FIELDS}
            record["source_db"] = "GWAS Catalog"
            record["is_priority_trait"] = is_priority
            evidence_records.append(record)
            if not is_priority:
                continue
            for gene in split_genes(row.get("MAPPED_GENE", "")) + split_genes(row.get("REPORTED GENE(S)", "")):
                evidence_genes.add(gene.upper())
            rsid = (row.get("SNPS") or row.get("SNP_ID_CURRENT") or "").strip()
            if rsid and rsid in rsid_index:
                sample_variant = rsid_index[rsid]
                risk_allele = parse_risk_allele(row.get("STRONGEST SNP-RISK ALLELE", ""))
                observed_alt = str(sample_variant.get("alt") or "").upper()
                called_alts = called_alt_alleles(
                    sample_variant.get("ref"),
                    sample_variant.get("alt"),
                    sample_variant.get("genotype"),
                )
                hit = {
                        "rsid": rsid,
                        "gene": sample_variant.get("gene"),
                        **variant_coordinates(sample_variant),
                        "genotype": sample_variant.get("genotype"),
                        "zygosity": sample_variant.get("zygosity"),
                        "observed_alt": observed_alt,
                        "called_alt_alleles": sorted(called_alts),
                        "risk_allele": risk_allele,
                        "risk_allele_match": bool(risk_allele and risk_allele in called_alts),
                        "trait": disease_trait,
                        "p_value": row.get("P-VALUE"),
                        "effect_size": row.get("OR or BETA"),
                        "pubmed_id": row.get("PUBMEDID"),
                        "initial_sample_size": row.get("INITIAL SAMPLE SIZE"),
                        "replication_sample_size": row.get("REPLICATION SAMPLE SIZE"),
                        "study_accession": row.get("STUDY ACCESSION"),
                        "reported_gene": row.get("REPORTED GENE(S)"),
                        "mapped_gene": row.get("MAPPED_GENE"),
                        "source_db": "GWAS Catalog",
                        "is_priority_trait": True,
                    }
                hit["evidence_evaluation"] = evaluate_gwas_hit(hit)
                sample_hits.append(hit)
    return evidence_records, evidence_genes, sample_hits


def collect_omim_genes(
    genemap2_path: Path,
    morbidmap_path: Path,
    trait_def: Dict[str, Any],
    valid_gene_symbols: Set[str] | None = None,
    mim2gene_index: Optional[Dict[str, Dict[str, Any]]] = None,
    mim_title_index: Optional[Dict[str, Dict[str, Any]]] = None,
) -> Tuple[List[Dict[str, Any]], Set[str]]:
    include_terms = trait_def["include_terms"]
    exclude_terms = trait_def["exclude_terms"]
    records: List[Dict[str, Any]] = []
    genes: Set[str] = set()

    with genemap2_path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 13:
                continue
            phenotype_text = parts[12]
            matched_phenotypes = find_matching_trait_values(phenotype_text, include_terms, exclude_terms)
            if not matched_phenotypes:
                continue
            gene_symbol = (parts[8] or "").strip()
            if gene_symbol:
                genes.add(gene_symbol.upper())
            for matched_phenotype in matched_phenotypes:
                omim_reference = build_omim_reference_record(parts[5], mim2gene_index or {}, mim_title_index or {})
                record = {
                    "source_db": "OMIM genemap2",
                    "gene": gene_symbol,
                    "mim_number": parts[5],
                    "phenotype": matched_phenotype,
                    "omim_reference": omim_reference,
                }
                record.update(omim_reference.get("mim2gene", {}))
                record.update(omim_reference.get("mim_title", {}))
                records.append(record)

    with morbidmap_path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            phenotype = parts[0]
            matched_phenotypes = find_matching_trait_values(phenotype, include_terms, exclude_terms)
            if not matched_phenotypes:
                continue
            gene_blob = parts[1]
            candidate_genes = split_genes(gene_blob)
            if valid_gene_symbols is not None:
                candidate_genes = [gene for gene in candidate_genes if gene.upper() in valid_gene_symbols]
            for gene in candidate_genes:
                genes.add(gene.upper())
                for matched_phenotype in matched_phenotypes:
                    omim_reference = build_omim_reference_record(parts[2], mim2gene_index or {}, mim_title_index or {})
                    records.append(
                        {
                            "source_db": "OMIM morbidmap",
                            "gene": gene,
                            "mim_number": parts[2],
                            "phenotype": matched_phenotype,
                            "omim_reference": omim_reference,
                            **omim_reference.get("mim2gene", {}),
                            **omim_reference.get("mim_title", {}),
                        }
                    )

    return records, genes


def build_matched_omim_reference_records(
    omim_records: List[Dict[str, Any]],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    mim2gene_rows: List[Dict[str, Any]] = []
    mim_title_rows: List[Dict[str, Any]] = []
    seen_mim2gene: Set[str] = set()
    seen_titles: Set[str] = set()
    for row in omim_records:
        mim_number = str(row.get("mim_number") or "").strip()
        if not mim_number:
            continue
        mim2gene = row.get("omim_reference", {}).get("mim2gene", {})
        if mim2gene and mim_number not in seen_mim2gene:
            seen_mim2gene.add(mim_number)
            mim2gene_rows.append(
                {
                    "source_db": "OMIM mim2gene",
                    "mim_number": mim_number,
                    "gene": row.get("gene") or mim2gene.get("approved_gene_symbol", ""),
                    "phenotype": row.get("phenotype"),
                    **mim2gene,
                }
            )
        mim_title = row.get("omim_reference", {}).get("mim_title", {})
        if mim_title and mim_number not in seen_titles:
            seen_titles.add(mim_number)
            mim_title_rows.append(
                {
                    "source_db": "OMIM mimTitles",
                    "mim_number": mim_number,
                    "gene": row.get("gene", ""),
                    "phenotype": row.get("phenotype"),
                    **mim_title,
                }
            )
    return mim2gene_rows, mim_title_rows


def collect_hpo_genes(path: Path, trait_def: Dict[str, Any]) -> Tuple[List[Dict[str, Any]], Set[str]]:
    include_terms = trait_def["include_terms"]
    exclude_terms = trait_def["exclude_terms"]
    records: List[Dict[str, Any]] = []
    genes: Set[str] = set()
    with path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            hpo_name = row.get("hpo_name", "")
            if not matches_trait(hpo_name, include_terms, exclude_terms):
                continue
            gene = (row.get("gene_symbol") or "").strip()
            if gene:
                genes.add(gene.upper())
            records.append(
                {
                    "source_db": "HPO phenotype_to_genes",
                    "hpo_id": row.get("hpo_id"),
                    "hpo_name": hpo_name,
                    "gene": gene,
                    "disease_id": row.get("disease_id"),
                }
            )
    return records, genes


def collect_ctd_genes(path: Path, trait_def: Dict[str, Any]) -> Tuple[List[Dict[str, Any]], Set[str]]:
    exact_terms = {term.lower() for term in trait_def.get("ctd_exact_terms", [])}
    df = pd.read_parquet(path)
    records: List[Dict[str, Any]] = []
    genes: Set[str] = set()
    for _, row in df.iterrows():
        gene = str(row["c0"]).strip()
        disease = str(row["c2"]).strip()
        disease_lower = disease.lower()
        if disease_lower not in exact_terms:
            continue
        if gene:
            genes.add(gene.upper())
        records.append(
            {
                "source_db": "CTD human_gene_disease",
                "gene": gene,
                "disease": disease,
                "disease_id": row["c3"],
            }
        )
    return records, genes


def build_gene_support_summary(
    gene_index: Dict[str, List[Dict[str, Any]]],
    omim_genes: Set[str],
    hpo_genes: Set[str],
    ctd_genes: Set[str],
    gwas_genes: Set[str],
) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    all_genes = sorted(set(gene_index) & (omim_genes | hpo_genes | ctd_genes | gwas_genes))
    for gene in all_genes:
        variants = gene_index[gene]
        rows.append(
            {
                "gene": gene,
                "sample_variant_count": len(variants),
                "sample_rsids": sorted({str(variant.get("rsid") or "") for variant in variants if variant.get("rsid")}),
                "support_sources": [
                    source
                    for source, source_genes in (
                        ("GWAS", gwas_genes),
                        ("OMIM", omim_genes),
                        ("HPO", hpo_genes),
                        ("CTD", ctd_genes),
                    )
                    if gene in source_genes
                ],
            }
        )
    rows.sort(key=lambda row: (-len(row["support_sources"]), -row["sample_variant_count"], row["gene"]))
    return rows


def build_direct_annotation_hits(variants: List[Dict[str, Any]], trait_def: Dict[str, Any]) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for variant in variants:
        per_source_hits: Dict[str, List[str]] = {}

        omim_matches = find_matching_trait_values(
            variant.get("omim_phenotypes"),
            trait_def["include_terms"],
            trait_def["exclude_terms"],
        )
        if omim_matches:
            per_source_hits["OMIM"] = omim_matches

        ctd_matches = [
            value
            for value in split_trait_values(variant.get("ctd_disease_names"))
            if value.lower() in {term.lower() for term in trait_def.get("ctd_exact_terms", [])}
        ]
        if ctd_matches:
            per_source_hits["CTD"] = ctd_matches

        pharmgkb_matches = find_matching_trait_values(
            variant.get("pharmgkb_phenotypes") or variant.get("pharmgkb"),
            trait_def["include_terms"],
            trait_def["exclude_terms"],
        )
        if pharmgkb_matches:
            per_source_hits["PharmGKB"] = pharmgkb_matches

        gwas_matches = [
            value
            for value in split_trait_values(variant.get("gwas_traits"))
            if is_priority_gwas_trait(value, trait_def)
        ]
        if gwas_matches:
            per_source_hits["GWAS"] = gwas_matches
        if not per_source_hits:
            continue
        has_direct_omim_match = "OMIM" in per_source_hits
        supports_medication_guidance = "PharmGKB" in per_source_hits
        evidence_role = "direct_omim_trait_annotation" if has_direct_omim_match else "supporting_annotation_only"
        causality_level = "candidate_trait_annotation" if has_direct_omim_match else "supporting_non_decisive_annotation"
        why_it_matters = (
            "Sample variant carries an OMIM phenotype annotation that matches this trait definition; "
            "ClinVar review strength, genotype and inheritance compatibility still control escalation."
            if has_direct_omim_match
            else "Sample variant is trait-related in supporting sources, but does not by itself satisfy the risk escalation rule."
        )
        row = {
                "rsid": variant.get("rsid"),
                "gene": variant.get("gene"),
                "clinvar_significance": variant.get("clinvar_significance"),
                "clinvar_review_status": variant.get("clinvar_review_status"),
                "clinvar_disease": variant.get("clinvar_disease"),
                "genotype": variant.get("genotype"),
                "zygosity": variant.get("zygosity"),
                "allele_frequency": variant.get("allele_frequency"),
                "east_asian_allele_frequency": variant.get("east_asian_allele_frequency"),
                "vep_consequence": variant.get("vep_consequence"),
                "vep_impact": variant.get("vep_impact"),
                "condition_concordant": bool(
                    find_matching_trait_values(
                        variant.get("clinvar_disease"),
                        trait_def["include_terms"],
                        trait_def["exclude_terms"],
                    )
                ),
                **variant_coordinates(variant),
                "matched_sources": per_source_hits,
                "source_chain": annotation_source_chain(per_source_hits),
                "supports_medication_guidance": supports_medication_guidance,
                "evidence_role": evidence_role,
                "causality_level": causality_level,
                "why_it_matters": why_it_matters,
            }
        evaluation = evaluate_direct_hit(row)
        row["evidence_evaluation"] = evaluation
        row["supports_risk_call"] = evaluation["decision"] == "high_confidence_direct_evidence"
        row["supports_moderate_call"] = evaluation["decision"] in {
            "moderate_direct_evidence",
            "moderate_susceptibility_evidence",
        }
        row["causality_level"] = evaluation["decision"]
        rows.append(row)
    rows.sort(
        key=lambda row: (
            -int((row.get("evidence_evaluation") or {}).get("score") or 0),
            row["gene"] or "",
            row["rsid"] or "",
        )
    )
    return rows


def summarize_assessment(direct_hits: List[Dict[str, Any]], gwas_sample_hits: List[Dict[str, Any]], gene_support_rows: List[Dict[str, Any]], trait_def: Dict[str, Any]) -> Dict[str, Any]:
    result = summarize_level(direct_hits, gwas_sample_hits, len(gene_support_rows))
    why_this_label = (
        f"Evidence tier {result['evidence_tier']}: "
        f"{result['high_confidence_direct_hit_count']} genotype/inheritance-compatible reviewed clinical hit(s), "
        f"{result['moderate_direct_hit_count']} moderate direct hit(s), "
        f"{result['carrier_evidence_count']} carrier-only hit(s), and "
        f"{result['valid_gwas_locus_count']} independently qualified GWAS locus/loci."
    )
    return {
        **result,
        "authoritative_direct_hit_count": result["high_confidence_direct_hit_count"],
        "gwas_risk_allele_match_count": result["valid_gwas_locus_count"],
        "decision_rule": trait_def["risk_logic_note"],
        "why_this_label": why_this_label,
    }


def build_key_evidence_variants(direct_hits: List[Dict[str, Any]], gwas_sample_hits: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    seen: Set[Tuple[str, str]] = set()
    rows: List[Dict[str, Any]] = []
    for hit in direct_hits:
        evaluation = hit.get("evidence_evaluation") or evaluate_direct_hit(hit)
        if evaluation.get("decision") == "non_decisive":
            continue
        key = (str(hit.get("gene") or ""), str(hit.get("rsid") or ""))
        if key in seen:
            continue
        seen.add(key)
        rows.append(
            {
                "gene": hit.get("gene"),
                "rsid": hit.get("rsid"),
                **variant_coordinates(hit),
                "evidence_type": "direct_annotation",
                "evidence_role": hit.get("evidence_role"),
                "causality_level": hit.get("causality_level"),
                "clinvar_significance": hit.get("clinvar_significance"),
                "clinvar_review_status": hit.get("clinvar_review_status"),
                "clinvar_disease": hit.get("clinvar_disease"),
                "condition_concordant": hit.get("condition_concordant"),
                "genotype": hit.get("genotype"),
                "zygosity": hit.get("zygosity"),
                "allele_frequency": hit.get("allele_frequency"),
                "east_asian_allele_frequency": hit.get("east_asian_allele_frequency"),
                "vep_consequence": hit.get("vep_consequence"),
                "vep_impact": hit.get("vep_impact"),
                "evidence_evaluation": evaluation,
                "matched_sources": hit.get("matched_sources"),
                "source_chain": hit.get("source_chain"),
                "why_it_matters": hit.get("why_it_matters"),
            }
        )
    for hit in gwas_sample_hits:
        evaluation = hit.get("evidence_evaluation") or evaluate_gwas_hit(hit)
        if not evaluation.get("eligible"):
            continue
        key = (str(hit.get("gene") or ""), str(hit.get("rsid") or ""))
        if key in seen:
            continue
        seen.add(key)
        rows.append(
            {
                "gene": hit.get("gene"),
                "rsid": hit.get("rsid"),
                **variant_coordinates(hit),
                "evidence_type": "gwas_risk_allele_match",
                "evidence_role": "gwas_risk_allele_match",
                "causality_level": "population_level_susceptibility_signal",
                "trait": hit.get("trait"),
                "risk_allele": hit.get("risk_allele"),
                "observed_alt": hit.get("observed_alt"),
                "called_alt_alleles": hit.get("called_alt_alleles"),
                "genotype": hit.get("genotype"),
                "zygosity": hit.get("zygosity"),
                "p_value": hit.get("p_value"),
                "effect_size": hit.get("effect_size"),
                "pubmed_id": hit.get("pubmed_id"),
                "initial_sample_size": hit.get("initial_sample_size"),
                "replication_sample_size": hit.get("replication_sample_size"),
                "study_accession": hit.get("study_accession"),
                "evidence_evaluation": evaluation,
                "source_chain": [
                    {
                        "source_db": "GWAS Catalog",
                        "matched_terms": [hit.get("trait")] if hit.get("trait") else [],
                    }
                ],
                "why_it_matters": (
                    "The sample ALT allele matches the GWAS Catalog risk allele for this trait, "
                    "so this variant contributes susceptibility evidence."
                ),
            }
        )
    return rows


def write_markdown(
    path: Path,
    trait_def: Dict[str, Any],
    assessment: Dict[str, Any],
    evidence_chain: Dict[str, Any],
    key_evidence_variants: List[Dict[str, Any]],
    direct_hits: List[Dict[str, Any]],
    gwas_hits: List[Dict[str, Any]],
    gene_support_rows: List[Dict[str, Any]],
) -> None:
    lines = [
        f"# {trait_def['trait_name_cn']} 证据包",
        "",
        f"- Trait: `{trait_def['trait_name_en']}`",
        f"- Candidate templates: `{', '.join(trait_def['candidate_templates'])}`",
        f"- Current assessment: `{assessment['assessment_label']}`",
        f"- Why this label: {assessment['why_this_label']}",
        f"- Rule boundary: {assessment['decision_rule']}",
        "",
        "## Risk definition",
        "",
        f"- Elevated definition: {evidence_chain['risk_definition']['label_definition']['elevated_genetic_evidence']}",
        f"- Moderate definition: {evidence_chain['risk_definition']['label_definition']['moderate_genetic_evidence']}",
        f"- Clinical boundary: {evidence_chain['risk_definition']['clinical_boundary']}",
        "",
        "## Why this sample got this label",
        "",
        f"- {evidence_chain['assessment_explanation']['why_this_label']}",
        "",
        "## Key evidence variants",
        "",
    ]
    if key_evidence_variants:
        for row in key_evidence_variants[:20]:
            if row["evidence_type"] == "direct_annotation":
                lines.append(
                    f"- `{row['gene']}` / `{row['rsid']}` / `{row['chrom']}:{row['pos']} {row['ref']}>{row['alt']}` / direct / ClinVar=`{row['clinvar_significance']}` / why=`{row['why_it_matters']}`"
                )
            else:
                lines.append(
                    f"- `{row['gene']}` / `{row['rsid']}` / `{row['chrom']}:{row['pos']} {row['ref']}>{row['alt']}` / GWAS / trait=`{row['trait']}` / risk_allele=`{row['risk_allele']}` / observed_alt=`{row['observed_alt']}` / p=`{row['p_value']}` / PMID=`{row['pubmed_id']}`"
                )
    else:
        lines.append("- None")

    lines.extend([
        "",
        "## Direct sample annotation hits",
        "",
    ])
    if direct_hits:
        for hit in direct_hits[:20]:
            lines.append(
                f"- `{hit['gene']}` / `{hit['rsid']}` / `{hit['chrom']}:{hit['pos']} {hit['ref']}>{hit['alt']}` / `{hit['clinvar_significance']}` / risk_direct=`{hit['supports_risk_call']}` / med_guidance=`{hit['supports_medication_guidance']}` / why=`{hit['why_it_matters']}`"
            )
    else:
        lines.append("- None")

    lines.extend(["", "## GWAS rsid hits", ""])
    if gwas_hits:
        for hit in gwas_hits[:20]:
            lines.append(
                f"- `{hit['gene']}` / `{hit['rsid']}` / `{hit['chrom']}:{hit['pos']} {hit['ref']}>{hit['alt']}` / trait=`{hit['trait']}` / risk_allele=`{hit['risk_allele']}` / observed_alt=`{hit['observed_alt']}` / match=`{hit['risk_allele_match']}` / p=`{hit['p_value']}` / PMID=`{hit['pubmed_id']}`"
            )
    else:
        lines.append("- None")

    lines.extend(["", "## Gene-level support", ""])
    if gene_support_rows:
        for row in gene_support_rows[:30]:
            lines.append(
                f"- `{row['gene']}` / sample_rsids=`{', '.join(row['sample_rsids'])}` / support=`{', '.join(row['support_sources'])}`"
            )
    else:
        lines.append("- None")

    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    trait_def = load_trait_definition(Path(args.trait_config), args.trait_id)
    output_dir = Path(args.output_dir)
    ensure_dir(output_dir)

    variants, gene_index, rsid_index = load_sample_variants(Path(args.report_json), trait_def)
    gwas_records, gwas_genes, gwas_sample_hits = collect_gwas_evidence(Path(args.gwas_tsv), trait_def, rsid_index)
    mim2gene_path = Path(args.mim2gene) if args.mim2gene else None
    mim_titles_path = Path(args.mim_titles) if args.mim_titles else None
    mim2gene_index = load_mim2gene_index(mim2gene_path)
    mim_title_index = load_mim_title_index(mim_titles_path)
    omim_records, omim_genes = collect_omim_genes(
        Path(args.genemap2),
        Path(args.morbidmap),
        trait_def,
        valid_gene_symbols=set(gene_index),
        mim2gene_index=mim2gene_index,
        mim_title_index=mim_title_index,
    )
    omim_mim2gene_records, omim_title_records = build_matched_omim_reference_records(omim_records)
    hpo_records, hpo_genes = collect_hpo_genes(Path(args.phenotype_to_genes), trait_def)
    ctd_records, ctd_genes = collect_ctd_genes(Path(args.ctd_parquet), trait_def)
    direct_hits = build_direct_annotation_hits(variants, trait_def)
    gene_support_rows = build_gene_support_summary(gene_index, omim_genes, hpo_genes, ctd_genes, gwas_genes)
    assessment = summarize_assessment(direct_hits, gwas_sample_hits, gene_support_rows, trait_def)
    key_evidence_variants = build_key_evidence_variants(direct_hits, gwas_sample_hits)
    knowledge_base_validation = build_knowledge_base_validation(
        {**trait_def, "trait_id": args.trait_id},
        assessment,
        key_evidence_variants,
        direct_hits,
        gwas_sample_hits,
        gene_support_rows,
        omim_records,
        hpo_records,
        ctd_records,
        gwas_records,
    )
    evidence_chain = {
        "risk_definition": build_risk_definition(trait_def, assessment),
        "assessment_explanation": build_assessment_explanation(
            assessment,
            direct_hits,
            gwas_sample_hits,
            gene_support_rows,
        ),
    }

    payload = {
        "trait_id": args.trait_id,
        "trait_definition": trait_def,
        "summary": {
            "sample_variant_count": len(variants),
            "direct_annotation_hit_count": len(direct_hits),
            "gwas_record_count": len(gwas_records),
            "gwas_sample_hit_count": len(gwas_sample_hits),
            "omim_record_count": len(omim_records),
            "omim_mim2gene_record_count": len(omim_mim2gene_records),
            "omim_title_record_count": len(omim_title_records),
            "hpo_record_count": len(hpo_records),
            "ctd_record_count": len(ctd_records),
            "gene_level_support_count": len(gene_support_rows),
        },
        "assessment": assessment,
        "knowledge_base_validation": knowledge_base_validation,
        "evidence_chain": evidence_chain,
        "key_evidence_variants": key_evidence_variants,
        "direct_annotation_hits": direct_hits,
        "gwas_sample_hits": gwas_sample_hits,
        "gene_support_rows": gene_support_rows,
        "source_records": {
            "gwas_top_records": gwas_records[:200],
            "omim_records": omim_records[:200],
            "omim_mim2gene_records": omim_mim2gene_records[:200],
            "omim_title_records": omim_title_records[:200],
            "hpo_records": hpo_records[:200],
            "ctd_records": ctd_records[:200],
        },
        "source_provenance": {
            "sample_report": source_file_provenance(Path(args.report_json)),
            "gwas_catalog": source_file_provenance(Path(args.gwas_tsv)),
            "omim_genemap2": source_file_provenance(Path(args.genemap2)),
            "omim_morbidmap": source_file_provenance(Path(args.morbidmap)),
            "omim_mim2gene": source_file_provenance(mim2gene_path),
            "omim_mim_titles": source_file_provenance(mim_titles_path),
            "hpo_phenotype_to_genes": source_file_provenance(Path(args.phenotype_to_genes)),
            "ctd_gene_disease": source_file_provenance(Path(args.ctd_parquet)),
        },
    }

    json_path = output_dir / f"{args.trait_id}_evidence.json"
    md_path = output_dir / f"{args.trait_id}_evidence.md"
    if args.llm_mode == "controlled":
        api_key = resolve_controlled_llm_api_key(args.llm_api_key_env)
        if not api_key:
            raise RuntimeError(
                f"LLM mode is enabled but environment variable {args.llm_api_key_env} is empty."
            )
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
        llm_path = attach_llm_results(json_path, payload, llm_result)
        payload["llm_controlled_review_path"] = str(llm_path)
    write_json(json_path, payload)
    write_markdown(md_path, trait_def, assessment, evidence_chain, key_evidence_variants, direct_hits, gwas_sample_hits, gene_support_rows)
    print(f"Wrote {json_path}")
    print(f"Wrote {md_path}")


if __name__ == "__main__":
    main()
