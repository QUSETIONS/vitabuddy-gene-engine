from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Tuple

from build_trait_evidence import parse_risk_allele
from pipeline_utils import TEXT_READ_ENCODING, ensure_dir, is_called_alt_variant, normalize_variant, stream_variants, write_json

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RSID_RE = re.compile(r"rs\d+", re.IGNORECASE)

TEMPLATE_RULES = [
    (
        (
            "drug",
            "medication",
            "warfarin",
            "statin",
            "metformin",
            "pharmacogen",
            "response",
        ),
        ["药物指南"],
    ),
    (
        (
            "diet",
            "food",
            "coffee",
            "tea",
            "alcohol",
            "milk",
            "dairy",
            "lactose",
            "taste",
            "odor",
            "sweet",
            "bitter",
            "salt",
            "fatty acid",
            "vitamin",
            "nutrient",
        ),
        ["饮食偏好", "营养代谢"],
    ),
    (
        (
            "sleep",
            "smoking",
            "physical activity",
            "exercise",
            "sedentary",
            "chronotype",
        ),
        ["生活指导"],
    ),
    (
        (
            "depression",
            "anxiety",
            "neuroticism",
            "cognitive",
            "intelligence",
            "education",
            "attention",
            "autism",
        ),
        ["心理特质", "健康风险"],
    ),
    (
        (
            "cancer",
            "carcinoma",
            "tumor",
            "neoplasm",
            "melanoma",
            "leukemia",
            "lymphoma",
        ),
        ["健康风险", "遗传倾向"],
    ),
    (
        (
            "blood pressure",
            "hypertension",
            "diabetes",
            "cholesterol",
            "triglyceride",
            "coronary",
            "stroke",
            "atrial fibrillation",
            "body mass index",
            "obesity",
            "kidney",
            "liver",
            "asthma",
            "arthritis",
            "disease",
        ),
        ["健康风险", "遗传倾向"],
    ),
    (
        (
            "height",
            "hair",
            "eye color",
            "pigmentation",
            "facial",
            "skin",
        ),
        ["遗传特征"],
    ),
]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Expand selectable traits from GWAS Catalog rows that match sample risk alleles."
    )
    parser.add_argument(
        "--report-json",
        default=str(PROJECT_ROOT / "data" / "10010_report.json"),
        help="Path to the normalized 10010 report JSON.",
    )
    parser.add_argument(
        "--gwas-tsv",
        default=str(PROJECT_ROOT / "data" / "gwas-catalog-download-associations-alt-full.tsv"),
        help="Path to the GWAS Catalog associations TSV.",
    )
    parser.add_argument(
        "--sample-vcf",
        default="",
        help="Optional full sample VCF/VCF.GZ. When set, rsID genotypes are read from this file instead of only the report JSON.",
    )
    parser.add_argument(
        "--bcftools",
        default="bcftools",
        help="bcftools executable used with --sample-vcf.",
    )
    parser.add_argument(
        "--existing-trait-config",
        default=str(PROJECT_ROOT / "wgs_phase1_pipeline" / "config" / "trait_definitions.json"),
        help="Existing curated trait definitions. Exact GWAS priority terms are skipped to avoid duplicates.",
    )
    parser.add_argument(
        "--output-dir",
        default=str(PROJECT_ROOT / "outputs" / "trait_evidence_gwas_expanded"),
        help="Directory where auto-expanded GWAS evidence packets will be written.",
    )
    parser.add_argument(
        "--min-risk-matches",
        type=int,
        default=1,
        help="Minimum sample risk-allele matches required before a GWAS trait is published.",
    )
    return parser


def slugify(value: str, max_len: int = 96) -> str:
    slug = re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")
    return (slug[:max_len].strip("_") or "gwas_trait")


def dedupe_preserve_order(values: Iterable[str]) -> List[str]:
    seen = set()
    result: List[str] = []
    for value in values:
        normalized = value.strip()
        if not normalized:
            continue
        key = normalized.lower()
        if key in seen:
            continue
        seen.add(key)
        result.append(normalized)
    return result


def load_existing_gwas_terms(path: Path) -> set[str]:
    if not path.exists():
        return set()
    payload = json.loads(path.read_text(encoding=TEXT_READ_ENCODING))
    terms: set[str] = set()
    for trait in payload.values():
        for term in trait.get("gwas_priority_terms", []):
            normalized = str(term).strip().lower()
            if normalized:
                terms.add(normalized)
    return terms


def build_sample_rsid_index(report_json: Path) -> Dict[str, Dict[str, Any]]:
    rsid_index: Dict[str, Dict[str, Any]] = {}
    for raw_index, raw_variant in enumerate(stream_variants(report_json)):
        variant = normalize_variant(raw_variant, raw_index)
        if not is_called_alt_variant(variant):
            continue
        rsid = str(variant.get("rsid") or "").strip()
        alt = str(variant.get("alt") or "").strip().upper()
        if not rsid or not alt:
            continue
        rsid_index.setdefault(rsid.lower(), variant)
    return rsid_index


def build_sample_rsid_index_from_vcf(vcf_path: Path, bcftools: str) -> Dict[str, Dict[str, Any]]:
    """Read observed non-reference alleles by rsID from a complete sample VCF."""
    command = [
        bcftools,
        "query",
        "-f",
        r"%CHROM\t%POS\t%ID\t%REF\t%ALT\t[%GT]\n",
        str(vcf_path),
    ]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, text=True, encoding="utf-8")
    if process.stdout is None:
        raise RuntimeError("bcftools query did not expose stdout")
    rsid_index: Dict[str, Dict[str, Any]] = {}
    for raw_index, line in enumerate(process.stdout):
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 6:
            continue
        chrom, pos, raw_ids, ref, raw_alts, genotype = fields[:6]
        if not raw_ids or raw_ids == ".":
            continue
        alts = raw_alts.upper().split(",")
        allele_indexes = {
            int(token)
            for token in re.split(r"[|/]", genotype.split(":", 1)[0])
            if token.isdigit() and int(token) > 0
        }
        observed_alts = [alts[index - 1] for index in sorted(allele_indexes) if index <= len(alts)]
        if not observed_alts:
            continue
        for rsid in RSID_RE.findall(raw_ids):
            rsid_index.setdefault(
                rsid.lower(),
                {
                    "variant_id": f"{chrom}:{pos}:{ref}:{','.join(observed_alts)}",
                    "chrom": chrom,
                    "pos": int(pos),
                    "ref": ref,
                    "alt": observed_alts[0],
                    "observed_alts": observed_alts,
                    "genotype": genotype,
                    "rsid": rsid,
                    "raw_index": raw_index,
                },
            )
    return_code = process.wait()
    if return_code != 0:
        raise subprocess.CalledProcessError(return_code, command)
    return rsid_index


def extract_rsids(row: Dict[str, Any]) -> List[str]:
    candidates: List[str] = []
    for field in ("SNPS", "SNP_ID_CURRENT", "STRONGEST SNP-RISK ALLELE"):
        candidates.extend(RSID_RE.findall(row.get(field) or ""))
    return dedupe_preserve_order(candidates)


def infer_templates(trait_term: str) -> List[str]:
    lowered = trait_term.lower()
    templates: List[str] = []
    for keywords, mapped_templates in TEMPLATE_RULES:
        if any(keyword in lowered for keyword in keywords):
            for template_name in mapped_templates:
                if template_name not in templates:
                    templates.append(template_name)
    if "研究项目" not in templates:
        templates.append("研究项目")
    if "全基因组WGS" not in templates:
        templates.append("全基因组WGS")
    return templates


def first_gene(row: Dict[str, Any]) -> str:
    raw_values = [
        row.get("MAPPED_GENE") or "",
        row.get("REPORTED GENE(S)") or "",
        row.get("UPSTREAM_GENE_ID") or "",
        row.get("DOWNSTREAM_GENE_ID") or "",
    ]
    for raw in raw_values:
        parts = re.split(r"[,;]\s*|\s+-\s+|\s+x\s+", str(raw))
        for part in parts:
            cleaned = part.strip()
            if cleaned and cleaned.upper() not in {"NR", "INTERGENIC"}:
                return cleaned
    return "NA"


def copy_gwas_row(row: Dict[str, Any]) -> Dict[str, Any]:
    keep_fields = [
        "DATE",
        "PUBMEDID",
        "FIRST AUTHOR",
        "DISEASE/TRAIT",
        "MAPPED_TRAIT",
        "REPORTED GENE(S)",
        "MAPPED_GENE",
        "SNPS",
        "SNP_ID_CURRENT",
        "STRONGEST SNP-RISK ALLELE",
        "P-VALUE",
        "OR or BETA",
        "INITIAL SAMPLE SIZE",
        "REPLICATION SAMPLE SIZE",
        "95% CI (TEXT)",
        "CONTEXT",
        "LINK",
    ]
    return {field: row.get(field) for field in keep_fields if row.get(field) not in (None, "")}


def build_evidence_variant(
    trait_term: str,
    row: Dict[str, Any],
    sample_variant: Dict[str, Any],
    rsid: str,
    risk_allele: str,
    report_json: Path,
    gwas_tsv: Path,
) -> Dict[str, Any]:
    gene = first_gene(row)
    sample_id = report_json.stem.removesuffix("_report")
    return {
        "gene": gene,
        "rsid": rsid,
        "variant_id": sample_variant.get("variant_id"),
        "chrom": sample_variant.get("chrom"),
        "pos": sample_variant.get("pos"),
        "ref": sample_variant.get("ref"),
        "alt": sample_variant.get("alt"),
        "genotype": sample_variant.get("genotype"),
        "zygosity": sample_variant.get("zygosity"),
        "alt_dosage": sample_variant.get("alt_dosage"),
        "evidence_type": "gwas_catalog_risk_allele_match",
        "evidence_role": "sample_risk_allele_support",
        "causality_level": "association_not_diagnostic",
        "trait": trait_term,
        "risk_allele": risk_allele,
        "risk_allele_match": True,
        "observed_alt": str(sample_variant.get("alt") or "").upper(),
        "p_value": row.get("P-VALUE"),
        "effect_size": row.get("OR or BETA"),
        "pubmed_id": row.get("PUBMEDID"),
        "initial_sample_size": row.get("INITIAL SAMPLE SIZE"),
        "replication_sample_size": row.get("REPLICATION SAMPLE SIZE"),
        "why_it_matters": (
            f"{sample_id} 样本携带 {rsid} 的 ALT={sample_variant.get('alt')}，"
            f"与 GWAS Catalog 中 “{trait_term}” 的风险/倾向等位基因 {risk_allele} 匹配。"
            "这只作为关联或倾向证据，不作为疾病诊断。"
        ),
        "matched_sources": {
            "gwas_catalog_trait": trait_term,
            "gwas_catalog_risk_allele": risk_allele,
            "sample_observed_alt": sample_variant.get("alt"),
        },
        "source_chain": [
            {
                "source_db": "sample_report_json",
                "source_file": str(report_json),
                "matched_rsid": rsid,
                "sample_variant_id": sample_variant.get("variant_id"),
                "observed_alt": sample_variant.get("alt"),
                "genotype": sample_variant.get("genotype"),
            },
            {
                "source_db": "GWAS Catalog",
                "source_file": str(gwas_tsv),
                "source_field": "STRONGEST SNP-RISK ALLELE",
                "matched_trait": trait_term,
                "risk_allele": risk_allele,
                "pubmed_id": row.get("PUBMEDID"),
            },
        ],
    }


def scan_gwas_matches(
    gwas_tsv: Path,
    report_json: Path,
    rsid_index: Dict[str, Dict[str, Any]],
    skipped_terms: set[str],
) -> Dict[str, List[Dict[str, Any]]]:
    grouped: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    with gwas_tsv.open("r", encoding=TEXT_READ_ENCODING, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            trait_term = str(row.get("DISEASE/TRAIT") or "").strip()
            if not trait_term or trait_term.lower() in skipped_terms:
                continue
            risk_allele = parse_risk_allele(row.get("STRONGEST SNP-RISK ALLELE") or "")
            if not risk_allele:
                continue
            risk_allele = risk_allele.upper()
            for rsid in extract_rsids(row):
                sample_variant = rsid_index.get(rsid.lower())
                if not sample_variant:
                    continue
                observed_alts = sample_variant.get("observed_alts") or [sample_variant.get("alt")]
                observed_alts = {str(value).strip().upper() for value in observed_alts if value}
                if risk_allele not in observed_alts:
                    continue
                matched_variant = {**sample_variant, "alt": risk_allele}
                evidence_variant = build_evidence_variant(
                    trait_term,
                    row,
                    matched_variant,
                    rsid,
                    risk_allele,
                    report_json,
                    gwas_tsv,
                )
                grouped[trait_term].append(
                    {
                        "gwas_record": copy_gwas_row(row),
                        "evidence_variant": evidence_variant,
                    }
                )
    return grouped


def build_trait_payload(
    trait_id: str,
    trait_term: str,
    rows: List[Dict[str, Any]],
    report_json: Path,
    gwas_tsv: Path,
) -> Dict[str, Any]:
    sample_id = report_json.stem.removesuffix("_report")
    key_variants = [row["evidence_variant"] for row in rows]
    gwas_records = [row["gwas_record"] for row in rows]
    genes = dedupe_preserve_order(str(row.get("gene") or "") for row in key_variants if row.get("gene"))
    rsids = dedupe_preserve_order(str(row.get("rsid") or "") for row in key_variants if row.get("rsid"))
    candidate_templates = infer_templates(trait_term)
    source_checks = {
        "gwas_top_records": {
            "status": "matched",
            "matched_record_count": len(gwas_records),
            "risk_allele_match_count": len(key_variants),
            "source_file": str(gwas_tsv),
        },
        "sample_report": {
            "status": "matched",
            "matched_record_count": len(rsids),
            "sample_rsid_hit_count": len(rsids),
            "source_file": str(report_json),
        },
    }
    # A GWAS locus is association evidence.  Without a validated, ancestry-
    # calibrated PRS it must not be promoted to a moderate individual-level
    # conclusion, regardless of how many matching catalog rows are present.
    label = "supportive_gene_level_evidence_only"
    return {
        "trait_id": trait_id,
        "trait_definition": {
            "trait_name_cn": f"GWAS项目：{trait_term}",
            "trait_name_en": trait_term,
            "target_scope": "gwas_catalog_sample_matched_trait",
            "candidate_templates": candidate_templates,
            "include_terms": [trait_term],
            "exclude_terms": [],
            "gwas_priority_terms": [trait_term],
            "risk_logic_note": (
                f"This auto-expanded item is published only when the {sample_id} sample carries an ALT allele "
                "matching the GWAS Catalog risk/effect allele for the exact DISEASE/TRAIT term. "
                "It is association evidence, not a diagnosis."
            ),
        },
        "summary": {
            "direct_annotation_hit_count": 0,
            "gwas_risk_allele_match_count": len(key_variants),
            "key_evidence_variant_count": len(key_variants),
            "gene_level_support_count": len(genes),
            "unique_gene_count": len(genes),
            "unique_rsid_count": len(rsids),
            "source": "gwas_catalog_auto_expansion",
        },
        "assessment": {
            "assessment_label": label,
            "evidence_tier": "tier_3_limited_support",
            "evidence_score": 20,
            "high_confidence_direct_hit_count": 0,
            "moderate_direct_hit_count": 0,
            "carrier_evidence_count": 0,
            "valid_gwas_locus_count": len(rsids),
            "authoritative_direct_hit_count": 0,
            "gwas_risk_allele_match_count": len(key_variants),
            "gene_level_support_count": len(genes),
            "decision_rule": (
                "GWAS-only auto-expanded traits remain supportive association evidence. "
                "They require exact trait-term evidence plus sample rsID/risk-allele match."
            ),
            "why_this_label": (
                f"该样本在 GWAS Catalog 的 “{trait_term}” 项目中有 {len(key_variants)} 条"
                "风险/倾向等位基因匹配；由于当前没有经祖源校准和独立验证的 PRS，"
                "因此仅作为支持性遗传倾向证据展示。"
            ),
        },
        "evidence_chain": {
            "risk_definition": {
                "label_definition": {
                    "supportive_gene_level_evidence_only": (
                        "At least one sample allele matches a GWAS Catalog risk/effect allele for the exact trait term."
                    )
                },
                "rule_boundary": (
                    "This item enters the selectable project list only when both routing evidence "
                    "(exact GWAS trait term) and knowledge evidence (GWAS Catalog source row) are present. "
                    "Validation reuses the same source bundle to check the final label."
                ),
                "clinical_boundary": (
                    "GWAS Catalog associations are susceptibility or tendency evidence and cannot be treated "
                    "as single-variant diagnostic proof."
                ),
                "non_escalating_evidence": [
                    "Gene-only support is not used to publish this auto-expanded item.",
                    "GWAS rows without a sample risk-allele match are not published.",
                    "The label is capped at moderate evidence unless a curated direct annotation exists elsewhere.",
                ],
            },
            "assessment_explanation": {
                "why_this_label": (
                    f"{sample_id} 样本携带 {len(key_variants)} 个与 “{trait_term}” 相关的 GWAS 风险/倾向等位基因。"
                ),
                "gwas_risk_matches_used_for_call": key_variants[:8],
                "authoritative_direct_hits_used_for_call": [],
            },
        },
        "key_evidence_variants": key_variants,
        "direct_annotation_hits": [],
        "gwas_sample_hits": key_variants,
        "gene_support_rows": [
            {
                "gene": gene,
                "support_sources": ["GWAS Catalog risk-allele matched sample variants"],
                "sample_rsids": [row.get("rsid") for row in key_variants if row.get("gene") == gene][:12],
            }
            for gene in genes[:80]
        ],
        "source_records": {
            "gwas_top_records": gwas_records,
        },
        "knowledge_base_validation": {
            "verdict": "pass",
            "verdict_reason": (
                "通过：该自动扩展项目同时具备精确 GWAS trait 路由证据、GWAS Catalog 来源证据、"
                f"以及 {sample_id} 样本 rsID/风险等位基因匹配证据。"
            ),
            "source_checks": source_checks,
            "rule_checks": {
                "authoritative_direct_hit_count": 0,
                "gwas_risk_allele_match_count": len(key_variants),
                "gene_level_support_count": len(genes),
                "label_cap": "supportive_gene_level_evidence_only",
            },
            "traceability": {
                "key_evidence_variant_count": len(key_variants),
                "key_evidence_with_source_chain_count": sum(1 for row in key_variants if row.get("source_chain")),
                "source_json_has_exact_trait_term": True,
                "source_json_has_sample_allele_match": True,
            },
            "manual_review_flags": [
                "GWAS-only association: keep wording as tendency/susceptibility, not diagnosis.",
            ],
        },
        "quality_control": {
            "generated_by": "build_gwas_trait_expansion.py",
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "input_report_json": str(report_json),
            "input_gwas_tsv": str(gwas_tsv),
        },
    }


def write_payloads(
    grouped: Dict[str, List[Dict[str, Any]]],
    output_dir: Path,
    report_json: Path,
    gwas_tsv: Path,
    min_risk_matches: int,
) -> Tuple[int, List[Dict[str, Any]]]:
    ensure_dir(output_dir)
    manifest_rows: List[Dict[str, Any]] = []
    used_ids: set[str] = set()
    for trait_term, rows in sorted(grouped.items(), key=lambda item: (-len(item[1]), item[0].lower())):
        if len(rows) < min_risk_matches:
            continue
        base_id = f"gwas_auto_{slugify(trait_term)}"
        trait_id = base_id
        suffix = 2
        while trait_id in used_ids:
            trait_id = f"{base_id}_{suffix}"
            suffix += 1
        used_ids.add(trait_id)
        payload = build_trait_payload(trait_id, trait_term, rows, report_json, gwas_tsv)
        write_json(output_dir / f"{trait_id}_evidence.json", payload)
        manifest_rows.append(
            {
                "trait_id": trait_id,
                "trait_name_en": trait_term,
                "risk_allele_match_count": len(rows),
                "candidate_templates": payload["trait_definition"]["candidate_templates"],
                "evidence_json": str(output_dir / f"{trait_id}_evidence.json"),
            }
        )
    return len(manifest_rows), manifest_rows


def main() -> None:
    args = build_parser().parse_args()
    report_json = Path(args.report_json)
    gwas_tsv = Path(args.gwas_tsv)
    output_dir = Path(args.output_dir)
    existing_terms = load_existing_gwas_terms(Path(args.existing_trait_config))

    rsid_index = (
        build_sample_rsid_index_from_vcf(Path(args.sample_vcf), args.bcftools)
        if args.sample_vcf
        else build_sample_rsid_index(report_json)
    )
    grouped = scan_gwas_matches(gwas_tsv, report_json, rsid_index, existing_terms)
    trait_count, manifest_rows = write_payloads(
        grouped,
        output_dir,
        report_json,
        gwas_tsv,
        args.min_risk_matches,
    )
    summary = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "input_report_json": str(report_json),
        "input_gwas_tsv": str(gwas_tsv),
        "sample_rsid_count": len(rsid_index),
        "input_sample_vcf": args.sample_vcf or None,
        "skipped_existing_gwas_priority_term_count": len(existing_terms),
        "auto_expanded_trait_count": trait_count,
        "traits": manifest_rows,
    }
    write_json(output_dir / "batch_summary.json", summary)
    print(f"Built {trait_count} auto-expanded GWAS trait evidence packets into {output_dir}")


if __name__ == "__main__":
    main()
