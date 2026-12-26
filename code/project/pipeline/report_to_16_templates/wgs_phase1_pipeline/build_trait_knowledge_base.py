from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Tuple

from knowledge_base_bundle import build_knowledge_base_bundle
from pipeline_utils import TEXT_READ_ENCODING, ensure_dir, write_json


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Materialize per-trait knowledge-base packages from validated evidence packets."
    )
    parser.add_argument(
        "--evidence-dir",
        required=True,
        help="Directory containing *_evidence.json files.",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory where trait/template knowledge-base packages will be written.",
    )
    return parser


def load_evidence_packets(evidence_dir: Path) -> List[Tuple[Path, Dict[str, Any]]]:
    packets: List[Tuple[Path, Dict[str, Any]]] = []
    for path in sorted(evidence_dir.glob("*_evidence.json")):
        payload = json.loads(path.read_text(encoding=TEXT_READ_ENCODING))
        packets.append((path, payload))
    return packets


def dedupe_preserve_order(values: Iterable[str]) -> List[str]:
    seen = set()
    deduped: List[str] = []
    for value in values:
        if not value:
            continue
        normalized = value.strip()
        if not normalized or normalized in seen:
            continue
        seen.add(normalized)
        deduped.append(normalized)
    return deduped


def build_source_statistics(source_records: Dict[str, List[Dict[str, Any]]]) -> Dict[str, Any]:
    stats: Dict[str, Any] = {}
    for source_name, rows in source_records.items():
        genes = dedupe_preserve_order(str(row.get("gene", "")).strip() for row in rows)
        rsids = dedupe_preserve_order(str(row.get("SNPS", "")).strip() for row in rows if row.get("SNPS"))
        diseases = dedupe_preserve_order(
            str(
                row.get("DISEASE/TRAIT")
                or row.get("phenotype")
                or row.get("hpo_name")
                or row.get("disease")
                or ""
            ).strip()
            for row in rows
        )
        stats[source_name] = {
            "record_count": len(rows),
            "unique_gene_count": len(genes),
            "unique_rsid_count": len(rsids),
            "unique_disease_term_count": len(diseases),
            "top_genes": genes[:20],
            "top_rsids": rsids[:20],
            "top_disease_terms": diseases[:20],
        }
    return stats


def build_variant_traceability(key_evidence_variants: List[Dict[str, Any]]) -> Dict[str, Any]:
    trace_rows: List[Dict[str, Any]] = []
    all_genes: List[str] = []
    all_rsids: List[str] = []
    for row in key_evidence_variants:
        gene = str(row.get("gene") or "").strip()
        rsid = str(row.get("rsid") or "").strip()
        all_genes.append(gene)
        all_rsids.append(rsid)
        trace_rows.append(
            {
                "variant_id": row.get("variant_id"),
                "gene": gene,
                "rsid": rsid,
                "chrom": row.get("chrom"),
                "pos": row.get("pos"),
                "ref": row.get("ref"),
                "alt": row.get("alt"),
                "evidence_type": row.get("evidence_type"),
                "evidence_role": row.get("evidence_role"),
                "causality_level": row.get("causality_level"),
                "clinvar_significance": row.get("clinvar_significance"),
                "matched_sources": row.get("matched_sources", {}),
                "source_chain": row.get("source_chain", []),
                "why_it_matters": row.get("why_it_matters"),
            }
        )
    return {
        "key_evidence_variant_count": len(key_evidence_variants),
        "unique_gene_count": len(dedupe_preserve_order(all_genes)),
        "unique_rsid_count": len(dedupe_preserve_order(all_rsids)),
        "rows": trace_rows,
    }


def build_trait_package(payload: Dict[str, Any]) -> Dict[str, Any]:
    trait_definition = payload.get("trait_definition", {})
    summary = payload.get("summary", {})
    assessment = payload.get("assessment", {})
    kb_validation = payload.get("knowledge_base_validation", {})
    source_records = payload.get("source_records", {})
    key_evidence_variants = payload.get("key_evidence_variants", [])

    return {
        "trait_id": payload.get("trait_id"),
        "trait_name_cn": trait_definition.get("trait_name_cn"),
        "trait_name_en": trait_definition.get("trait_name_en"),
        "target_scope": trait_definition.get("target_scope"),
        "candidate_templates": trait_definition.get("candidate_templates", []),
        "knowledge_base_role": {
            "generation_input": "Use knowledge_base_bundle as the trait-specific retrieval pack during template filling.",
            "validation_input": "Use the same knowledge_base_bundle again to reverse-check whether the final label and explanation stay inside evidence boundaries.",
        },
        "knowledge_base_bundle": build_knowledge_base_bundle(payload),
        "summary": summary,
        "assessment": assessment,
        "knowledge_base_validation": kb_validation,
        "source_statistics": build_source_statistics(source_records),
        "variant_traceability_summary": build_variant_traceability(key_evidence_variants),
    }


def build_trait_markdown(package: Dict[str, Any]) -> str:
    assessment = package.get("assessment", {})
    kb_validation = package.get("knowledge_base_validation", {})
    source_statistics = package.get("source_statistics", {})
    trace_summary = package.get("variant_traceability_summary", {})
    lines = [
        f"# {package.get('trait_name_cn')} / {package.get('trait_id')}",
        "",
        "## Trait Position",
        f"- English name: {package.get('trait_name_en')}",
        f"- Target scope: {package.get('target_scope')}",
        f"- Candidate templates: {', '.join(package.get('candidate_templates', []))}",
        "",
        "## Current Assessment",
        f"- Assessment label: {assessment.get('assessment_label')}",
        f"- Why this label: {assessment.get('why_this_label')}",
        f"- Knowledge-base verdict: {kb_validation.get('verdict')}",
        f"- Verdict reason: {kb_validation.get('verdict_reason')}",
        "",
        "## Traceability",
        f"- Key evidence variants: {trace_summary.get('key_evidence_variant_count')}",
        f"- Unique genes: {trace_summary.get('unique_gene_count')}",
        f"- Unique rsids: {trace_summary.get('unique_rsid_count')}",
        "",
        "## Source Statistics",
    ]
    for source_name, stats in source_statistics.items():
        lines.append(
            f"- {source_name}: records={stats.get('record_count')}, genes={stats.get('unique_gene_count')}, rsids={stats.get('unique_rsid_count')}, disease_terms={stats.get('unique_disease_term_count')}"
        )
    manual_flags = kb_validation.get("manual_review_flags", [])
    lines.extend(["", "## Manual Review Flags"])
    if manual_flags:
        lines.extend(f"- {flag}" for flag in manual_flags)
    else:
        lines.append("- none")
    return "\n".join(lines) + "\n"


def main() -> None:
    args = build_parser().parse_args()
    evidence_dir = Path(args.evidence_dir)
    output_dir = Path(args.output_dir)
    trait_dir = output_dir / "traits"
    template_dir = output_dir / "templates"
    ensure_dir(output_dir)
    ensure_dir(trait_dir)
    ensure_dir(template_dir)

    packets = load_evidence_packets(evidence_dir)
    if not packets:
        raise FileNotFoundError(f"No *_evidence.json files found in {evidence_dir}")

    trait_manifest_rows: List[Dict[str, Any]] = []
    template_index: Dict[str, List[Dict[str, Any]]] = defaultdict(list)

    for _, payload in packets:
        package = build_trait_package(payload)
        trait_id = str(package["trait_id"])
        kb_validation = package.get("knowledge_base_validation", {})
        source_records = payload.get("source_records", {})
        traceability = package.get("variant_traceability_summary", {})

        current_trait_dir = trait_dir / trait_id
        sources_dir = current_trait_dir / "sources"
        ensure_dir(current_trait_dir)
        ensure_dir(sources_dir)

        write_json(current_trait_dir / "knowledge_base.json", package)
        write_json(current_trait_dir / "variant_traceability.json", traceability)
        for source_name, rows in source_records.items():
            write_json(sources_dir / f"{source_name}.json", rows)
        (current_trait_dir / "README.md").write_text(build_trait_markdown(package), encoding="utf-8")

        trait_manifest_row = {
            "trait_id": trait_id,
            "trait_name_cn": package.get("trait_name_cn"),
            "trait_name_en": package.get("trait_name_en"),
            "candidate_templates": package.get("candidate_templates", []),
            "knowledge_base_dir": str(current_trait_dir),
            "knowledge_base_json": str(current_trait_dir / "knowledge_base.json"),
            "knowledge_base_readme": str(current_trait_dir / "README.md"),
            "knowledge_base_verdict": kb_validation.get("verdict"),
            "manual_review_flags": kb_validation.get("manual_review_flags", []),
            "key_evidence_variant_count": traceability.get("key_evidence_variant_count", 0),
        }
        trait_manifest_rows.append(trait_manifest_row)

        for template_name in package.get("candidate_templates", []):
            template_index[template_name].append(trait_manifest_row)

    template_manifest_rows: List[Dict[str, Any]] = []
    for template_name, rows in sorted(template_index.items()):
        current_template_dir = template_dir / template_name
        ensure_dir(current_template_dir)
        template_payload = {
            "template_name": template_name,
            "trait_count": len(rows),
            "traits": rows,
        }
        write_json(current_template_dir / "template_knowledge_base_index.json", template_payload)
        template_manifest_rows.append(
            {
                "template_name": template_name,
                "trait_count": len(rows),
                "template_knowledge_base_index": str(current_template_dir / "template_knowledge_base_index.json"),
            }
        )

    manifest = {
        "trait_count": len(trait_manifest_rows),
        "template_count": len(template_manifest_rows),
        "traits": trait_manifest_rows,
        "templates": template_manifest_rows,
    }
    write_json(output_dir / "knowledge_base_manifest.json", manifest)
    print(f"Built {len(trait_manifest_rows)} trait knowledge-base packages into {output_dir}")


if __name__ == "__main__":
    main()
