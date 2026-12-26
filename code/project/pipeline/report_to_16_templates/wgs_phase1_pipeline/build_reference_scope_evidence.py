from __future__ import annotations

import argparse
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(
        description="Build a current-sample evidence set with the same trait scope as a reference evidence directory."
    )
    result.add_argument("--reference-evidence-dir", required=True)
    result.add_argument("--curated-evidence-dir", required=True)
    result.add_argument("--current-gwas-evidence-dir", required=True)
    result.add_argument("--sample-id", required=True)
    result.add_argument("--sample-report", required=True)
    result.add_argument("--output-dir", required=True)
    return result


def evidence_files(path: Path) -> dict[str, Path]:
    suffix = "_evidence.json"
    return {item.name[: -len(suffix)]: item for item in path.glob(f"*{suffix}")}


def load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def write(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def safe_unmatched_payload(reference: dict[str, Any], sample_id: str, sample_report: str) -> dict[str, Any]:
    trait_id = str(reference.get("trait_id") or "")
    definition = dict(reference.get("trait_definition") or {})
    definition["risk_logic_note"] = (
        f"The reference trait remains in the report catalog, but {sample_id} has no exact GWAS "
        "risk/effect-allele match for this trait. This is not a low-risk claim."
    )
    source_records = reference.get("source_records") or {}
    gwas_records = list(source_records.get("gwas_top_records") or [])[:20]
    label = "insufficient_for_high_risk_call"
    return {
        "trait_id": trait_id,
        "trait_definition": definition,
        "summary": {
            "direct_annotation_hit_count": 0,
            "gwas_risk_allele_match_count": 0,
            "key_evidence_variant_count": 0,
            "gene_level_support_count": 0,
            "unique_gene_count": 0,
            "unique_rsid_count": 0,
            "source": "reference_trait_catalog_without_current_sample_match",
        },
        "assessment": {
            "assessment_label": label,
            "evidence_tier": "tier_4_insufficient_evidence",
            "evidence_score": 0,
            "high_confidence_direct_hit_count": 0,
            "moderate_direct_hit_count": 0,
            "carrier_evidence_count": 0,
            "valid_gwas_locus_count": 0,
            "authoritative_direct_hit_count": 0,
            "gwas_risk_allele_match_count": 0,
            "gene_level_support_count": 0,
            "decision_rule": "No individual-level tendency is reported without an exact sample rsID and risk/effect-allele match.",
            "why_this_label": f"{sample_id} 在该项目中没有检出可用于个体结论的精确风险/效应等位基因匹配。",
        },
        "evidence_chain": {
            "risk_definition": {
                "label_definition": {label: "No qualifying current-sample evidence is available for an individual-level call."},
                "rule_boundary": "Background GWAS literature does not establish that this sample carries the reported effect allele.",
                "clinical_boundary": "Evidence absence is not proof of low risk and is not a diagnosis.",
            },
            "assessment_explanation": {
                "why_this_label": f"保留参考报告项目目录，但未发现 {sample_id} 的精确风险等位基因匹配。",
                "gwas_risk_matches_used_for_call": [],
                "authoritative_direct_hits_used_for_call": [],
            },
        },
        "key_evidence_variants": [],
        "direct_annotation_hits": [],
        "gwas_sample_hits": [],
        "gene_support_rows": [],
        "source_records": {"gwas_top_records": gwas_records},
        "knowledge_base_validation": {
            "verdict": "pass",
            "verdict_reason": "通过：报告未将背景文献或旧样本位点提升为当前样本的遗传结论。",
            "source_checks": {
                "gwas_top_records": {
                    "status": "background_only_no_sample_match",
                    "matched_record_count": len(gwas_records),
                    "risk_allele_match_count": 0,
                },
                "sample_report": {
                    "status": "no_exact_risk_allele_match",
                    "sample_rsid_hit_count": 0,
                    "source_file": sample_report,
                },
            },
            "rule_checks": {
                "authoritative_direct_hit_count": 0,
                "gwas_risk_allele_match_count": 0,
                "gene_level_support_count": 0,
                "label_cap": label,
            },
            "traceability": {
                "key_evidence_variant_count": 0,
                "key_evidence_with_source_chain_count": 0,
                "source_json_has_exact_trait_term": bool(gwas_records),
                "source_json_has_sample_allele_match": False,
            },
            "manual_review_flags": [],
        },
        "quality_control": {
            "generated_by": "build_reference_scope_evidence.py",
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "input_report_json": sample_report,
            "reference_trait_preserved": True,
            "old_sample_specific_evidence_removed": True,
        },
    }


def main() -> None:
    args = parser().parse_args()
    reference = evidence_files(Path(args.reference_evidence_dir))
    curated = evidence_files(Path(args.curated_evidence_dir))
    current_gwas = evidence_files(Path(args.current_gwas_evidence_dir))
    output = Path(args.output_dir)
    output.mkdir(parents=True, exist_ok=True)
    for old in output.glob("*_evidence.json"):
        old.unlink()

    counts = {"curated": 0, "current_gwas": 0, "safe_unmatched": 0}
    for trait_id, reference_path in sorted(reference.items()):
        target = output / f"{trait_id}_evidence.json"
        source = curated.get(trait_id) or current_gwas.get(trait_id)
        if source:
            os.symlink(source, target)
            counts["curated" if trait_id in curated else "current_gwas"] += 1
        else:
            write(target, safe_unmatched_payload(load(reference_path), args.sample_id, args.sample_report))
            counts["safe_unmatched"] += 1

    write(
        output / "batch_summary.json",
        {
            "sample_id": args.sample_id,
            "reference_trait_count": len(reference),
            "output_trait_count": sum(counts.values()),
            "counts": counts,
            "current_gwas_extra_traits_not_in_reference": len(set(current_gwas) - set(reference)),
        },
    )
    print(json.dumps(counts, ensure_ascii=False))


if __name__ == "__main__":
    main()
