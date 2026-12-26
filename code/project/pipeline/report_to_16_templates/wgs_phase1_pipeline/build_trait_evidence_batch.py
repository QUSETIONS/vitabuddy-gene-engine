from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import List

from pipeline_utils import TEXT_READ_ENCODING, ensure_dir, write_json


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build evidence packets for multiple trait ids.")
    parser.add_argument("--trait-config", required=True, help="Path to trait_definitions.json")
    parser.add_argument("--report-json", required=True, help="Path to 10010_report.json")
    parser.add_argument("--gwas-tsv", required=True, help="Path to GWAS catalog TSV")
    parser.add_argument("--genemap2", required=True, help="Path to OMIM genemap2.txt")
    parser.add_argument("--morbidmap", required=True, help="Path to OMIM morbidmap.txt")
    parser.add_argument("--mim2gene", default="", help="Path to OMIM mim2gene.txt")
    parser.add_argument("--mim-titles", default="", help="Path to OMIM mimTitles.txt")
    parser.add_argument("--phenotype-to-genes", required=True, help="Path to phenotype_to_genes.txt")
    parser.add_argument("--ctd-parquet", required=True, help="Path to CTD human_gene_disease.parquet")
    parser.add_argument("--output-dir", required=True, help="Directory for per-trait evidence outputs")
    parser.add_argument(
        "--trait-ids",
        default="",
        help="Comma-separated trait ids to run. Defaults to all trait ids from the config.",
    )
    parser.add_argument(
        "--llm-mode",
        choices=["off", "controlled"],
        default="off",
        help="Whether to run controlled LLM generation and validation for each trait.",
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


def load_trait_ids(path: Path, trait_ids_arg: str) -> List[str]:
    payload = json.loads(path.read_text(encoding=TEXT_READ_ENCODING))
    if trait_ids_arg.strip():
        trait_ids = [part.strip() for part in trait_ids_arg.split(",") if part.strip()]
    else:
        trait_ids = list(payload.keys())
    missing = [trait_id for trait_id in trait_ids if trait_id not in payload]
    if missing:
        missing_blob = ", ".join(missing)
        raise KeyError(f"Trait ids not found in config: {missing_blob}")
    return trait_ids


def main() -> None:
    args = build_parser().parse_args()
    trait_config = Path(args.trait_config)
    output_dir = Path(args.output_dir)
    ensure_dir(output_dir)
    script_path = Path(__file__).with_name("build_trait_evidence.py")
    trait_ids = load_trait_ids(trait_config, args.trait_ids)

    batch_rows = []
    for trait_id in trait_ids:
        command = [
            sys.executable,
            str(script_path),
            "--trait-id",
            trait_id,
            "--trait-config",
            str(trait_config),
            "--report-json",
            args.report_json,
            "--gwas-tsv",
            args.gwas_tsv,
            "--genemap2",
            args.genemap2,
            "--morbidmap",
            args.morbidmap,
            "--mim2gene",
            args.mim2gene,
            "--mim-titles",
            args.mim_titles,
            "--phenotype-to-genes",
            args.phenotype_to_genes,
            "--ctd-parquet",
            args.ctd_parquet,
            "--output-dir",
            str(output_dir),
            "--llm-mode",
            args.llm_mode,
            "--llm-api-key-env",
            args.llm_api_key_env,
            "--llm-model",
            args.llm_model,
            "--llm-provider",
            args.llm_provider,
            "--llm-timeout-sec",
            str(args.llm_timeout_sec),
        ]
        if args.llm_base_url:
            command.extend(["--llm-base-url", args.llm_base_url])
        if args.llm_thinking:
            command.append("--llm-thinking")
        subprocess.run(command, check=True)
        evidence_path = output_dir / f"{trait_id}_evidence.json"
        evidence = json.loads(evidence_path.read_text(encoding=TEXT_READ_ENCODING))
        assessment = evidence.get("assessment", {})
        summary = evidence.get("summary", {})
        trait_definition = evidence.get("trait_definition", {})
        kb_validation = evidence.get("knowledge_base_validation", {})
        batch_rows.append(
            {
                "trait_id": trait_id,
                "trait_name_cn": trait_definition.get("trait_name_cn"),
                "candidate_templates": trait_definition.get("candidate_templates", []),
                "assessment_label": assessment.get("assessment_label"),
                "knowledge_base_verdict": kb_validation.get("verdict"),
                "knowledge_base_verdict_reason": kb_validation.get("verdict_reason"),
                "knowledge_base_manual_review_flags": kb_validation.get("manual_review_flags", []),
                "authoritative_direct_hit_count": assessment.get("authoritative_direct_hit_count", 0),
                "gwas_risk_allele_match_count": assessment.get("gwas_risk_allele_match_count", 0),
                "direct_annotation_hit_count": summary.get("direct_annotation_hit_count", 0),
                "gwas_sample_hit_count": summary.get("gwas_sample_hit_count", 0),
                "key_evidence_variant_count": len(evidence.get("key_evidence_variants", [])),
                "json_path": str(evidence_path),
            }
        )

    summary_path = output_dir / "batch_summary.json"
    verdict_counts = {}
    for row in batch_rows:
        verdict = row.get("knowledge_base_verdict") or "missing"
        verdict_counts[verdict] = verdict_counts.get(verdict, 0) + 1
    write_json(
        summary_path,
        {
            "trait_count": len(batch_rows),
            "knowledge_base_verdict_counts": verdict_counts,
            "traits": batch_rows,
        },
    )
    print(f"Built {len(batch_rows)} trait evidence packets into {output_dir}")


if __name__ == "__main__":
    main()
