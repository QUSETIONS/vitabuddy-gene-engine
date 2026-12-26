from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent.parent
PIPELINE_DIR = Path(__file__).resolve().parent


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run template fill, merge, and demo assembly for one WGS case."
    )
    parser.add_argument("--case-root", required=True, help="Case root such as /mnt/userData/10010/wgs_phase1_outputs")
    parser.add_argument("--knowledge-base-manifest", required=True, help="Path to knowledge_base_manifest.json")
    parser.add_argument("--evidence-dir", required=True, help="Directory containing trait evidence packets")
    parser.add_argument("--fill-output-dir", required=True, help="Directory for template fill packets")
    parser.add_argument("--merge-output-dir", required=True, help="Directory for merged template summaries")
    parser.add_argument("--demo-output-dir", required=True, help="Directory for demo html/json outputs")
    parser.add_argument(
        "--rules-json",
        default=str(PIPELINE_DIR / "config" / "report_level_rules.json"),
        help="Path to report_level_rules.json",
    )
    parser.add_argument("--case-id", default="10010", help="Case id shown in the demo")
    parser.add_argument(
        "--llm-mode",
        choices=["off", "controlled"],
        default="off",
        help="Pass-through llm mode for template fill packets",
    )
    parser.add_argument(
        "--llm-api-key-env",
        default="DEEPSEEK_API_KEY",
        help="Environment variable name for the controlled LLM API key",
    )
    parser.add_argument(
        "--llm-model",
        default="deepseek-v4-flash",
        help="Model name for controlled template filling",
    )
    parser.add_argument(
        "--llm-provider",
        choices=["auto", "anthropic", "openai_compat"],
        default="openai_compat",
        help="LLM API protocol. Default uses an OpenAI-compatible GLM gateway.",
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
        help="Timeout in seconds for one LLM request",
    )
    parser.add_argument(
        "--llm-thinking",
        action="store_true",
        help="Enable provider thinking mode when supported during template filling",
    )
    parser.add_argument(
        "--persist-llm-review",
        action="store_true",
        help="Persist fresh LLM review outputs back to the evidence directory",
    )
    parser.add_argument(
        "--llm-max-traits",
        type=int,
        default=0,
        help="Maximum number of traits to send to LLM during template filling. 0 means no cap.",
    )
    return parser


def run_step(cmd: list[str]) -> None:
    print("RUN", " ".join(cmd))
    subprocess.run(cmd, check=True)


def main() -> None:
    args = build_parser().parse_args()
    python_exe = sys.executable

    fill_cmd = [
        python_exe,
        str(PIPELINE_DIR / "build_template_fill_packets.py"),
        "--knowledge-base-manifest",
        args.knowledge_base_manifest,
        "--case-root",
        args.case_root,
        "--evidence-dir",
        args.evidence_dir,
        "--output-dir",
        args.fill_output_dir,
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
        "--llm-max-traits",
        str(args.llm_max_traits),
    ]
    if args.llm_base_url:
        fill_cmd.extend(["--llm-base-url", args.llm_base_url])
    if args.llm_thinking:
        fill_cmd.append("--llm-thinking")
    if args.persist_llm_review:
        fill_cmd.append("--persist-llm-review")
    run_step(fill_cmd)

    merge_cmd = [
        python_exe,
        str(PIPELINE_DIR / "build_template_merge_summary.py"),
        "--fill-manifest",
        str(Path(args.fill_output_dir) / "template_fill_manifest.json"),
        "--rules-json",
        args.rules_json,
        "--output-dir",
        args.merge_output_dir,
    ]
    run_step(merge_cmd)

    demo_cmd = [
        python_exe,
        str(PIPELINE_DIR / "build_case_template_demo.py"),
        "--case-root",
        args.case_root,
        "--knowledge-base-manifest",
        args.knowledge_base_manifest,
        "--fill-manifest",
        str(Path(args.fill_output_dir) / "template_fill_manifest.json"),
        "--merge-summary",
        str(Path(args.merge_output_dir) / "final_template_merge_summary.json"),
        "--output-dir",
        args.demo_output_dir,
        "--case-id",
        args.case_id,
    ]
    run_step(demo_cmd)


if __name__ == "__main__":
    main()
