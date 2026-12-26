from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DEMO_LLM_API_KEY_ENV = "DEEPSEEK_API_KEY"
DEMO_LLM_MODEL = "deepseek-v4-flash"
DEMO_LLM_BASE_URL = "https://mydamoxing.cn"
DEMO_LLM_PROVIDER = "openai_compat"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run the 10010 WGS backend pipeline with one of two LLM plans."
    )
    parser.add_argument(
        "plan",
        nargs="?",
        choices=("advice", "full"),
        default="advice",
        help="advice: LLM only writes customer advice; full: controlled LLM fill review plus advice validation.",
    )
    parser.add_argument("--output-dir", type=Path, default=None, help="Optional output directory.")
    parser.add_argument(
        "--max-advice-items",
        type=int,
        default=None,
        help="Maximum final template items sent to the LLM advice step. Defaults: advice=1, full=2.",
    )
    parser.add_argument(
        "--max-fill-traits",
        type=int,
        default=16,
        help="Only for full mode: maximum traits reviewed by controlled LLM during template filling. Use 0 for all.",
    )
    parser.add_argument("--timeout-sec", type=int, default=240, help="Per-call LLM timeout.")
    parser.add_argument("--no-clean", action="store_true", help="Keep existing output directory contents.")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    output_dir = args.output_dir or ROOT / "outputs" / f"backend_demo_10010_{args.plan}"
    max_advice_items = args.max_advice_items
    if max_advice_items is None:
        max_advice_items = 1 if args.plan == "advice" else 2

    cmd = [
        sys.executable,
        str(ROOT / "wgs_phase1_pipeline" / "run_backend_analysis_demo.py"),
        "--llm-plan",
        args.plan,
        "--output-dir",
        str(output_dir),
        "--llm-timeout-sec",
        str(args.timeout_sec),
        "--llm-advice-max-items",
        str(max_advice_items),
        "--llm-provider",
        DEMO_LLM_PROVIDER,
        "--llm-api-key-env",
        DEMO_LLM_API_KEY_ENV,
        "--llm-model",
        DEMO_LLM_MODEL,
        "--llm-base-url",
        DEMO_LLM_BASE_URL,
    ]
    if args.plan == "full":
        cmd.extend(["--llm-max-traits", str(args.max_fill_traits)])
    if args.no_clean:
        cmd.append("--no-clean")

    print("RUN", " ".join(cmd))
    return subprocess.call(cmd, cwd=str(ROOT))


if __name__ == "__main__":
    raise SystemExit(main())
