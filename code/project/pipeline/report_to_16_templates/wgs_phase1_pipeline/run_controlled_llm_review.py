from __future__ import annotations

import argparse
from pathlib import Path

from llm_controlled_evidence import (
    attach_llm_results,
    load_json_file,
    resolve_controlled_llm_api_key,
    run_controlled_llm,
)
from pipeline_utils import write_json


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the controlled LLM review on an existing evidence JSON.")
    parser.add_argument("--input", required=True, help="Path to *_evidence.json")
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


def main() -> None:
    args = build_parser().parse_args()
    api_key = resolve_controlled_llm_api_key(args.llm_api_key_env)
    if not api_key:
        raise RuntimeError(f"Environment variable {args.llm_api_key_env} is empty.")

    input_path = Path(args.input)
    payload = load_json_file(input_path)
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
    llm_path = attach_llm_results(input_path, payload, llm_result)
    payload["llm_controlled_review_path"] = str(llm_path)
    write_json(input_path, payload)
    print(f"Wrote {llm_path}")
    print(f"Updated {input_path}")


if __name__ == "__main__":
    main()
