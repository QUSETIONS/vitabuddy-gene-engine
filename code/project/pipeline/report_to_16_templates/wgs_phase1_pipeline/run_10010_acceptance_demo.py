from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import time
from collections.abc import Mapping
from pathlib import Path
from typing import Any, cast


PROJECT_ROOT = Path(__file__).resolve().parent.parent
PIPELINE_DIR = Path(__file__).resolve().parent
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "outputs" / "acceptance_demo_10010"
DEFAULT_RUN_ROOT = DEFAULT_OUTPUT_DIR / "full_pipeline_run"

DEFAULT_TEMPLATE_NAMES = [
    "遗传性疾病",
    "健康风险",
    "遗传倾向",
    "皮肤特性",
    "营养代谢",
    "体检分析助手",
    "感染抗性",
    "运动基因",
    "药物指南",
    "全基因组WGS",
    "暴露风险",
    "饮食偏好",
    "研究项目",
    "心理特质",
    "遗传特征",
    "生活指导",
]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run the 10010 acceptance demo. By default this re-runs the full local "
            "pipeline from data/10010_report.json through normalization, chunking, "
            "routing, stage5 summary, template filling, merge, demo assembly, and web audit."
        )
    )
    parser.add_argument("--project-root", default=str(PROJECT_ROOT), help="WGS phase-1 project root.")
    parser.add_argument(
        "--input-json",
        default=str(PROJECT_ROOT / "data" / "10010_report.json"),
        help="Source 10010 report JSON to process from the beginning.",
    )
    parser.add_argument(
        "--output-dir",
        default=str(DEFAULT_OUTPUT_DIR),
        help="Directory for the acceptance report.",
    )
    parser.add_argument(
        "--run-root",
        default=str(DEFAULT_RUN_ROOT),
        help="Fresh full-pipeline run directory used when --reuse-existing is not set.",
    )
    parser.add_argument(
        "--knowledge-base-manifest",
        default=str(PROJECT_ROOT / "outputs" / "knowledge_bases_all_expanded" / "knowledge_base_manifest.json"),
        help="Knowledge-base manifest used as generation input and validation input.",
    )
    parser.add_argument(
        "--evidence-dir",
        default=str(PROJECT_ROOT / "outputs" / "trait_evidence_all_expanded"),
        help="Directory containing trait evidence packets used by template filling.",
    )
    parser.add_argument(
        "--keyword-map",
        default=str(PIPELINE_DIR / "config" / "template_keyword_map.json"),
        help="Keyword map for variant-to-template routing.",
    )
    parser.add_argument("--chunk-size", type=int, default=5000, help="Variants per chunk.")
    parser.add_argument(
        "--keep-all",
        action="store_true",
        help="Keep every normalized variant instead of prefiltering to interpretation signals.",
    )
    parser.add_argument(
        "--reuse-existing",
        action="store_true",
        help="Fast mode: do not rerun 10010 processing; only rebuild/read the existing demo outputs.",
    )
    parser.add_argument(
        "--skip-site-rebuild",
        action="store_true",
        help="Only relevant with --reuse-existing; skip rebuilding outputs/web_demo_10010.",
    )
    parser.add_argument(
        "--no-clean",
        action="store_true",
        help="Do not delete the run-root before a full rerun.",
    )
    parser.add_argument("--sample-items-per-template", type=int, default=2)
    parser.add_argument("--llm-mode", choices=["off", "controlled"], default="off")
    parser.add_argument("--llm-api-key-env", default="DEEPSEEK_API_KEY")
    parser.add_argument("--llm-model", default="deepseek-v4-flash")
    parser.add_argument(
        "--llm-provider",
        choices=["auto", "anthropic", "openai_compat"],
        default="anthropic",
    )
    parser.add_argument("--llm-base-url", default=None)
    parser.add_argument("--llm-timeout-sec", type=int, default=180)
    parser.add_argument("--llm-thinking", action="store_true")
    parser.add_argument("--persist-llm-review", action="store_true")
    parser.add_argument(
        "--llm-max-traits",
        type=int,
        default=0,
        help="Maximum number of traits to send to LLM during this acceptance run. 0 means no cap.",
    )
    parser.add_argument(
        "--cost-input-per-1m-tokens",
        type=float,
        default=0.0,
        help="Optional input-token price for cost estimation.",
    )
    parser.add_argument(
        "--cost-output-per-1m-tokens",
        type=float,
        default=0.0,
        help="Optional output-token price for cost estimation.",
    )
    return parser


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def safe_int(value: Any) -> int:
    if isinstance(value, bool):
        return int(value)
    if isinstance(value, int | float | str):
        try:
            return int(value)
        except ValueError:
            return 0
    return 0


def safe_text(value: Any, fallback: str = "") -> str:
    return value if isinstance(value, str) else fallback


def shorten(text: Any, limit: int = 170) -> str:
    raw = safe_text(text).strip().replace("\n", " ")
    if len(raw) <= limit:
        return raw
    return raw[: limit - 1].rstrip() + "…"


def list_preview(values: Any, limit: int = 6) -> str:
    if not isinstance(values, list):
        return "无"
    filtered = [str(value) for value in values if value not in (None, "")]
    if not filtered:
        return "无"
    suffix = f" 等 {len(filtered)} 项" if len(filtered) > limit else ""
    return "、".join(filtered[:limit]) + suffix


def dict_preview(values: Any) -> str:
    if not isinstance(values, Mapping) or not values:
        return "无"
    return "；".join(f"{key}: {value}" for key, value in values.items())


def file_status(path: Path) -> dict[str, Any]:
    return {
        "path": str(path),
        "exists": path.exists(),
        "bytes": path.stat().st_size if path.exists() else 0,
    }


def reset_run_root(run_root: Path, project_root: Path) -> None:
    resolved = run_root.resolve()
    project_resolved = project_root.resolve()
    try:
        resolved.relative_to(project_resolved)
    except ValueError as exc:
        raise ValueError(f"Refusing to clean run-root outside project: {resolved}") from exc
    if resolved.exists():
        shutil.rmtree(resolved)
    resolved.mkdir(parents=True, exist_ok=True)


def run_command(cmd: list[str], cwd: Path, step_name: str, outputs: list[Path] | None = None) -> dict[str, Any]:
    started = time.perf_counter()
    print("RUN", " ".join(cmd))
    subprocess.run(cmd, cwd=str(cwd), check=True)
    elapsed = time.perf_counter() - started
    return {
        "step": step_name,
        "command": " ".join(cmd),
        "elapsed_seconds": round(elapsed, 3),
        "outputs": [str(path) for path in outputs or []],
    }


def collect_template_names(project_root: Path, kb_manifest: dict[str, Any]) -> list[str]:
    names: list[str] = []
    demo_data = project_root / "outputs" / "demo_case_10010" / "case_template_demo_data.json"
    if demo_data.exists():
        payload = load_json(demo_data)
        for row in payload.get("templates", []):
            name = safe_text(row.get("template_name")) if isinstance(row, Mapping) else ""
            if name and name not in names:
                names.append(name)
    for row in kb_manifest.get("templates", []):
        name = safe_text(row.get("template_name")) if isinstance(row, Mapping) else ""
        if name and name not in names:
            names.append(name)
    for name in DEFAULT_TEMPLATE_NAMES:
        if name not in names:
            names.append(name)
    return names


def build_template_catalog(
    *,
    project_root: Path,
    kb_manifest_path: Path,
    output_path: Path,
) -> dict[str, Any]:
    kb_manifest = load_json(kb_manifest_path)
    template_names = collect_template_names(project_root, kb_manifest)
    items_by_template: dict[str, list[dict[str, Any]]] = {name: [] for name in template_names}

    for trait in kb_manifest.get("traits", []):
        if not isinstance(trait, Mapping):
            continue
        aliases = [
            safe_text(trait.get("trait_id")),
            safe_text(trait.get("trait_name_cn")),
            safe_text(trait.get("trait_name_en")),
        ]
        aliases = [alias for alias in aliases if alias]
        candidate_templates = trait.get("candidate_templates", [])
        if not isinstance(candidate_templates, list):
            candidate_templates = []
        for template_name in candidate_templates:
            if template_name not in items_by_template:
                items_by_template[str(template_name)] = []
            items_by_template[str(template_name)].append(
                {
                    "template_name": str(template_name),
                    "section_name": str(template_name),
                    "item_name": aliases[1] if len(aliases) > 1 else aliases[0] if aliases else str(template_name),
                    "item_aliases": aliases,
                    "item_type": "knowledge_base_trait",
                }
            )

    templates = []
    for template_name in template_names:
        items = items_by_template.get(template_name, [])
        if not items:
            items = [
                {
                    "template_name": template_name,
                    "section_name": template_name,
                    "item_name": template_name,
                    "item_aliases": [template_name],
                    "item_type": "template_placeholder",
                }
            ]
        templates.append(
            {
                "template_name": template_name,
                "template_file": "",
                "template_aliases": [template_name],
                "item_count": len(items),
                "items": items,
            }
        )

    catalog = {"template_count": len(templates), "templates": templates}
    write_json(output_path, catalog)
    return catalog


def collect_token_usage(node: Any) -> dict[str, int]:
    totals = {
        "llm_call_count": 0,
        "prompt_tokens": 0,
        "completion_tokens": 0,
        "total_tokens": 0,
    }

    def walk(value: Any) -> None:
        if isinstance(value, Mapping):
            skip_current_usage = (
                isinstance(value.get("generation"), Mapping)
                and isinstance(value.get("validation"), Mapping)
                and any(key in value for key in ("prompt_tokens", "input_tokens", "total_tokens"))
            )
            lower_keys = {str(key).lower(): key for key in value}
            has_usage_key = any("token" in key or key == "usage" for key in lower_keys)
            if (
                not skip_current_usage
                and has_usage_key
                and any(alias in lower_keys for alias in ("prompt_tokens", "input_tokens", "total_tokens"))
            ):
                totals["llm_call_count"] += 1
            for target, aliases in {
                "prompt_tokens": ["prompt_tokens", "input_tokens"],
                "completion_tokens": ["completion_tokens", "output_tokens"],
                "total_tokens": ["total_tokens"],
            }.items():
                if skip_current_usage:
                    continue
                for alias in aliases:
                    original_key = lower_keys.get(alias)
                    if original_key is not None:
                        totals[target] += safe_int(value.get(original_key))
            for child in value.values():
                walk(child)
        elif isinstance(value, list):
            for child in value:
                walk(child)

    walk(node)
    if totals["total_tokens"] == 0:
        totals["total_tokens"] = totals["prompt_tokens"] + totals["completion_tokens"]
    return totals


def collect_token_usage_from_paths(paths: list[Path]) -> dict[str, int]:
    totals = {
        "llm_call_count": 0,
        "prompt_tokens": 0,
        "completion_tokens": 0,
        "total_tokens": 0,
    }
    for path in paths:
        if path.is_dir():
            candidates = sorted(path.rglob("*.json"))
        elif path.exists():
            candidates = [path]
        else:
            candidates = []
        for candidate in candidates:
            try:
                usage = collect_token_usage(load_json(candidate))
            except Exception:
                continue
            for key in totals:
                totals[key] += usage[key]
    if totals["total_tokens"] == 0:
        totals["total_tokens"] = totals["prompt_tokens"] + totals["completion_tokens"]
    return totals


def estimate_cost(token_usage: dict[str, int], input_price: float, output_price: float) -> dict[str, Any]:
    input_cost = token_usage["prompt_tokens"] * input_price / 1_000_000
    output_cost = token_usage["completion_tokens"] * output_price / 1_000_000
    return {
        "input_price_per_1m_tokens": input_price,
        "output_price_per_1m_tokens": output_price,
        "estimated_input_cost": round(input_cost, 6),
        "estimated_output_cost": round(output_cost, 6),
        "estimated_total_cost": round(input_cost + output_cost, 6),
        "currency": "USD",
        "note": "Cost is zero when llm_mode=off or when no token usage is emitted by the provider wrapper.",
    }


def run_full_pipeline(args: argparse.Namespace, project_root: Path) -> dict[str, Any]:
    run_root = Path(args.run_root).resolve()
    if not args.no_clean:
        reset_run_root(run_root, project_root)
    else:
        run_root.mkdir(parents=True, exist_ok=True)

    input_dir = run_root / "stage0_inputs"
    stage1_dir = run_root / "stage1_normalized"
    stage2_dir = run_root / "stage2_chunks"
    stage4_dir = run_root / "stage4_routed"
    stage5_dir = run_root / "stage5_summary"
    fill_dir = run_root / "template_fill_packets"
    merge_dir = run_root / "template_merge_summary"
    demo_dir = run_root / "demo_case_10010"
    web_dir = run_root / "web_demo_10010"
    input_dir.mkdir(parents=True, exist_ok=True)

    input_json = Path(args.input_json).resolve()
    kb_manifest = Path(args.knowledge_base_manifest).resolve()
    evidence_dir = Path(args.evidence_dir).resolve()
    keyword_map = Path(args.keyword_map).resolve()
    template_catalog = input_dir / "template_catalog.json"

    build_template_catalog(project_root=project_root, kb_manifest_path=kb_manifest, output_path=template_catalog)
    write_json(
        input_dir / "run_settings.json",
        {
            "input_json": str(input_json),
            "knowledge_base_manifest": str(kb_manifest),
            "evidence_dir": str(evidence_dir),
            "keyword_map": str(keyword_map),
            "chunk_size": args.chunk_size,
            "keep_all": bool(args.keep_all),
            "llm_mode": args.llm_mode,
            "llm_model": args.llm_model,
            "llm_timeout_sec": args.llm_timeout_sec,
        },
    )

    steps: list[dict[str, Any]] = []
    normalize_cmd = [
        sys.executable,
        str(PIPELINE_DIR / "parse_and_normalize_10010.py"),
        "--input",
        str(input_json),
        "--output-dir",
        str(stage1_dir),
    ]
    if args.keep_all:
        normalize_cmd.append("--keep-all")
    steps.append(
        run_command(
            normalize_cmd,
            project_root,
            "stage1_parse_and_normalize_10010",
            [stage1_dir / "variants.jsonl", stage1_dir / "variants_stats.json"],
        )
    )

    steps.append(
        run_command(
            [
                sys.executable,
                str(PIPELINE_DIR / "build_chunks.py"),
                "--input",
                str(stage1_dir / "variants.jsonl"),
                "--output-dir",
                str(stage2_dir),
                "--chunk-size",
                str(args.chunk_size),
            ],
            project_root,
            "stage2_build_chunks",
            [stage2_dir / "chunk_manifest.json"],
        )
    )

    steps.append(
        run_command(
            [
                sys.executable,
                str(PIPELINE_DIR / "route_variants_to_templates.py"),
                "--input",
                str(stage1_dir / "variants.jsonl"),
                "--template-catalog",
                str(template_catalog),
                "--keyword-map",
                str(keyword_map),
                "--output-dir",
                str(stage4_dir),
            ],
            project_root,
            "stage4_route_variants_to_templates",
            [stage4_dir / "routing_summary.json", stage4_dir / "unmatched_variants.jsonl"],
        )
    )

    steps.append(
        run_command(
            [
                sys.executable,
                str(PIPELINE_DIR / "summarize_template_evidence.py"),
                "--input-dir",
                str(stage4_dir / "template_evidence"),
                "--output-dir",
                str(stage5_dir),
            ],
            project_root,
            "stage5_summarize_template_evidence",
            [stage5_dir / "summary_index.json"],
        )
    )

    case_cmd = [
        sys.executable,
        str(PIPELINE_DIR / "run_case_template_pipeline.py"),
        "--case-root",
        str(run_root),
        "--knowledge-base-manifest",
        str(kb_manifest),
        "--evidence-dir",
        str(evidence_dir),
        "--fill-output-dir",
        str(fill_dir),
        "--merge-output-dir",
        str(merge_dir),
        "--demo-output-dir",
        str(demo_dir),
        "--case-id",
        "10010",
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
        case_cmd.extend(["--llm-base-url", args.llm_base_url])
    if args.llm_thinking:
        case_cmd.append("--llm-thinking")
    if args.persist_llm_review:
        case_cmd.append("--persist-llm-review")
    steps.append(
        run_command(
            case_cmd,
            project_root,
            "stage6_template_fill_merge_demo",
            [
                fill_dir / "template_fill_manifest.json",
                merge_dir / "final_template_merge_summary.json",
                demo_dir / "case_template_demo_data.json",
            ],
        )
    )

    steps.append(
        run_command(
            [
                sys.executable,
                str(PIPELINE_DIR / "build_web_demo_site.py"),
                "--template-demo-dir",
                str(demo_dir),
                "--output-dir",
                str(web_dir),
            ],
            project_root,
            "stage7_build_web_demo_site",
            [web_dir / "template_audit.html", web_dir / "template_audit_summary.json"],
        )
    )

    return {
        "run_mode": "full_rerun",
        "run_root": run_root,
        "input_json": input_json,
        "knowledge_base_manifest": kb_manifest,
        "evidence_dir": evidence_dir,
        "template_catalog": template_catalog,
        "stage1_stats": stage1_dir / "variants_stats.json",
        "stage2_manifest": stage2_dir / "chunk_manifest.json",
        "routing_summary": stage4_dir / "routing_summary.json",
        "stage5_summary_index": stage5_dir / "summary_index.json",
        "demo_data": demo_dir / "case_template_demo_data.json",
        "web_dir": web_dir,
        "audit_summary": web_dir / "template_audit_summary.json",
        "audit_page": web_dir / "template_audit.html",
        "fill_manifest": fill_dir / "template_fill_manifest.json",
        "merge_summary": merge_dir / "final_template_merge_summary.json",
        "token_scan_paths": [fill_dir, evidence_dir],
        "steps": steps,
    }


def reuse_existing_outputs(args: argparse.Namespace, project_root: Path) -> dict[str, Any]:
    steps: list[dict[str, Any]] = []
    web_dir = project_root / "outputs" / "web_demo_10010"
    if not args.skip_site_rebuild:
        steps.append(
            run_command(
                [
                    sys.executable,
                    str(PIPELINE_DIR / "build_web_demo_site.py"),
                    "--template-demo-dir",
                    str(project_root / "outputs" / "demo_case_10010"),
                    "--output-dir",
                    str(web_dir),
                ],
                project_root,
                "reuse_existing_build_web_demo_site",
                [web_dir / "template_audit.html", web_dir / "template_audit_summary.json"],
            )
        )
    return {
        "run_mode": "reuse_existing",
        "run_root": project_root / "outputs",
        "input_json": Path(args.input_json).resolve(),
        "knowledge_base_manifest": project_root / "outputs" / "knowledge_bases_validated_all" / "knowledge_base_manifest.json",
        "evidence_dir": project_root / "outputs" / "trait_evidence_validated_all",
        "template_catalog": None,
        "stage1_stats": None,
        "stage2_manifest": None,
        "routing_summary": None,
        "stage5_summary_index": None,
        "demo_data": project_root / "outputs" / "demo_case_10010" / "case_template_demo_data.json",
        "web_dir": web_dir,
        "audit_summary": web_dir / "template_audit_summary.json",
        "audit_page": web_dir / "template_audit.html",
        "fill_manifest": project_root / "outputs" / "template_fill_packets_validated_all" / "template_fill_manifest.json",
        "merge_summary": project_root / "outputs" / "template_merge_summary_validated_all" / "final_template_merge_summary.json",
        "token_scan_paths": [project_root / "outputs" / "template_fill_packets_validated_all"],
        "steps": steps,
    }


def extract_summary_counts(audit_summary: dict[str, Any], full_paths: dict[str, Any]) -> dict[str, Any]:
    summary = audit_summary.get("summary", {})
    if not isinstance(summary, Mapping):
        summary = {}
    counts: dict[str, Any] = {
        "template_count": safe_int(summary.get("template_count")),
        "direct_knowledge_base_template_count": safe_int(summary.get("direct_knowledge_base_template_count")),
        "bridge_template_count": safe_int(summary.get("bridge_template_count")),
        "missing_template_count": safe_int(summary.get("missing_template_count")),
        "stage1_total_variant_count": safe_int(summary.get("stage1_total_variant_count")),
        "stage1_filtered_variant_count": safe_int(summary.get("stage1_filtered_variant_count")),
        "stage2_chunk_count": safe_int(summary.get("stage2_chunk_count")),
        "stage4_unmatched_variant_count": safe_int(summary.get("stage4_unmatched_variant_count")),
        "knowledge_base_trait_count": safe_int(summary.get("knowledge_base_trait_count")),
        "knowledge_base_template_count": safe_int(summary.get("knowledge_base_template_count")),
    }
    stage1_stats = full_paths.get("stage1_stats")
    stage2_manifest = full_paths.get("stage2_manifest")
    routing_summary = full_paths.get("routing_summary")
    if isinstance(stage1_stats, Path) and stage1_stats.exists():
        stats = load_json(stage1_stats)
        counts["stage1_total_variant_count"] = safe_int(stats.get("scanned_variant_count"))
        counts["stage1_filtered_variant_count"] = safe_int(stats.get("retained_variant_count"))
    if isinstance(stage2_manifest, Path) and stage2_manifest.exists():
        manifest = load_json(stage2_manifest)
        counts["stage2_chunk_count"] = safe_int(manifest.get("chunk_count"))
    if isinstance(routing_summary, Path) and routing_summary.exists():
        routing = load_json(routing_summary)
        counts["stage4_unmatched_variant_count"] = safe_int(routing.get("unmatched_variant_count"))
    return counts


def build_template_rows(audit_summary: dict[str, Any], sample_items_per_template: int) -> list[dict[str, Any]]:
    rows = audit_summary.get("rows", [])
    if not isinstance(rows, list):
        return []
    template_rows: list[dict[str, Any]] = []
    for row_obj in rows:
        if not isinstance(row_obj, Mapping):
            continue
        items = row_obj.get("items_preview")
        if not isinstance(items, list):
            items = []
        template_rows.append(
            {
                "index": safe_int(row_obj.get("index")),
                "template_name": safe_text(row_obj.get("template_name")),
                "status_label": safe_text(row_obj.get("status_label")),
                "variant_count": safe_int(row_obj.get("variant_count")),
                "gene_count": safe_int(row_obj.get("gene_count")),
                "rsid_count": safe_int(row_obj.get("rsid_count")),
                "item_count": safe_int(row_obj.get("item_count")),
                "evidence_types": row_obj.get("evidence_types", {}),
                "matched_topics": row_obj.get("matched_topics", []),
                "genes_preview": row_obj.get("genes_preview", []),
                "rsids_preview": row_obj.get("rsids_preview", []),
                "template_fill_packet": safe_text(row_obj.get("template_fill_packet")),
                "template_validation_packet": safe_text(row_obj.get("template_validation_packet")),
                "merge_highest_display_level": safe_text(row_obj.get("merge_highest_display_level")),
                "merge_additive_points": safe_int(row_obj.get("merge_additive_points")),
                "merge_reuse_passed": bool(row_obj.get("merge_reuse_passed")),
                "sample_items": items[:sample_items_per_template],
            }
        )
    return template_rows


def build_report(
    *,
    project_root: Path,
    output_dir: Path,
    full_paths: dict[str, Any],
    required_files: list[dict[str, Any]],
    audit_summary: dict[str, Any],
    fill_manifest: dict[str, Any],
    merge_summary: dict[str, Any],
    elapsed_seconds: float,
    token_usage: dict[str, int],
    cost_estimate: dict[str, Any],
    sample_items_per_template: int,
) -> tuple[dict[str, Any], str]:
    template_rows = build_template_rows(audit_summary, sample_items_per_template)
    counts = extract_summary_counts(audit_summary, full_paths)
    llm_mode = safe_text(fill_manifest.get("llm_mode"), "unknown")
    if llm_mode == "off":
        token_usage = {"llm_call_count": 0, "prompt_tokens": 0, "completion_tokens": 0, "total_tokens": 0}
        cost_estimate = estimate_cost(token_usage, cost_estimate["input_price_per_1m_tokens"], cost_estimate["output_price_per_1m_tokens"])

    step_timings = full_paths.get("steps", [])
    total_step_seconds = round(sum(float(step.get("elapsed_seconds", 0.0)) for step in step_timings), 3)
    counts.update(
        {
            "llm_mode": llm_mode,
            "token_usage": token_usage,
            "cost_estimate": cost_estimate,
            "manual_review_queue_count": safe_int(merge_summary.get("manual_review_queue_count")),
            "knowledge_base_used_twice_required": bool(merge_summary.get("knowledge_base_used_twice_required")),
        }
    )

    input_contract = [
        {
            "name": "10010 原始输入",
            "path": str(full_paths["input_json"]),
            "role": "从这里开始重新解析、归一化、筛选可解释变异。",
        },
        {
            "name": "模板路由目录",
            "path": str(full_paths.get("template_catalog") or "reuse_existing"),
            "role": "定义 16 个模板及知识库 trait 别名，用于路由证据。",
        },
        {
            "name": "模板知识库",
            "path": str(full_paths["knowledge_base_manifest"]),
            "role": "第一次用于生成/填充模板，第二次用于后续验证复用。",
        },
        {
            "name": "trait evidence",
            "path": str(full_paths["evidence_dir"]),
            "role": "知识库条目的真实证据包，包含基因、rsID、来源和解释边界。",
        },
    ]

    output_contract = [
        {"name": "stage1 归一化", "path": str(full_paths.get("stage1_stats") or "reuse_existing")},
        {"name": "stage2 分块", "path": str(full_paths.get("stage2_manifest") or "reuse_existing")},
        {"name": "stage4 路由", "path": str(full_paths.get("routing_summary") or "reuse_existing")},
        {"name": "stage5 模板摘要", "path": str(full_paths.get("stage5_summary_index") or "reuse_existing")},
        {"name": "模板填充清单", "path": str(full_paths["fill_manifest"])},
        {"name": "模板合并判断", "path": str(full_paths["merge_summary"])},
        {"name": "可测 demo 数据", "path": str(full_paths["demo_data"])},
        {"name": "网页审计页", "path": str(full_paths["audit_page"])},
    ]

    boundary_notes = [
        "默认模式是真实重跑：从 data/10010_report.json 开始生产新的 stage1/stage2/stage4/stage5/template/demo/web 输出。",
        "模板项进入报告至少要有路由证据和知识库输入证据；后续还会用同一知识库做验证证据。",
        "bridge/桥接解释只能说明现有知识库与该模板路由结果发生基因或 rsID 层面的重叠，不能冒充直接疾病因果结论。",
        "llm_mode=off 时 token 和成本为 0；如开启 controlled，报告会扫描输出中的 token usage 字段并按给定单价估算成本。",
    ]

    payload = {
        "generated_at_epoch": int(time.time()),
        "project_root": str(project_root),
        "run_mode": full_paths["run_mode"],
        "run_root": str(full_paths["run_root"]),
        "elapsed_seconds": round(elapsed_seconds, 3),
        "total_step_seconds": total_step_seconds,
        "step_timings": step_timings,
        "required_files": required_files,
        "input_contract": input_contract,
        "output_contract": output_contract,
        "summary": counts,
        "templates": template_rows,
        "web_outputs": {
            "site_index": str(full_paths["web_dir"] / "index.html"),
            "template_audit_page": str(full_paths["audit_page"]),
            "template_audit_summary": str(full_paths["audit_summary"]),
        },
        "boundary_notes": boundary_notes,
    }

    lines: list[str] = []
    lines.append("# 10010 到 16 个模板全流程验收报告")
    lines.append("")
    lines.append("## 一句话结论")
    lines.append(
        "本次命令从 10010 原始 JSON 开始重新跑完整链路，并输出每一步的输入、输出、耗时、token 与成本口径。"
    )
    lines.append("")
    lines.append("## 现场命令")
    lines.append("")
    lines.append("```powershell")
    lines.append("cd D:\\project\\wgs_phase1")
    lines.append("python .\\wgs_phase1_pipeline\\run_10010_acceptance_demo.py")
    lines.append("```")
    lines.append("")
    lines.append(f"- 运行模式：`{payload['run_mode']}`")
    lines.append(f"- 运行根目录：`{payload['run_root']}`")
    lines.append(f"- 总耗时：{payload['elapsed_seconds']} 秒")
    lines.append(f"- 步骤耗时合计：{payload['total_step_seconds']} 秒")
    lines.append(f"- LLM 模式：`{llm_mode}`")
    lines.append(f"- LLM 调用次数：{token_usage['llm_call_count']}")
    lines.append(f"- LLM token：prompt={token_usage['prompt_tokens']}，completion={token_usage['completion_tokens']}，total={token_usage['total_tokens']}")
    lines.append(f"- 估算成本：{cost_estimate['estimated_total_cost']} {cost_estimate['currency']}")
    lines.append("")
    lines.append("## 输入输出")
    lines.append("")
    for item in input_contract:
        lines.append(f"- 输入 `{item['name']}`：`{item['path']}`；{item['role']}")
    for item in output_contract:
        lines.append(f"- 输出 `{item['name']}`：`{item['path']}`")
    lines.append("")
    lines.append("## 每一步耗时")
    lines.append("")
    lines.append("| 步骤 | 耗时秒 | 主要输出 |")
    lines.append("|---|---:|---|")
    for step in step_timings:
        lines.append(
            f"| {step.get('step')} | {step.get('elapsed_seconds')} | {list_preview(step.get('outputs'), 2)} |"
        )
    lines.append("")
    lines.append("## 运行结果摘要")
    lines.append("")
    lines.append(f"- 扫描原始变异数：{counts['stage1_total_variant_count']:,}")
    lines.append(f"- 进入阶段一的有效变异数：{counts['stage1_filtered_variant_count']:,}")
    lines.append(f"- 分块数：{counts['stage2_chunk_count']}")
    lines.append(f"- 未命中变异数：{counts['stage4_unmatched_variant_count']:,}")
    lines.append(f"- 输出模板数：{counts['template_count']}")
    lines.append(
        f"- 直接知识库模板：{counts['direct_knowledge_base_template_count']}；"
        f"桥接解释模板：{counts['bridge_template_count']}；"
        f"完全缺失模板：{counts['missing_template_count']}"
    )
    lines.append(f"- 知识库是否要求两次使用：{counts['knowledge_base_used_twice_required']}")
    lines.append(f"- 人工复核队列：{counts['manual_review_queue_count']}")
    lines.append("")
    lines.append("## 16 个模板逐项核对")
    lines.append("")
    lines.append("| # | 模板 | 状态 | 变异 | 基因 | rsID | 条目 | 合并判断 | 知识库复用 |")
    lines.append("|---:|---|---|---:|---:|---:|---:|---|---|")
    for row in template_rows:
        lines.append(
            f"| {row['index']} | {row['template_name']} | {row['status_label']} | "
            f"{row['variant_count']} | {row['gene_count']} | {row['rsid_count']} | "
            f"{row['item_count']} | {row['merge_highest_display_level'] or '无'} | {row['merge_reuse_passed']} |"
        )
    lines.append("")
    lines.append("## 每个模板怎么填")
    lines.append("")
    for row in template_rows:
        lines.append(f"### {row['index']}. {row['template_name']}")
        lines.append("")
        lines.append(f"- 路由证据：{row['variant_count']} 个变异，{row['gene_count']} 个基因，{row['rsid_count']} 个 rsID。")
        lines.append(f"- 证据类型：{dict_preview(row['evidence_types'])}")
        lines.append(f"- 命中主题：{list_preview(row['matched_topics'], 6)}")
        lines.append(f"- 基因示例：{list_preview(row['genes_preview'], 8)}")
        lines.append(f"- rsID 示例：{list_preview(row['rsids_preview'], 8)}")
        lines.append(f"- 填充包：`{row['template_fill_packet'] or '无'}`")
        lines.append(f"- 验证包：`{row['template_validation_packet'] or '无'}`")
        sample_items = row.get("sample_items", [])
        if isinstance(sample_items, list) and sample_items:
            lines.append("- 条目示例：")
            for item_obj in sample_items:
                if not isinstance(item_obj, Mapping):
                    continue
                trait_name = safe_text(item_obj.get("trait_name_cn")) or safe_text(item_obj.get("trait_name_en"))
                variants = item_obj.get("key_variants_preview")
                variant_line = "无"
                if isinstance(variants, list) and variants:
                    first_variant = variants[0]
                    if isinstance(first_variant, Mapping):
                        variant_line = (
                            f"{safe_text(first_variant.get('gene'))}/"
                            f"{safe_text(first_variant.get('rsid'), '无rsID')} "
                            f"{safe_text(first_variant.get('variant'))}"
                        )
                lines.append(
                    f"  - `{trait_name}`：结论 `{safe_text(item_obj.get('current_label'))}`；"
                    f"填充方式 `{safe_text(item_obj.get('fill_method'))}`；"
                    f"验证 `{safe_text(item_obj.get('validation_verdict'))}`；"
                    f"知识库输入 `{safe_text(item_obj.get('generation_input'))}`；"
                    f"关键变异示例 {variant_line}。"
                )
                reason = shorten(item_obj.get("validation_reason"), 180)
                if reason:
                    lines.append(f"    - 验证理由：{reason}")
        else:
            lines.append("- 条目示例：当前结果包没有展开条目。")
        lines.append("")
    lines.append("## 边界说明")
    lines.append("")
    for note in boundary_notes:
        lines.append(f"- {note}")
    lines.append("")
    lines.append("## 报告输出")
    lines.append("")
    lines.append(f"- JSON：`{output_dir / '10010_acceptance_demo_report.json'}`")
    lines.append(f"- Markdown：`{output_dir / '10010_acceptance_demo_report.md'}`")
    lines.append(f"- 审计页面：`{full_paths['audit_page']}`")

    return payload, "\n".join(lines) + "\n"


def main() -> None:
    args = build_parser().parse_args()
    project_root = Path(args.project_root).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    started = time.perf_counter()
    full_paths = reuse_existing_outputs(args, project_root) if args.reuse_existing else run_full_pipeline(args, project_root)

    required_paths = [
        Path(full_paths["input_json"]),
        Path(full_paths["knowledge_base_manifest"]),
        Path(full_paths["evidence_dir"]),
        Path(full_paths["demo_data"]),
        Path(full_paths["audit_summary"]),
        Path(full_paths["fill_manifest"]),
        Path(full_paths["merge_summary"]),
    ]
    for optional_key in ("stage1_stats", "stage2_manifest", "routing_summary", "stage5_summary_index"):
        optional_path = full_paths.get(optional_key)
        if isinstance(optional_path, Path):
            required_paths.append(optional_path)

    required_files = [file_status(path) for path in required_paths]
    missing_files = [item["path"] for item in required_files if not item["exists"]]
    if missing_files:
        raise FileNotFoundError("Missing required demo files: " + "; ".join(missing_files))

    audit_summary = load_json(Path(full_paths["audit_summary"]))
    fill_manifest = load_json(Path(full_paths["fill_manifest"]))
    merge_summary = load_json(Path(full_paths["merge_summary"]))
    token_usage = collect_token_usage_from_paths([Path(path) for path in full_paths["token_scan_paths"]])
    cost_est = estimate_cost(token_usage, args.cost_input_per_1m_tokens, args.cost_output_per_1m_tokens)
    elapsed_seconds = time.perf_counter() - started

    payload, markdown = build_report(
        project_root=project_root,
        output_dir=output_dir,
        full_paths=full_paths,
        required_files=required_files,
        audit_summary=audit_summary,
        fill_manifest=fill_manifest,
        merge_summary=merge_summary,
        elapsed_seconds=elapsed_seconds,
        token_usage=token_usage,
        cost_estimate=cost_est,
        sample_items_per_template=max(1, args.sample_items_per_template),
    )

    json_path = output_dir / "10010_acceptance_demo_report.json"
    md_path = output_dir / "10010_acceptance_demo_report.md"
    write_json(json_path, payload)
    md_path.write_text(markdown, encoding="utf-8")

    summary = cast(dict[str, Any], payload["summary"])
    print("")
    print("10010 full acceptance demo completed")
    print(f"- run_mode: {payload['run_mode']}")
    print(f"- run_root: {payload['run_root']}")
    print(f"- templates: {summary['template_count']}")
    print(f"- variants scanned: {summary['stage1_total_variant_count']}")
    print(f"- variants used in phase1: {summary['stage1_filtered_variant_count']}")
    print(f"- chunks: {summary['stage2_chunk_count']}")
    print(f"- direct KB templates: {summary['direct_knowledge_base_template_count']}")
    print(f"- bridge templates: {summary['bridge_template_count']}")
    print(f"- unmatched variants: {summary['stage4_unmatched_variant_count']}")
    print(f"- llm_mode: {summary['llm_mode']}")
    print(f"- prompt_tokens: {summary['token_usage']['prompt_tokens']}")
    print(f"- completion_tokens: {summary['token_usage']['completion_tokens']}")
    print(f"- total_tokens: {summary['token_usage']['total_tokens']}")
    print(f"- estimated_cost_usd: {summary['cost_estimate']['estimated_total_cost']}")
    print(f"- elapsed_seconds: {payload['elapsed_seconds']}")
    print(f"- report_md: {md_path}")
    print(f"- report_json: {json_path}")
    print(f"- audit_page: {full_paths['audit_page']}")


if __name__ == "__main__":
    main()
