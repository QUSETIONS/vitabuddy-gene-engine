from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import time
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from run_10010_acceptance_demo import (
    DEFAULT_TEMPLATE_NAMES,
    PIPELINE_DIR,
    PROJECT_ROOT,
    build_template_catalog,
    collect_token_usage_from_paths,
    estimate_cost,
    load_json,
    reset_run_root,
    safe_int,
    safe_text,
)
from llm_advice_generator import apply_llm_advice, build_advice_cards
from report_quality_gate import audit_filled_templates


DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "outputs" / "backend_demo_10010"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Backend acceptance demo: input one 10010 mutation JSON, run the evidence-bounded "
            "pipeline, and output 16 filled templates plus trace/report/token/log files."
        )
    )
    parser.add_argument(
        "--mutation-json",
        "--input-json",
        dest="mutation_json",
        default=str(PROJECT_ROOT / "data" / "10010_report.json"),
        help="Personal mutation JSON used as the only sample input.",
    )
    parser.add_argument(
        "--case-id",
        default="10010",
        help="Case/sample identifier written to reports and intermediate outputs.",
    )
    parser.add_argument(
        "--output-dir",
        default=str(DEFAULT_OUTPUT_DIR),
        help="Directory for the backend demo deliverables.",
    )
    parser.add_argument(
        "--knowledge-base-manifest",
        default=str(PROJECT_ROOT / "outputs" / "knowledge_bases_all_expanded" / "knowledge_base_manifest.json"),
        help="Knowledge-base manifest used once for template filling and once for validation.",
    )
    parser.add_argument(
        "--evidence-dir",
        default=str(PROJECT_ROOT / "outputs" / "trait_evidence_all_expanded"),
        help="Trait evidence packets referenced by the knowledge-base manifest.",
    )
    parser.add_argument(
        "--keyword-map",
        default=str(PIPELINE_DIR / "config" / "template_keyword_map.json"),
        help="Routing keyword map for assigning variants to templates.",
    )
    parser.add_argument("--chunk-size", type=int, default=5000)
    parser.add_argument(
        "--keep-all",
        action="store_true",
        help="Keep all normalized variants instead of retaining interpretation-bearing variants only.",
    )
    parser.add_argument(
        "--llm-plan",
        choices=["advice", "full"],
        default=None,
        help=(
            "Unified LLM plan. advice = deterministic template fill plus LLM user advice; "
            "full = controlled template LLM review plus LLM advice validation."
        ),
    )
    parser.add_argument("--llm-mode", choices=["off", "controlled"], default="off")
    parser.add_argument("--llm-api-key-env", default="DEEPSEEK_API_KEY")
    parser.add_argument("--llm-model", default="deepseek-v4-flash")
    parser.add_argument(
        "--llm-provider",
        choices=["auto", "anthropic", "openai_compat"],
        default="openai_compat",
    )
    parser.add_argument("--llm-base-url", default=None)
    parser.add_argument("--llm-timeout-sec", type=int, default=180)
    parser.add_argument("--llm-thinking", action="store_true")
    parser.add_argument("--persist-llm-review", action="store_true")
    parser.add_argument(
        "--llm-max-traits",
        type=int,
        default=0,
        help="Maximum number of traits sent to LLM in this run. 0 means no cap.",
    )
    parser.add_argument(
        "--llm-advice-max-items",
        type=int,
        default=24,
        help="Maximum final template items sent to LLM for customer-facing advice. 0 means no cap.",
    )
    parser.add_argument("--cost-input-per-1m-tokens", type=float, default=0.0)
    parser.add_argument("--cost-output-per-1m-tokens", type=float, default=0.0)
    parser.add_argument(
        "--sample-items-per-template",
        type=int,
        default=8,
        help="Number of item examples shown in filled_templates.md. JSON/CSV remain complete.",
    )
    parser.add_argument(
        "--no-clean",
        action="store_true",
        help="Do not remove the previous output work directory before running.",
    )
    parser.add_argument(
        "--quality-gate-mode",
        choices=["strict", "warn"],
        default="strict",
        help="strict blocks publication when the 16-report evidence gate fails; warn records failures only.",
    )
    return parser


def apply_llm_plan_defaults(args: argparse.Namespace) -> None:
    if args.llm_plan == "advice":
        args.llm_mode = "off"
    elif args.llm_plan == "full":
        args.llm_mode = "controlled"


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def shorten(value: Any, limit: int = 220) -> str:
    text = safe_text(value).replace("\r", " ").replace("\n", " ").strip()
    if len(text) <= limit:
        return text
    return text[: limit - 1].rstrip() + "…"


def safe_filename(value: Any, fallback: str) -> str:
    text = safe_text(value).strip()
    cleaned = "".join(char if char.isalnum() or char in ("-", "_") else "_" for char in text)
    cleaned = "_".join(part for part in cleaned.split("_") if part)
    return cleaned or fallback


def resolve_artifact_path(raw: Any, base_dir: Path) -> Path:
    text = safe_text(raw)
    path = Path(text)
    if path.is_absolute():
        return path
    return (base_dir / path).resolve()


def file_size(path: Path) -> int:
    return path.stat().st_size if path.exists() else 0


def count_jsonl(path: Path) -> int:
    if not path.exists():
        return 0
    with path.open("r", encoding="utf-8-sig") as handle:
        return sum(1 for line in handle if line.strip())


def merge_token_usage(*blocks: Mapping[str, Any]) -> dict[str, int]:
    totals = {
        "llm_call_count": 0,
        "prompt_tokens": 0,
        "completion_tokens": 0,
        "total_tokens": 0,
    }
    for block in blocks:
        if not isinstance(block, Mapping):
            continue
        for key in totals:
            totals[key] += safe_int(block.get(key))
    if totals["total_tokens"] == 0:
        totals["total_tokens"] = totals["prompt_tokens"] + totals["completion_tokens"]
    return totals


class PipelineLogger:
    def __init__(self) -> None:
        self.lines: list[str] = []
        self.steps: list[dict[str, Any]] = []

    def add(self, text: str = "") -> None:
        self.lines.append(text)

    def run(self, step_name: str, cmd: list[str], cwd: Path, outputs: list[Path]) -> None:
        started = time.perf_counter()
        command_text = " ".join(cmd)
        self.add(f"## {step_name}")
        self.add(f"$ {command_text}")
        print("RUN", command_text)
        result = subprocess.run(
            cmd,
            cwd=str(cwd),
            text=True,
            encoding="utf-8",
            errors="replace",
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
        elapsed = time.perf_counter() - started
        if result.stdout:
            self.add("[stdout]")
            self.add(result.stdout.rstrip())
        if result.stderr:
            self.add("[stderr]")
            self.add(result.stderr.rstrip())
        output_status = [
            {"path": str(path), "exists": path.exists(), "bytes": file_size(path)} for path in outputs
        ]
        self.steps.append(
            {
                "step": step_name,
                "command": command_text,
                "elapsed_seconds": round(elapsed, 3),
                "returncode": result.returncode,
                "outputs": output_status,
            }
        )
        self.add(f"[elapsed_seconds] {elapsed:.3f}")
        self.add("")
        if result.returncode != 0:
            raise subprocess.CalledProcessError(result.returncode, cmd, result.stdout, result.stderr)


def prepare_paths(args: argparse.Namespace) -> dict[str, Path]:
    output_dir = Path(args.output_dir).resolve()
    work_dir = output_dir / "work"
    if not args.no_clean:
        reset_run_root(output_dir, PROJECT_ROOT)
    else:
        output_dir.mkdir(parents=True, exist_ok=True)
        work_dir.mkdir(parents=True, exist_ok=True)

    paths = {
        "output_dir": output_dir,
        "work_dir": work_dir,
        "stage0_dir": work_dir / "stage0_inputs",
        "stage1_dir": work_dir / "stage1_normalized",
        "stage2_dir": work_dir / "stage2_chunks",
        "stage4_dir": work_dir / "stage4_routed",
        "stage5_dir": work_dir / "stage5_summary",
        "fill_dir": work_dir / "template_fill_packets",
        "merge_dir": work_dir / "template_merge_summary",
        "demo_dir": work_dir / f"demo_case_{args.case_id}",
        "mutation_json": Path(args.mutation_json).resolve(),
        "knowledge_base_manifest": Path(args.knowledge_base_manifest).resolve(),
        "evidence_dir": Path(args.evidence_dir).resolve(),
        "keyword_map": Path(args.keyword_map).resolve(),
    }
    paths["stage0_dir"].mkdir(parents=True, exist_ok=True)
    return paths


def run_backend_pipeline(args: argparse.Namespace, paths: dict[str, Path], logger: PipelineLogger) -> None:
    template_catalog = paths["stage0_dir"] / "template_catalog.json"
    build_template_catalog(
        project_root=PROJECT_ROOT,
        kb_manifest_path=paths["knowledge_base_manifest"],
        output_path=template_catalog,
    )
    write_json(
        paths["stage0_dir"] / "run_inputs.json",
        {
            "mutation_json": str(paths["mutation_json"]),
            "template_catalog": str(template_catalog),
            "knowledge_base_manifest": str(paths["knowledge_base_manifest"]),
            "evidence_dir": str(paths["evidence_dir"]),
            "keyword_map": str(paths["keyword_map"]),
            "chunk_size": args.chunk_size,
            "keep_all": bool(args.keep_all),
            "llm_mode": args.llm_mode,
            "llm_provider": args.llm_provider,
            "llm_base_url": args.llm_base_url or "env:OPENAI_COMPAT_BASE_URL/default_mydamoxing",
            "llm_model": args.llm_model,
            "llm_max_traits": args.llm_max_traits,
        },
    )

    normalize_cmd = [
        sys.executable,
        str(PIPELINE_DIR / "parse_and_normalize_10010.py"),
        "--input",
        str(paths["mutation_json"]),
        "--output-dir",
        str(paths["stage1_dir"]),
    ]
    if args.keep_all:
        normalize_cmd.append("--keep-all")
    logger.run(
        "stage1_parse_and_normalize",
        normalize_cmd,
        PROJECT_ROOT,
        [paths["stage1_dir"] / "variants.jsonl", paths["stage1_dir"] / "variants_stats.json"],
    )

    logger.run(
        "stage2_chunk_jsonl",
        [
            sys.executable,
            str(PIPELINE_DIR / "build_chunks.py"),
            "--input",
            str(paths["stage1_dir"] / "variants.jsonl"),
            "--output-dir",
            str(paths["stage2_dir"]),
            "--chunk-size",
            str(args.chunk_size),
        ],
        PROJECT_ROOT,
        [paths["stage2_dir"] / "chunk_manifest.json"],
    )

    logger.run(
        "stage3_route_to_templates",
        [
            sys.executable,
            str(PIPELINE_DIR / "route_variants_to_templates.py"),
            "--input",
            str(paths["stage1_dir"] / "variants.jsonl"),
            "--template-catalog",
            str(template_catalog),
            "--keyword-map",
            str(paths["keyword_map"]),
            "--output-dir",
            str(paths["stage4_dir"]),
        ],
        PROJECT_ROOT,
        [paths["stage4_dir"] / "routing_summary.json", paths["stage4_dir"] / "unmatched_variants.jsonl"],
    )

    logger.run(
        "stage4_summarize_template_evidence",
        [
            sys.executable,
            str(PIPELINE_DIR / "summarize_template_evidence.py"),
            "--input-dir",
            str(paths["stage4_dir"] / "template_evidence"),
            "--output-dir",
            str(paths["stage5_dir"]),
        ],
        PROJECT_ROOT,
        [paths["stage5_dir"] / "summary_index.json"],
    )

    case_cmd = [
        sys.executable,
        str(PIPELINE_DIR / "run_case_template_pipeline.py"),
        "--case-root",
        str(paths["work_dir"]),
        "--knowledge-base-manifest",
        str(paths["knowledge_base_manifest"]),
        "--evidence-dir",
        str(paths["evidence_dir"]),
        "--fill-output-dir",
        str(paths["fill_dir"]),
        "--merge-output-dir",
        str(paths["merge_dir"]),
        "--demo-output-dir",
        str(paths["demo_dir"]),
        "--case-id",
        args.case_id,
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
    logger.run(
        "stage5_fill_merge_validate_templates",
        case_cmd,
        PROJECT_ROOT,
        [
            paths["fill_dir"] / "template_fill_manifest.json",
            paths["merge_dir"] / "final_template_merge_summary.json",
            paths["demo_dir"] / "case_template_demo_data.json",
        ],
    )


def load_stage5_template_map(paths: dict[str, Path]) -> dict[str, dict[str, Any]]:
    summary_path = paths["stage5_dir"] / "summary_index.json"
    if not summary_path.exists():
        return {}
    payload = load_json(summary_path)
    rows = payload.get("templates", [])
    if not isinstance(rows, list):
        return {}
    result: dict[str, dict[str, Any]] = {}
    for row in rows:
        if not isinstance(row, Mapping):
            continue
        name = safe_text(row.get("template_name"))
        if name:
            result[name] = dict(row)
    return result


def load_template_packets(paths: dict[str, Path]) -> list[dict[str, Any]]:
    manifest = load_json(paths["fill_dir"] / "template_fill_manifest.json")
    template_rows = manifest.get("templates", [])
    packets: list[dict[str, Any]] = []
    seen: set[str] = set()
    for row in template_rows if isinstance(template_rows, list) else []:
        if not isinstance(row, Mapping):
            continue
        packet_path = resolve_artifact_path(row.get("template_fill_packet"), PROJECT_ROOT)
        if not packet_path.exists():
            continue
        packet = load_json(packet_path)
        packet["_packet_path"] = str(packet_path)
        packet["_validation_packet_path"] = safe_text(row.get("template_validation_packet"))
        packets.append(packet)
        seen.add(safe_text(packet.get("template_name")))

    for name in DEFAULT_TEMPLATE_NAMES:
        if name in seen:
            continue
        packets.append(
            {
                "template_name": name,
                "item_count": 0,
                "template_fill_mode": "missing",
                "knowledge_base_reused_twice": False,
                "knowledge_base_validation_counts": {},
                "items": [],
            }
        )
    packets.sort(key=lambda row: DEFAULT_TEMPLATE_NAMES.index(row["template_name"]) if row["template_name"] in DEFAULT_TEMPLATE_NAMES else 999)
    return packets


def variant_rows_from_item(item: Mapping[str, Any]) -> list[dict[str, Any]]:
    trace = item.get("evidence_traceability", {})
    if not isinstance(trace, Mapping):
        return []
    rows = trace.get("key_variants_preview")
    if isinstance(rows, list) and rows:
        return [dict(row) if isinstance(row, Mapping) else {"variant_note": str(row)} for row in rows]
    rows = trace.get("draft_variant_support")
    if isinstance(rows, list) and rows:
        return [dict(row) if isinstance(row, Mapping) else {"variant_note": str(row)} for row in rows]
    # safe_evidence_chain_summary contains prose statements, not variant rows.
    # Treating those strings as variants used to create "未知基因" records and
    # made the customer explanation claim that prose summaries were mutations.
    return []


def source_db_text(item: Mapping[str, Any]) -> str:
    trace = item.get("evidence_traceability", {})
    if not isinstance(trace, Mapping):
        return ""
    values = trace.get("source_dbs") or []
    if not values:
        provenance = trace.get("source_provenance")
        if isinstance(provenance, Mapping):
            values = list(provenance)
    if isinstance(values, list):
        return ";".join(str(value) for value in values)
    return str(values)


RISK_TEMPLATE_NAMES = {"健康风险", "遗传性疾病", "感染抗性", "暴露风险", "药物指南", "体检分析助手"}

LEVEL_RULES = {
    "elevated_genetic_evidence": {
        "category": "高",
        "score": 3,
        "evidence_strength": "high",
        "definition": "证据较强：存在经复核且与基因型、遗传方式相容的临床优先证据；该级别不等于确诊。",
    },
    "moderate_genetic_evidence": {
        "category": "中",
        "score": 2,
        "evidence_strength": "moderate",
        "definition": "证据中等：存在需要进一步分相/遗传方式确认的直接证据，或多个合格 GWAS 位点。",
    },
    "supportive_gene_level_evidence_only": {
        "category": "有限",
        "score": 1,
        "evidence_strength": "supportive",
        "definition": "证据有限：目前只有携带者、少量 GWAS 位点或基因层面支持，不能作为个人风险结论。",
    },
    "insufficient_for_high_risk_call": {
        "category": "不足",
        "score": 0,
        "evidence_strength": "insufficient",
        "definition": "证据不足：当前数据不能支持个人层面的结论；这不等于低风险。",
    },
}


def template_level_type(template_name: str) -> str:
    return "risk" if template_name in RISK_TEMPLATE_NAMES else "tendency"


def level_display(category: str, level_type: str) -> str:
    if level_type == "risk":
        return {
            "高": "高优先级遗传证据（需临床确认）",
            "中": "中等证据提示（建议复核）",
            "有限": "有限支持证据",
            "不足": "证据不足（不代表低风险）",
        }.get(category, category)
    return {
        "高": "较强遗传倾向证据",
        "中": "中等遗传倾向证据",
        "有限": "有限倾向证据",
        "不足": "暂无足够倾向证据",
    }.get(category, category)


def direct_and_gwas_counts(item: Mapping[str, Any]) -> tuple[int, int]:
    trace = item.get("evidence_traceability", {})
    if not isinstance(trace, Mapping):
        return 0, 0
    direct = safe_int(trace.get("direct_hit_count"))
    gwas = safe_int(trace.get("gwas_hit_count"))
    if direct or gwas:
        return direct, gwas
    direct = safe_int(trace.get("omim_direct_hit_count"))
    gwas = safe_int(trace.get("gwas_risk_allele_match_count"))
    if direct or gwas:
        return direct, gwas

    for variant in variant_rows_from_item(item):
        if not isinstance(variant, Mapping):
            continue
        evidence_type = safe_text(variant.get("evidence_type")).lower()
        evidence_role = safe_text(variant.get("evidence_role")).lower()
        if "gwas" in evidence_type or "risk_allele" in evidence_role:
            gwas += 1
        elif "direct" in evidence_type or "omim" in evidence_role:
            direct += 1
    return direct, gwas


def key_variant_count(item: Mapping[str, Any]) -> int:
    trace = item.get("evidence_traceability", {})
    if not isinstance(trace, Mapping):
        return len(variant_rows_from_item(item))
    # Zero is meaningful: it means the evidence chain only contains aggregate
    # summaries (for example a GWAS catalogue match without a sample hit).
    if "key_evidence_variant_count" in trace:
        return max(0, safe_int(trace.get("key_evidence_variant_count")))
    return len(variant_rows_from_item(item))


def variant_user_label(variant: Mapping[str, Any]) -> str:
    gene = safe_text(variant.get("gene"))
    rsid = safe_text(variant.get("rsid"))
    variant_text = safe_text(variant.get("variant"))
    genotype = safe_text(variant.get("genotype"))
    parts = [value for value in (gene, rsid) if value and value.upper() not in {"N/A", "NA", "UNKNOWN"}]
    if variant_text:
        parts.append(variant_text)
    elif genotype:
        parts.append(f"genotype={genotype}")
    return "/".join(parts)


def has_displayable_variant_identifier(variant: Mapping[str, Any]) -> bool:
    invalid = {"", "n/a", "na", "unknown", "null", "未知基因", "未检出具体变异位点"}
    return any(
        safe_text(variant.get(key)).lower() not in invalid
        for key in ("gene", "rsid", "variant")
    )


def source_chain_preview(variant: Mapping[str, Any], limit: int = 2) -> list[str]:
    chain = variant.get("source_chain")
    if not isinstance(chain, list):
        chain = variant.get("source_chain_preview")
    if not isinstance(chain, list):
        return []
    previews: list[str] = []
    for source in chain:
        if isinstance(source, str) and source.strip():
            previews.append(source.strip())
            if len(previews) >= limit:
                break
            continue
        if not isinstance(source, Mapping):
            continue
        db = safe_text(source.get("source_db") or source.get("database") or source.get("source"))
        terms = source.get("matched_terms")
        term = ""
        if isinstance(terms, list) and terms:
            term = safe_text(terms[0])
        elif isinstance(terms, str):
            term = terms
        if db and term:
            previews.append(f"{db}:{term}")
        elif db:
            previews.append(db)
        if len(previews) >= limit:
            break
    return previews


def detected_variant_summary(item: Mapping[str, Any], max_variants: int = 4) -> tuple[str, list[dict[str, Any]]]:
    variants = [row for row in variant_rows_from_item(item) if isinstance(row, Mapping)]
    # Only expose a variant when both its identifier and its source chain are
    # present.  Aggregate evidence remains in evidence_traceability, while the
    # customer-facing list must never contain a fabricated or untraceable row.
    variants = [
        row for row in variants
        if has_displayable_variant_identifier(row) and source_chain_preview(row)
    ]
    examples: list[dict[str, Any]] = []
    for variant in variants[:max_variants]:
        why = safe_text(variant.get("why_it_matters"))
        examples.append(
            {
                "gene": safe_text(variant.get("gene")),
                "rsid": safe_text(variant.get("rsid")),
                "genotype": safe_text(variant.get("genotype")),
                "variant": safe_text(variant.get("variant")),
                "evidence_type": safe_text(variant.get("evidence_type")),
                "evidence_role": safe_text(variant.get("evidence_role")),
                "causality_level": safe_text(variant.get("causality_level")),
                "source_chain_preview": source_chain_preview(variant),
                "why_it_matters": why,
            }
        )
    if not examples:
        total = key_variant_count(item)
        if total:
            return f"有 {total} 条证据记录，但没有同时具备可展示标识和证据链的变异示例。", []
        return "当前没有可展示的关键变异示例。", []
    labels = [variant_user_label(variant) for variant in variants[:max_variants]]
    total = key_variant_count(item)
    suffix = f"等 {total} 条关键证据变异" if total > len(labels) else "关键证据变异"
    return f"检测到 {', '.join(labels)} {suffix}。", examples


def customer_evidence_phrase(direct_count: int, gwas_count: int, variant_count: int) -> str:
    parts: list[str] = []
    if direct_count:
        parts.append(f"{direct_count} 条权威疾病/项目注释证据")
    if gwas_count:
        parts.append(f"{gwas_count} 条人群研究关联证据")
    if not parts and variant_count:
        parts.append(f"{variant_count} 条相关变异证据")
    if not parts:
        return "目前没有足够强的直接证据"
    return "、".join(parts)


GWAS_CONTEXT_TERMS = (
    ("chronic kidney disease", "慢性肾病"),
    ("hypertension", "高血压"),
    ("no diabetes", "无糖尿病"),
    ("type 2 diabetes", "2 型糖尿病"),
    ("diabetes", "糖尿病"),
    ("breast cancer", "乳腺癌"),
    ("lung cancer", "肺癌"),
    ("colorectal cancer", "结直肠癌"),
    ("coronary artery disease", "冠心病"),
    ("atrial fibrillation", "房颤"),
    ("blood pressure", "血压"),
    ("body mass index", "体重指数"),
    ("cholesterol", "胆固醇"),
    ("triglycerides", "甘油三酯"),
)


def customer_trait_name(item: Mapping[str, Any]) -> str:
    raw = safe_text(item.get("trait_name_cn")) or safe_text(item.get("trait_name_en")) or "该项目"
    if not raw.startswith("GWAS项目："):
        return raw

    title = raw.removeprefix("GWAS项目：").strip()
    context = title
    if " in " in title:
        context = title.split(" in ", 1)[1]
    elif " for " in title:
        context = title.split(" for ", 1)[1]
    context = re.sub(r"\s*\([^)]*\)\s*$", "", context).strip()

    translated = context
    lowered = translated.lower()
    for english, chinese in GWAS_CONTEXT_TERMS:
        if english in lowered:
            translated = re.sub(re.escape(english), chinese, translated, flags=re.IGNORECASE)
            lowered = translated.lower()
    translated = translated.replace(" with ", "伴").replace(" and ", "且").strip()
    if translated and translated != title:
        return f"{translated}相关研究指标"
    return "GWAS 人群研究关联项目"


def build_user_why_level(item: Mapping[str, Any], template_name: str, display: str, rule: Mapping[str, Any]) -> str:
    trait_name = customer_trait_name(item)
    direct_count, gwas_count = direct_and_gwas_counts(item)
    variant_count = key_variant_count(item)
    detected_text, examples = detected_variant_summary(item, max_variants=3)
    validation = item.get("knowledge_base_validation", {})
    verdict_reason = ""
    if isinstance(validation, Mapping):
        verdict_reason = safe_text(validation.get("verdict_reason"))
    evidence_phrase = customer_evidence_phrase(direct_count, gwas_count, variant_count)
    if examples:
        evidence_sentence = f"这些可追溯变异和“{trait_name}”相关，知识库中找到 {evidence_phrase}，所以系统给出这个等级。"
    elif variant_count:
        evidence_sentence = (
            f"当前有 {variant_count} 条证据记录，但没有同时具备可展示标识和完整证据链的变异示例；"
            f"知识库复核结果为 {evidence_phrase}，所以系统保守给出这个等级。"
        )
    else:
        evidence_sentence = f"当前没有可展示的样本变异证据；知识库复核结果为 {evidence_phrase}，所以系统给出这个等级。"
    pieces = [
        f"本项结果为{display}。",
        f"原因是：在您的检测数据中，{detected_text}",
        evidence_sentence,
        safe_text(rule.get("definition")),
    ]
    if verdict_reason:
        pieces.append("系统已用同一知识库做了复核，证据链可以追溯。")
    pieces.append("这个结果是遗传风险/倾向提示，不等于临床诊断。")
    return "".join(piece for piece in pieces if piece)


def build_associated_condition(item: Mapping[str, Any], level_type: str) -> str:
    trait_name = customer_trait_name(item)
    if level_type == "risk":
        return (
            f"这表示您在“{trait_name}”相关方向上有一定遗传风险提示。"
            "风险等级越高，越建议结合体检、家族史和症状进一步确认。"
        )
    return (
        f"这表示您在“{trait_name}”相关方向上可能有一定遗传倾向。"
        "倾向不是好坏判断，只适合作为饮食、运动或生活方式参考。"
    )


def build_user_recommendation(item: Mapping[str, Any], category: str, level_type: str) -> str:
    trait_name = customer_trait_name(item)
    if level_type == "risk":
        if category == "不足":
            return (
                f"当前数据不足以对“{trait_name}”形成个人遗传结论，也不能据此认为风险较低。"
                "请继续按常规体检、家族史和症状管理；待数据库或检测证据更新后再评估。"
            )
        if category == "高":
            return (
                f"建议重点关注“{trait_name}”。可以结合体检指标、家族史和近期症状做复核；"
                "如果已经有不适或既往异常，建议咨询医生。请不要只凭基因检测结果自我诊断或自行用药。"
            )
        if category == "中":
            return (
                f"建议把“{trait_name}”作为日常关注项。先关注体检指标和生活方式；"
                "如果有家族史、既往异常或相关症状，再考虑进一步检查。"
            )
        return (
            f"当前“{trait_name}”只有有限支持证据，不足以形成个人风险结论。"
            "保持常规健康管理即可，后续可随检测或知识库更新再评估。"
        )
    if category == "不足":
        return (
            f"当前数据不足以判断“{trait_name}”的个人遗传倾向。"
            "请不要把证据不足解释为没有倾向，可结合实际体验并等待知识库更新。"
        )
    if category == "高":
        return (
            f"可以把“{trait_name}”作为较明显的个人倾向参考。做饮食、运动或生活方式调整时，"
            "建议先小范围尝试，并观察自己的真实反应。"
        )
    if category == "中":
        return (
            f"可以把“{trait_name}”作为一般倾向参考。是否调整，建议结合个人体验、环境和习惯来判断。"
        )
    return f"当前“{trait_name}”只有有限倾向证据，暂不建议据此做明显改变，可作为背景信息保留。"


def enrich_item_for_user(item: Mapping[str, Any], template_name: str) -> dict[str, Any]:
    enriched = dict(item)
    label = safe_text(item.get("current_label"))
    rule = LEVEL_RULES.get(label, LEVEL_RULES["insufficient_for_high_risk_call"])
    category = safe_text(rule.get("category"))
    level_type = template_level_type(template_name)
    display = level_display(category, level_type)
    trait_name = customer_trait_name(item)
    detected_text, examples = detected_variant_summary(item)
    interpretation = {
        "level_category": category,
        "level_display": display,
        "level_score": safe_int(rule.get("score")),
        "level_type": level_type,
        "level_scale": {"高": 3, "中": 2, "有限": 1, "不足": 0},
        "level_rule": safe_text(rule.get("definition")),
        "detected_summary": detected_text,
        "detected_variants": examples,
        "why_this_level": build_user_why_level(item, template_name, display, rule),
        "associated_condition_or_tendency": build_associated_condition(item, level_type),
        "recommendation": build_user_recommendation(item, category, level_type),
        "recommendation_source": "rule_based_evidence_bounded_advice",
        "llm_suggestion_status": safe_text(item.get("llm_review_status")) or "not_run_in_current_output",
        "boundary": (
            "本解释只使用检测到的变异、模板匹配证据和知识库复核结果；"
            "遗传提示不等于临床诊断，也不应替代医生建议。"
        ),
    }
    enriched["level"] = display
    enriched["level_category"] = category
    enriched["level_score"] = safe_int(rule.get("score"))
    enriched["display_trait_name"] = trait_name
    enriched["customer_summary"] = f"{display}（{safe_int(rule.get('score'))}/3）：{interpretation['associated_condition_or_tendency']}"
    enriched["why_level"] = interpretation["why_this_level"]
    enriched["detected_variants_for_user"] = examples
    enriched["associated_condition_or_tendency"] = interpretation["associated_condition_or_tendency"]
    enriched["recommendation"] = interpretation["recommendation"]
    enriched["user_interpretation"] = interpretation
    return enriched


def _walk_text_values(value: Any) -> list[str]:
    if isinstance(value, str):
        return [value]
    if isinstance(value, Mapping):
        result: list[str] = []
        for child in value.values():
            result.extend(_walk_text_values(child))
        return result
    if isinstance(value, list):
        result = []
        for child in value:
            result.extend(_walk_text_values(child))
        return result
    return []


_QUALIFIED_LOW_RISK_PHRASES = (
    "不代表低风险",
    "不等于低风险",
    "不显示为低风险",
    "不得解释为低风险",
    "不能解释为低风险",
)


def _has_unqualified_low_risk(value: Any) -> bool:
    for text in _walk_text_values(value):
        if "低风险" in text and not any(phrase in text for phrase in _QUALIFIED_LOW_RISK_PHRASES):
            return True
        if re.search(r"\blow risk\b", text, flags=re.IGNORECASE):
            return True
    return False


def repair_user_visible_output(filled: dict[str, Any]) -> dict[str, int]:
    """Apply deterministic safety repairs after any optional LLM rewrite.

    The evidence trace is the source of truth.  This pass intentionally does
    not invent a replacement variant or upgrade a level; it removes rows that
    lack an identifier/source chain and restores rule-based wording whenever a
    model leaks a placeholder or an unqualified low-risk claim.
    """

    stats = {
        "items_scanned": 0,
        "display_variant_lists_repaired": 0,
        "unsafe_text_repaired": 0,
        "placeholder_text_repaired": 0,
    }
    templates = filled.get("templates", [])
    if not isinstance(templates, list):
        return stats

    for template in templates:
        if not isinstance(template, dict):
            continue
        template_name = safe_text(template.get("template_name"))
        items = template.get("items", [])
        if not isinstance(items, list):
            continue
        for item in items:
            if not isinstance(item, dict):
                continue
            stats["items_scanned"] += 1
            detected_text, examples = detected_variant_summary(item)
            interpretation = item.get("user_interpretation")
            if not isinstance(interpretation, dict):
                interpretation = {}
                item["user_interpretation"] = interpretation

            variants_changed = item.get("detected_variants_for_user") != examples
            if variants_changed:
                item["detected_variants_for_user"] = examples
                interpretation["detected_summary"] = detected_text
                interpretation["detected_variants"] = examples
                stats["display_variant_lists_repaired"] += 1

            visible_fields = [
                item.get("customer_summary"),
                item.get("why_level"),
                item.get("recommendation"),
                item.get("reporting_boundary"),
                item.get("template_item_conclusion"),
                item.get("template_item_explanation"),
                item.get("user_interpretation"),
            ]
            all_text = " ".join(_walk_text_values(visible_fields))
            has_placeholder = any(
                placeholder in all_text
                for placeholder in ("未知基因", "CURRENT_USER_ID_MISSING", "<MISSING>", "<NULL>")
            )
            unsafe_low_risk = item.get("current_label") == "insufficient_for_high_risk_call" and _has_unqualified_low_risk(visible_fields)
            if variants_changed or has_placeholder or unsafe_low_risk:
                label = safe_text(item.get("current_label"))
                rule = LEVEL_RULES.get(label, LEVEL_RULES["insufficient_for_high_risk_call"])
                category = safe_text(rule.get("category"))
                level_type = template_level_type(template_name)
                display = level_display(category, level_type)
                why_level = build_user_why_level(item, template_name, display, rule)
                recommendation = build_user_recommendation(item, category, level_type)
                item["why_level"] = why_level
                item["recommendation"] = recommendation
                interpretation["detected_summary"] = detected_text
                interpretation["detected_variants"] = examples
                interpretation["why_this_level"] = why_level
                interpretation["recommendation"] = recommendation
                if has_placeholder or unsafe_low_risk:
                    safe_boundary = (
                        "本结果只表示当前证据强度，不构成临床诊断；证据不足不代表低风险，"
                        "也不能替代医生结合症状、家族史和体检做出的判断。"
                    )
                    item["reporting_boundary"] = safe_boundary
                    item["template_item_conclusion"] = why_level
                    item["template_item_explanation"] = why_level
                    interpretation["boundary"] = safe_boundary
                item["llm_suggestion_status"] = "llm_advice_safety_repaired"
                item["safety_repair"] = {
                    "display_variants_repaired": variants_changed,
                    "placeholder_text_repaired": has_placeholder,
                    "unqualified_low_risk_repaired": unsafe_low_risk,
                }
                if has_placeholder:
                    stats["placeholder_text_repaired"] += 1
                if unsafe_low_risk:
                    stats["unsafe_text_repaired"] += 1
    return stats


def route_summary_text(route_row: Mapping[str, Any]) -> str:
    return (
        f"template_route variant_count={safe_int(route_row.get('variant_count'))}; "
        f"gene_count={safe_int(route_row.get('gene_count'))}; "
        f"rsid_count={safe_int(route_row.get('rsid_count'))}; "
        f"evidence_types={json.dumps(route_row.get('evidence_types', {}), ensure_ascii=False)}"
    )


def build_filled_templates(
    packets: list[dict[str, Any]],
    paths: dict[str, Path],
    stage5_map: dict[str, dict[str, Any]],
    case_id: str,
) -> dict[str, Any]:
    templates: list[dict[str, Any]] = []
    for index, packet in enumerate(packets, start=1):
        template_id = f"template_{index:02d}"
        template_name = safe_text(packet.get("template_name"))
        route_row = stage5_map.get(template_name, {})
        items = packet.get("items", [])
        if not isinstance(items, list):
            items = []
        enriched_items = [
            enrich_item_for_user(item, template_name) for item in items if isinstance(item, Mapping)
        ]
        templates.append(
            {
                "template_id": template_id,
                "template_name": template_name,
                "template_name_cn": template_name,
                "template_fill_mode": packet.get("template_fill_mode"),
                "item_count": len(enriched_items),
                "route_evidence": {
                    "variant_count": safe_int(route_row.get("variant_count")),
                    "gene_count": safe_int(route_row.get("gene_count")),
                    "rsid_count": safe_int(route_row.get("rsid_count")),
                    "evidence_types": route_row.get("evidence_types", {}),
                    "genes_preview": route_row.get("genes", [])[:20] if isinstance(route_row.get("genes"), list) else [],
                    "rsids_preview": route_row.get("rsids", [])[:20] if isinstance(route_row.get("rsids"), list) else [],
                },
                "knowledge_base_reused_twice": packet.get("knowledge_base_reused_twice"),
                "knowledge_base_validation_counts": packet.get("knowledge_base_validation_counts", {}),
                "template_fill_packet": packet.get("_packet_path"),
                "template_validation_packet": packet.get("_validation_packet_path"),
                "items": enriched_items,
            }
        )
    return {
        "case_id": case_id,
        "input_file": str(paths["mutation_json"]),
        "output_rule": f"{case_id} mutation JSON -> route evidence + knowledge-base generation input + knowledge-base validation -> 16 filled templates",
        "template_count": len(templates),
        "templates": templates,
    }


def write_individual_template_jsons(filled: dict[str, Any], output_dir: Path) -> list[dict[str, Any]]:
    template_dir = output_dir / "filled_templates"
    template_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows: list[dict[str, Any]] = []
    templates = filled.get("templates", [])
    if not isinstance(templates, list):
        return manifest_rows

    for template in templates:
        if not isinstance(template, Mapping):
            continue
        template_id = safe_text(template.get("template_id"))
        template_name = safe_text(template.get("template_name"))
        filename = f"{template_id}_{safe_filename(template_name, 'template')}.json"
        path = template_dir / filename
        payload = {
            "case_id": filled.get("case_id"),
            "input_file": filled.get("input_file"),
            "output_rule": filled.get("output_rule"),
            "template_id": template_id,
            "template_name": template_name,
            "template_name_cn": safe_text(template.get("template_name_cn")) or template_name,
            "template_fill_mode": template.get("template_fill_mode"),
            "item_count": safe_int(template.get("item_count")),
            "route_evidence": template.get("route_evidence", {}),
            "knowledge_base_reused_twice": template.get("knowledge_base_reused_twice"),
            "knowledge_base_validation_counts": template.get("knowledge_base_validation_counts", {}),
            "source_packets": {
                "template_fill_packet": template.get("template_fill_packet"),
                "template_validation_packet": template.get("template_validation_packet"),
            },
            "items": template.get("items", []),
        }
        write_json(path, payload)
        manifest_rows.append(
            {
                "template_id": template_id,
                "template_name": template_name,
                "template_name_cn": payload["template_name_cn"],
                "template_fill_mode": payload["template_fill_mode"],
                "item_count": payload["item_count"],
                "knowledge_base_reused_twice": payload["knowledge_base_reused_twice"],
                "knowledge_base_validation_counts": payload["knowledge_base_validation_counts"],
                "route_variant_count": safe_int(payload["route_evidence"].get("variant_count"))
                if isinstance(payload["route_evidence"], Mapping)
                else 0,
                "json_file": str(path),
            }
        )
    return manifest_rows


def build_filled_templates_manifest(filled: dict[str, Any], template_files: list[dict[str, Any]], output_dir: Path) -> dict[str, Any]:
    return {
        "case_id": filled.get("case_id"),
        "input_file": filled.get("input_file"),
        "output_rule": filled.get("output_rule"),
        "template_count": len(template_files),
        "template_json_dir": str(output_dir / "filled_templates"),
        "note": "This is an index only. The complete filled template contents are stored as 16 separate JSON files under template_json_dir.",
        "templates": template_files,
    }


def write_evidence_trace(
    trace_path: Path,
    packets: list[dict[str, Any]],
    stage5_map: dict[str, dict[str, Any]],
    filled: dict[str, Any] | None = None,
) -> int:
    trace_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "template_id",
        "template_name",
        "template_name_cn",
        "trait_id",
        "trait_name_cn",
        "trait_name_en",
        "fill_method",
        "current_label",
        "level",
        "level_category",
        "level_score",
        "why_level",
        "associated_condition_or_tendency",
        "recommendation",
        "recommendation_source",
        "route_evidence_present",
        "route_evidence",
        "knowledge_base_generation_input",
        "knowledge_base_validation_input",
        "same_kb_reused_for_generation_and_validation",
        "knowledge_base_validation_verdict",
        "knowledge_base_validation_reason",
        "source_dbs",
        "rsid",
        "gene",
        "genotype",
        "variant",
        "evidence_type",
        "evidence_role",
        "causality_level",
        "why_it_matters",
        "template_item_conclusion",
        "reporting_boundary",
        "llm_review_status",
        "can_enter_template_gate",
    ]
    filled_item_map: dict[tuple[str, str], dict[str, Any]] = {}
    if isinstance(filled, Mapping):
        templates = filled.get("templates", [])
        if isinstance(templates, list):
            for template in templates:
                if not isinstance(template, Mapping):
                    continue
                template_name = safe_text(template.get("template_name"))
                items = template.get("items", [])
                if not isinstance(items, list):
                    continue
                for item in items:
                    if isinstance(item, Mapping):
                        filled_item_map[(template_name, safe_text(item.get("trait_id")))] = dict(item)

    row_count = 0
    with trace_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for index, packet in enumerate(packets, start=1):
            template_id = f"template_{index:02d}"
            template_name = safe_text(packet.get("template_name"))
            route_row = stage5_map.get(template_name, {})
            route_present = safe_int(route_row.get("variant_count")) > 0
            items = packet.get("items", [])
            if not isinstance(items, list):
                continue
            for item in items:
                if not isinstance(item, Mapping):
                    continue
                user_item = dict(
                    filled_item_map.get(
                        (template_name, safe_text(item.get("trait_id"))),
                        enrich_item_for_user(item, template_name),
                    )
                )
                user_interpretation = user_item.get("user_interpretation", {})
                if not isinstance(user_interpretation, Mapping):
                    user_interpretation = {}
                kb_inputs = item.get("knowledge_base_inputs", {})
                if not isinstance(kb_inputs, Mapping):
                    kb_inputs = {}
                validation = item.get("knowledge_base_validation", {})
                if not isinstance(validation, Mapping):
                    validation = {}
                generation_input = safe_text(kb_inputs.get("generation_input"))
                validation_input = safe_text(kb_inputs.get("validation_input"))
                same_kb = bool(kb_inputs.get("same_bundle_reused")) and generation_input == validation_input
                verdict = safe_text(validation.get("verdict")) or safe_text(validation.get("summary"))
                gate = route_present and bool(generation_input) and bool(validation_input) and same_kb
                variants = variant_rows_from_item(item) or [{}]
                for variant in variants:
                    row = {
                        "template_id": template_id,
                        "template_name": template_name,
                        "template_name_cn": template_name,
                        "trait_id": safe_text(item.get("trait_id")),
                        "trait_name_cn": safe_text(item.get("trait_name_cn")),
                        "trait_name_en": safe_text(item.get("trait_name_en")),
                        "fill_method": safe_text(item.get("fill_method")),
                        "current_label": safe_text(item.get("current_label")),
                        "level": safe_text(user_item.get("level")),
                        "level_category": safe_text(user_item.get("level_category")),
                        "level_score": safe_int(user_item.get("level_score")),
                        "why_level": safe_text(user_item.get("why_level")),
                        "associated_condition_or_tendency": safe_text(
                            user_item.get("associated_condition_or_tendency")
                        ),
                        "recommendation": safe_text(user_item.get("recommendation")),
                        "recommendation_source": safe_text(user_item.get("recommendation_source"))
                        or safe_text(user_interpretation.get("recommendation_source")),
                        "route_evidence_present": str(route_present),
                        "route_evidence": route_summary_text(route_row),
                        "knowledge_base_generation_input": generation_input,
                        "knowledge_base_validation_input": validation_input,
                        "same_kb_reused_for_generation_and_validation": str(same_kb),
                        "knowledge_base_validation_verdict": verdict,
                        "knowledge_base_validation_reason": safe_text(validation.get("verdict_reason")),
                        "source_dbs": source_db_text(item),
                        "rsid": safe_text(variant.get("rsid")) if isinstance(variant, Mapping) else "",
                        "gene": safe_text(variant.get("gene")) if isinstance(variant, Mapping) else "",
                        "genotype": safe_text(variant.get("genotype")) if isinstance(variant, Mapping) else "",
                        "variant": safe_text(variant.get("variant")) if isinstance(variant, Mapping) else "",
                        "evidence_type": safe_text(variant.get("evidence_type")) if isinstance(variant, Mapping) else "",
                        "evidence_role": safe_text(variant.get("evidence_role")) if isinstance(variant, Mapping) else "",
                        "causality_level": safe_text(variant.get("causality_level")) if isinstance(variant, Mapping) else "",
                        "why_it_matters": safe_text(variant.get("why_it_matters")) if isinstance(variant, Mapping) else "",
                        "template_item_conclusion": safe_text(item.get("template_item_conclusion")),
                        "reporting_boundary": safe_text(item.get("reporting_boundary")),
                        "llm_review_status": safe_text(item.get("llm_review_status")),
                        "can_enter_template_gate": str(gate),
                    }
                    writer.writerow(row)
                    row_count += 1
    return row_count


def write_filled_templates_md(path: Path, filled: dict[str, Any], sample_items_per_template: int) -> None:
    lines: list[str] = []
    lines.append(f"# {filled['case_id']} 填入 16 个模板结果")
    lines.append("")
    lines.append(f"- 输入文件：`{filled['input_file']}`")
    lines.append(f"- 输出模板数：{filled['template_count']}")
    lines.append("- 完整逐项证据请看 `filled_templates/` 下的 16 个模板 JSON 和 `evidence_trace.csv`。")
    lines.append("")
    for index, template in enumerate(filled.get("templates", []), start=1):
        if not isinstance(template, Mapping):
            continue
        route = template.get("route_evidence", {})
        if not isinstance(route, Mapping):
            route = {}
        lines.append(f"## {index}. {template.get('template_id')} / {template.get('template_name')}")
        lines.append("")
        lines.append(f"- 填充模式：`{template.get('template_fill_mode')}`")
        lines.append(f"- 条目数：{template.get('item_count')}")
        lines.append(
            "- 路由证据："
            f"{safe_int(route.get('variant_count'))} 个变异，"
            f"{safe_int(route.get('gene_count'))} 个基因，"
            f"{safe_int(route.get('rsid_count'))} 个 rsID。"
        )
        lines.append(f"- 知识库验证计数：`{template.get('knowledge_base_validation_counts')}`")
        lines.append(f"- 填充包：`{template.get('template_fill_packet')}`")
        lines.append(f"- 验证包：`{template.get('template_validation_packet')}`")
        items = template.get("items", [])
        if isinstance(items, list) and items:
            lines.append("")
            lines.append("| 条目 | Level | 为什么是这个等级 | 建议 | 关键变异示例 |")
            lines.append("|---|---|---|---|---|")
            for item in items[:sample_items_per_template]:
                if not isinstance(item, Mapping):
                    continue
                variants = variant_rows_from_item(item)
                variant_text = "无"
                if variants:
                    first = variants[0]
                    variant_text = f"{safe_text(first.get('gene'))}/{safe_text(first.get('rsid'))} {safe_text(first.get('variant'))}"
                lines.append(
                    "| "
                    f"{safe_text(item.get('trait_name_cn')) or safe_text(item.get('trait_name_en'))} | "
                    f"{safe_text(item.get('level'))} / {safe_int(item.get('level_score'))} | "
                    f"{shorten(item.get('why_level'), 120)} | "
                    f"{shorten(item.get('recommendation'), 100)} | "
                    f"{shorten(variant_text, 100)} |"
                )
            if len(items) > sample_items_per_template:
                lines.append("")
                lines.append(f"- 其余 {len(items) - sample_items_per_template} 个条目见 `filled_templates.json`。")
        else:
            lines.append("- 当前模板没有可填条目。")
        lines.append("")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def copy_top_level_deliverable(source: Path, destination: Path) -> None:
    if source.exists():
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)


def build_reports(
    args: argparse.Namespace,
    paths: dict[str, Path],
    logger: PipelineLogger,
    elapsed_seconds: float,
) -> dict[str, Any]:
    output_dir = paths["output_dir"]
    packets = load_template_packets(paths)
    stage5_map = load_stage5_template_map(paths)
    filled = build_filled_templates(packets, paths, stage5_map, args.case_id)
    llm_advice_report: dict[str, Any] = {
        "status": "not_requested",
        "requested_items": 0,
        "applied_items": 0,
        "validated_items": 0,
        "usage": {"llm_call_count": 0, "prompt_tokens": 0, "completion_tokens": 0, "total_tokens": 0},
    }
    if args.llm_plan in {"advice", "full"}:
        logger.add("## stage6_llm_customer_advice")
        logger.add(f"llm_plan={args.llm_plan}")
        advice_started = time.perf_counter()
        try:
            llm_advice_report = apply_llm_advice(
                filled,
                api_key_env=args.llm_api_key_env,
                model=args.llm_model,
                provider=args.llm_provider,
                base_url=args.llm_base_url,
                timeout_sec=args.llm_timeout_sec,
                thinking_enabled=args.llm_thinking,
                max_items=args.llm_advice_max_items,
                validate=args.llm_plan == "full",
                cache_dir=PROJECT_ROOT / "outputs" / "llm_cache",
            )
        except Exception as exc:
            try:
                requested_items = len(build_advice_cards(filled, max_items=args.llm_advice_max_items)[0])
            except Exception:
                requested_items = 0
            llm_advice_report = {
                "status": "failed_rule_fallback",
                "error": str(exc),
                "requested_items": requested_items,
                "applied_items": 0,
                "validated_items": 0,
                "usage": {
                    "llm_call_count": 0,
                    "prompt_tokens": 0,
                    "completion_tokens": 0,
                    "total_tokens": 0,
                },
            }
        advice_elapsed = time.perf_counter() - advice_started
        llm_advice_report["elapsed_seconds"] = round(advice_elapsed, 3)
        logger.add(json.dumps(llm_advice_report, ensure_ascii=False))
        logger.add(f"[elapsed_seconds] {advice_elapsed:.3f}")
        logger.add("")

    safety_repair_report = repair_user_visible_output(filled)
    logger.add("## deterministic_output_safety_repair")
    logger.add(json.dumps(safety_repair_report, ensure_ascii=False))
    logger.add("")

    filled_json = output_dir / "filled_templates.json"
    filled_md = output_dir / "filled_templates.md"
    evidence_csv = output_dir / "evidence_trace.csv"
    run_report_json = output_dir / "run_report.json"
    token_usage_json = output_dir / "token_usage.json"
    llm_advice_json = output_dir / "llm_advice_report.json"
    quality_gate_json = output_dir / "report_quality_gate.json"
    pipeline_log = output_dir / "pipeline_log.txt"

    template_files = write_individual_template_jsons(filled, output_dir)
    filled_manifest = build_filled_templates_manifest(filled, template_files, output_dir)
    quality_gate = audit_filled_templates(filled, expected_template_count=16)
    write_json(quality_gate_json, quality_gate)
    logger.add("## report_quality_gate")
    logger.add(json.dumps(quality_gate, ensure_ascii=False))
    logger.add("")
    write_json(filled_json, filled_manifest)
    write_filled_templates_md(filled_md, filled, max(1, args.sample_items_per_template))
    evidence_rows = write_evidence_trace(evidence_csv, packets, stage5_map, filled)
    write_json(llm_advice_json, llm_advice_report)

    fill_manifest = load_json(paths["fill_dir"] / "template_fill_manifest.json")
    merge_summary = load_json(paths["merge_dir"] / "final_template_merge_summary.json")
    demo_data = load_json(paths["demo_dir"] / "case_template_demo_data.json")
    stage1_stats = load_json(paths["stage1_dir"] / "variants_stats.json")
    chunk_manifest = load_json(paths["stage2_dir"] / "chunk_manifest.json")
    routing_summary = load_json(paths["stage4_dir"] / "routing_summary.json")
    token_usage = collect_token_usage_from_paths([paths["fill_dir"]])
    if safe_text(fill_manifest.get("llm_mode")) == "off":
        token_usage = {"llm_call_count": 0, "prompt_tokens": 0, "completion_tokens": 0, "total_tokens": 0}
    advice_usage = llm_advice_report.get("usage", {})
    if not isinstance(advice_usage, Mapping):
        advice_usage = {}
    token_usage = merge_token_usage(token_usage, advice_usage)
    token_payload = {
        "llm_plan": args.llm_plan or "legacy",
        "llm_mode": fill_manifest.get("llm_mode"),
        "llm_model": args.llm_model,
        "llm_max_traits": fill_manifest.get("llm_max_traits", args.llm_max_traits),
        "llm_advice_max_items": args.llm_advice_max_items,
        "llm_reviewed_traits": fill_manifest.get("llm_reviewed_traits", 0),
        "llm_skipped_by_cap": fill_manifest.get("llm_skipped_by_cap", 0),
        "llm_advice": llm_advice_report,
        "usage": token_usage,
        "cost_estimate": estimate_cost(
            token_usage,
            args.cost_input_per_1m_tokens,
            args.cost_output_per_1m_tokens,
        ),
    }
    write_json(token_usage_json, token_payload)

    run_report = {
        "case_id": args.case_id,
        "input_file": str(paths["mutation_json"]),
        "output_dir": str(output_dir),
        "work_dir": str(paths["work_dir"]),
        "elapsed_seconds": round(elapsed_seconds, 3),
        "pipeline_steps": logger.steps,
        "inputs": {
            "mutation_json": str(paths["mutation_json"]),
            "template_catalog": str(paths["stage0_dir"] / "template_catalog.json"),
            "knowledge_base_manifest": str(paths["knowledge_base_manifest"]),
            "trait_evidence_dir": str(paths["evidence_dir"]),
            "keyword_map": str(paths["keyword_map"]),
        },
        "outputs": {
            "filled_templates_manifest_json": str(filled_json),
            "filled_template_json_dir": str(output_dir / "filled_templates"),
            "filled_template_json_files": [row["json_file"] for row in template_files],
            "filled_templates_md": str(filled_md),
            "evidence_trace_csv": str(evidence_csv),
            "run_report_json": str(run_report_json),
            "token_usage_json": str(token_usage_json),
            "llm_advice_report_json": str(llm_advice_json),
            "report_quality_gate_json": str(quality_gate_json),
            "pipeline_log_txt": str(pipeline_log),
            "raw_template_fill_manifest": str(paths["fill_dir"] / "template_fill_manifest.json"),
            "raw_merge_summary": str(paths["merge_dir"] / "final_template_merge_summary.json"),
            "raw_demo_data": str(paths["demo_dir"] / "case_template_demo_data.json"),
        },
        "summary": {
            "total_variants_detected": safe_int(stage1_stats.get("detected_variant_count") or stage1_stats.get("scanned_variant_count")),
            "total_variants_read": safe_int(stage1_stats.get("normalized_variant_count") or stage1_stats.get("retained_variant_count")) or count_jsonl(paths["stage1_dir"] / "variants.jsonl"),
            "chunk_count": safe_int(chunk_manifest.get("chunk_count")),
            "chunk_size": args.chunk_size,
            "unmatched_variants": safe_int(routing_summary.get("unmatched_variant_count")) or count_jsonl(paths["stage4_dir"] / "unmatched_variants.jsonl"),
            "template_count": filled["template_count"],
            "template_json_file_count": len(template_files),
            "filled_template_count": sum(1 for template in filled["templates"] if safe_int(template.get("item_count")) > 0),
            "template_item_count": sum(safe_int(template.get("item_count")) for template in filled["templates"]),
            "evidence_trace_rows": evidence_rows,
            "knowledge_base_trait_count": safe_int(fill_manifest.get("trait_count")),
            "knowledge_base_template_count": safe_int(fill_manifest.get("template_count")),
            "knowledge_base_reuse_rule": fill_manifest.get("knowledge_base_reuse_rule"),
            "manual_review_queue_count": safe_int(merge_summary.get("manual_review_queue_count")),
            "knowledge_base_used_twice_required": bool(merge_summary.get("knowledge_base_used_twice_required")),
            "report_publishable": bool(quality_gate.get("publishable")),
            "report_quality_error_count": safe_int(quality_gate.get("error_count")),
            "report_quality_warning_count": safe_int(quality_gate.get("warning_count")),
            "llm_plan": args.llm_plan or "legacy",
            "llm_mode": fill_manifest.get("llm_mode"),
            "llm_advice": llm_advice_report,
            "deterministic_output_safety_repair": safety_repair_report,
            "token_usage": token_usage,
        },
        "demo_overview": demo_data.get("overview", {}) if isinstance(demo_data, Mapping) else {},
        "boundary": [
            "LLM is not allowed to invent trait-template membership. A template item must carry routing evidence, knowledge-base generation input, and knowledge-base validation input.",
            "When llm_mode=off, the pipeline is deterministic and token usage is zero.",
            "When llm_mode=controlled, the LLM only rewrites/explains inside the supplied evidence bundle; token usage is recorded in token_usage.json.",
            "When llm_plan=advice, template membership stays deterministic and the LLM only writes customer-facing advice from bounded evidence.",
            "When llm_plan=full, controlled LLM review participates in template explanation and the final customer advice is validated against the same evidence cards.",
            "Bridge rows mean there is gene/rsID overlap with the existing knowledge base; they are marked as bridge explanations, not direct clinical diagnosis.",
        ],
    }
    write_json(run_report_json, run_report)

    logger.add("# Deliverables")
    outputs_payload = run_report.get("outputs", {})
    if isinstance(outputs_payload, Mapping):
        for key, value in outputs_payload.items():
            logger.add(f"- {key}: {value}")
    pipeline_log.write_text("\n".join(logger.lines) + "\n", encoding="utf-8")

    if args.quality_gate_mode == "strict" and not quality_gate.get("publishable"):
        raise RuntimeError(
            f"Report quality gate blocked publication: {quality_gate.get('error_count')} error(s). "
            f"See {quality_gate_json}."
        )

    return run_report


def main() -> None:
    args = build_parser().parse_args()
    apply_llm_plan_defaults(args)
    started = time.perf_counter()
    paths = prepare_paths(args)

    logger = PipelineLogger()
    logger.add(f"# {args.case_id} backend analysis demo")
    logger.add(f"mutation_json={paths['mutation_json']}")
    logger.add(f"output_dir={paths['output_dir']}")
    logger.add(f"llm_plan={args.llm_plan or 'legacy'}")
    logger.add(f"llm_mode={args.llm_mode}")
    logger.add("")

    try:
        run_backend_pipeline(args, paths, logger)
    finally:
        partial_log = paths["output_dir"] / "pipeline_log.txt"
        partial_log.write_text("\n".join(logger.lines) + "\n", encoding="utf-8")

    elapsed = time.perf_counter() - started
    run_report = build_reports(args, paths, logger, elapsed)

    summary = run_report["summary"]
    print("")
    print(f"{args.case_id} backend analysis demo completed")
    print(f"- input_file: {run_report['input_file']}")
    print(f"- output_dir: {run_report['output_dir']}")
    print(f"- templates: {summary['template_count']}")
    print(f"- filled_templates: {summary['filled_template_count']}")
    print(f"- template_items: {summary['template_item_count']}")
    print(f"- variants_read: {summary['total_variants_read']}")
    print(f"- unmatched_variants: {summary['unmatched_variants']}")
    print(f"- evidence_trace_rows: {summary['evidence_trace_rows']}")
    print(f"- llm_plan: {summary['llm_plan']}")
    print(f"- llm_mode: {summary['llm_mode']}")
    print(f"- total_tokens: {summary['token_usage']['total_tokens']}")
    print(f"- elapsed_seconds: {run_report['elapsed_seconds']}")
    print(f"- filled_template_json_dir: {run_report['outputs']['filled_template_json_dir']}")
    print(f"- filled_templates_manifest_json: {run_report['outputs']['filled_templates_manifest_json']}")
    print(f"- evidence_trace_csv: {run_report['outputs']['evidence_trace_csv']}")
    print(f"- run_report_json: {run_report['outputs']['run_report_json']}")


if __name__ == "__main__":
    main()
