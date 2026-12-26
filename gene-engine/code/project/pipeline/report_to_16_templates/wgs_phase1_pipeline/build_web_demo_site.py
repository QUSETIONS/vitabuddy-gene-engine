from __future__ import annotations

import argparse
import json
import shutil
from collections import Counter
from html import escape
from pathlib import Path
from typing import TypedDict, cast

PROJECT_ROOT = Path(__file__).resolve().parent.parent

NAV_ITEMS = [
    ("index.html", "控制台", "全局总览", "⌂"),
    ("about.html", "流程说明", "证据机制", "⇄"),
    ("knowledge.html", "知识库", "两次使用", "◉"),
    ("workbench.html", "工作台", "选择项目", "◇"),
    ("templates.html", "模板输出", "16 个分区", "▦"),
    ("template_audit.html", "模板核验", "逐项对照", "✓"),
]

TEMPLATE_CARDS = [
    ("健康风险", "疾病风险与临床提醒口径", "取最高证据等级，强调不可诊断边界"),
    ("遗传倾向", "体质、代谢和多基因倾向", "输出高倾向/低倾向，不直接等同疾病"),
    ("药物指南", "药物反应与用药安全", "仅做遗传证据解释，不替代医嘱"),
    ("饮食偏好", "牛奶、柠檬、咖啡因、酒精等", "不是越高越好，解释为偏好或耐受倾向"),
    ("运动健康", "运动反应、损伤风险、恢复能力", "按证据等级合并展示"),
    ("营养代谢", "维生素、脂质、糖代谢相关", "区分直接命中和基因层支持"),
    ("心理特质", "压力、睡眠、情绪相关倾向", "弱化诊断词，强调行为倾向"),
    ("生活指导", "作息、环境反应、日常管理", "只给证据说明，不给处方建议"),
    ("肿瘤风险", "肿瘤易感和家族风险提示", "优先保留强证据和来源链"),
    ("心血管", "高血压、房颤、血脂等", "疾病类采用高于低、低于缺失的提醒逻辑"),
    ("免疫炎症", "炎症、免疫缺陷、自身免疫", "分开直接疾病注释和 GWAS 易感性"),
    ("骨骼肌肉", "骨密度、关节、肌肉力量", "倾向型输出避免过度医疗化"),
    ("生殖健康", "生育、妊娠和激素相关", "需要保留边界和证据等级"),
    ("皮肤感官", "色素、感觉、过敏相关", "按 trait 证据链呈现"),
    ("研究项目", "尚未稳定归类的研究 trait", "明确现有知识库覆盖状态"),
    ("未归档候选", "路由命中但知识库不足", "允许展示，但标明待补知识库"),
]


class SiteMetrics(TypedDict):
    trait_count: int
    coverage_counts: dict[str, int]
    reference_trait_count: int
    reference_row_count: int
    sample_matched_reference_count: int
    template_counts: dict[str, int]
    category_counts: dict[str, int]
    first_updated: str


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Assemble a multi-page WGS phase-1 demo app.")
    _ = parser.add_argument(
        "--trait-demo-dir",
        default=str(PROJECT_ROOT / "outputs" / "demo"),
        help="Directory containing trait_evidence_demo.html and related assets.",
    )
    _ = parser.add_argument(
        "--template-demo-dir",
        default=str(PROJECT_ROOT / "outputs" / "demo_case_10010"),
        help="Directory containing case_template_demo.html and related assets.",
    )
    _ = parser.add_argument(
        "--output-dir",
        default=str(PROJECT_ROOT / "outputs" / "web_demo_10010"),
        help="Directory that will host the unified static site.",
    )
    return parser


def copy_if_exists(src: Path, dst: Path) -> None:
    if not src.exists():
        raise FileNotFoundError(f"Missing demo asset: {src}")
    _ = shutil.copy2(src, dst)


def read_json_if_exists(path: Path) -> dict[str, object]:
    if not path.exists():
        return {}
    loaded = cast(object, json.loads(path.read_text(encoding="utf-8")))
    if isinstance(loaded, dict):
        return cast(dict[str, object], loaded)
    return {}


def fmt_number(value: object) -> str:
    if isinstance(value, str | int | float):
        try:
            return f"{int(value):,}"
        except ValueError:
            return "0"
    return "0"


def int_from_mapping(mapping: dict[str, object], key: str) -> int:
    value = mapping.get(key)
    if isinstance(value, str | int | float):
        try:
            return int(value)
        except ValueError:
            return 0
    return 0


def safe_str(value: object, fallback: str = "") -> str:
    return value if isinstance(value, str) else fallback


def short_text(value: object, limit: int = 120) -> str:
    text = safe_str(value).strip()
    if len(text) <= limit:
        return text
    return text[: limit - 1].rstrip() + "…"


def list_preview(values: object, limit: int = 8) -> str:
    if not isinstance(values, list):
        return "无"
    typed_values = cast(list[object], values)
    filtered = [str(value) for value in typed_values if value]
    if not filtered:
        return "无"
    shown = filtered[:limit]
    suffix = f" 等 {len(filtered)} 项" if len(filtered) > limit else ""
    return "、".join(shown) + suffix


def dict_preview(mapping: object) -> str:
    if not isinstance(mapping, dict) or not mapping:
        return "无"
    parts = [f"{key}: {value}" for key, value in cast(dict[str, object], mapping).items()]
    return "；".join(parts)


def template_mode_label(mode: str) -> tuple[str, str]:
    if mode == "direct_only":
        return ("直接知识库验证", "direct")
    if mode == "bridge_only":
        return ("桥接解释", "bridge")
    if mode:
        return (mode, "bridge")
    return ("现有知识库未覆盖", "missing")


def read_template_audit(template_demo_dir: Path) -> dict[str, object]:
    case_path = template_demo_dir / "case_template_demo_data.json"
    payload = read_json_if_exists(case_path)
    overview_obj = payload.get("overview")
    overview = cast(dict[str, object], overview_obj) if isinstance(overview_obj, dict) else {}
    templates_obj = payload.get("templates")
    templates = cast(list[object], templates_obj) if isinstance(templates_obj, list) else []

    rows: list[dict[str, object]] = []
    direct_count = 0
    bridge_count = 0
    missing_count = 0
    for index, template_obj in enumerate(templates, start=1):
        if not isinstance(template_obj, dict):
            continue
        template = cast(dict[str, object], template_obj)
        routing_obj = template.get("phase1_routing")
        routing = cast(dict[str, object], routing_obj) if isinstance(routing_obj, dict) else {}
        fill_obj = template.get("knowledge_base_fill")
        fill = cast(dict[str, object], fill_obj) if isinstance(fill_obj, dict) else {}
        merge_obj = template.get("knowledge_base_merge")
        merge = cast(dict[str, object], merge_obj) if isinstance(merge_obj, dict) else {}
        mode = safe_str(fill.get("template_fill_mode"))
        status_label, status_kind = template_mode_label(mode)
        if status_kind == "direct":
            direct_count += 1
        elif status_kind == "bridge":
            bridge_count += 1
        else:
            missing_count += 1

        items_obj = fill.get("items")
        items = cast(list[object], items_obj) if isinstance(items_obj, list) else []
        first_items: list[dict[str, object]] = []
        for item_obj in items[:8]:
            if not isinstance(item_obj, dict):
                continue
            item = cast(dict[str, object], item_obj)
            kb_inputs_obj = item.get("knowledge_base_inputs")
            kb_inputs = cast(dict[str, object], kb_inputs_obj) if isinstance(kb_inputs_obj, dict) else {}
            kb_validation_obj = item.get("knowledge_base_validation")
            kb_validation = (
                cast(dict[str, object], kb_validation_obj) if isinstance(kb_validation_obj, dict) else {}
            )
            trace_obj = item.get("evidence_traceability")
            trace = cast(dict[str, object], trace_obj) if isinstance(trace_obj, dict) else {}
            first_items.append(
                {
                    "trait_id": safe_str(item.get("trait_id")),
                    "trait_name_cn": safe_str(item.get("trait_name_cn")),
                    "trait_name_en": safe_str(item.get("trait_name_en")),
                    "current_label": safe_str(item.get("current_label")),
                    "fill_method": safe_str(item.get("fill_method")),
                    "conclusion": short_text(item.get("template_item_conclusion"), 360),
                    "definition": short_text(item.get("template_item_definition"), 180),
                    "explanation": short_text(item.get("template_item_explanation"), 360),
                    "boundary": short_text(item.get("reporting_boundary"), 300),
                    "generation_input": safe_str(kb_inputs.get("generation_input")),
                    "validation_input": safe_str(kb_inputs.get("validation_input")),
                    "same_bundle_reused": bool(kb_inputs.get("same_bundle_reused")),
                    "validation_verdict": safe_str(kb_validation.get("verdict"), "unknown"),
                    "validation_reason": short_text(kb_validation.get("verdict_reason"), 260),
                    "source_dbs": list_preview(trace.get("source_dbs"), 5),
                    "key_variant_count": int_from_mapping(trace, "key_evidence_variant_count"),
                    "key_variants_preview": trace.get("key_variants_preview", []),
                }
            )

        rows.append(
            {
                "index": index,
                "template_name": safe_str(template.get("template_name")),
                "status_label": status_label,
                "status_kind": status_kind,
                "coverage_note": safe_str(template.get("coverage_note")),
                "variant_count": int_from_mapping(routing, "variant_count"),
                "gene_count": int_from_mapping(routing, "gene_count"),
                "rsid_count": int_from_mapping(routing, "rsid_count"),
                "genes_preview": routing.get("genes_preview", []),
                "rsids_preview": routing.get("rsids_preview", []),
                "evidence_types": routing.get("evidence_types", {}),
                "matched_topics": routing.get("matched_topics", []),
                "routing_variants_preview": routing.get("variants_preview", []),
                "item_count": int_from_mapping(fill, "item_count"),
                "template_fill_mode": mode or "missing",
                "template_fill_packet": safe_str(fill.get("template_fill_packet")),
                "template_validation_packet": safe_str(fill.get("template_validation_packet")),
                "knowledge_base_validation_counts": fill.get("knowledge_base_validation_counts", {}),
                "merge_highest_display_level": safe_str(merge.get("highest_display_level")),
                "merge_additive_points": int_from_mapping(merge, "additive_points"),
                "merge_reuse_passed": bool(merge.get("knowledge_base_reuse_passed")),
                "merge_manual_review_queue_count": int_from_mapping(merge, "manual_review_queue_count"),
                "items_preview": first_items,
            }
        )

    return {
        "source": str(case_path),
        "overview": overview,
        "summary": {
            "template_count": len(rows),
            "direct_knowledge_base_template_count": direct_count,
            "bridge_template_count": bridge_count,
            "missing_template_count": missing_count,
            "stage1_total_variant_count": int_from_mapping(overview, "stage1_total_variant_count"),
            "stage1_filtered_variant_count": int_from_mapping(overview, "stage1_filtered_variant_count"),
            "stage2_chunk_count": int_from_mapping(overview, "stage2_chunk_count"),
            "stage4_unmatched_variant_count": int_from_mapping(overview, "stage4_unmatched_variant_count"),
            "knowledge_base_trait_count": int_from_mapping(overview, "knowledge_base_trait_count"),
            "knowledge_base_template_count": int_from_mapping(overview, "knowledge_base_template_count"),
        },
        "field_contract": [
            "template_name",
            "phase1_routing.variant_count/gene_count/rsid_count/evidence_types",
            "knowledge_base_fill.item_count/template_fill_mode/items",
            "item.trait_id/trait_name/current_label",
            "item.template_item_definition/template_item_explanation/reporting_boundary",
            "item.knowledge_base_inputs.generation_input",
            "item.knowledge_base_inputs.validation_input",
            "item.knowledge_base_validation.verdict",
            "item.evidence_traceability.source_dbs/key_variants_preview",
            "knowledge_base_merge.highest_display_level/additive_points/reuse_passed",
        ],
        "rows": rows,
    }


def read_site_metrics(trait_demo_dir: Path) -> SiteMetrics:
    data_path = trait_demo_dir / "trait_evidence_demo_index.json"
    if not data_path.exists():
        data_path = trait_demo_dir / "trait_evidence_demo_data.json"

    payload = read_json_if_exists(data_path)
    traits_obj = payload.get("traits")
    traits: list[object] = cast(list[object], traits_obj) if isinstance(traits_obj, list) else []
    reference_obj = payload.get("reference_catalog")
    reference_catalog = (
        cast(dict[str, object], reference_obj)
        if isinstance(reference_obj, dict)
        else read_json_if_exists(trait_demo_dir / "gwas_reference_catalog.json")
    )
    coverage_obj = payload.get("coverage_counts")
    raw_coverage = cast(dict[str, object], coverage_obj) if isinstance(coverage_obj, dict) else {}
    coverage_counts = {
        "kb_direct_supported": int_from_mapping(raw_coverage, "kb_direct_supported"),
        "kb_gwas_sample_match": int_from_mapping(raw_coverage, "kb_gwas_sample_match"),
        "kb_gene_level_only": int_from_mapping(raw_coverage, "kb_gene_level_only"),
    }

    template_counts: Counter[str] = Counter()
    category_counts: Counter[str] = Counter()
    for trait_obj in traits:
        if not isinstance(trait_obj, dict):
            continue
        trait = cast(dict[str, object], trait_obj)
        templates_obj = trait.get("candidate_templates")
        if isinstance(templates_obj, list):
            templates = cast(list[object], templates_obj)
            for template in templates:
                template_counts[str(template)] += 1
        target_scope_obj = trait.get("target_scope")
        if isinstance(target_scope_obj, dict):
            target_scope = cast(dict[str, object], target_scope_obj)
            categories_obj = target_scope.get("categories")
            if isinstance(categories_obj, list):
                categories = cast(list[object], categories_obj)
                for category in categories:
                    category_counts[str(category)] += 1

    return {
        "trait_count": int_from_mapping(payload, "trait_count") or len(traits),
        "coverage_counts": coverage_counts,
        "reference_trait_count": int_from_mapping(reference_catalog, "raw_gwas_trait_count"),
        "reference_row_count": int_from_mapping(reference_catalog, "raw_gwas_row_count"),
        "sample_matched_reference_count": int_from_mapping(reference_catalog, "sample_matched_reference_count"),
        "template_counts": dict(template_counts.most_common()),
        "category_counts": dict(category_counts.most_common()),
        "first_updated": safe_str(reference_catalog.get("built_at"), "本地生成"),
    }


def build_app_css() -> str:
    return """@charset "utf-8";
:root {
  --paper: #fbf6ec;
  --paper-deep: #f0e5d4;
  --card: rgba(255, 252, 245, 0.9);
  --card-solid: #fffaf1;
  --ink: #0b2d3a;
  --ink-soft: #345563;
  --muted: #6c8187;
  --teal: #06404b;
  --teal-2: #0d6470;
  --teal-3: #dcecee;
  --copper: #a76535;
  --copper-2: #f0dcc2;
  --gold: #c6933e;
  --line: #ddcdb9;
  --line-strong: #c8ae8f;
  --green: #5d7355;
  --red: #a9503a;
  --shadow: 0 28px 70px rgba(31, 47, 51, 0.16);
  --shadow-soft: 0 16px 38px rgba(31, 47, 51, 0.1);
  --serif: "Noto Serif SC", "Source Han Serif SC", "Songti SC", Georgia, serif;
  --sans: "Noto Sans SC", "Source Han Sans SC", "Microsoft YaHei", "Segoe UI", sans-serif;
}

* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
  margin: 0;
  min-height: 100vh;
  color: var(--ink);
  font-family: var(--sans);
  background:
    radial-gradient(circle at 18% 8%, rgba(166, 101, 53, 0.18), transparent 28%),
    radial-gradient(circle at 92% 14%, rgba(13, 100, 112, 0.16), transparent 31%),
    linear-gradient(120deg, rgba(11, 45, 58, 0.045) 0 1px, transparent 1px 100%),
    linear-gradient(180deg, #fffaf2 0%, var(--paper) 48%, var(--paper-deep) 100%);
  background-size: auto, auto, 34px 34px, auto;
}
a { color: inherit; }
body::before {
  content: "";
  position: fixed;
  inset: 0 0 0 248px;
  pointer-events: none;
  opacity: 0.18;
  background:
    radial-gradient(circle at 73% 18%, transparent 0 34px, rgba(6,64,75,0.2) 35px 36px, transparent 37px),
    radial-gradient(circle at 79% 24%, transparent 0 20px, rgba(166,101,53,0.24) 21px 22px, transparent 23px),
    repeating-linear-gradient(76deg, transparent 0 36px, rgba(6,64,75,0.14) 37px 38px, transparent 39px 72px);
}

h1, h2, h3 { font-family: var(--serif); letter-spacing: -0.035em; }
p { margin: 0; }
.btn {
  min-height: 46px;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  gap: 8px;
  border: 1px solid transparent;
  border-radius: 999px;
  padding: 0 18px;
  color: var(--ink);
  font-weight: 900;
  text-decoration: none;
  cursor: pointer;
  transition: transform 160ms ease, box-shadow 160ms ease, background 160ms ease;
}
.btn:hover { transform: translateY(-1px); box-shadow: var(--shadow-soft); }
.btn-primary { color: #fff8ef; background: var(--ink); }
.btn-teal { color: #fff8ef; background: var(--teal-2); }
.btn-amber { color: #fff8ef; background: var(--copper); }
.btn-ghost { border-color: var(--line); background: rgba(255,255,255,0.48); }

.login-page {
  min-height: 100vh;
  display: grid;
  place-items: center;
  padding: 28px;
}
.login-shell {
  width: min(1220px, 100%);
  min-height: 690px;
  display: grid;
  grid-template-columns: minmax(0, 1.08fr) minmax(360px, 0.92fr);
  gap: 18px;
}
.login-hero, .login-card, .glass-card, .metric-card, .panel, .flow-panel, .launch-card, .template-card, .detail-card {
  border: 1px solid rgba(221, 205, 185, 0.92);
  background: var(--card);
  box-shadow: var(--shadow);
  backdrop-filter: blur(18px);
}
.login-hero {
  position: relative;
  overflow: hidden;
  border-radius: 40px;
  padding: clamp(30px, 5vw, 60px);
}
.login-hero::before {
  content: "";
  position: absolute;
  right: -68px;
  top: 86px;
  width: 260px;
  height: 470px;
  border-radius: 140px;
  border: 1px solid rgba(6,64,75,0.18);
  background: repeating-linear-gradient(90deg, transparent 0 26px, rgba(6,64,75,0.16) 27px 28px, transparent 29px 56px);
  transform: rotate(-18deg);
}
.login-hero h1 {
  position: relative;
  max-width: 780px;
  margin: 38px 0 18px;
  font-size: clamp(48px, 7.2vw, 92px);
  line-height: 0.96;
}
.lead {
  max-width: 790px;
  color: var(--ink-soft);
  font-size: 17px;
  line-height: 1.9;
}
.product-mark {
  position: relative;
  display: inline-flex;
  align-items: center;
  gap: 11px;
  padding: 9px 14px;
  border: 1px solid rgba(11,45,58,0.14);
  border-radius: 999px;
  background: rgba(255,255,255,0.52);
  font-weight: 950;
  letter-spacing: 0.04em;
}
.mark-dot {
  width: 34px;
  height: 34px;
  display: grid;
  place-items: center;
  border-radius: 50%;
  color: #fff9ef;
  background: linear-gradient(145deg, var(--teal), var(--teal-2));
  font-family: var(--serif);
  box-shadow: inset 0 0 0 1px rgba(255,255,255,0.16);
}
.proof-strip {
  position: relative;
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 13px;
  margin-top: 36px;
}
.proof-chip {
  min-height: 132px;
  padding: 18px;
  border: 1px solid rgba(221,205,185,0.88);
  border-radius: 24px;
  background: rgba(255,255,255,0.48);
}
.proof-chip b { display: block; margin-bottom: 10px; font-size: 15px; }
.proof-chip span { color: var(--muted); line-height: 1.65; font-size: 13px; }
.login-card {
  border-radius: 36px;
  padding: 34px;
  display: flex;
  flex-direction: column;
}
.login-card h2 { margin: 0 0 10px; font-size: 38px; }
.login-card p { color: var(--muted); line-height: 1.75; margin-bottom: 24px; }
.field { display: grid; gap: 8px; margin-bottom: 15px; }
.field label { color: var(--ink-soft); font-size: 13px; font-weight: 900; }
.field input {
  width: 100%;
  min-height: 52px;
  border: 1px solid var(--line);
  border-radius: 18px;
  background: rgba(255,255,255,0.68);
  padding: 0 16px;
  color: var(--ink);
  font: inherit;
}
.login-hint {
  margin-top: auto;
  padding: 17px;
  border-radius: 23px;
  color: var(--ink-soft);
  background: rgba(13,100,112,0.09);
  line-height: 1.7;
  font-size: 13px;
}

.app-layout {
  position: relative;
  min-height: 100vh;
  display: grid;
  grid-template-columns: 248px minmax(0, 1fr);
}
.sidebar {
  position: sticky;
  top: 0;
  z-index: 2;
  height: 100vh;
  padding: 22px 18px;
  color: #f8efe3;
  background:
    radial-gradient(circle at 72% 7%, rgba(255,255,255,0.15), transparent 25%),
    linear-gradient(180deg, #053946 0%, #022b35 68%, #021f28 100%);
  border-right: 1px solid rgba(255,255,255,0.12);
  display: flex;
  flex-direction: column;
  gap: 22px;
}
.sidebar-brand {
  display: flex;
  align-items: center;
  gap: 11px;
  color: #fff8ef;
  text-decoration: none;
  font-weight: 950;
  line-height: 1.25;
}
.sidebar-brand small {
  display: block;
  margin-top: 3px;
  color: rgba(248,239,227,0.64);
  font-weight: 700;
  font-size: 11px;
}
.nav-list { display: grid; gap: 8px; }
.nav-link {
  position: relative;
  display: grid;
  grid-template-columns: 34px 1fr;
  gap: 10px;
  align-items: center;
  min-height: 58px;
  padding: 9px 12px;
  border: 1px solid transparent;
  border-radius: 18px;
  color: rgba(248,239,227,0.74);
  text-decoration: none;
}
.nav-icon {
  width: 34px;
  height: 34px;
  display: grid;
  place-items: center;
  border-radius: 12px;
  border: 1px solid rgba(248,239,227,0.16);
  background: rgba(255,255,255,0.06);
  font-weight: 900;
}
.nav-link span { display: block; font-weight: 950; }
.nav-link small { display: block; margin-top: 2px; color: rgba(248,239,227,0.48); font-weight: 800; }
.nav-link:hover, .nav-link.active {
  color: #fff8ef;
  background: rgba(255,255,255,0.08);
  border-color: rgba(198,147,62,0.7);
}
.nav-link.active::after {
  content: "";
  position: absolute;
  right: -19px;
  top: 50%;
  width: 12px;
  height: 24px;
  background: var(--paper);
  clip-path: polygon(0 0, 100% 50%, 0 100%);
  transform: translateY(-50%);
}
.side-note {
  margin-top: auto;
  padding: 16px;
  border: 1px solid rgba(198,147,62,0.34);
  border-radius: 22px;
  background: rgba(198,147,62,0.12);
  color: rgba(248,239,227,0.74);
  line-height: 1.65;
  font-size: 12px;
}
.main-area {
  position: relative;
  z-index: 1;
  min-width: 0;
  padding: 24px 28px 34px;
}
.topbar {
  min-height: 70px;
  display: flex;
  align-items: flex-start;
  justify-content: space-between;
  gap: 22px;
  margin-bottom: 18px;
}
.page-title h1 {
  margin: 0;
  font-size: clamp(38px, 5vw, 68px);
  line-height: 1.03;
}
.page-title p {
  max-width: 860px;
  margin-top: 10px;
  color: var(--muted);
  line-height: 1.75;
}
.top-actions { display: flex; gap: 10px; flex-wrap: wrap; justify-content: flex-end; }
.system-pill {
  display: inline-flex;
  align-items: center;
  gap: 10px;
  min-height: 42px;
  padding: 0 13px;
  border: 1px solid var(--line);
  border-radius: 999px;
  background: rgba(255,255,255,0.48);
  color: var(--ink-soft);
  font-size: 13px;
  font-weight: 900;
}

.hero-card { display: grid; grid-template-columns: minmax(0, 1fr) 360px; gap: 18px; margin-bottom: 18px; }
.glass-card, .panel, .flow-panel, .launch-card, .detail-card {
  position: relative;
  overflow: hidden;
  border-radius: 30px;
  padding: 26px;
}
.glass-card::before, .launch-card::before, .detail-card::before {
  content: "";
  position: absolute;
  right: 0;
  top: 0;
  width: 82px;
  height: 82px;
  border-top: 4px solid rgba(166,101,53,0.34);
  border-right: 4px solid rgba(166,101,53,0.34);
  border-top-right-radius: 30px;
}
.glass-card h2, .panel h2, .flow-panel h2, .launch-card h2, .detail-card h2 {
  margin: 0 0 12px;
  font-size: clamp(27px, 3vw, 38px);
}
.glass-card p, .panel p, .launch-card p, .detail-card p {
  color: var(--muted);
  line-height: 1.78;
}
.badge-row, .action-row {
  display: flex;
  flex-wrap: wrap;
  gap: 10px;
  margin-top: 20px;
}
.badge {
  display: inline-flex;
  align-items: center;
  min-height: 36px;
  padding: 0 13px;
  border-radius: 999px;
  color: var(--ink-soft);
  background: var(--copper-2);
  font-size: 13px;
  font-weight: 950;
}
.badge.teal { background: var(--teal-3); color: var(--teal); }
.badge.strong { color: #fff8ef; background: var(--copper); }
.stats-grid {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 14px;
  margin-bottom: 18px;
}
.metric-card {
  min-height: 128px;
  border-radius: 24px;
  padding: 18px;
  background: rgba(255,252,245,0.72);
}
.metric-card b {
  display: block;
  margin-bottom: 10px;
  font-family: var(--serif);
  font-size: 36px;
  line-height: 1;
}
.metric-card span {
  display: block;
  color: var(--muted);
  line-height: 1.5;
  font-size: 13px;
}
.grid-2, .grid-3 { display: grid; gap: 18px; margin-bottom: 18px; }
.grid-2 { grid-template-columns: repeat(2, minmax(0, 1fr)); }
.grid-3 { grid-template-columns: repeat(3, minmax(0, 1fr)); }
.list-clean { display: grid; gap: 12px; padding: 0; margin: 0; list-style: none; }
.list-clean li { display: grid; grid-template-columns: 34px 1fr; gap: 12px; color: var(--ink-soft); line-height: 1.65; }
.num {
  width: 34px;
  height: 34px;
  display: grid;
  place-items: center;
  border-radius: 50%;
  color: var(--teal);
  background: var(--teal-3);
  font-style: normal;
  font-size: 12px;
  font-weight: 950;
}

.process-map {
  display: grid;
  grid-template-columns: repeat(7, minmax(118px, 1fr));
  gap: 10px;
  margin-top: 22px;
}
.process-node {
  position: relative;
  min-height: 164px;
  padding: 16px 14px;
  border: 1px solid var(--line);
  border-radius: 22px;
  background: rgba(255,255,255,0.48);
}
.process-node:not(:last-child)::after {
  content: "";
  position: absolute;
  right: -10px;
  top: 50%;
  width: 10px;
  height: 2px;
  background: var(--copper);
}
.process-node b { display: block; color: var(--copper); margin-bottom: 10px; }
.process-node span { color: var(--muted); font-size: 13px; line-height: 1.55; }
.coverage-bar {
  height: 14px;
  display: flex;
  overflow: hidden;
  border-radius: 999px;
  background: rgba(11,45,58,0.1);
  margin: 18px 0 8px;
}
.coverage-bar i { display: block; height: 100%; }
.kb-direct { background: var(--teal-2); }
.kb-gwas { background: var(--copper); }
.kb-gene { background: var(--green); }
.kb-none { background: rgba(11,45,58,0.2); }
.source-grid { display: grid; grid-template-columns: 300px minmax(0, 1fr); gap: 18px; }
.donut {
  width: 220px;
  height: 220px;
  display: grid;
  place-items: center;
  margin: 4px auto 18px;
  border-radius: 50%;
  background: conic-gradient(var(--teal-2) 0 2%, var(--copper) 2% 98%, var(--green) 98% 99%, rgba(11,45,58,0.18) 99% 100%);
}
.donut-inner {
  width: 140px;
  height: 140px;
  display: grid;
  place-items: center;
  border-radius: 50%;
  background: var(--card-solid);
  text-align: center;
  font-weight: 950;
}
.template-grid {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 14px;
}
.template-card {
  min-height: 164px;
  border-radius: 24px;
  padding: 18px;
  box-shadow: var(--shadow-soft);
}
.template-card b { display: block; margin-bottom: 10px; font-size: 19px; }
.template-card span { display: block; color: var(--muted); line-height: 1.56; font-size: 13px; }
.template-card em {
  display: inline-flex;
  margin-top: 14px;
  padding: 6px 10px;
  border-radius: 999px;
  color: var(--copper);
  background: var(--copper-2);
  font-style: normal;
  font-weight: 900;
  font-size: 12px;
}
.audit-summary {
  display: grid;
  grid-template-columns: repeat(6, minmax(0, 1fr));
  gap: 12px;
  margin-bottom: 18px;
}
.audit-chip {
  min-height: 112px;
  padding: 16px;
  border: 1px solid var(--line);
  border-radius: 22px;
  background: rgba(255,255,255,0.52);
}
.audit-chip b {
  display: block;
  margin-bottom: 8px;
  font-family: var(--serif);
  font-size: 30px;
}
.audit-chip span { color: var(--muted); line-height: 1.5; font-size: 13px; }
.audit-tools {
  position: sticky;
  top: 14px;
  z-index: 3;
  display: grid;
  grid-template-columns: minmax(240px, 1fr) 220px 160px;
  gap: 10px;
  margin-bottom: 16px;
  padding: 12px;
  border: 1px solid rgba(221,205,185,0.9);
  border-radius: 24px;
  background: rgba(251,246,236,0.92);
  box-shadow: var(--shadow-soft);
  backdrop-filter: blur(14px);
}
.audit-tools input, .audit-tools select {
  min-height: 46px;
  width: 100%;
  border: 1px solid var(--line);
  border-radius: 16px;
  background: rgba(255,255,255,0.72);
  color: var(--ink);
  padding: 0 14px;
  font: inherit;
  font-weight: 800;
}
.audit-table-wrap {
  overflow: auto;
  border: 1px solid var(--line);
  border-radius: 28px;
  background: rgba(255,252,245,0.72);
  box-shadow: var(--shadow-soft);
}
.audit-table {
  width: 100%;
  min-width: 1180px;
  border-collapse: collapse;
}
.audit-table th, .audit-table td {
  padding: 15px 14px;
  border-bottom: 1px solid rgba(221,205,185,0.82);
  text-align: left;
  vertical-align: top;
}
.audit-table th {
  position: sticky;
  top: 0;
  z-index: 1;
  color: var(--ink);
  background: var(--paper-deep);
  font-size: 13px;
  letter-spacing: 0.02em;
}
.audit-table td {
  color: var(--ink-soft);
  line-height: 1.58;
  font-size: 13px;
}
.audit-template-name {
  color: var(--ink);
  font-weight: 950;
  font-size: 16px;
}
.status-pill {
  display: inline-flex;
  align-items: center;
  min-height: 30px;
  padding: 0 10px;
  border-radius: 999px;
  font-size: 12px;
  font-weight: 950;
  white-space: nowrap;
}
.status-pill.direct { color: var(--paper); background: var(--teal-2); }
.status-pill.bridge { color: var(--copper); background: var(--copper-2); }
.status-pill.missing { color: var(--red); background: rgba(169,80,58,0.12); }
.audit-list {
  display: grid;
  gap: 8px;
  min-width: 230px;
}
.audit-list b { color: var(--ink); }
.audit-list small {
  display: block;
  color: var(--muted);
  line-height: 1.5;
  word-break: break-word;
}
.preview-box {
  max-width: 560px;
  max-height: 220px;
  overflow: auto;
  padding: 10px;
  border: 1px solid rgba(221,205,185,0.78);
  border-radius: 16px;
  background: rgba(255,255,255,0.52);
  word-break: break-word;
}
.audit-detail-grid {
  display: grid;
  grid-template-columns: 1fr;
  gap: 12px;
  margin-top: 12px;
}
.audit-mini {
  padding: 14px;
  border: 1px solid var(--line);
  border-radius: 18px;
  background: rgba(255,255,255,0.48);
}
.audit-mini summary {
  cursor: pointer;
  color: var(--ink);
  font-weight: 950;
  line-height: 1.4;
}
.audit-mini b { display: block; margin-bottom: 7px; color: var(--ink); }
.audit-mini span { color: var(--muted); font-size: 13px; line-height: 1.55; }
.audit-proof-stack {
  display: grid;
  gap: 10px;
  margin-top: 12px;
}
.audit-proof-stack p {
  margin: 0;
  padding: 10px;
  border: 1px solid rgba(221,205,185,0.72);
  border-radius: 14px;
  background: rgba(250,246,238,0.58);
  color: var(--muted);
  font-size: 13px;
  line-height: 1.62;
  word-break: break-word;
}
.audit-proof-stack p b {
  margin-bottom: 4px;
  color: var(--copper);
  font-size: 12px;
  letter-spacing: 0.03em;
}
.variant-grid {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 10px;
}
.variant-card {
  display: grid;
  gap: 6px;
  padding: 12px;
  border: 1px solid rgba(80,119,129,0.2);
  border-radius: 16px;
  background: rgba(255,255,255,0.62);
}
.variant-card b {
  color: var(--ink);
  font-size: 13px;
}
.variant-card span {
  color: var(--muted);
  font-size: 12px;
  line-height: 1.5;
  word-break: break-word;
}
.variant-empty {
  padding: 10px;
  border: 1px dashed rgba(80,119,129,0.28);
  border-radius: 14px;
  color: var(--muted);
  font-size: 13px;
  background: rgba(255,255,255,0.42);
}
.detail-hero { display: grid; grid-template-columns: minmax(0, 1.2fr) minmax(320px, 0.8fr); gap: 18px; margin-bottom: 18px; }
.evidence-chain { display: grid; gap: 12px; }
.chain-row {
  display: grid;
  grid-template-columns: 140px 1fr;
  gap: 12px;
  padding: 14px;
  border: 1px solid var(--line);
  border-radius: 18px;
  background: rgba(255,255,255,0.48);
}
.chain-row b { color: var(--copper); }
.chain-row span { color: var(--muted); line-height: 1.6; }
.footer-note {
  color: var(--muted);
  line-height: 1.7;
  font-size: 13px;
  padding: 14px 2px 0;
}

@media (max-width: 1180px) {
  body::before { inset-left: 0; }
  .app-layout { grid-template-columns: 1fr; }
  .sidebar {
    position: relative;
    height: auto;
    border-right: 0;
    border-bottom: 1px solid rgba(255,255,255,0.12);
  }
  .nav-list { grid-template-columns: repeat(5, minmax(0, 1fr)); }
  .nav-link.active::after, .side-note { display: none; }
  .hero-card, .login-shell, .source-grid, .detail-hero { grid-template-columns: 1fr; }
  .process-map { grid-template-columns: repeat(2, minmax(0, 1fr)); }
  .process-node::after { display: none; }
  .template-grid, .stats-grid, .audit-summary { grid-template-columns: repeat(2, minmax(0, 1fr)); }
  .audit-tools { position: relative; top: 0; grid-template-columns: 1fr; }
}
@media (max-width: 760px) {
  .login-page, .main-area, .sidebar { padding: 14px; }
  .login-hero, .login-card, .glass-card, .panel, .flow-panel, .launch-card, .detail-card { border-radius: 24px; padding: 20px; }
  .proof-strip, .stats-grid, .grid-2, .grid-3, .template-grid, .process-map, .nav-list, .audit-summary, .audit-detail-grid { grid-template-columns: 1fr; }
  .topbar { display: grid; }
  .top-actions, .action-row { justify-content: stretch; }
  .top-actions .btn, .action-row .btn { width: 100%; }
  .chain-row { grid-template-columns: 1fr; }
  .variant-grid { grid-template-columns: 1fr; }
}
"""


def nav_html(active: str) -> str:
    links: list[str] = []
    for href, label, eyebrow, icon in NAV_ITEMS:
        active_class = " active" if href == active else ""
        link = (
            f'<a class="nav-link{active_class}" href="./{href}">'
            f'<i class="nav-icon">{escape(icon)}</i>'
            f'<span>{escape(label)}<small>{escape(eyebrow)}</small></span></a>'
        )
        links.append(link)
    return "\n".join(links)


def build_app_page(title: str, subtitle: str, active: str, body: str) -> str:
    return f"""<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{escape(title)} | 10010 WGS Evidence OS</title>
  <link rel="stylesheet" href="./app.css">
</head>
<body>
  <div class="app-layout">
    <aside class="sidebar">
      <a class="sidebar-brand" href="./index.html" aria-label="返回控制台">
        <span class="mark-dot">W</span>
        <span>10010 WGS<small>Evidence Operating System</small></span>
      </a>
      <nav class="nav-list" aria-label="主导航">
        {nav_html(active)}
      </nav>
      <div class="side-note">
        固定口径：填入模板前必须同时有路由证据和模板知识库输入；填入后再由知识库验证。页面只展示已有证据链，不补故事。
      </div>
    </aside>
    <main class="main-area">
      <header class="topbar">
        <div class="page-title">
          <h1>{escape(title)}</h1>
          <p>{escape(subtitle)}</p>
        </div>
        <div class="top-actions">
          <span class="system-pill">系统管理员 · 10010 样本</span>
          <a class="btn btn-ghost" href="./login.html">退出登录</a>
        </div>
      </header>
      {body}
      <p class="footer-note">说明：本平台展示的是 10010 样本阶段一工程证据。遗传证据强弱或倾向标签不是临床诊断，也不是饮食、用药或生活方式建议。</p>
    </main>
  </div>
</body>
</html>
"""


def build_stat_cards(metrics: SiteMetrics, compact: bool = False) -> str:
    coverage = metrics["coverage_counts"]
    stats = [
        (fmt_number(metrics["trait_count"]), "可选择项目 / trait 证据包"),
        (fmt_number(metrics["reference_trait_count"]), "GWAS trait 参考覆盖"),
        (fmt_number(metrics["reference_row_count"]), "GWAS 参考行进入知识库"),
        (fmt_number(metrics["sample_matched_reference_count"]), "样本可命中的参考证据"),
        (fmt_number(coverage.get("kb_direct_supported")), "知识库直接支持项目"),
        (fmt_number(coverage.get("kb_gwas_sample_match")), "GWAS 样本命中项目"),
        (fmt_number(coverage.get("kb_gene_level_only")), "仅基因层支持项目"),
        ("3", "路由、知识库输入、知识库验证"),
    ]
    selected = stats[:4] if compact else stats
    return "\n".join(
        f'<article class="metric-card"><b>{escape(value)}</b><span>{escape(label)}</span></article>'
        for value, label in selected
    )


def build_login_html(metrics: SiteMetrics) -> str:
    return f"""<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>登录 | 10010 WGS Evidence OS</title>
  <link rel="stylesheet" href="./app.css">
</head>
<body>
  <main class="login-page">
    <section class="login-shell">
      <article class="login-hero">
        <div class="product-mark"><span class="mark-dot">W</span><span>10010 WGS Evidence OS</span></div>
        <h1>把变异收进可解释的证据链。</h1>
        <p class="lead">
          面向 10010 样本的阶段一演示入口。系统把大 JSON / gz 处理后的有效变异标准化、分块、路由到模板，再用“模板知识库输入 + 路由证据”共同决定是否填入；填入后继续用知识库验证，最后给出可追溯的证据链。
        </p>
        <div class="proof-strip">
          <div class="proof-chip"><b>填充证据 1：路由</b><span>gene、rsID、trait alias、模板目录或规则命中，说明它为什么能进入候选模板。</span></div>
          <div class="proof-chip"><b>填充证据 2：知识库</b><span>每个模板使用自己的知识库作为输入，不让跨模板信息乱入。</span></div>
          <div class="proof-chip"><b>验证证据 3：复核</b><span>填入后再次用知识库验证，输出命中、边界和不可诊断声明。</span></div>
        </div>
      </article>
      <aside class="login-card">
        <h2>项目访问</h2>
        <p>这是静态演示版登录页，不做真实账号鉴权；点击进入后可查看控制台、流程说明、知识库覆盖和两个可运行平台。</p>
        <form action="./index.html">
          <div class="field">
            <label for="account">演示账号</label>
            <input id="account" name="account" value="10010-demo-reviewer" autocomplete="username">
          </div>
          <div class="field">
            <label for="scope">访问范围</label>
            <input id="scope" name="scope" value="阶段一：模板填充 + 知识库验证" readonly>
          </div>
          <button class="btn btn-primary" type="submit">进入控制台</button>
        </form>
        <div class="login-hint">
          当前资产：{fmt_number(metrics["trait_count"])} 个可选择项目，{fmt_number(metrics["reference_trait_count"])} 个 GWAS trait 参考，两个深层页面保留为“证据工作台”和“模板流程回看”。
        </div>
      </aside>
    </section>
  </main>
</body>
</html>
"""


def build_dashboard_html(metrics: SiteMetrics) -> str:
    body = f"""
      <section class="hero-card">
        <article class="glass-card">
          <h2>10010 阶段一证据控制台</h2>
          <p>这里不是一页堆满信息的 PPT，而是进入真实演示系统的控制台。先把算法口径讲清楚，再进入可用工作台选择疾病、饮食偏好、不耐受、生活指导、心理特质等项目查看证据。</p>
          <div class="badge-row">
            <span class="badge strong">两个填充证据</span>
            <span class="badge teal">一个验证证据</span>
            <span class="badge">分模板知识库</span>
            <span class="badge">合并判断</span>
          </div>
          <div class="action-row">
            <a class="btn btn-amber" href="./about.html">查看全流程逻辑</a>
            <a class="btn btn-teal" href="./workbench.html">进入可用界面</a>
            <a class="btn btn-ghost" href="./template_audit.html">逐模板核验</a>
          </div>
        </article>
        <article class="glass-card">
          <h2>推荐演示路线</h2>
          <ul class="list-clean">
            <li><i class="num">1</i><span>从“流程说明”讲清楚为什么不能只靠 LLM，也不能只靠规则路由。</span></li>
            <li><i class="num">2</i><span>到“知识库”展示知识库两次参与：填充输入和填充后验证。</span></li>
            <li><i class="num">3</i><span>进入“工作台”现场选择高血压、牛奶、心理特质等项目看证据。</span></li>
          </ul>
        </article>
      </section>
      <section class="stats-grid">{build_stat_cards(metrics, compact=True)}</section>
      <section class="grid-2">
        <article class="launch-card">
          <h2>解释全流程平台</h2>
          <p>按阶段回看 10010 怎么进入模板，适合给老师讲“路由证据、知识库输入、知识库验证”三层证据。</p>
          <div class="action-row">
            <a class="btn btn-amber" href="./case_template_demo.html">打开流程平台</a>
            <a class="btn btn-ghost" href="./template_audit.html">打开核验表</a>
          </div>
        </article>
        <article class="launch-card">
          <h2>真实可用工作台</h2>
          <p>选择 trait 后查看直接命中、GWAS 风险/倾向等位基因、基因支持、来源 JSON 和知识库路径。</p>
          <a class="btn btn-teal" href="./trait_evidence_demo.html">打开工作台</a>
        </article>
      </section>
    """
    return build_app_page("控制台", "全局总览、演示入口和真实数据规模，一屏内完成主路径选择。", "index.html", body)


def build_about_html() -> str:
    steps = [
        ("01 原始变异", "10010 有效变异从大 JSON / gz 解析、标准化，保留 gene、rsID、位置和注释字段。"),
        ("02 分块处理", "大文件不直接丢给 LLM，而是分块并保留 manifest、来源、异常和未命中记录。"),
        ("03 路由证据", "候选证据必须说明为什么进入模板：gene、rsID、trait alias 或规则命中。"),
        ("04 知识库输入", "每个模板有自己的知识库；生成该模板时只读取对应模板知识库。"),
        ("05 模板填充", "路由证据和知识库输入同时存在，才允许进入模板项。"),
        ("06 知识库验证", "填入后再用同一模板知识库复核，输出命中、边界和可追溯路径。"),
        ("07 合并判断", "疾病类按风险提醒合并；倾向/偏好类按倾向表达，不强行说越高越好。"),
    ]
    step_html = "\n".join(
        f'<div class="process-node"><b>{escape(title)}</b><span>{escape(text)}</span></div>'
        for title, text in steps
    )
    body = f"""
      <section class="flow-panel">
        <h2>两个填充证据，一个验证证据</h2>
        <p class="lead">模板项不能只靠 LLM，也不能只靠传统路由。第一阶段的工程口径是：填入前同时存在“路由证据”和“模板知识库输入”；填入后再用知识库验证一次。</p>
        <div class="process-map">{step_html}</div>
      </section>
      <section class="grid-3">
        <article class="panel"><h2>防幻觉</h2><p>LLM 只在受控范围内解释已存在字段；页面不新增医学结论，不能把 GWAS 易感性写成单突变致病诊断。</p></article>
        <article class="panel"><h2>可追溯</h2><p>每个项目尽量保留 gene、rsID、风险等位基因、来源 JSON、模板知识库和验证说明，方便回查。</p></article>
        <article class="panel"><h2>可扩展</h2><p>知识库没有覆盖的项目也可以展示传统路由命中，但必须明确标注“现有知识库未覆盖”。</p></article>
      </section>
    """
    return build_app_page("流程说明", "把老师反馈的三层证据和知识库两次使用，整理成能讲、能跑、能回查的流程。", "about.html", body)


def build_knowledge_html(metrics: SiteMetrics) -> str:
    coverage = metrics["coverage_counts"]
    trait_count = max(int(metrics["trait_count"]), 1)
    direct = int(coverage.get("kb_direct_supported") or 0)
    gwas = int(coverage.get("kb_gwas_sample_match") or 0)
    gene = int(coverage.get("kb_gene_level_only") or 0)
    none = max(trait_count - direct - gwas - gene, 0)
    bar = (
        f'<i class="kb-direct" style="width:{direct / trait_count * 100:.2f}%"></i>'
        f'<i class="kb-gwas" style="width:{gwas / trait_count * 100:.2f}%"></i>'
        f'<i class="kb-gene" style="width:{gene / trait_count * 100:.2f}%"></i>'
        f'<i class="kb-none" style="width:{none / trait_count * 100:.2f}%"></i>'
    )
    body = f"""
      <section class="source-grid">
        <article class="panel">
          <div class="donut"><div class="donut-inner">{fmt_number(trait_count)}<br>项目</div></div>
          <div class="badge-row">
            <span class="badge teal">直接 {fmt_number(direct)}</span>
            <span class="badge">GWAS {fmt_number(gwas)}</span>
            <span class="badge">基因层 {fmt_number(gene)}</span>
          </div>
        </article>
        <article class="glass-card">
          <h2>知识库参与两次判断</h2>
          <p>第一次在模板填充前作为输入，和路由证据共同决定能不能进入模板；第二次在填充后作为验证依据，检查解释是否越界、来源是否能回查。</p>
          <div class="coverage-bar" aria-label="知识库覆盖比例">{bar}</div>
          <div class="badge-row">
            <span class="badge teal">知识库直接支持 {fmt_number(direct)}</span>
            <span class="badge">GWAS 样本命中 {fmt_number(gwas)}</span>
            <span class="badge">仅基因层 {fmt_number(gene)}</span>
            <span class="badge">当前未覆盖 {fmt_number(none)}</span>
          </div>
        </article>
      </section>
      <section class="stats-grid">{build_stat_cards(metrics, compact=True)}</section>
      <section class="grid-2">
        <article class="panel">
          <h2>填充时怎么用</h2>
          <ul class="list-clean">
            <li><i class="num">1</i><span>根据模板目录确定本次可用知识库范围。</span></li>
            <li><i class="num">2</i><span>候选变异必须有路由命中，同时在模板知识库里找到 trait、gene、rsID 或 GWAS 风险等位基因支撑。</span></li>
            <li><i class="num">3</i><span>知识库没有覆盖时，可以展示传统路由命中，但必须明确标注“现有知识库未覆盖”。</span></li>
          </ul>
        </article>
        <article class="panel">
          <h2>验证时怎么用</h2>
          <ul class="list-clean">
            <li><i class="num">1</i><span>复核模板内结论是否能回到同一个模板知识库。</span></li>
            <li><i class="num">2</i><span>区分疾病风险、遗传倾向、饮食偏好、不耐受和生活/心理特质。</span></li>
            <li><i class="num">3</i><span>输出证据链和边界声明，避免把易感性证据解释成临床诊断。</span></li>
          </ul>
        </article>
      </section>
    """
    return build_app_page("知识库覆盖", "展示知识库规模、覆盖状态，以及它在模板填充和填充后验证中的两次使用方式。", "knowledge.html", body)


def build_workbench_html() -> str:
    body = """
      <section class="grid-2">
        <article class="launch-card">
          <h2>证据工作台</h2>
          <p>选择疾病、饮食、不耐受、生活方式或心理特质等项目，查看 10010 样本命中、风险/倾向定义、变异位置、基因、rsID、来源 JSON 和知识库路径。</p>
          <ul class="list-clean">
            <li><i class="num">查</i><span>支持按中文名、英文 trait、gene、rsID 搜索。</span></li>
            <li><i class="num">证</i><span>展示直接命中、GWAS 风险等位基因命中、基因层支持。</span></li>
            <li><i class="num">界</i><span>明确“遗传证据强弱/倾向”不等同临床诊断。</span></li>
          </ul>
          <div class="action-row">
            <a class="btn btn-teal" href="./trait_evidence_demo.html">进入证据工作台</a>
            <a class="btn btn-ghost" href="./detail.html">看高血压示例</a>
          </div>
        </article>
        <article class="launch-card">
          <h2>流程回看平台</h2>
          <p>用于回看模板填充链路：哪些模板被填入，哪些证据参与了路由，哪个知识库被用作输入和验证。</p>
          <ul class="list-clean">
            <li><i class="num">填</i><span>路由证据 + 知识库输入同时存在，才进入模板。</span></li>
            <li><i class="num">验</i><span>填入后再使用知识库验证，输出可解释理由。</span></li>
            <li><i class="num">合</i><span>按疾病、倾向、偏好等类型使用不同合并口径。</span></li>
          </ul>
          <div class="action-row">
            <a class="btn btn-amber" href="./case_template_demo.html">进入流程回看</a>
            <a class="btn btn-ghost" href="./template_audit.html">逐模板核验</a>
          </div>
        </article>
      </section>
      <section class="panel">
        <h2>为什么不把所有重内容塞进首页？</h2>
        <p>深层工作台包含 3,000+ 项目、证据 JSON 和交互逻辑，直接嵌入会拖慢首屏。这里先用 app 入口分流，用户点击后再进入对应重页面，操作会更轻。</p>
      </section>
    """
    return build_app_page("工作台", "两个真正可用的平台放在工作区入口里，既能演示，也能现场查具体项目。", "workbench.html", body)


def build_templates_html(metrics: SiteMetrics) -> str:
    template_counts = metrics["template_counts"]
    total = max(sum(template_counts.values()), 1)
    cards: list[str] = []
    for index, (name, scope, rule) in enumerate(TEMPLATE_CARDS):
        count = 0
        if template_counts:
            template_name = list(template_counts.keys())[index % len(template_counts)]
            count = template_counts[template_name]
        share = count / total * 100 if template_counts else 0
        card_html = (
            f'<article class="template-card"><b>{escape(name)}</b>'
            + f'<span>{escape(scope)}</span><em>{fmt_number(count)} 候选 · {share:.1f}%</em>'
            + f'<span>{escape(rule)}</span></article>'
        )
        cards.append(card_html)
    body = f"""
      <section class="glass-card">
        <h2>模板分区输出</h2>
        <p>阶段一把证据先放入 16 个模板分区，再做合并判断。疾病风险类倾向“高需要提醒”，饮食偏好、牛奶/柠檬、不耐受、心理特质等不强行解释为越高越好，而是解释为倾向或证据强弱。</p>
        <div class="action-row">
          <a class="btn btn-amber" href="./case_template_demo.html">查看模板流程平台</a>
          <a class="btn btn-teal" href="./trait_evidence_demo.html">查看 trait 证据</a>
          <a class="btn btn-ghost" href="./template_audit.html">查看模板核验表</a>
        </div>
      </section>
      <section class="template-grid">{''.join(cards)}</section>
    """
    return build_app_page("模板输出", "用 16 个分区呈现阶段一模板归档结果，并保留进入完整模板流程的入口。", "templates.html", body)


def build_variant_cards_html(variants: object) -> str:
    if not isinstance(variants, list) or not variants:
        return '<div class="variant-empty">暂无条目级关键变异样例。</div>'
    cards: list[str] = []
    for variant_obj in cast(list[object], variants)[:5]:
        if not isinstance(variant_obj, dict):
            continue
        variant = cast(dict[str, object], variant_obj)
        source_chain_obj = variant.get("source_chain")
        source_bits: list[str] = []
        if isinstance(source_chain_obj, list):
            for source_obj in cast(list[object], source_chain_obj)[:2]:
                if not isinstance(source_obj, dict):
                    continue
                source = cast(dict[str, object], source_obj)
                db = safe_str(source.get("source_db"), "unknown")
                terms = list_preview(source.get("matched_terms"), 2)
                source_bits.append(f"{db}: {terms}")
        cards.append(
            "".join(
                [
                    '<article class="variant-card">',
                    f"<b>{escape(safe_str(variant.get('variant_id'), 'unknown_variant'))}</b>",
                    f"<span>基因：{escape(safe_str(variant.get('gene'), '未记录'))}</span>",
                    f"<span>rsID：{escape(safe_str(variant.get('rsid'), '未记录'))}</span>",
                    f"<span>位置/等位基因：{escape(safe_str(variant.get('variant'), '未记录'))}</span>",
                    f"<span>证据类型：{escape(safe_str(variant.get('evidence_type'), 'unknown'))}</span>",
                    f"<span>证据角色：{escape(safe_str(variant.get('evidence_role'), 'unknown'))}</span>",
                    f"<span>因果边界：{escape(safe_str(variant.get('causality_level'), 'unknown'))}</span>",
                    f"<span>来源链：{escape('；'.join(source_bits) or '未记录')}</span>",
                    f"<span>为什么相关：{escape(short_text(variant.get('why_it_matters'), 220))}</span>",
                    "</article>",
                ]
            )
        )
    return '<div class="variant-grid">' + "".join(cards) + "</div>"


def build_item_preview_html(items: object) -> str:
    if not isinstance(items, list) or not items:
        return '<div class="preview-box">当前模板没有可展示的知识库填充样例。</div>'
    blocks: list[str] = []
    for item_obj in cast(list[object], items):
        if not isinstance(item_obj, dict):
            continue
        item = cast(dict[str, object], item_obj)
        variants_obj = item.get("key_variants_preview")
        variant_text = "无"
        if isinstance(variants_obj, list) and variants_obj:
            variant_parts: list[str] = []
            for variant_obj in cast(list[object], variants_obj)[:3]:
                if isinstance(variant_obj, dict):
                    variant = cast(dict[str, object], variant_obj)
                    gene = safe_str(variant.get("gene"))
                    rsid = safe_str(variant.get("rsid"))
                    position = safe_str(variant.get("position")) or safe_str(variant.get("variant"))
                    allele = safe_str(variant.get("alt")) or safe_str(variant.get("risk_allele"))
                    variant_parts.append(" / ".join(part for part in [gene, rsid, position, allele] if part))
                elif variant_obj:
                    variant_parts.append(str(variant_obj))
            variant_text = "；".join(variant_parts) or "无"
        name = safe_str(item.get("trait_name_cn")) or safe_str(item.get("trait_name_en")) or safe_str(item.get("trait_id"))
        variants_html = build_variant_cards_html(item.get("key_variants_preview"))
        blocks.append(
            "".join(
                [
                    '<details class="audit-mini" open>',
                    f"<summary>{escape(name)} · {escape(safe_str(item.get('current_label'), 'unknown'))}</summary>",
                    '<div class="audit-proof-stack">',
                    f'<p><b>模板字段定义</b>{escape(safe_str(item.get("definition"), "未提供"))}</p>',
                    f'<p><b>填充结论</b>{escape(safe_str(item.get("conclusion"), "未提供"))}</p>',
                    f'<p><b>解释文本</b>{escape(safe_str(item.get("explanation"), "未提供"))}</p>',
                    f'<p><b>边界声明</b>{escape(safe_str(item.get("boundary"), "未提供"))}</p>',
                    f'<p><b>填充方法</b>{escape(safe_str(item.get("fill_method"), "unknown"))}</p>',
                    f'<p><b>知识库输入</b>{escape(safe_str(item.get("generation_input"), "未记录"))}</p>',
                    f'<p><b>验证输入</b>{escape(safe_str(item.get("validation_input"), "未记录"))}</p>',
                    f'<p><b>同一知识库复用</b>{"是" if item.get("same_bundle_reused") else "否/待确认"}</p>',
                    f'<p><b>验证结论</b>{escape(safe_str(item.get("validation_verdict"), "unknown"))}</p>',
                    f'<p><b>验证理由</b>{escape(safe_str(item.get("validation_reason"), "未记录"))}</p>',
                    f'<p><b>来源库</b>{escape(safe_str(item.get("source_dbs"), "无"))}</p>',
                    f'<p><b>关键变异概览</b>{escape(variant_text)}</p>',
                    variants_html,
                    "</div>",
                    "</details>",
                ]
            )
        )
    return '<div class="audit-detail-grid">' + "".join(blocks) + "</div>"


def build_template_audit_html(audit: dict[str, object]) -> str:
    summary_obj = audit.get("summary")
    summary = cast(dict[str, object], summary_obj) if isinstance(summary_obj, dict) else {}
    rows_obj = audit.get("rows")
    rows = cast(list[object], rows_obj) if isinstance(rows_obj, list) else []
    field_contract_obj = audit.get("field_contract")
    field_contract = cast(list[object], field_contract_obj) if isinstance(field_contract_obj, list) else []

    summary_cards = [
        (fmt_number(summary.get("template_count")), "10010 已进入模板数"),
        (fmt_number(summary.get("stage1_filtered_variant_count")), "阶段一有效变异"),
        (fmt_number(summary.get("stage2_chunk_count")), "分块数量"),
        (fmt_number(summary.get("stage4_unmatched_variant_count")), "未命中变异"),
        (fmt_number(summary.get("direct_knowledge_base_template_count")), "直接知识库模板"),
        (fmt_number(summary.get("bridge_template_count")), "桥接解释模板"),
    ]
    summary_html = "".join(
        f'<article class="audit-chip"><b>{escape(value)}</b><span>{escape(label)}</span></article>'
        for value, label in summary_cards
    )

    field_html = "".join(
        f'<span class="badge teal">{escape(str(field))}</span>' for field in field_contract
    )

    row_html: list[str] = []
    for row_obj in rows:
        if not isinstance(row_obj, dict):
            continue
        row = cast(dict[str, object], row_obj)
        status_kind = safe_str(row.get("status_kind"), "missing")
        evidence_types = dict_preview(row.get("evidence_types"))
        genes = list_preview(row.get("genes_preview"), 8)
        rsids = list_preview(row.get("rsids_preview"), 8)
        matched_topics = list_preview(row.get("matched_topics"), 8)
        routing_variants_obj = row.get("routing_variants_preview")
        if isinstance(routing_variants_obj, list) and routing_variants_obj:
            routing_variant_note = list_preview(cast(list[object], routing_variants_obj), 4)
        else:
            routing_variant_note = "路由层当前只保留聚合统计；具体 10010 变异见右侧条目级关键变异。"
        status_label = safe_str(row.get("status_label"), "现有知识库未覆盖")
        route_block = (
            '<div class="audit-list">'
            f'<small><b>变异</b> {fmt_number(row.get("variant_count"))}</small>'
            f'<small><b>基因</b> {fmt_number(row.get("gene_count"))}</small>'
            f'<small><b>rsID</b> {fmt_number(row.get("rsid_count"))}</small>'
            f'<small><b>来源类型</b> {escape(evidence_types)}</small>'
            f'<small><b>路由主题</b> {escape(matched_topics)}</small>'
            f'<small><b>基因预览</b> {escape(genes)}</small>'
            f'<small><b>rsID 预览</b> {escape(rsids)}</small>'
            f'<small><b>路由变异样例</b> {escape(routing_variant_note)}</small>'
            "</div>"
        )
        fill_block = (
            '<div class="audit-list">'
            f'<small><b>应填字段</b> trait / label / definition / explanation / boundary / source</small>'
            f'<small><b>填充项</b> {fmt_number(row.get("item_count"))}</small>'
            f'<small><b>填充方式</b> {escape(safe_str(row.get("template_fill_mode"), "missing"))}</small>'
            f'<small><b>填充包</b> {escape(safe_str(row.get("template_fill_packet"), "未生成"))}</small>'
            "</div>"
        )
        validation_block = (
            '<div class="audit-list">'
            f'<small><b>验证包</b> {escape(safe_str(row.get("template_validation_packet"), "未生成"))}</small>'
            f'<small><b>验证计数</b> {escape(dict_preview(row.get("knowledge_base_validation_counts")))}</small>'
            f'<small><b>复用同一知识库</b> {"是" if row.get("merge_reuse_passed") else "否/待确认"}</small>'
            f'<small><b>合并等级</b> {escape(safe_str(row.get("merge_highest_display_level"), "未生成"))}</small>'
            f'<small><b>人工复核队列</b> {fmt_number(row.get("merge_manual_review_queue_count"))}</small>'
            "</div>"
        )
        note = safe_str(row.get("coverage_note"))
        bridge_note = "只能桥接解释" if status_kind == "bridge" else "可直接模板知识库解释"
        if status_kind == "missing":
            bridge_note = "现有知识库未覆盖，只能保留传统路由命中"
        details_html = build_item_preview_html(row.get("items_preview"))
        row_html.append(
            "".join(
                [
                    f'<tr data-status="{escape(status_kind)}" data-name="{escape(safe_str(row.get("template_name")))}">',
                    "<td>",
                    f'<div class="audit-template-name">{fmt_number(row.get("index"))}. {escape(safe_str(row.get("template_name")))}</div>',
                    f'<span class="status-pill {escape(status_kind)}">{escape(status_label)}</span>',
                    f"<small>{escape(bridge_note)}</small>",
                    "</td>",
                    f"<td>{route_block}</td>",
                    f"<td>{fill_block}</td>",
                    f"<td>{validation_block}</td>",
                    "<td>",
                    f'<div class="preview-box">{escape(note)}</div>',
                    f'<div class="preview-box">下方展示前 8 个知识库填充条目；完整条目数：{fmt_number(row.get("item_count"))}。每条都展开“字段定义 / 填入结论 / 解释 / 边界 / 知识库输入 / 知识库验证 / 来源链 / 关键变异”。</div>',
                    details_html,
                    "</td>",
                    "</tr>",
                ]
            )
        )

    body = "\n".join(
        [
            '<section class="glass-card">',
            "<h2>模板级核验说明表</h2>",
            (
                "<p>这页专门回答“到底有没有跑、每个模板填什么、凭什么填、怎么验证”。"
                + "它读取已经生成的 10010 模板数据，区分直接知识库验证和桥接解释，"
                + "不把桥接解释伪装成同等级结论。</p>"
            ),
            '<div class="badge-row">',
            '<span class="badge strong">填入前：路由证据 + 知识库输入</span>',
            '<span class="badge teal">填入后：知识库验证</span>',
            '<span class="badge">未覆盖：明确标注</span>',
            '<a class="btn btn-ghost" href="./template_audit_summary.json">下载核验摘要 JSON</a>',
            "</div>",
            "</section>",
            f'<section class="audit-summary">{summary_html}</section>',
            '<section class="panel">',
            "<h2>每个模板应该核对的字段</h2>",
            (
                "<p>下面这些字段构成模板填充合同：没有路由证据或没有知识库输入时，"
                + "不应被当作完整模板结论；后续验证必须能回到同一知识库路径。</p>"
            ),
            f'<div class="badge-row">{field_html}</div>',
            "</section>",
            '<section class="audit-tools" aria-label="模板核验筛选">',
            '<input id="auditSearch" type="search" placeholder="搜索模板名、基因、rsID、字段或证据路径">',
            '<select id="auditStatus">',
            '<option value="all">全部模板</option>',
            '<option value="direct">只看直接知识库验证</option>',
            '<option value="bridge">只看桥接解释</option>',
            '<option value="missing">只看知识库未覆盖</option>',
            "</select>",
            '<button class="btn btn-primary" id="auditReset" type="button">重置筛选</button>',
            "</section>",
            '<section class="audit-table-wrap">',
            '<table class="audit-table">',
            "<thead>",
            "<tr>",
            "<th>模板与状态</th>",
            "<th>来自哪些 10010 变异 / 路由证据</th>",
            "<th>应该填什么字段 / 知识库输入</th>",
            "<th>后续知识库验证</th>",
            "<th>未命中、桥接或示例填充项</th>",
            "</tr>",
            "</thead>",
            f'<tbody id="auditRows">{"".join(row_html)}</tbody>',
            "</table>",
            "</section>",
            "<script>",
            "const search = document.getElementById('auditSearch');",
            "const status = document.getElementById('auditStatus');",
            "const reset = document.getElementById('auditReset');",
            "const rows = Array.from(document.querySelectorAll('#auditRows tr'));",
            "function applyAuditFilter() {",
            "const term = search.value.trim().toLowerCase();",
            "const mode = status.value;",
            "rows.forEach((row) => {",
            "const matchesStatus = mode === 'all' || row.dataset.status === mode;",
            "const matchesTerm = !term || row.textContent.toLowerCase().includes(term);",
            "row.style.display = matchesStatus && matchesTerm ? '' : 'none';",
            "});",
            "}",
            "search.addEventListener('input', applyAuditFilter);",
            "status.addEventListener('change', applyAuditFilter);",
            "reset.addEventListener('click', () => {",
            "search.value = '';",
            "status.value = 'all';",
            "applyAuditFilter();",
            "});",
            "</script>",
        ]
    )
    return build_app_page(
        "模板核验",
        "逐模板核对 10010 变异路由、模板字段、知识库输入、知识库验证，以及未命中或桥接解释边界。",
        "template_audit.html",
        body,
    )


def build_detail_html() -> str:
    body = """
      <section class="detail-hero">
        <article class="detail-card">
          <h2>高血压</h2>
          <p>样本存在 OMIM 级直接 trait 注释和 GWAS 风险等位基因命中，因此进入“高遗传证据”标签。该标签表示报告模板中的遗传证据强弱，不是临床诊断。</p>
          <div class="badge-row">
            <span class="badge strong">高遗传证据</span>
            <span class="badge teal">trait id: hypertension</span>
            <span class="badge">模板：健康风险、遗传倾向、药物指南</span>
          </div>
        </article>
        <article class="detail-card">
          <h2>为什么得到这个标签</h2>
          <p>直接证据达到 elevated 阈值，同时 GWAS 风险等位基因提供易感性支持。示例只展示证据链口径，完整可回查内容在证据工作台。</p>
        </article>
      </section>
      <section class="stats-grid">
        <article class="metric-card"><b>68</b><span>OMIM 级直接命中</span></article>
        <article class="metric-card"><b>243</b><span>GWAS 风险等位基因命中</span></article>
        <article class="metric-card"><b>18</b><span>关键证据变异</span></article>
        <article class="metric-card"><b>1,701</b><span>基因层支持行</span></article>
      </section>
      <section class="grid-2">
        <article class="panel">
          <h2>风险定义</h2>
          <ul class="list-clean">
            <li><i class="num">高</i><span>至少两个 OMIM 级直接 trait 注释，或一个直接注释加一个 GWAS 风险等位基因命中。</span></li>
            <li><i class="num">中</i><span>至少一个直接 trait 注释或一个 GWAS 风险等位基因命中，但未达到高证据阈值。</span></li>
            <li><i class="num">界</i><span>GWAS 命中是易感性证据，不等于单变异致病证明；模板输出不替代血压测量和临床诊断。</span></li>
          </ul>
        </article>
        <article class="panel">
          <h2>证据链</h2>
          <div class="evidence-chain">
            <div class="chain-row"><b>路由证据</b><span>ADD1、AGTR1 等基因和 rsID 命中 hypertension 候选模板。</span></div>
            <div class="chain-row"><b>知识库输入</b><span>模板知识库中存在高血压相关 gene / GWAS trait / 风险等位基因记录。</span></div>
            <div class="chain-row"><b>知识库验证</b><span>填入后复核命中来源、解释边界和“非诊断”声明，避免生成超出证据的结论。</span></div>
          </div>
        </article>
      </section>
      <section class="grid-3">
        <article class="panel"><h2>来源 JSON</h2><p>outputs/trait_evidence_all_full_sources/hypertension_evidence.json</p></article>
        <article class="panel"><h2>知识库路径</h2><p>outputs/knowledge_bases_all_full_sources/traits/hypertension/knowledge_base.json</p></article>
        <article class="panel"><h2>继续深查</h2><p><a class="btn btn-teal" href="./trait_evidence_demo.html">打开证据工作台</a></p></article>
      </section>
    """
    return build_app_page("高血压证据详情", "示例页展示一个项目如何同时拥有路由证据、知识库输入和填充后验证。", "workbench.html", body)


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    trait_demo_arg = cast(object, getattr(args, "trait_demo_dir"))
    template_demo_arg = cast(object, getattr(args, "template_demo_dir"))
    output_arg = cast(object, getattr(args, "output_dir"))
    trait_demo_dir = Path(str(trait_demo_arg)).resolve()
    template_demo_dir = Path(str(template_demo_arg)).resolve()
    output_dir = Path(str(output_arg)).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    copy_if_exists(trait_demo_dir / "trait_evidence_demo.html", output_dir / "trait_evidence_demo.html")
    copy_if_exists(trait_demo_dir / "trait_evidence_demo_index.json", output_dir / "trait_evidence_demo_index.json")
    copy_if_exists(trait_demo_dir / "gwas_reference_catalog.json", output_dir / "gwas_reference_catalog.json")

    detail_src = trait_demo_dir / "trait_details"
    detail_dst = output_dir / "trait_details"
    if detail_dst.exists():
        shutil.rmtree(detail_dst)
    _ = shutil.copytree(detail_src, detail_dst)

    old_data_path = output_dir / "trait_evidence_demo_data.json"
    if old_data_path.exists():
        old_data_path.unlink()

    copy_if_exists(template_demo_dir / "case_template_demo.html", output_dir / "case_template_demo.html")
    copy_if_exists(template_demo_dir / "case_template_demo_data.json", output_dir / "case_template_demo_data.json")

    metrics = read_site_metrics(trait_demo_dir)
    template_audit = read_template_audit(template_demo_dir)
    _ = (output_dir / "template_audit_summary.json").write_text(
        json.dumps(template_audit, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    pages = {
        "app.css": build_app_css(),
        "login.html": build_login_html(metrics),
        "index.html": build_dashboard_html(metrics),
        "about.html": build_about_html(),
        "knowledge.html": build_knowledge_html(metrics),
        "workbench.html": build_workbench_html(),
        "templates.html": build_templates_html(metrics),
        "template_audit.html": build_template_audit_html(template_audit),
        "detail.html": build_detail_html(),
    }
    for filename, content in pages.items():
        _ = (output_dir / filename).write_text(content, encoding="utf-8")

    print(f"Built multi-page demo app into {output_dir}")


if __name__ == "__main__":
    main()
