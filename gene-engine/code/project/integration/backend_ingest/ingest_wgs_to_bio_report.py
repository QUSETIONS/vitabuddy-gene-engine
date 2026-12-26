#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ingest_wgs_to_bio_report.py
把 wgs_phase1 的 16 模板成品 (filled_templates/*.json) 灌入后端 bio_report_results 表。

契约要点（详见同目录 WGS_INGEST_契约与方案.md）：
- WGS 模板名 template_name_cn  == bio_report_results.report_type 的合法分区枚举（16/16 直接命中）。
- 每个 trait item -> bio_report_results 一行：
    index_id   = trait_id
    index_name = trait_name_cn (或 display_trait_name)
    level      = current_label (NOT NULL -> 兜底)
    analysis   = template_item_conclusion (NOT NULL -> 兜底 customer_summary / "暂无解读")
    raw_data_json = 受控证据与溯源 (fill_method/level_score/knowledge_base_validation/evidence_traceability/...)
- bio_report_results 按 (user_id, sample_id) 或 relation_id 做幂等：先删后插。

用法：
    python ingest_wgs_to_bio_report.py --dry-run \
        --user-id 10010 --relation-id 10010 --sample-id S10010 \
        --filled-dir "D:\project\wgs_phase1\outputs\backend_demo_10010_advice\filled_templates" \
        --mysql-host 127.0.0.1 --mysql-port 3306 --mysql-user root --mysql-password REPLACE_WITH_LOCAL_PASSWORD --mysql-db ry
去掉 --dry-run 真正写库；加 --clear-existing 先删该样本旧行（默认开）。
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

# bio_report_results 的 report_type 合法分区枚举（来自 genemind.sql DDL）。
# WGS 的 16 个模板名是其子集；非法值会被 MySQL 分区拒绝，这里提前拦截。
VALID_REPORT_TYPES = {
    "暴露风险", "感染抗性", "健康风险", "皮肤特性", "全基因组WGS", "生活指导",
    "体检分析助手", "心理特质", "研究项目", "药物指南", "遗传倾向", "遗传特征",
    "遗传性疾病", "饮食偏好", "营养代谢", "运动基因", "祖源分析", "菌群检测报告",
}

FALLBACK_LEVEL = "未评估"
FALLBACK_ANALYSIS = "暂无解读"
LEGACY_HEALTH_RISK_LEVELS = {"高风险提示", "中等遗传信号", "低证据支持"}


def validate_release_manifest(filled_dir: Path, sample_id: str) -> None:
    """Refuse a review-only or historical region-count report before any DB write.

    Old manifests can say publishable=true even for omim_region_burden, so the
    policy check is independent of the historical quality-gate Boolean.
    """
    manifest_path = filled_dir.parent / "generation_manifest.json"
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ValueError("missing or invalid generation_manifest.json; report import denied") from exc
    if not isinstance(manifest, dict) or str(manifest.get("sample_id") or "") != sample_id:
        raise ValueError("generation manifest sample does not match the import target")
    if manifest.get("level_policy") == "omim_region_burden":
        raise ValueError("legacy region-burden grades are not personal risk estimates")
    gate = manifest.get("quality_gate")
    if not isinstance(gate, dict) or gate.get("publishable") is not True or gate.get("release_blockers"):
        raise ValueError("review-only or unpublishable report import denied")
    if gate.get("error_count") != 0:
        raise ValueError("report manifest has quality errors")


def first_nonempty(*vals):
    for v in vals:
        if v is not None and str(v).strip() != "":
            return v
    return None


def _variant_preview(variants):
    rows = []
    for variant in (variants or [])[:5]:
        if not isinstance(variant, dict):
            continue
        rows.append({
            "variantId": variant.get("variant_id"),
            "gene": variant.get("gene"),
            "rsid": variant.get("rsid"),
            "genotype": variant.get("genotype"),
            "variant": variant.get("variant"),
            "evidenceType": variant.get("evidence_type"),
            "evidenceRole": variant.get("evidence_role"),
            "causalityLevel": variant.get("causality_level"),
            "whyItMatters": variant.get("why_it_matters"),
            "sourceChain": variant.get("source_chain") or [],
        })
    return rows


def _evidence_traceability(value):
    evidence = value if isinstance(value, dict) else {}
    return {
        "knowledgeBaseJson": evidence.get("knowledge_base_json"),
        "sourceDbs": evidence.get("source_dbs") or [],
        "keyEvidenceVariantCount": evidence.get("key_evidence_variant_count"),
        "keyVariantsPreview": _variant_preview(evidence.get("key_variants_preview")),
    }


def _user_interpretation(value):
    interpretation = value if isinstance(value, dict) else {}
    return {
        "levelCategory": interpretation.get("level_category"),
        "levelDisplay": interpretation.get("level_display"),
        "levelScore": interpretation.get("level_score"),
        "levelType": interpretation.get("level_type"),
        "levelRule": interpretation.get("level_rule"),
        "detectedSummary": interpretation.get("detected_summary"),
        "whyThisLevel": interpretation.get("why_this_level"),
        "recommendationSource": interpretation.get("recommendation_source"),
        "llmSuggestionStatus": interpretation.get("llm_suggestion_status"),
        "boundary": interpretation.get("boundary"),
    }


def build_row(user_id: int, relation_id, sample_id: str, template: dict, item: dict):
    """把一个 WGS trait item 映射成 bio_report_results 的一行（字典）。"""
    template_name = template.get("template_name_cn") or template.get("template_name") or ""
    template_id = template.get("template_id") or template_name
    report_type = template_name
    trait_id = item.get("trait_id") or ""
    index_name = first_nonempty(
        item.get("display_trait_name"),
        item.get("trait_name_cn"),
        item.get("trait_name_en"),
        trait_id,
    )
    # level / analysis 是 NOT NULL，必须兜底
    level = first_nonempty(item.get("level"), item.get("current_label"), item.get("level_category"), FALLBACK_LEVEL)
    if report_type == "健康风险" and level in LEGACY_HEALTH_RISK_LEVELS:
        raise ValueError(f"legacy region-burden health-risk grade is not publishable: {trait_id}")
    analysis = first_nonempty(
        item.get("template_item_conclusion"),
        item.get("customer_summary"),
        item.get("user_interpretation"),
        FALLBACK_ANALYSIS,
    )
    parent_trait_id = item.get("parent_trait_id") or template_id
    parent_trait_name = first_nonempty(
        item.get("parent_trait_name_cn"),
        item.get("parent_trait_name"),
        template_name,
    )
    # 与 task_queue Java 导入器使用同一 template_json_v1 契约，保证同一份
    # 报告无论通过脚本还是后端队列写库，前端都按相同字段展示。
    raw = {
        "source": "backend_ingest",
        "format": "template_json_v1",
        "userId": user_id,
        "relationId": relation_id,
        "testBoxNo": sample_id,
        "reportType": report_type,
        "templateId": template_id,
        "templateName": template_name,
        "templateTraitId": trait_id,
        "templateTraitNameCn": item.get("trait_name_cn"),
        "templateTraitNameEn": item.get("trait_name_en"),
        "displayTraitName": item.get("display_trait_name"),
        "templateParentTraitId": parent_trait_id,
        "templateParentTraitName": parent_trait_name,
        "currentLabel": item.get("current_label"),
        "level": item.get("level"),
        "levelCategory": item.get("level_category"),
        "levelScore": item.get("level_score"),
        "fillMethod": item.get("fill_method"),
        "levelAlgorithmVersion": item.get("level_algorithm_version"),
        "evidenceTier": item.get("evidence_tier"),
        "evidenceScore": item.get("evidence_score"),
        "evidenceQualityFlags": item.get("evidence_quality_flags") or [],
        "templateItemDefinition": item.get("template_item_definition"),
        "templateItemConclusion": item.get("template_item_conclusion"),
        "templateItemExplanation": item.get("template_item_explanation"),
        "scientificInterpretation": item.get("scientific_interpretation"),
        "customerSummary": item.get("customer_summary"),
        "whyLevel": item.get("why_level"),
        "associatedConditionOrTendency": item.get("associated_condition_or_tendency"),
        "reportingBoundary": item.get("reporting_boundary"),
        "recommendation": item.get("recommendation"),
        "recommendationSource": item.get("recommendation_source"),
        "knowledgeBaseInputs": item.get("knowledge_base_inputs") or {},
        "knowledgeBaseValidation": item.get("knowledge_base_validation") or {},
        "detectedVariantsPreview": _variant_preview(item.get("detected_variants_for_user")),
        "evidenceTraceability": _evidence_traceability(item.get("evidence_traceability")),
        "userInterpretation": _user_interpretation(item.get("user_interpretation")),
    }
    return {
        "user_id": user_id,
        "relation_id": relation_id,
        "sample_id": sample_id,
        "report_type": report_type,
        "category_name": item.get("category_name_cn") or template_name,
        "parent_trait_id": parent_trait_id,
        "parent_trait_name": parent_trait_name,
        "index_id": str(trait_id or index_name)[:255],
        "index_name": str(index_name)[:255],
        "level": str(level)[:50],
        "unit": item.get("unit"),
        "analysis": str(analysis),
        "raw_data_json": json.dumps(raw, ensure_ascii=False),
    }


INSERT_SQL = (
    "INSERT INTO bio_report_results "
    "(user_id, relation_id, sample_id, report_type, category_name, "
    " parent_trait_id, parent_trait_name, index_id, index_name, level, unit, analysis, raw_data_json) "
    "VALUES (%(user_id)s, %(relation_id)s, %(sample_id)s, %(report_type)s, %(category_name)s, "
    " %(parent_trait_id)s, %(parent_trait_name)s, %(index_id)s, %(index_name)s, %(level)s, "
    " %(unit)s, %(analysis)s, %(raw_data_json)s)"
)


def collect_rows(filled_dir: Path, user_id, relation_id, sample_id):
    rows = []
    skipped = []
    for fp in sorted(filled_dir.glob("template_*.json")):
        try:
            j = json.load(open(fp, encoding="utf-8"))
        except Exception as e:
            skipped.append((fp.name, f"读取失败: {e}"))
            continue
        report_type = j.get("template_name_cn") or fp.stem
        if report_type not in VALID_REPORT_TYPES:
            skipped.append((fp.name, f"report_type '{report_type}' 不在分区枚举，跳过"))
            continue
        items = j.get("items") or []
        if not items:
            skipped.append((fp.name, "无 items"))
            continue
        for it in items:
            rows.append(build_row(user_id, relation_id, sample_id, j, it))
        print(f"  [OK] {fp.name}  report_type={report_type}  items={len(items)}")
    return rows, skipped


def main():
    ap = argparse.ArgumentParser(description="Ingest WGS phase-1 filled templates into bio_report_results.")
    ap.add_argument("--filled-dir", required=True, help="filled_templates 目录（含 template_*.json）")
    ap.add_argument("--user-id", type=int, required=True)
    ap.add_argument("--relation-id", type=int, default=None)
    ap.add_argument("--sample-id", required=True)
    ap.add_argument("--mysql-host", default="127.0.0.1")
    ap.add_argument("--mysql-port", type=int, default=3306)
    ap.add_argument("--mysql-user", default="root")
    ap.add_argument("--mysql-password", default="")
    ap.add_argument("--mysql-db", default="ry")
    ap.add_argument("--dry-run", action="store_true", help="只打印，不写库")
    ap.add_argument("--clear-existing", action="store_true", default=True,
                    help="写库前删除该 (user_id, sample_id) 的旧行，保证幂等（默认开）")
    ap.add_argument("--no-clear-existing", dest="clear_existing", action="store_false")
    args = ap.parse_args()

    filled_dir = Path(args.filled_dir)
    if not filled_dir.is_dir():
        print(f"[ERR] filled-dir 不存在: {filled_dir}", file=sys.stderr)
        return 2

    try:
        validate_release_manifest(filled_dir, args.sample_id)
    except ValueError as exc:
        print(f"[ERR] {exc}", file=sys.stderr)
        return 2

    print(f"== 读取 WGS 成品: {filled_dir}")
    print(f"   user_id={args.user_id} relation_id={args.relation_id} sample_id={args.sample_id}")
    try:
        rows, skipped = collect_rows(filled_dir, args.user_id, args.relation_id, args.sample_id)
    except ValueError as exc:
        print(f"[ERR] {exc}", file=sys.stderr)
        return 2
    print(f"== 汇总: 待写入 {len(rows)} 行; 跳过 {len(skipped)} 项")
    for name, why in skipped:
        print(f"   [SKIP] {name}: {why}")

    if not rows:
        print("[WARN] 没有可写入的行。", file=sys.stderr)
        return 1

    # 按模板统计
    from collections import Counter
    stat = Counter(r["report_type"] for r in rows)
    print("== 按类别计数:")
    for k, v in stat.items():
        print(f"   {k}: {v}")

    if args.dry_run:
        print("== --dry-run，未写库。示例前 2 行预览:")
        for r in rows[:2]:
            print(json.dumps(r, ensure_ascii=False)[:300])
        return 0

    try:
        import pymysql
    except ImportError:
        print("[ERR] 需要 pymysql: pip install pymysql", file=sys.stderr)
        return 3

    conn = pymysql.connect(
        host=args.mysql_host, port=args.mysql_port,
        user=args.mysql_user, password=args.mysql_password,
        database=args.mysql_db, charset="utf8mb4",
        autocommit=False,
    )
    try:
        with conn.cursor() as cur:
            if args.clear_existing:
                cur.execute(
                    "DELETE FROM bio_report_results WHERE user_id=%s AND sample_id=%s",
                    (args.user_id, args.sample_id),
                )
                print(f"== 已删除旧样本行 user_id={args.user_id} sample_id={args.sample_id}")
            cur.executemany(INSERT_SQL, rows)
        conn.commit()
        print(f"== 写入完成: {len(rows)} 行 -> {args.mysql_db}.bio_report_results")
    except Exception as e:
        conn.rollback()
        print(f"[ERR] 写库失败，已回滚: {e}", file=sys.stderr)
        return 4
    finally:
        conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
