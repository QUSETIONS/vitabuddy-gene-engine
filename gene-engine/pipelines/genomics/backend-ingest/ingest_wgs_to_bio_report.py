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
import re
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
# 这些药物按 CYP2C19 星号等位基因定义直接分型，前端需要同一条记录里的完整位点。
# 只为它们保留 full_variant_evidence，避免把数十万行的多基因模型写进库。
FULL_EVIDENCE_ITEM_IDS = {
    "055e951034b701316d4a",  # 舍曲林
    "77070cb3a251252bdaed",  # 伏立康唑
    "08112ad64433e7aeecaa",  # 奥美拉唑
    "c0bebeaff78c03b8b494",  # 艾司奥美拉唑
    "e358008ed41a053f8b84",  # 泮托拉唑
    "e519f8591104abb1f00d",  # 地西泮
    # 遗传性疾病：位点解读要列出全部致病位点
    "fed2cc781b9e54cafc52",
    "21da154bbddc86befcd8",
    "27c120a257b137778316",
    "b1587ccb28ff9cfb0d9e",
    "8cbc7d44f0bfc3b1e393",
    "4a905be5bda57b8d66e8",
    "f6d62217a00a3b369547",
    "fcabaa255995b2425259",
    "65638ad184ddcba63335",
    "a7106b2d549fed48a788",
    "30fe6121545451801f63",
    "cbd60a1de122a0f8266d",
    "c5e060e9ceed9387e873",
    "c923fab3eef3032c8ea2",
    "666c9866f071874e95ea",
    "dd1f7f59ffc484f7078d",
    "3e112d4fa47726114781",
    "027d1e5b653c150d75ee",
    "1937ec00d277ef1f15a6",
    "a71ee6a1cd2d4f2e8cb4",
    "b865f77f2e91a99e1e40",
    "128121c7af8f43714bef",
    "37704f32a041353023ac",
    "922e5ece58ecf3d44903",
    "9ad4cdf1cab59a6b31fb",
    "2dc31b3b75f520d3047f",
    "a7422b1d8e505ef6cc7c",
    "649ba49d8297be9bd4d8",
    "9057e9c4d888726473a0",
}
FALLBACK_ANALYSIS = "暂无解读"


def first_nonempty(*vals):
    for v in vals:
        if v is not None and str(v).strip() != "":
            return v
    return None


def build_row(user_id: int, relation_id, sample_id: str, template_name: str, item: dict):
    """把一个 WGS trait item 映射成 bio_report_results 的一行（字典）。"""
    report_type = template_name
    trait_id = item.get("trait_id") or ""
    index_name = first_nonempty(
        item.get("display_trait_name"),
        item.get("trait_name_cn"),
        item.get("trait_name_en"),
        trait_id,
    )
    # `level` 是给用户展示的中文等级（如“高风险”“中等倾向”）；
    # `current_label` 保留在 raw_data_json 中供审计和规则追溯，不能抢占展示值。
    # 兼容旧包：历史 JSON 没有 level 时才回退到 current_label。
    level = first_nonempty(item.get("level"), item.get("current_label"), FALLBACK_LEVEL)
    # 列表和快捷解读应先使用短、面向用户的结论；完整技术结论仍保留在
    # raw_data_json，供详情页“证据链/完整判读”展开，而不挤占首屏。
    analysis = first_nonempty(
        item.get("customer_summary"),
        item.get("why_level"),
        item.get("template_item_conclusion"),
        item.get("user_interpretation"),
        FALLBACK_ANALYSIS,
    )
    # raw_data_json：保留受控证据与溯源（这是你 WGS 方案相对原版的核心价值，不要丢）
    raw = {
        k: item.get(k)
        for k in (
            "fill_method", "level_category", "level_score",
            "current_label", "customer_summary", "why_level",
            "recommendation", "recommendation_source", "user_interpretation",
            "associated_condition_or_tendency", "reporting_boundary",
            "knowledge_base_inputs", "knowledge_base_validation",
            "evidence_traceability", "llm_suggestion_status",
            # New reader-facing report is a per-item view of the same sample.
            # Keep its text, locus table, citations and source IDs in the
            # account-scoped row; list/summary APIs can still omit raw JSON.
            "visual_report", "visual_references", "report_v2",
            "name_cn", "template_name", "canonical_item_id",
            "source_item_ids", "source_model",
        )
        if item.get(k) is not None
    }
    if item.get("canonical_item_id") in FULL_EVIDENCE_ITEM_IDS and item.get("full_variant_evidence"):
        raw["full_variant_evidence"] = item["full_variant_evidence"]
    else:
        display_loci = build_display_loci(item, report_type)
        if display_loci:
            raw["display_loci"] = display_loci
    return {
        "user_id": user_id,
        "relation_id": relation_id,
        "sample_id": sample_id,
        "report_type": report_type,
        "category_name": template_name,
        "parent_trait_id": item.get("parent_trait_id"),
        "parent_trait_name": item.get("parent_trait_name"),
        "index_id": (trait_id or index_name)[:64],
        "index_name": str(index_name)[:100],
        "level": str(level)[:50],
        "unit": item.get("unit"),
        "analysis": str(analysis),
        "raw_data_json": json.dumps(raw, ensure_ascii=False),
    }


# 位点表每项只显示 5 行，大模型的完整位点放不进一行记录（单项可达 171 MB）。
# 这里只保留显示可能用到的候选位点，选取顺序与前端 locusSections 一致。
_FRONTEND_MODEL = Path(os.environ.get("GENE_FRONTEND_MODEL_DIR") or
                       Path(__file__).resolve().parents[3] / "interpretation/src/features/gene/model")
_NOISE = re.compile(r"^(?:LOC\d+|MIR\d+\w*|LINC\d+\w*|RNU\S+|SNOR\S+|ENSG\d+)$|-AS\d+$|-DT$")
_PREFERRED_GENE = {
    "GPHN;RDH12": "RDH12", "BCKDHA;EXOSC5": "BCKDHA", "DCLRE1C;MEIG1": "DCLRE1C", "CXorf65;IL2RG": "IL2RG",
    "EDAR;RANBP2": "EDAR", "PYGM;RASGRP2": "PYGM", "AFG2A;SPATA5": "AFG2A", "ATP7B;TMEM272": "ATP7B",
}
_DISPLAY_FIELDS = ("gene", "id", "coordinate", "reference_allele", "effect_allele", "genotype",
                   "source_weight", "observed_dose", "source_classification", "qualified")
_HIT_CANDIDATES = 12
_OTHER_CANDIDATES = 8
_causal_ids = None
_locus_fill = None


def _frontend_tables():
    """因果位点和补充基因名以前端文件为准，避免两边维护两份。"""
    global _causal_ids, _locus_fill
    if _causal_ids is None:
        source = (_FRONTEND_MODEL / "geneTemplateLocusText.ts").read_text(encoding="utf-8")
        block = source[source.index("const CAUSAL_SCOPE"):source.index("const DISEASE_CATEGORIES")]
        _causal_ids = set(re.findall(r"\b(rs\d+):", block))
        _locus_fill = json.loads((_FRONTEND_MODEL / "geneLocusFill.json").read_text(encoding="utf-8"))
    return _causal_ids, _locus_fill


def clean_gene_name(value) -> str:
    raw = str(value if value is not None else "").strip()
    if raw in _PREFERRED_GENE:
        return _PREFERRED_GENE[raw]
    for part in raw.split(";"):
        part = part.strip()
        if part and part != "未注释" and not _NOISE.search(part):
            return part
    return ""


def _is_hit(row) -> bool:
    alleles = str(row.get("genotype") or "").upper().replace("|", "/").split("/")
    ref = str(row.get("reference_allele") or "").upper()
    if len(alleles) != 2 or not ref or any(a not in ("A", "C", "G", "T") for a in alleles):
        return False
    return any(a != ref for a in alleles)


def _score_position(rows):
    score = low = high = 0.0
    for row in rows:
        try:
            weight, dose = float(row.get("source_weight")), float(row.get("observed_dose"))
        except (TypeError, ValueError):
            continue
        score += weight * dose
        low += min(0.0, 2 * weight)
        high += max(0.0, 2 * weight)
    return round((score - low) / (high - low), 6) if high > low else None


def _unique_loci(rows):
    seen, unique = set(), []
    for row in rows:
        key = row.get("id") or row.get("coordinate")
        if key in seen:
            continue
        seen.add(key)
        unique.append(row)
    return unique


def build_display_loci(item: dict, report_type: str):
    evidence = item.get("full_variant_evidence")
    if not evidence or evidence.get("complete") is not True or not evidence.get("rows"):
        return None
    causal_ids, fill = _frontend_tables()
    rows = _unique_loci(evidence["rows"])

    def weight(row):
        try:
            return abs(float(row.get("source_weight")))
        except (TypeError, ValueError):
            return 0.0

    def has_gene(row):
        return bool(clean_gene_name(row.get("gene")) or (fill.get(str(row.get("id"))) or [""])[0])

    order = sorted(rows, key=lambda r: (not has_gene(r), -weight(r)))
    hits = [r for r in order if _is_hit(r)]
    if report_type == "遗传性疾病":
        # 判断是否检出要看全部命中；再留一些已确认致病的位点用于显示。
        picked = hits + [r for r in rows if r.get("source_classification") == "Pathogenic"][:_OTHER_CANDIDATES] + rows[:_OTHER_CANDIDATES]
    else:
        picked = [r for r in rows if str(r.get("id")) in causal_ids] + hits[:_HIT_CANDIDATES] + order[:_OTHER_CANDIDATES]
    chosen = {id(r) for r in picked}
    return {
        "schema": "VB_DISPLAY_LOCI_V1",
        "item_id": evidence.get("item_id"),
        "template": evidence.get("template"),
        "source_model": evidence.get("source_model"),
        "sample_alias": evidence.get("sample_alias"),
        "genome_build": evidence.get("genome_build"),
        "total_loci": evidence.get("total_loci"),
        "gene_count": len({g for g in (clean_gene_name(r.get("gene")) for r in rows) if g}),
        "score_position": _score_position(rows),
        # 保持原始顺序，前端排序才与完整位点一致。
        "rows": [{k: r.get(k) for k in _DISPLAY_FIELDS if r.get(k) is not None} for r in rows if id(r) in chosen],
    }


INSERT_SQL = (
    "INSERT INTO bio_report_results "
    "(user_id, relation_id, sample_id, report_type, category_name, "
    " parent_trait_id, parent_trait_name, index_id, index_name, level, unit, analysis, raw_data_json) "
    "VALUES (%(user_id)s, %(relation_id)s, %(sample_id)s, %(report_type)s, %(category_name)s, "
    " %(parent_trait_id)s, %(parent_trait_name)s, %(index_id)s, %(index_name)s, %(level)s, "
    " %(unit)s, %(analysis)s, %(raw_data_json)s)"
)


def load_full_evidence(evidence_dir: Path | None) -> dict:
    """按 canonical_item_id 读取完整位点附录；写库时由 build_row 决定存完整位点还是候选位点。"""
    if evidence_dir is None:
        return {}
    found = {}
    for fp in sorted(evidence_dir.glob("template_*.json")):
        for it in json.load(open(fp, encoding="utf-8")).get("items") or []:
            if it.get("full_variant_evidence"):
                found[it["canonical_item_id"]] = it["full_variant_evidence"]
    return found


def collect_rows(filled_dir: Path, user_id, relation_id, sample_id, full_evidence: dict | None = None):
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
            evidence = (full_evidence or {}).get(it.get("canonical_item_id"))
            if evidence and not it.get("full_variant_evidence"):
                it = {**it, "full_variant_evidence": evidence}
            rows.append(build_row(user_id, relation_id, sample_id, report_type, it))
        print(f"  [OK] {fp.name}  report_type={report_type}  items={len(items)}")
    return rows, skipped


def main():
    ap = argparse.ArgumentParser(description="Ingest WGS phase-1 filled templates into bio_report_results.")
    ap.add_argument("--filled-dir", required=True, help="filled_templates 目录（含 template_*.json）")
    ap.add_argument("--full-evidence-dir", default=None,
                    help="同一样本的完整位点附录目录（含 template_*.json）；CYP2C19 分型药物存完整位点，其他项目存候选位点；补入完整位点")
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

    print(f"== 读取 WGS 成品: {filled_dir}")
    print(f"   user_id={args.user_id} relation_id={args.relation_id} sample_id={args.sample_id}")
    full_evidence = load_full_evidence(Path(args.full_evidence_dir) if args.full_evidence_dir else None)
    if args.full_evidence_dir:
        print(f"== 完整位点附录: {len(full_evidence)}/{len(FULL_EVIDENCE_ITEM_IDS)} 个分型药物已找到")
    rows, skipped = collect_rows(filled_dir, args.user_id, args.relation_id, args.sample_id, full_evidence)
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
