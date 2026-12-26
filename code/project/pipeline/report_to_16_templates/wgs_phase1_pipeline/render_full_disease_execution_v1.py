"""Render every disease row without hiding unsupported or failed models."""
import argparse
from collections import Counter
import json
import math
import os
from pathlib import Path


def clean(value):
    return str(value).replace("|", "／").replace("\n", " ")


def reason(row):
    if row.get("experimental_weight_grade"):
        return "完整加权分数及独立复算通过；工程档位，非已验证风险等级"
    if row["template"] == "遗传病":
        return "有有限SNV规则，尚未运行本人的规则调用；不是PGS求和" if row.get("fixed_rule_available") else "需补具体病种的变异／结构／重复检测规则；不是PGS求和"
    if row.get("admission_failure"):
        return row["admission_failure"].get("public_error", "公开模型未通过全位点核验")
    if row.get("status") == "caller_or_preparation_failed":
        return "已实际尝试调用，程序／输入准备失败：" + row.get("failure_type", "unknown")
    if row.get("real_calling_attempted"):
        counts = row.get("call_failure_reason_counts", {})
        return "真实位点调用不完整或质量不合格：" + json.dumps(counts, ensure_ascii=False)
    flags = row.get("structural_flags", {})
    problems = []
    for key, label in (("non_autosomal_rows", "非普通常染色体／倍性未适配"), ("missing_position_rows", "缺统一版本坐标"),
                       ("missing_other_rows", "缺另一等位基因"), ("explicit_complex_allele_rows", "复杂等位基因未核验")):
        if flags.get(key): problems.append(f"{label}（{flags[key]}行）")
    if row.get("material_status") == "association_evidence_without_fixed_score":
        return "只有关联材料，缺完整固定评分模型"
    return "；".join(problems) + ("；" if problems else "") + "完整候选尚未接入可执行模型；" + row.get("scope_note", "")


def render(summary):
    rows = summary.get("results", [])
    if len(rows) != 66 or len({r["trait_id"] for r in rows}) != 66:
        raise ValueError("all_66_unique_result_rows_required")
    if sum(r["template"] == "健康风险" for r in rows) != 35:
        raise ValueError("all_35_health_rows_required")
    if summary.get("genotypes_exported") is not False or summary.get("raw_scores_exported") is not False:
        raise ValueError("no_genotypes_or_raw_scores_in_report")
    for row in rows:
        if any(field in row for field in ("sample_id", "calls", "raw_score", "raw_score_exact_decimal")):
            raise ValueError("private_fields_in_export")
        grade, index = row.get("experimental_weight_grade"), row.get("algebraic_interval_index")
        if grade is not None:
            if grade not in ("low", "medium", "high") or row.get("status") != "experimental_weight_band_computed" or row.get("clinical_risk_fields_null") is not True:
                raise ValueError("invalid_or_clinical_grade_in_export")
            if isinstance(index, bool) or not isinstance(index, (int, float)) or not math.isfinite(index) or not 0 <= index <= 100:
                raise ValueError("invalid_interval_index")
    if sum(bool(r.get("real_calling_attempted")) for r in rows) != summary["real_calling_attempted_count"] or sum(bool(r.get("experimental_weight_grade")) for r in rows) != summary["computed_score_band_count"]:
        raise ValueError("execution_count_does_not_match_rows")
    bands = Counter(r.get("experimental_weight_grade") for r in rows if r.get("experimental_weight_grade"))
    lines = ["# 全疾病清单：一个真实样本的运行结果", "",
        f"健康35项、遗传病31项全部列出。健康实际运行{summary['real_calling_attempted_count']}套完整模型，"
        f"{summary['computed_score_band_count']}项产生工程分数档位。不能把66行清单叫作66项已完成评分。", "",
        f"有效工程档位：低{bands['low']}、中{bands['medium']}、高{bands['high']}。这些是同一个人的结果，不是人群比例。", "",
        "区间指数是独立代数区间位置，不是患病概率或人群百分位；三等分未经过临床验证。年龄、性别、器官和生活资料未参与，不能据此判断疾病项目是否适用于该人。", ""]
    for category in ("健康风险", "遗传病"):
        lines += ["## " + category, "", "| 项目 | 是否实际运行 | 合格位点／模型 | 区间指数 | 工程档位 | 原因／范围 |", "| --- | --- | --- | --- | --- | --- |"]
        for row in rows:
            if row["template"] != category: continue
            index = row.get("algebraic_interval_index")
            grade = {"low": "低档", "medium": "中档", "high": "高档"}.get(row.get("experimental_weight_grade"), "未计算")
            count = f"{row.get('qualified_calls', '—')}／{row.get('model_locus_count', '—')}" if row.get("real_calling_attempted") else "—"
            note = reason(row)
            if row.get("limited_endpoint"): note = "只对应限定结局：" + row["published_endpoint"] + "；" + note
            lines.append("| " + " | ".join(clean(v) for v in (row["name_cn"], "是" if row.get("real_calling_attempted") else "否", count,
                f"{index:.2f}" if index is not None else "—", grade, note)) + " |")
        lines.append("")
    lines += ["## 数据与证据边界", "", "本轮使用同一人的完整原始BAM选取全部可执行模型所需读段，保留配对端，以原完整参考重新做ALT-aware目标比对；不是完整WGS替代品。没有改权重、删位点或降低DP/GQ门槛。原始分数、基因型和私有失败日志留在服务器，报告仅包含去标识的个人衍生档位、质量计数及公开模型缺口。", "", "单基因遗传病按致病变异及遗传方式解释，不能把PGS三等分直接套用；本轮表中明确标记尚未运行，不当低风险。"]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists(): raise ValueError("output_must_be_new")
    os.umask(0o077)
    args.output.write_text(render(json.loads(args.summary.read_text())), encoding="utf-8")
