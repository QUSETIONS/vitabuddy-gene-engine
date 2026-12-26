"""Attach verified marker counts to a new report bundle. No database access."""
import argparse
import csv
import io
import json
import math
import re
import sys
from pathlib import Path
from zipfile import ZipFile

SCHEMA = "VB_SPARSE_MARKER_COUNTS_V1"
MINIMUM = {"健康风险": 5, "感染抗性": 4, "饮食偏好": 4, "心理特质": 5,
           "皮肤特性": 5, "营养代谢": 5, "运动基因": 5, "遗传倾向": 5,
           "遗传特征": 5, "研究项目": 5}
BASES = set("ACGT")
COORD = re.compile(r"(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)")


def counts_at_qualified_sites(rows, alias):
    seen = set()
    hit = 0
    for row in rows:
        chrom, pos = row["染色体_GRCh38"], row["位置_1起始"]
        alleles = re.split(r"[|/]", row["本次基因型"])
        effect = row["计分等位基因"]
        try:
            dp = float(row["本次深度DP"])
            gq = float(row["本次基因型质量GQ"])
            dose = float(row["本次指定等位基因份数"])
        except ValueError:
            return None
        key = (chrom.removeprefix("chr"), int(pos)) if re.fullmatch(r"[1-9]\d*", pos) else None
        if (row["样本代号"] != alias or row["本次状态"] != "合格"
                or not COORD.fullmatch(chrom) or key is None or key in seen
                or len(alleles) != 2 or not set(alleles) <= BASES or effect not in BASES
                or not math.isfinite(dp) or dp < 10 or not math.isfinite(gq) or gq < 20
                or dose != alleles.count(effect)):
            return None
        seen.add(key)
        hit += int(dose > 0)
    return len(seen), hit


def enrich(report, trace, appendix):
    alias = trace.get("sample_alias")
    if not alias or not trace.get("source_sample_id"):
        raise ValueError("Missing sample trace identity")
    if not isinstance(report, list) or not report or not isinstance(trace.get("items"), list):
        raise ValueError("Unexpected report or trace shape")
    by_id = {item["item_id"]: item for item in trace["items"]}
    if len(by_id) != len(trace["items"]) or len({row["canonical_item_id"] for row in report}) != len(report):
        raise ValueError("Duplicate project identity")
    for row in report:
        if row.get("sample_alias") != alias or row["report_v2"].get("sample_alias") != alias:
            raise ValueError("Report and trace sample identity mismatch")
        summary = row.get("visual_report", {}).get("variant_summary")
        if not isinstance(summary, list) or not summary or not isinstance(summary[0], dict):
            continue
        if any(isinstance(block, dict) and "sparseMarkerCounts" in block for block in summary):
            raise ValueError("Input must be the original report bundle")
        if not isinstance(summary[0].get("text"), str):
            continue
        template = row.get("template_name")
        if template not in MINIMUM:
            continue
        t = by_id.get(row["item_id"])
        if (not t or t.get("sample_alias") != alias or t.get("name_cn") != row.get("name_cn")
                or t.get("template_name") != template or not t.get("source_model")
                or t.get("source_model") != row.get("source_model")
                or t.get("status") != "computed" or row.get("score_status") != "computed"
                or t.get("score_kind") in {"HTT_repeat_count", "subtype_score_count", "single_variant_relative_odds_index"}
                or t.get("score") != row.get("research_score_0_100")):
            continue
        observations = t.get("observed_evidence") or {}
        n = observations.get("listed_unique_positions")
        q = observations.get("qualified_unique_positions")
        h = observations.get("effect_positive_unique_positions")
        if (type(n) is not int or type(q) is not int or type(h) is not int
                or not 0 < n < MINIMUM[template] or not 0 <= h <= q or q != n
                or n != t.get("listed_loci") or q != t.get("observed_loci")):
            continue
        name = t.get("appendix_csv")
        if name not in appendix.namelist():
            continue
        with appendix.open(name) as binary, io.TextIOWrapper(binary, encoding="utf-8-sig") as text:
            if counts_at_qualified_sites(csv.DictReader(text), alias) != (n, h):
                continue
        summary[0]["sparseMarkerCounts"] = {
            "schema": SCHEMA, "itemId": row["canonical_item_id"],
            "sourceModel": row["source_model"], "listed": n, "called": q, "hits": h,
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("trace", type=Path)
    parser.add_argument("appendix", type=Path)
    parser.add_argument("output", help="new private output filename, or '-' for a local pipe")
    args = parser.parse_args()
    report = json.loads(args.report.read_bytes())
    trace = json.loads(args.trace.read_bytes())
    with ZipFile(args.appendix) as appendix:
        result = enrich(report, trace, appendix)
    if args.output == "-":
        json.dump(result, sys.stdout, ensure_ascii=False, separators=(",", ":"))
    else:
        # Exclusive creation; avoid overwriting an input or creating a world-readable derivative.
        import os
        fd = os.open(args.output, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(result, f, ensure_ascii=False, separators=(",", ":"))


if __name__ == "__main__":
    main()
