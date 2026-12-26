"""Bind real item-level scores by template path; no keyword or demo-score fallback.

This adapter serializes numeric research components. It does not turn an
algebraic marker index into a disease probability or a clinical diagnosis.
"""
from copy import deepcopy
from pathlib import Path
import argparse
import json
import math

META = {"item_id", "template_name", "path", "trait_id", "index_id", "ancestor_trait_ids", "name_cn"}


def score_text(row):
    value = row.get("score")
    if value is None:
        return "尚无分数"
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError("finite_numeric_score_required")
    text = str(value) if isinstance(value, int) else format(value, ".2f")
    band = row.get("index_band_cn")
    if row.get("score_unit") == "index_0_100" and band:
        return f"{text}分（指标{band}分段）"
    # Keep source counts/points distinct; do not silently put them on a 100-point scale.
    unit = row.get("score_unit") or "原始计分单位"
    return f"{text}（{unit}）"


def bind_report_item_scores(templates, rows, sample_alias):
    if len(templates) != 16:
        raise ValueError("exactly_16_templates_required")
    if not sample_alias or not rows:
        raise ValueError("sample_and_rows_required")
    result = deepcopy(templates)
    seen = set()
    for row in rows:
        identifier = row["item_id"]
        if identifier in seen:
            raise ValueError("duplicate_item_id")
        seen.add(identifier)
        if row.get("sample_alias") != sample_alias:
            raise ValueError("sample_mismatch")
        template = row["template_name"]
        if template not in result or not row.get("path"):
            raise ValueError("unmapped_template_or_path")
        node = result[template]
        try:
            for part in row["path"]:
                node = node[part]
        except (KeyError, IndexError, TypeError) as exc:
            raise ValueError("invalid_item_path") from exc
        if not isinstance(node, dict) or node.get("name_cn") != row.get("name_cn"):
            raise ValueError("item_name_path_mismatch")
        for key in ("trait_id", "index_id"):
            if row.get(key) is not None and node.get(key) != row[key]:
                # Ancestry category-only rows use their fixed 1-based category
                # position as the ledger index; the source JSON has no index_id.
                path = row["path"]
                category_index = (template == "祖源分析" and key == "index_id"
                                  and node.get(key) is None and len(path) == 3
                                  and path[1] == "categories" and type(path[2]) is int
                                  and row[key] == path[2] + 1)
                if not category_index:
                    raise ValueError("item_id_path_mismatch")
        text = score_text(row)
        node["assessment"] = {k: deepcopy(v) for k, v in row.items() if k not in META}
        node["score"] = row.get("score")
        node["score_unit"] = row.get("score_unit")
        node["score_display"] = text
        node["level"] = text
        node["analysis"] = f"结果：{text}。\n原因：{row.get('explanation') or '本项尚未计算。'}"
        node["sample_alias"] = sample_alias
        node["score_semantics"] = row.get("score_measure")
    for template, doc in result.items():
        selected = [r for r in rows if r["template_name"] == template]
        doc["report_summary"] = {
            "item_count": len(selected), "numeric_item_count": sum(r.get("score") is not None for r in selected),
            "sample_alias": sample_alias, "score": None, "level": None, "risk": None,
            "template_aggregate_generated": False, "binding_mode": "exact_item_path_v1",
        }
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--templates", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    args = parser.parse_args()
    rows = json.loads(args.ledger.read_text(encoding="utf-8"))
    names = sorted({r["template_name"] for r in rows})
    templates = {n: json.loads((args.templates / (n + ".json")).read_text(encoding="utf-8")) for n in names}
    documents = bind_report_item_scores(templates, rows, args.sample)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, document in documents.items():
        p = args.out / (name + ".json")
        tmp = p.with_name(p.name + ".tmp")
        tmp.write_text(json.dumps(document, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        tmp.replace(p)
    (args.out / "逐项结果.json").write_text(json.dumps(rows, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"ADAPTER PASS templates={len(documents)} items={len(rows)} numeric={sum(r.get('score') is not None for r in rows)} sample={args.sample} exact_path=true fabricated_scores=0")


if __name__ == "__main__":
    main()
