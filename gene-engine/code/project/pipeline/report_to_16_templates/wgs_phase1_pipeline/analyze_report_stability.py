from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable


INTERPRETATION_PREFIXES = (
    "current_label",
    "level",
    "level_category",
    "level_score",
    "customer_summary",
    "why_level",
    "associated_condition_or_tendency",
    "recommendation",
    "template_item_conclusion",
    "template_item_definition",
    "template_item_explanation",
    "scientific_interpretation",
    "user_interpretation",
    "reporting_boundary",
    "llm_review_status",
)


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description="Compare repeated and cross-model 16-template report outputs.")
    result.add_argument("--repeat", action="append", required=True, help="label=/absolute/run/directory")
    result.add_argument("--model", action="append", required=True, help="label=/absolute/run/directory")
    result.add_argument("--output-dir", required=True)
    return result


def parse_specs(values: Iterable[str]) -> list[tuple[str, Path]]:
    result = []
    for value in values:
        label, path = value.split("=", 1)
        result.append((label, Path(path)))
    return result


def canonical(value: Any) -> str:
    if value is None:
        return "<NULL>"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return json.dumps(value, ensure_ascii=False, allow_nan=False)
    if isinstance(value, str):
        return value.replace("\r\n", "\n").replace("\r", "\n").strip()
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def flatten(value: Any, prefix: str, output: dict[str, str]) -> None:
    if isinstance(value, dict):
        if not value:
            output[prefix] = "{}"
        for key in sorted(value):
            flatten(value[key], f"{prefix}.{key}" if prefix else str(key), output)
        return
    if isinstance(value, list):
        output[prefix] = canonical(value)
        return
    output[prefix] = canonical(value)


def load_run(run_dir: Path) -> tuple[dict[str, dict[str, str]], dict[str, Any]]:
    records: dict[str, dict[str, str]] = {}
    duplicate_counts: Counter[tuple[str, str]] = Counter()
    for path in sorted((run_dir / "filled_templates").glob("*.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        template_name = str(payload.get("template_name") or path.stem)
        for item in payload.get("items", []):
            trait_id = str(item.get("trait_id") or "missing_trait_id")
            duplicate_counts[(template_name, trait_id)] += 1
            duplicate = duplicate_counts[(template_name, trait_id)]
            record_id = f"{template_name}|{trait_id}|{duplicate}"
            flattened: dict[str, str] = {}
            flatten(item, "", flattened)
            records[record_id] = flattened
    token_path = run_dir / "token_usage.json"
    quality_path = run_dir / "report_quality_gate.json"
    report_path = run_dir / "run_report.json"
    metadata = {
        "run_dir": str(run_dir),
        "record_count": len(records),
        "token_usage": json.loads(token_path.read_text(encoding="utf-8")) if token_path.exists() else {},
        "quality_gate": json.loads(quality_path.read_text(encoding="utf-8")) if quality_path.exists() else {},
        "run_report": json.loads(report_path.read_text(encoding="utf-8")) if report_path.exists() else {},
    }
    return records, metadata


def field_universe(runs: dict[str, dict[str, dict[str, str]]]) -> list[tuple[str, str]]:
    fields: set[tuple[str, str]] = set()
    for records in runs.values():
        for record_id, record in records.items():
            fields.update((record_id, field_path) for field_path in record)
    return sorted(fields)


def is_interpretation(field_path: str) -> bool:
    return field_path.startswith(INTERPRETATION_PREFIXES)


def compare_group(
    group_name: str,
    ordered_labels: list[str],
    runs: dict[str, dict[str, dict[str, str]]],
    metadata: dict[str, dict[str, Any]],
    output_dir: Path,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    baseline = ordered_labels[0]
    fields = field_universe({label: runs[label] for label in ordered_labels})
    metrics: list[dict[str, Any]] = []
    for label in ordered_labels:
        total = changed = interpretation_total = interpretation_changed = 0
        for record_id, field_path in fields:
            before = runs[baseline].get(record_id, {}).get(field_path, "<MISSING>")
            after = runs[label].get(record_id, {}).get(field_path, "<MISSING>")
            total += 1
            changed += before != after
            if is_interpretation(field_path):
                interpretation_total += 1
                interpretation_changed += before != after
        token_payload = metadata[label].get("token_usage", {})
        usage = token_payload.get("usage", {}) if isinstance(token_payload, dict) else {}
        quality = metadata[label].get("quality_gate", {})
        report = metadata[label].get("run_report", {})
        metrics.append(
            {
                "group": group_name,
                "baseline": baseline,
                "run": label,
                "total_fields": total,
                "changed_fields": changed,
                "variation_rate": changed / total if total else 0,
                "interpretation_fields": interpretation_total,
                "changed_interpretation_fields": interpretation_changed,
                "interpretation_variation_rate": interpretation_changed / interpretation_total if interpretation_total else 0,
                "record_count": metadata[label].get("record_count", 0),
                "publishable": quality.get("publishable"),
                "quality_errors": quality.get("error_count"),
                "quality_warnings": quality.get("warning_count"),
                "llm_model": token_payload.get("llm_model"),
                "llm_reviewed_traits": token_payload.get("llm_reviewed_traits"),
                "llm_call_count": usage.get("llm_call_count"),
                "prompt_tokens": usage.get("prompt_tokens"),
                "completion_tokens": usage.get("completion_tokens"),
                "total_tokens": usage.get("total_tokens"),
                "elapsed_seconds": report.get("elapsed_seconds"),
            }
        )

    inconsistent: list[dict[str, Any]] = []
    for record_id, field_path in fields:
        values = [runs[label].get(record_id, {}).get(field_path, "<MISSING>") for label in ordered_labels]
        if len(set(values)) <= 1:
            continue
        template_name, trait_id, duplicate = record_id.split("|", 2)
        row: dict[str, Any] = {
            "group": group_name,
            "template_name": template_name,
            "trait_id": trait_id,
            "duplicate_index": int(duplicate),
            "field_path": field_path,
            "field_class": "interpretation" if is_interpretation(field_path) else "other",
            "distinct_value_count": len(set(values)),
            "changed_vs_baseline_count": sum(value != values[0] for value in values[1:]),
            "variation_rate_vs_baseline": sum(value != values[0] for value in values[1:]) / max(1, len(values) - 1),
        }
        row.update({label: value for label, value in zip(ordered_labels, values)})
        inconsistent.append(row)

    csv_path = output_dir / f"{group_name}_inconsistent_fields.csv"
    fieldnames = list(inconsistent[0]) if inconsistent else [
        "group", "template_name", "trait_id", "duplicate_index", "field_path", "field_class",
        "distinct_value_count", "changed_vs_baseline_count", "variation_rate_vs_baseline", *ordered_labels,
    ]
    with csv_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(inconsistent)
    return metrics, inconsistent


def main() -> None:
    args = parser().parse_args()
    repeat_specs = parse_specs(args.repeat)
    model_specs = parse_specs(args.model)
    all_specs = dict(repeat_specs + model_specs)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    runs: dict[str, dict[str, dict[str, str]]] = {}
    metadata: dict[str, dict[str, Any]] = {}
    for label, path in all_specs.items():
        runs[label], metadata[label] = load_run(path)

    repeat_metrics, repeat_rows = compare_group(
        "repeat", [label for label, _ in repeat_specs], runs, metadata, output_dir
    )
    model_metrics, model_rows = compare_group(
        "model", [label for label, _ in model_specs], runs, metadata, output_dir
    )
    metrics = repeat_metrics + model_metrics
    with (output_dir / "run_metrics.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(metrics[0]))
        writer.writeheader()
        writer.writerows(metrics)

    aggregate: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for group, rows in (("repeat", repeat_rows), ("model", model_rows)):
        for row in rows:
            key = row["field_path"]
            aggregate[key][f"{group}_inconsistent_instances"] += 1
            aggregate[key][f"{group}_changed_comparisons"] += int(row["changed_vs_baseline_count"])
    field_rows = [
        {
            "field_path": field_path,
            "field_class": "interpretation" if is_interpretation(field_path) else "other",
            "repeat_inconsistent_instances": counts.get("repeat_inconsistent_instances", 0),
            "repeat_changed_comparisons": counts.get("repeat_changed_comparisons", 0),
            "model_inconsistent_instances": counts.get("model_inconsistent_instances", 0),
            "model_changed_comparisons": counts.get("model_changed_comparisons", 0),
        }
        for field_path, counts in sorted(aggregate.items(), key=lambda item: (-sum(item[1].values()), item[0]))
    ]
    with (output_dir / "field_variation_summary.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(field_rows[0]) if field_rows else ["field_path"])
        writer.writeheader()
        writer.writerows(field_rows)

    summary = {
        "definition": "variation_rate = fields whose canonical value differs from baseline / all comparable field instances",
        "repeat_baseline": repeat_specs[0][0],
        "model_baseline": model_specs[0][0],
        "repeat_run_count": len(repeat_specs),
        "model_count": len(model_specs),
        "metrics": metrics,
        "repeat_inconsistent_field_instances": len(repeat_rows),
        "model_inconsistent_field_instances": len(model_rows),
        "run_metadata": metadata,
    }
    (output_dir / "stability_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({"repeat_rows": len(repeat_rows), "model_rows": len(model_rows)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
