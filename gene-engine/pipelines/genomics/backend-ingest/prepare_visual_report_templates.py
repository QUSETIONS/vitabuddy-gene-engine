#!/usr/bin/env python3
"""Convert the reviewed 738-item visual report into the existing WGS ingest contract.

This prepares files only. The account/relation binding and database write remain
in ingest_wgs_to_bio_report.py, so a research sample cannot silently replace
another account's report.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from ingest_wgs_to_bio_report import VALID_REPORT_TYPES


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def prepare(source: Path, references: Path, output_dir: Path) -> dict:
    rows = load_json(source)
    ref_rows = load_json(references)
    if not isinstance(rows, list) or not isinstance(ref_rows, list):
        raise ValueError("source and references must both be JSON arrays")

    ref_index = {ref["id"]: ref for ref in ref_rows}
    if len(ref_index) != len(ref_rows):
        raise ValueError("duplicate reference ID")
    ids: set[str] = set()
    grouped: dict[str, list[dict]] = defaultdict(list)
    bands: Counter[str] = Counter()
    aliases: set[str] = set()
    for row in rows:
        name, template = row["name_cn"], row["template_name"]
        canonical = row["canonical_item_id"]
        report = row["report_v2"]
        visual = row["visual_report"]
        band = report["score_band"]
        if template not in VALID_REPORT_TYPES:
            raise ValueError(f"unsupported template: {template}")
        if canonical in ids or not name or not canonical or len(canonical) > 64:
            raise ValueError(f"duplicate or invalid item: {canonical}")
        if visual.get("schema") != "VB_VISUAL_REPORT_V3":
            raise ValueError(f"unexpected visual schema: {name}")
        if band not in {"低档", "中档", "高档", "暂不评级"}:
            raise ValueError(f"unexpected band: {name}: {band}")
        if not visual.get("risk_reading", {}).get("headline"):
            raise ValueError(f"missing risk reading: {name}")
        if len(visual.get("actions", [])) != 3:
            raise ValueError(f"expected three actions: {name}")
        reference_ids = visual.get("display_reference_ids", [])
        if any(ref_id not in ref_index for ref_id in reference_ids):
            raise ValueError(f"unresolved reference: {name}")
        ids.add(canonical)
        bands[band] += 1
        aliases.add(report["sample_alias"])
        grouped[template].append({
            "trait_id": canonical,
            "trait_name_cn": name,
            "level": band,
            # The lightweight summary endpoint omits raw JSON. Keep both the
            # item-specific result and its explanation in the short analysis.
            "customer_summary": (
                "结果：" + visual["risk_reading"]["headline"] + "\n"
                "原因：" + visual["risk_reading"].get("meaning", "")
            ),
            "why_level": visual["risk_reading"].get("meaning", ""),
            "name_cn": name,
            "template_name": template,
            "canonical_item_id": canonical,
            "source_item_ids": row.get("source_item_ids", []),
            "source_model": row.get("source_model", ""),
            "report_v2": report,
            "visual_report": visual,
            "visual_references": [ref_index[ref_id] for ref_id in dict.fromkeys(reference_ids)],
        })

    if len(aliases) != 1:
        raise ValueError(f"mixed samples in one import: {sorted(aliases)}")
    if not rows:
        raise ValueError("empty visual report")
    if output_dir.exists() and any(output_dir.iterdir()):
        raise ValueError(f"output directory is not empty: {output_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)
    for index, (template, items) in enumerate(sorted(grouped.items()), 1):
        payload = {
            "template_name_cn": template,
            "sample_alias": next(iter(aliases)),
            "item_count": len(items),
            "items": items,
        }
        (output_dir / f"template_{index:02d}.json").write_text(
            json.dumps(payload, ensure_ascii=False, separators=(",", ":")) + "\n",
            encoding="utf-8",
            newline="\n",
        )

    manifest = {
        "schema": "VB_VISUAL_REPORT_APP_IMPORT_V1",
        "source_sha256": sha256(source.read_bytes()).hexdigest(),
        "references_sha256": sha256(references.read_bytes()).hexdigest(),
        "sample_alias": next(iter(aliases)),
        "items": len(rows),
        "templates": dict(sorted((key, len(value)) for key, value in grouped.items())),
        "bands": dict(sorted(bands.items())),
        "database_written": False,
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n",
    )
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--references", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    manifest = prepare(args.source, args.references, args.out)
    print(f"PREPARED items={manifest['items']} templates={len(manifest['templates'])} "
          f"bands={manifest['bands']} sample={manifest['sample_alias']} database_written=False")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
