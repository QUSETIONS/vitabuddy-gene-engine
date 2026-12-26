from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Dict, Iterable, List, Set

from pipeline_utils import load_json, write_json


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Extract a lightweight template catalog from template JSON files.")
    parser.add_argument("--template-dir", required=True, help="Directory containing the 16 template JSON files")
    parser.add_argument("--output", required=True, help="Path to template_catalog.json")
    return parser


def collect_aliases(node: Dict[str, Any]) -> List[str]:
    aliases: List[str] = []
    for key in ("name_cn", "name_en", "name", "title", "item_name", "abbreviation", "trait_id"):
        value = node.get(key)
        if value not in (None, "", [], {}):
            aliases.append(str(value))
    return aliases


def dedupe(values: Iterable[str]) -> List[str]:
    seen: Set[str] = set()
    result: List[str] = []
    for value in values:
        normalized = value.strip()
        if not normalized:
            continue
        key = normalized.lower()
        if key in seen:
            continue
        seen.add(key)
        result.append(normalized)
    return result


def collect_items(node: Any, template_name: str, trail: List[str], rows: List[Dict[str, Any]]) -> None:
    if isinstance(node, dict):
        aliases = collect_aliases(node)
        item_name = aliases[0] if aliases else None
        current_trail = trail[:]
        if item_name:
            current_trail = trail + [str(item_name)]
            rows.append(
                {
                    "template_name": template_name,
                    "section_name": trail[-1] if trail else template_name,
                    "item_name": str(item_name),
                    "item_aliases": dedupe(aliases),
                    "item_type": node.get("type", "unknown"),
                }
            )
        for value in node.values():
            collect_items(value, template_name, current_trail, rows)
    elif isinstance(node, list):
        for value in node:
            collect_items(value, template_name, trail, rows)


def main() -> None:
    args = build_parser().parse_args()
    template_dir = Path(args.template_dir)
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    catalog = []
    for template_path in sorted(template_dir.glob("*.json")):
        payload = load_json(template_path)
        template_name = template_path.stem
        rows: List[Dict[str, Any]] = []
        collect_items(payload, template_name, [], rows)
        template_aliases = [template_name]
        catalog.append(
            {
                "template_name": template_name,
                "template_file": str(template_path),
                "template_aliases": template_aliases,
                "item_count": len(rows),
                "items": rows,
            }
        )

    write_json(output_path, {"template_count": len(catalog), "templates": catalog})
    print(f"Extracted {len(catalog)} templates to {output_path}")


if __name__ == "__main__":
    main()
