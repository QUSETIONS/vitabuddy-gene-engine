#!/usr/bin/env python3
"""Build a targeted GWAS locus panel for report items that lack carried-ALT evidence.

The ordinary report JSON contains called alternate variants only. This utility
uses the full GWAS Catalog to identify loci that must be genotyped from the BAM
before an item can be called reference/low instead of evidence-insufficient.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Any


GENERATOR_PATH = Path(__file__).with_name("generate_evidence_bounded_16.py")
SPEC = importlib.util.spec_from_file_location("report_generator", GENERATOR_PATH)
GENERATOR = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(GENERATOR)


def parse_float(value: Any) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def parse_risk_allele(value: Any) -> str | None:
    text = str(value or "").strip()
    if "-" not in text:
        return None
    allele = text.rsplit("-", 1)[-1].strip().upper()
    return allele if allele and allele != "?" else None


def load_target_items(template_dir: Path, trace_dir: Path) -> list[dict[str, Any]]:
    insufficient_keys: dict[str, set[str]] = {}
    for trace_path in trace_dir.glob("*.evidence.json"):
        payload = json.loads(trace_path.read_text(encoding="utf-8"))
        insufficient_keys[payload["template"]] = {
            row["item_key"]
            for row in payload.get("items", [])
            if row.get("evidence_tier") == "region_insufficient"
        }

    targets: list[dict[str, Any]] = []
    for template_path in sorted(template_dir.glob("*.json")):
        wanted = insufficient_keys.get(template_path.name, set())
        if not wanted:
            continue
        template = json.loads(template_path.read_text(encoding="utf-8"))
        for entry in GENERATOR.collect_items(template):
            if entry["key"] not in wanted:
                continue
            direct_item = {
                key: value
                for key, value in entry.get("match_item", entry["item"]).items()
                if key != "_context_identities"
            }
            identity = GENERATOR.item_identity(direct_item)
            token_set = GENERATOR.tokens(identity)
            if not token_set:
                continue
            targets.append({
                "template": template_path.name,
                "item_key": entry["key"],
                "item_identity": identity,
                "item": direct_item,
                "tokens": token_set,
            })
    return targets


def build_token_index(targets: list[dict[str, Any]]) -> dict[str, set[int]]:
    index: dict[str, set[int]] = defaultdict(set)
    for item_index, target in enumerate(targets):
        for token in target["tokens"]:
            index[token].add(item_index)
    return index


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--templates", required=True)
    parser.add_argument("--traces", required=True)
    parser.add_argument("--gwas-tsv", required=True)
    parser.add_argument("--output-tsv", required=True)
    parser.add_argument("--sites-bed", required=True)
    parser.add_argument("--max-p-value", type=float, default=5e-8)
    args = parser.parse_args()

    targets = load_target_items(Path(args.templates), Path(args.traces))
    token_index = build_token_index(targets)
    rows: dict[tuple[str, str, str, str, str], dict[str, Any]] = {}

    with Path(args.gwas_tsv).open("r", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for source in reader:
            p_value = parse_float(source.get("P-VALUE"))
            if p_value is None or p_value > args.max_p_value:
                continue
            chrom = str(source.get("CHR_ID") or "").strip()
            pos = str(source.get("CHR_POS") or "").strip()
            if not chrom or not pos or not pos.isdigit() or "x" in chrom.lower():
                continue
            trait = " | ".join(
                value for value in (
                    str(source.get("DISEASE/TRAIT") or "").strip(),
                    str(source.get("MAPPED_TRAIT") or "").strip(),
                ) if value
            )
            trait_tokens = GENERATOR.tokens(trait)
            candidate_indexes: set[int] = set()
            for token in trait_tokens:
                candidate_indexes.update(token_index.get(token, ()))
            if not candidate_indexes:
                continue
            pseudo_variant = {"GWAS_Traits": [trait]}
            risk_allele = parse_risk_allele(source.get("STRONGEST SNP-RISK ALLELE"))
            rsid = str(source.get("SNPS") or "").strip()
            if not risk_allele or not rsid.startswith("rs"):
                continue
            for item_index in candidate_indexes:
                target = targets[item_index]
                if GENERATOR.concordance_score(target["item"], pseudo_variant) < 0.72:
                    continue
                key = (target["item_key"], chrom, pos, rsid, risk_allele)
                current = rows.get(key)
                row = {
                    "template": target["template"],
                    "item_key": target["item_key"],
                    "item_identity": target["item_identity"],
                    "chrom": f"chr{chrom}" if not chrom.lower().startswith("chr") else chrom,
                    "pos": int(pos),
                    "rsid": rsid,
                    "risk_allele": risk_allele,
                    "p_value": p_value,
                    "gwas_trait": trait,
                    "pubmed_id": str(source.get("PUBMEDID") or "").strip(),
                }
                if current is None or p_value < current["p_value"]:
                    rows[key] = row

    output_path = Path(args.output_tsv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "template", "item_key", "item_identity", "chrom", "pos", "rsid",
        "risk_allele", "p_value", "gwas_trait", "pubmed_id",
    ]
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(sorted(rows.values(), key=lambda row: (row["chrom"], row["pos"], row["item_key"])))

    sites: dict[tuple[str, int], set[str]] = defaultdict(set)
    for row in rows.values():
        sites[(row["chrom"], row["pos"])].add(row["rsid"])
    bed_path = Path(args.sites_bed)
    bed_path.parent.mkdir(parents=True, exist_ok=True)
    with bed_path.open("w", encoding="utf-8") as handle:
        for (chrom, pos), rsids in sorted(sites.items()):
            handle.write(f"{chrom}\t{pos - 1}\t{pos}\t{','.join(sorted(rsids))}\n")

    covered_items = {row["item_key"] for row in rows.values()}
    print(json.dumps({
        "target_item_count": len(targets),
        "catalog_mapped_item_count": len(covered_items),
        "candidate_association_count": len(rows),
        "unique_site_count": len(sites),
        "output_tsv": str(output_path),
        "sites_bed": str(bed_path),
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
