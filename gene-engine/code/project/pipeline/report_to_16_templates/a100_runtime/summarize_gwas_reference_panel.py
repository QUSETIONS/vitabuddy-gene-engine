#!/usr/bin/env python3
"""Join targeted BAM genotypes to GWAS candidate associations."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path
from typing import Any


def read_vcf(path: Path) -> dict[tuple[str, int], dict[str, Any]]:
    opener = gzip.open if path.suffix == ".gz" else open
    calls: dict[tuple[str, int], dict[str, Any]] = {}
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            chrom, pos, _, ref, alt = fields[:5]
            format_keys = fields[8].split(":")
            sample_values = fields[9].split(":")
            sample = dict(zip(format_keys, sample_values))
            genotype = sample.get("GT", "./.")
            depth_text = sample.get("DP", "0")
            depth = int(depth_text) if depth_text.isdigit() else 0
            sequence_alleles = [ref] + ([] if alt == "." else alt.split(","))
            indexes = [int(value) for value in genotype.replace("|", "/").split("/") if value.isdigit()]
            alleles = [sequence_alleles[index] for index in indexes if index < len(sequence_alleles)]
            calls[(chrom, int(pos))] = {
                "ref": ref,
                "alt": alt,
                "genotype": genotype,
                "depth": depth,
                "called_alleles": alleles,
            }
    return calls


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--genotypes-vcf", required=True)
    parser.add_argument("--output-json", required=True)
    parser.add_argument("--min-depth", type=int, default=8)
    args = parser.parse_args()

    calls = read_vcf(Path(args.genotypes_vcf))
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    item_metadata: dict[str, dict[str, str]] = {}
    with Path(args.candidates).open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            item_key = row["item_key"]
            item_metadata[item_key] = {
                "template": row["template"],
                "item_identity": row["item_identity"],
            }
            call = calls.get((row["chrom"], int(row["pos"])))
            if not call:
                continue
            risk_allele = row["risk_allele"].upper()
            callable_site = call["depth"] >= args.min_depth and len(call["called_alleles"]) == 2
            dosage = sum(allele.upper() == risk_allele for allele in call["called_alleles"]) if callable_site else 0
            grouped[item_key].append({
                "variant_id": row["rsid"],
                "chrom": row["chrom"],
                "pos": int(row["pos"]),
                "ref": call["ref"],
                "alt": call["alt"],
                "genotype": call["genotype"],
                "depth": call["depth"],
                "risk_allele": risk_allele,
                "risk_allele_dosage": dosage,
                "callable": callable_site,
                "p_value": float(row["p_value"]),
                "gwas_trait": row["gwas_trait"],
                "pubmed_id": row["pubmed_id"],
                "source": "targeted_bam_genotype+GWAS_Catalog",
            })

    items: dict[str, dict[str, Any]] = {}
    for item_key, rows in grouped.items():
        deduped = list({
            (row["variant_id"], row["risk_allele"], row["gwas_trait"]): row
            for row in rows
        }.values())
        callable_rows = [row for row in deduped if row["callable"]]
        risk_rows = [row for row in callable_rows if row["risk_allele_dosage"] > 0]
        status = (
            "risk_allele_carried" if risk_rows
            else "reference_or_nonrisk_called" if callable_rows
            else "not_callable"
        )
        items[item_key] = {
            **item_metadata[item_key],
            "status": status,
            "candidate_association_count": len(deduped),
            "callable_association_count": len(callable_rows),
            "risk_allele_match_count": len(risk_rows),
            "evidence": sorted(
                deduped,
                key=lambda row: (not row["callable"], row["risk_allele_dosage"] == 0, row["p_value"]),
            )[:20],
        }

    payload = {
        "panel_version": "gwas-targeted-bam-v1",
        "min_depth": args.min_depth,
        "item_count": len(items),
        "status_counts": {
            status: sum(row["status"] == status for row in items.values())
            for status in ("risk_allele_carried", "reference_or_nonrisk_called", "not_callable")
        },
        "items": items,
    }
    output_path = Path(args.output_json)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: value for key, value in payload.items() if key != "items"}, ensure_ascii=False))


if __name__ == "__main__":
    main()
