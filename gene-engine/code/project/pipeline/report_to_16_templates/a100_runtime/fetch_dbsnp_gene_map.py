#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


API_TEMPLATE = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/{numeric_rsid}"


def report_blank_pharmgkb_rsids(report_dir: Path) -> list[str]:
    rsids = set()
    for path in report_dir.glob("template_*.json"):
        document = json.loads(path.read_text(encoding="utf-8"))
        for item in document.get("items") or []:
            trace = item.get("evidence_traceability") or {}
            for card in trace.get("key_variants_preview") or []:
                if str(card.get("gene") or "").strip():
                    continue
                pharmgkb_only = any(
                    str(source.get("source_db") or "").lower() == "pharmgkb"
                    for source in card.get("source_chain") or []
                )
                rsid = str(card.get("rsid") or card.get("variant_id") or "").lower()
                if pharmgkb_only and rsid.startswith("rs") and rsid[2:].isdigit():
                    rsids.add(rsid)
    return sorted(rsids, key=lambda value: int(value[2:]))


def genes_from_refsnp(document: dict[str, Any]) -> list[str]:
    genes = set()
    snapshot = document.get("primary_snapshot_data") or {}
    for allele in snapshot.get("allele_annotations") or []:
        for assembly in allele.get("assembly_annotation") or []:
            for gene in assembly.get("genes") or []:
                symbol = str(gene.get("locus") or "").strip()
                if symbol:
                    genes.add(symbol)
    return sorted(genes)


def fetch_refsnp(rsid: str, retries: int = 3) -> dict[str, Any]:
    url = API_TEMPLATE.format(numeric_rsid=rsid[2:])
    for attempt in range(retries):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "VitaBuddy-report-audit/1.0"})
            with urllib.request.urlopen(request, timeout=30) as response:
                return json.load(response)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
            if attempt + 1 == retries:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"unreachable fetch state for {rsid}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--report-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--request-interval", type=float, default=0.34)
    args = parser.parse_args()
    rsids = report_blank_pharmgkb_rsids(args.report_dir)
    records = {}
    failures = {}
    for index, rsid in enumerate(rsids):
        try:
            document = fetch_refsnp(rsid)
            records[rsid] = {
                "genes": genes_from_refsnp(document),
                "refsnp_id": str(document.get("refsnp_id") or rsid[2:]),
                "last_update_date": document.get("last_update_date"),
            }
        except Exception as exc:  # Persist individual failures for auditable retry.
            failures[rsid] = f"{type(exc).__name__}: {exc}"
        if index + 1 < len(rsids):
            time.sleep(args.request_interval)
    payload = {
        "source": "NCBI dbSNP RefSNP API",
        "endpoint_template": API_TEMPLATE,
        "retrieved_at": datetime.now(timezone.utc).isoformat(),
        "requested_rsid_count": len(rsids),
        "resolved_rsid_count": sum(bool(row["genes"]) for row in records.values()),
        "unmapped_rsid_count": sum(not row["genes"] for row in records.values()),
        "failed_rsid_count": len(failures),
        "records": records,
        "failures": failures,
    }
    args.output.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({key: payload[key] for key in (
        "requested_rsid_count", "resolved_rsid_count", "unmapped_rsid_count", "failed_rsid_count"
    )}, ensure_ascii=False))


if __name__ == "__main__":
    main()
