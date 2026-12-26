#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Add locus data to existing gene report rows so the new locus tables can render.

Only the rawDataJson of rows that already belong to this sample changes. Nothing is
inserted or deleted. Without --apply it only reports what would change; with --apply
it first saves the old values to --backup, then writes in one transaction.

The password is read from the MYSQL_PASSWORD environment variable, never an argument.

Evidence files are large, so build a small plan elsewhere and copy only the plan to the
database host:

    python backfill_display_loci.py --source FILLED_TEMPLATES --appendix APPENDIX.zip --write-plan plan.json
    python backfill_display_loci.py --sample-no S1 --plan plan.json \\
        --mysql-host HOST --mysql-user USER --mysql-db DB --backup backup.jsonl [--apply]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
import tempfile
from pathlib import Path


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ingest = _load("ingest_wgs_to_bio_report", Path(__file__).with_name("ingest_wgs_to_bio_report.py"))
_enrich_path = Path(__file__).resolve().parents[3] / "interpretation/scripts/enrich_gene_variant_evidence.py"
enrich = _load("enrich_gene_variant_evidence", _enrich_path) if _enrich_path.exists() else None

SELECT_SQL = (
    "SELECT c.id, sec.section_code, JSON_UNQUOTE(JSON_EXTRACT(c.structured_json,'$.indexId')), "
    "JSON_UNQUOTE(JSON_EXTRACT(c.structured_json,'$.rawDataJson')) "
    "FROM gene_report_content c JOIN gene_report_section sec ON sec.id=c.section_id "
    "JOIN gene_report r ON r.id=sec.report_id JOIN gene_sample s ON s.id=r.sample_id "
    "WHERE s.sample_no=%s AND c.content_type='BIO_RESULT'"
)
UPDATE_SQL = "UPDATE gene_report_content SET structured_json=JSON_SET(structured_json,'$.rawDataJson',%s) WHERE id=%s"


def build_plan(evidence_dir: Path) -> dict:
    """Keep only what each row needs: its identity and the one field to write."""
    plan = {}
    for path in sorted(evidence_dir.glob("template_*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        template = data.get("template_name_cn")
        for item in data.get("items") or []:
            evidence = item.get("full_variant_evidence")
            if not evidence:
                continue
            item_id = item["canonical_item_id"]
            if item_id in ingest.FULL_EVIDENCE_ITEM_IDS:
                field, value = "full_variant_evidence", evidence
            else:
                field, value = "display_loci", ingest.build_display_loci(item, template)
            if value:
                plan[item_id] = {"template": template, "sample_alias": evidence.get("sample_alias"),
                                 "source_model": evidence.get("source_model"),
                                 "score_band": (item.get("report_v2") or {}).get("score_band"),
                                 "field": field, "value": value}
    return plan


def plan_row(section_code, index_id, raw_text, plan):
    """Return (new rawDataJson, None), or (None, reason) when the row must stay as it is."""
    try:
        raw = json.loads(raw_text or "")
    except ValueError:
        return None, "bad-raw-json"
    entry = plan.get(raw.get("canonical_item_id") or index_id)
    if not entry:
        return None, "no-evidence"
    alias = (raw.get("report_v2") or {}).get("sample_alias")
    if not alias or alias != entry["sample_alias"]:
        return None, "other-sample"
    if raw.get("source_model") != entry["source_model"] or section_code != entry["template"]:
        return None, "identity-mismatch"
    if (raw.get("report_v2") or {}).get("score_band") != entry["score_band"]:
        return None, "band-mismatch"
    if raw.get(entry["field"]) == entry["value"]:
        return None, "unchanged"
    return json.dumps({**raw, entry["field"]: entry["value"]}, ensure_ascii=False), None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--evidence-dir", type=Path, help="with --write-plan: folder of template_*.json with evidence")
    ap.add_argument("--source", type=Path, help="with --write-plan and --appendix: the sample's filled_templates")
    ap.add_argument("--appendix", type=Path, help="with --write-plan and --source: the sample's locus appendix zip")
    ap.add_argument("--write-plan", type=Path, help="build the plan file and exit; needs no database")
    ap.add_argument("--plan", type=Path, help="plan file made by --write-plan")
    ap.add_argument("--sample-no")
    ap.add_argument("--mysql-host")
    ap.add_argument("--mysql-port", type=int, default=3306)
    ap.add_argument("--mysql-user")
    ap.add_argument("--mysql-db")
    ap.add_argument("--backup", type=Path, help="required with --apply; must not already exist")
    ap.add_argument("--apply", action="store_true")
    args = ap.parse_args()
    if args.write_plan:
        if bool(args.source) != bool(args.appendix) or bool(args.source) == bool(args.evidence_dir):
            ap.error("--write-plan needs --evidence-dir, or both --source and --appendix")
        if args.source:
            with tempfile.TemporaryDirectory() as tmp:
                evidence_dir = Path(tmp) / "evidence"
                enrich.build(args.source, args.appendix, evidence_dir)
                plan = build_plan(evidence_dir)
        else:
            plan = build_plan(args.evidence_dir)
        args.write_plan.write_text(json.dumps(plan, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
        print(f"Wrote {len(plan)} items to {args.write_plan}")
        return 0
    if not all([args.plan, args.sample_no, args.mysql_host, args.mysql_user, args.mysql_db]):
        ap.error("--plan, --sample-no, --mysql-host, --mysql-user and --mysql-db are required")
    if args.apply and (not args.backup or args.backup.exists()):
        print("[ERR] --apply needs a new --backup file", file=sys.stderr)
        return 2

    import pymysql
    plan = json.loads(args.plan.read_text(encoding="utf-8"))
    conn = pymysql.connect(host=args.mysql_host, port=args.mysql_port, user=args.mysql_user,
                           password=os.environ.get("MYSQL_PASSWORD", ""), database=args.mysql_db,
                           charset="utf8mb4", autocommit=False)
    try:
        with conn.cursor() as cur:
            cur.execute(SELECT_SQL, (args.sample_no,))
            rows = cur.fetchall()
            skipped, updates = {}, []
            for row_id, section_code, index_id, raw_text in rows:
                new_text, reason = plan_row(section_code, index_id, raw_text, plan)
                if reason:
                    skipped[reason] = skipped.get(reason, 0) + 1
                else:
                    updates.append((row_id, raw_text, new_text))
            size = sum(len(u[2].encode()) - len((u[1] or "").encode()) for u in updates)
            print(f"rows={len(rows)} update={len(updates)} skipped={skipped} added_bytes={size}")
            if skipped.get("other-sample") or skipped.get("identity-mismatch") or skipped.get("band-mismatch"):
                print("[ERR] evidence does not match this sample; nothing written", file=sys.stderr)
                return 3
            if not args.apply:
                print("Preview only. Add --apply to write.")
                return 0
            with args.backup.open("x", encoding="utf-8") as backup:
                for row_id, old_text, _ in updates:
                    backup.write(json.dumps({"id": row_id, "rawDataJson": old_text}, ensure_ascii=False) + "\n")
            cur.executemany(UPDATE_SQL, [(new, row_id) for row_id, _, new in updates])
        conn.commit()
        print(f"Updated {len(updates)} rows. Old values saved to {args.backup}")
        return 0
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())
