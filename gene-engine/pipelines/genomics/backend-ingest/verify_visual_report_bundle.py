#!/usr/bin/env python3
"""Verify the versioned visual-report bundle and its generated ingest payloads."""

from __future__ import annotations

from collections import Counter
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from prepare_visual_report_templates import prepare


DEFAULT_BUNDLE = Path(__file__).resolve().parent / "report-bundles/research-01-20261012"


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def verify(bundle: Path) -> str:
    source = bundle / "report.json"
    references = bundle / "references.json"
    prepared = bundle / "filled_templates"
    manifest = load_json(prepared / "manifest.json")
    rows = load_json(source)
    ref_rows = load_json(references)
    ref_index = {row["id"]: row for row in ref_rows}

    assert manifest["schema"] == "VB_VISUAL_REPORT_APP_IMPORT_V1"
    assert manifest["database_written"] is False
    assert manifest["source_sha256"] == sha256(source.read_bytes()).hexdigest()
    assert manifest["references_sha256"] == sha256(references.read_bytes()).hexdigest()
    assert len(ref_index) == len(ref_rows)
    assert len(rows) == manifest["items"] == 738
    assert len(manifest["templates"]) == 15

    ids = set()
    bands = Counter()
    rule_only = 0
    for row in rows:
        item_id = row["canonical_item_id"]
        assert item_id not in ids, item_id
        ids.add(item_id)
        band = row["report_v2"]["score_band"]
        bands[band] += 1
        visual = row["visual_report"]
        assert visual["schema"] == "VB_VISUAL_REPORT_V3", item_id
        assert len(visual["actions"]) == 3, item_id
        assert visual["introduction_blocks"], item_id
        assert all(ref_id in ref_index for ref_id in visual["display_reference_ids"]), item_id
        provenance = visual.get("source_scope", {}).get("reference_provenance")
        if provenance == "variant_rule_only":
            rule_only += 1
            assert band == "暂不评级" and row["report_v2"].get("source_score_band"), item_id

    assert dict(sorted(bands.items())) == manifest["bands"]
    assert rule_only == 24
    with (bundle / "24项未评级_证据缺口.csv").open(encoding="utf-8-sig", newline="") as stream:
        assert sum(1 for _ in csv.DictReader(stream)) == rule_only

    with TemporaryDirectory(prefix="visual-report-bundle-") as temp:
        generated = Path(temp)
        prepare(source, references, generated)
        committed = {path.name for path in prepared.glob("*.json")}
        assert committed == {path.name for path in generated.glob("*.json")}
        for name in committed:
            assert (prepared / name).read_bytes() == (generated / name).read_bytes(), name

    return (
        f"BUNDLE_OK items={len(rows)} templates={len(manifest['templates'])} "
        f"rule_only={rule_only} bands={dict(sorted(bands.items()))} "
        f"database_written=False source_sha256={manifest['source_sha256']}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, default=DEFAULT_BUNDLE)
    args = parser.parse_args()
    print(verify(args.bundle))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
