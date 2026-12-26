"""Offline structural checks. No report files or network access needed."""
import csv
import json
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def read_json(path):
    return json.loads((ROOT / path).read_text(encoding="utf-8-sig"))

def rows(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def require(condition, message):
    if not condition:
        raise ValueError(message)

def main():
    catalog = read_json("manifest/template_catalog.json")
    require(len(catalog["template_hashes"]) == 16 and len(catalog["items"]) == 1177, "template catalog")
    models = read_json("research/model_index.json")
    items = rows("research/catalog805.csv")
    ids = {x["item_id"] for x in models}
    require(len(ids) == len(models) == len(items) == 805 and ids == {x["project_id"] for x in items}, "model inventory")
    archive = "knowledge_base_archive/phase2_20260811/"
    traits = read_json(archive + "traits.json")
    index = read_json(archive + "template_index.json")
    require(len(traits) == len({t["trait_id"] for t in traits}) == 3931, "trait inventory")
    expected = {}
    for t in traits:
        for name in t.get("candidate_templates") or []:
            expected.setdefault(name, []).append(t["trait_id"])
    require(expected == index, "template links")
    pgs = rows("research/pgs_manifest.csv")
    require(len(pgs) == 91 and len({r["pgs_id"] for r in pgs}) == 89, "PGS index")
    dbs = [ROOT / "pipelines/genomics/family_history_kb/family_history_kb.sqlite",
           ROOT / "code/project/pipeline/report_to_16_templates/knowledge_base/derived/non_disease_20261007/knowledge_base.sqlite"]
    for path in dbs:
        db = sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
        try:
            require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], path.name)
        finally:
            db.close()
    print("PASS templates=16 leaves=1177 models=805 traits=3931 pgs_ids=89 sqlite=2")

if __name__ == "__main__":
    main()
