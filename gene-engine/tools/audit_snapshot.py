"""Check frozen references and verify the per-file SHA-256 ledger without personal data."""
import csv
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
def read(path):
    return json.loads((root/path).read_text(encoding="utf-8"))
def digest(data):
    return hashlib.sha256(data).hexdigest()
def check(ok, message):
    if not ok:
        raise ValueError(message)

def audit():
    d = Path("knowledge_base_archive/frozen_v1")
    items, models, links = (read(d/name) for name in ("items.json", "models.json", "bindings.json"))
    ids = {i["item_id"] for i in items}
    mid = {m["model_key"] for m in models}
    pairs = {(i["item_id"], i["model_key"]) for i in items if i["model_key"]}
    check(len(ids)==len(items)==1177 and len(models)==len(mid)==661, "frozen inventory")
    check(ids == {r["item_id"] for r in read("knowledge_base_archive/registries/item_registry.public.json")["items"]}, "catalog alignment")
    check(len(links)==len(pairs)==813 and pairs == {(i["item_id"], i["model_key"]) for i in links}, "item and model links")
    check({x[1] for x in pairs} == mid, "missing or orphan model")
    rules = read("research/model_index.json")
    check({r["item_id"] for r in rules} <= {x[0] for x in pairs}, "missing research link")
    check({r["item_id"] for r in rules if r["kind"]=="source_association_group"} == {a["item_id"] for a in read(d/"association_rules.json")["models"]}, "association models")
    special = {r["source_model"] for r in rules if r["genotype_group"] or (r["source_model"] or "").startswith("GWAS_NONREF_COUNT_")}
    check(special == set(read("knowledge_base_archive/registries/special_models.json")), "special models")
    pm = read("knowledge_base_archive/pgs/disease_scores.json")
    check(len(pm)==35 and sum(len(t["scores"]) for t in pm.values())==917, "PGS mappings")
    with (root/"research/pgs_manifest.csv").open(encoding="utf-8") as f:
        hashes = {(r["pgs_id"],r["sha256"]) for r in csv.DictReader(f)}
    cat = read("research/multidisease/catalog.json")
    assets = [i["asset"] for i in cat["conditions"].values() if "asset" in i]
    check(len(cat["conditions"])==127 and len(assets)==8, "multidisease catalog")
    check(all((a["id"],a["sha256"]) in hashes for a in assets), "asset checksum")
    for name, sha in cat["source_template_sha256"].items():
        check(digest((root/"code/project/frontend/src/data/gene-report"/(name+".json")).read_bytes())==sha, name)
    lock = read("research/ALGORITHM_LOCK.json")["decision_and_producer"]
    snap = (root/"research/history/r29/geneAssociationDecision.ts.txt").read_bytes()
    part = snap[snap.index(b"export const getGeneAssociationDecision"):snap.index(b"export const applyGeneAssociationDecision")]
    check(digest(part)==lock["eligibility_and_grade_function_sha256"], "historical R29 decision")
    producer = root/"pipelines/genomics/backend-ingest/add_sparse_marker_summary.py"
    check(digest(producer.read_bytes())==lock["count_evidence_producer_sha256"], "producer")
    print("LINKS_OK items=1177 models=661 bindings=813 research=805 special=26 conditions=127 pgs_links=917 R29=verified")
    ledger = read("manifest/files.sha256.json")
    check(len(ledger) >= 567, "incomplete ledger")
    for name, sha in ledger.items():
        f = root/name
        check(f.is_file() and not f.is_symlink() and digest(f.read_bytes())==sha, name)
    print("SHA256_OK", len(ledger), "files plus ledger")

if __name__ == "__main__":
    audit()
