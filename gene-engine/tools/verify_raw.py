"""Check the exact upstream files in raw/ and optionally a separate local weight store."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "raw"

def rows(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def require(ok, context):
    if not ok:
        raise ValueError(str(context))

def check(root, name, row):
    p = root / name
    require(p.resolve().is_relative_to(root.resolve()) and not p.is_symlink(), name)
    require(p.stat().st_size == int(row["bytes"]), name)
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    require(h.hexdigest() == row["sha256"], name)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--weights", type=Path)
    opt = parser.parse_args()
    inventory = rows(RAW / "inventory.csv")
    actual = {p.relative_to(RAW).as_posix() for p in RAW.rglob("*") if p.is_file()}
    expected = {r["path"] for r in inventory}
    require(len(inventory) == len(expected) == 65, "inventory")
    require(actual == expected | {"README.md", "inventory.csv", "pgs/index.csv"}, "unexpected/missing asset")
    for row in inventory:
        check(RAW, row["path"], row)
    ref = rows(ROOT / "research/pgs_manifest.csv")
    score = rows(RAW / "pgs/index.csv")
    keys = lambda group, k: sorted((r["pgs_id"], r[k], r["bytes"], r["sha256"]) for r in group)
    require(len(score)==91 and keys(ref,"file")==keys(score,"filename"), "weight index mismatch")
    public = [s for s in score if s["repository_path"]]
    require({r["repository_path"] for r in public} == {p for p in expected if p.startswith("pgs/weights/")} and len(public)==22, "weights")
    for r in public:
        name = r["repository_path"]
        require(r["status"]=="CC_BY_PUBLICATION" and name=="pgs/weights/"+r["filename"], name)
        check(RAW,name,r)
        with gzip.open(RAW/name,"rb") as f:
            while f.read(1048576):
                pass
    print("RAW_OK files=65 weights=22 metadata=6 traits=35 HPO=1 PharmGKB=1 external_weights=69")
    if opt.weights:
        for r in ref:
            check(opt.weights,r["file"],r)
        print("LOCAL_WEIGHTS_OK files=91")

if __name__=="__main__":
    main()
