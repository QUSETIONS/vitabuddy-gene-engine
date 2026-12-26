"""Deterministic technical assay; all members and genotypes are synthetic."""
import argparse
from copy import deepcopy
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "vendor"))
from pgs_reference_distribution_v1 import build_reference_distribution

TEMPLATE = json.loads((ROOT / "synthetic_jobs.json").read_text())[0]
POP = "synthetic"


def job(a, b):
    value = deepcopy(TEMPLATE)
    value["sample"]["calls"][0]["genotype_alleles"] = ["G"] * a + ["A"] * (2 - a)
    value["sample"]["calls"][1]["genotype_alleles"] = ["C"] * b + ["T"] * (2 - b)
    return value


def reference(mult=1):
    source = dict(reference_id="synthetic_cdf", reference_version="1",
                  source_reference="assay.py", population_selection_reference="fixed synthetic counts")
    counts = {(0,2):30, (0,1):100, (1,2):320, (1,1):100,
              (2,2):230, (2,1):180, (2,0):40}
    members = []
    for (a, b), count in counts.items():
        for _ in range(count * mult):
            v = job(a,b)["sample"]
            identity = f"REFERENCE_{len(members)}"
            v.update(sample_id=identity, callset_sha256=sha256(identity.encode()).hexdigest(),
                     input_kind="synthetic_test")
            members.append(v)
    return build_reference_distribution(TEMPLATE["model"], members, population_label=POP,
                                        source=source, input_kind="synthetic_test")


def drop(v, locus):
    value = deepcopy(v)
    value.update(missing_policy="observed_subset", subset_declared_before_scoring=True)
    value["sample"]["calls"].pop(locus)
    return value


def pairs():
    return [v for a,b in product(range(3), repeat=2) for locus in (0,1)
            for v in (job(a,b), drop(job(a,b),locus))]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=("prepare", "baseline", "modified"))
    args = parser.parse_args()
    work = ROOT / "work"
    if args.phase == "prepare":
        ref = reference()
        jobs = pairs()
        payload = {"jobs": jobs, "reference": ref, "reference_sha256": ref["asset_sha256"],
                   "population": POP}
        (work / "mask_jobs.json").write_text(json.dumps(jobs))
        (work / "shadow_input.json").write_text(json.dumps(payload))
        print(f"PREPARED cases={len(jobs)} reference={ref['sample_count']} synthetic=true")
        return
    legacy = json.loads((work / "baseline_mask.json").read_text())
    adjacent = list(zip(legacy[::2], legacy[1::2]))
    flips = sum(full["display_band"] != masked["display_band"] for full,masked in adjacent)
    assert len(adjacent) == 18 and flips > 0
    if args.phase == "baseline":
        print(f"BASELINE pairs={len(adjacent)} masked_issued={sum(x['display_band'] is not None for _,x in adjacent)} band_flips={flips}")
        return
    new = json.loads((work / "shadow_result.json").read_text())
    assert len(new) == len(legacy)
    assert all(row["reason"] == "full_model_calls_or_score_unavailable" and row["research_band"] is None for row in new[1::2])
    assert all(row["absolute_risk"] is None and row["clinical_risk_grade"] is None for row in new)
    assert all(row["raw_score_exact"] == old["raw_score_exact"] for row,old in zip(new[::2],legacy[::2]))
    print(f"MODIFIED masked_held={len(new[1::2])} complete_raw_equal={len(new[::2])} complete_bands={sum(row['research_band'] is not None for row in new[::2])}")


if __name__ == "__main__":
    main()
