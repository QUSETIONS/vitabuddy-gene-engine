"""Compare before/after PGS input QC and qualified-call agreement without export of genotypes."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from run_research_scores_v1 import _atomic_write


def compare_sections(old, new):
    if old.get("sample_id") != new.get("sample_id") or old.get("genome_build") != new.get("genome_build"):
        raise ValueError("before_after_input_identity_mismatch")
    def index(section):
        calls = {c["variant_id"]: c for c in section["calls"]}
        if len(calls) != len(section["calls"]):
            raise ValueError("duplicate_comparison_call")
        return calls
    previous, current = index(old), index(new)
    old_good = {k for k,c in previous.items() if c["qc_pass"]}
    new_good = {k for k,c in current.items() if c["qc_pass"]}
    common = old_good & new_good
    discordant = 0
    for key in common:
        a,b = previous[key], current[key]
        if (a["reference_allele"],a["alternate_allele"]) != (b["reference_allele"],b["alternate_allele"]):
            raise ValueError("before_after_allele_identity_changed")
        discordant += sorted(a["genotype_alleles"]) != sorted(b["genotype_alleles"])
    return {"before_qualified_calls":len(old_good),"after_qualified_calls":len(new_good),
        "newly_qualified_calls":len(new_good-old_good),"no_longer_qualified_calls":len(old_good-new_good),
        "both_qualified_calls":len(common),"both_qualified_genotype_discordant_count":discordant,
        "both_qualified_genotype_agreement":discordant==0}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("before-batch", "after-batch", "output"):
        parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():raise ValueError("comparison_output_exists")
    rows=[]
    for sample in sorted(args.after_batch.glob("RESEARCH_*")):
        if not sample.is_dir():continue
        old_sample=json.loads((args.before_batch/sample.name/"sample.calls.json").read_text())
        new_sample=json.loads((sample/"sample.calls.json").read_text())
        detail=json.loads((sample/"score.detail.json").read_text())
        result_rows={r["condition_id"]:r for r in detail["results"]}
        for directory in sorted(sample.glob("pgs*")):
            key=directory.name
            manifest=json.loads((directory/"input-manifest.json").read_text())
            model=json.loads(Path(manifest["assets"][0]["path"]).read_text())
            condition=model["condition_id"]
            counts=compare_sections(old_sample[key],new_sample[key])
            rows.append({"condition_id":condition,"full_model_loci":len(model["loci"]),**counts,
                         "after_status":result_rows[condition]["status"]})
    summary={"schema_version":"PGS-input-before-after-comparison-v1","rows":rows,
             "case_level_data_included":False,"sample_id_included":False,"genotypes_included":False}
    _atomic_write(args.output,summary)
    print(json.dumps(summary,sort_keys=True))


if __name__=="__main__":main()
