"""Audit missing PGS calls by independently checking BAM anchor coverage.

This diagnostic never fills genotypes or relaxes the scoring QC. samtools depth
default alignment exclusions stay in force at both quality thresholds.
"""
from __future__ import annotations

import argparse
import json
import subprocess
from collections import Counter
from pathlib import Path

from run_research_scores_v1 import _atomic_write


def coverage_category(unfiltered, filtered):
    if unfiltered < 0 or filtered < 0 or filtered > unfiltered:
        raise ValueError("invalid_coverage_counts")
    if unfiltered == 0:
        return "no_usable_alignment_coverage_at_BQ0_MAPQ0"
    if filtered == 0:
        return "coverage_lost_at_MAPQ20_BQ20"
    return "caller_missing_with_positive_filtered_depth"


def audit_missing(spec, section, depth):
    targets = {tuple(l["variant_id"].split(":")[:2]) for l in spec["loci"]}
    observed = {tuple(c["variant_id"].split(":")[:2]) for c in section["calls"]}
    if len(targets) != len(spec["loci"]) or len(observed) != len(section["calls"]) or not observed.issubset(targets):
        raise ValueError("duplicate_or_extra_target_calls")
    counts = Counter()
    for chrom, pos in sorted(targets-observed):
        counts[coverage_category(depth(chrom, int(pos), 0), depth(chrom, int(pos), 20))] += 1
    return {"condition_id": spec["condition_id"], "full_model_loci": len(targets),
            "uncalled_loci": len(targets-observed), "coverage_categories": dict(counts)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-dir", type=Path, required=True)
    parser.add_argument("--model-dir", action="append", type=Path, required=True)
    parser.add_argument("--bam", action="append", required=True, help="same RESEARCH_alias=BAM mapping as batch runner")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError("audit_output_already_exists")
    rows = []
    aliases = set()
    for value in args.bam:
        alias, separator, bam = value.partition("=")
        if not separator or alias in aliases or not alias.startswith("RESEARCH_") or Path(alias).name != alias:
            raise ValueError("invalid_or_duplicate_research_alias")
        aliases.add(alias)
        for model_dir in args.model_dir:
            spec = json.loads((model_dir/"model.json").read_text())
            key = spec["source_provenance"]["source_pgs_id"].lower()
            sample = json.loads((args.batch_dir/alias/key/"sample.calls.json").read_text())
            if sample["sample_id"] != alias or sample[key]["sample_id"] != alias:
                raise ValueError("sample_alias_mismatch")
            def depth(chrom, pos, quality):
                data = subprocess.check_output(["samtools", "depth", "-aa", "-r", f"chr{chrom}:{pos}-{pos}",
                    "-q", str(quality), "-Q", str(quality), bam], text=True)
                return max([int(l.split("\t")[2]) for l in data.splitlines()], default=0)
            rows.append(audit_missing(spec, sample[key], depth))
    summary = {"schema_version": "unusable-locus-independent-coverage-audit-v1", "sample_count": len(aliases),
        "case_level_data_included": False, "sample_id_included": False, "rows": rows,
        "scope": "anchor_depth_diagnostic_only_no_inferred_genotypes_or_score_changes",
        "alignment_exclusions": "samtools depth defaults at both BQ0/MAPQ0 and BQ20/MAPQ20"}
    _atomic_write(args.output, summary)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
