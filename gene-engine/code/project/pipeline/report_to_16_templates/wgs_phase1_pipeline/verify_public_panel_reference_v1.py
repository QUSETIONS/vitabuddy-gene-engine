"""Independent Decimal sum cross-check of public reference arithmetic.

Only aggregates and public distribution probes are exported; probes are members
of the construction cohort, not held-out patients or clinical validation cases.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import subprocess

from audit_pgs_public_panel_v1 import population_map
from pgs_reference_distribution_v1 import compare_raw_score, ranking_grid_score, validate_reference_distribution
from prepare_research_bam_input_v1 import file_sha256
from pgs_exact_arithmetic_v1 import EXACT_METHOD, parse_exact_score
from run_research_scores_v1 import _atomic_write


def run(args):
    model = json.loads(args.model.read_text())
    reference = json.loads(args.distribution.read_text())
    reference = validate_reference_distribution(model, reference,
        expected_sha256=args.expected_reference_sha256, population_label=reference["population_label"])
    fetch = json.loads(args.fetch_manifest.read_text())
    for file, expected in ((args.model, reference["public_panel_qc"]["model_file_sha256"]),
                           (args.fetch_manifest, reference["public_panel_qc"]["fetch_manifest_sha256"]),
                           (args.population_metadata, reference["public_panel_qc"]["population_metadata_sha256"])):
        if file_sha256(file) != expected:
            raise ValueError("independent_input_provenance_mismatch")
    metadata = population_map(args.population_metadata.read_text())
    targets = {locus["variant_id"]: locus for locus in model["loci"]}
    totals = {}
    excluded = set()
    seen = set()
    for subset in fetch["subsets"]:
        path = subset["subset_path"]
        if file_sha256(Path(path)) != subset["subset_sha256"]:
            raise ValueError("independent_subset_hash_mismatch")
        header = subprocess.check_output(["bcftools", "view", "-h", path], text=True)
        names = next(line for line in header.splitlines() if line.startswith("#CHROM\t")).split("\t")[9:]
        selected = [(i, name) for i, name in enumerate(names) if name in metadata and metadata[name][1] == "EAS"]
        for _, name in selected:
            totals.setdefault(name, Decimal(0))
        output = subprocess.check_output(["bcftools", "view", "-H", path], text=True)
        for line in output.splitlines():
            fields = line.split("\t")
            key = ":".join([fields[0].removeprefix("chr"), fields[1], fields[3], fields[4]])
            if key not in targets:
                continue
            if key in seen:
                raise ValueError("independent_duplicate_target")
            seen.add(key)
            index = fields[8].split(":").index("GT")
            for i, name in selected:
                values = fields[9+i].split(":")
                gt = values[index] if index < len(values) else "."
                if gt not in {"0|0", "0|1", "1|0", "1|1"}:
                    excluded.add(name)
                    continue
                allele_pair = [fields[3] if allele == "0" else fields[4] for allele in gt.split("|")]
                copies = sum(allele == targets[key]["effect_allele"] for allele in allele_pair)
                with localcontext() as context:
                    context.prec = 400
                    totals[name] += Decimal(str(targets[key]["weight"])) * copies
    if seen != set(targets):
        raise ValueError("independent_locus_set_incomplete")
    exact_scores = sorted(score for name, score in totals.items() if name not in excluded)
    scores = [float(score) for score in exact_scores]
    expected = reference["scores_sorted"]
    if len(scores) != len(expected):
        raise ValueError("independent_cohort_count_mismatch")
    max_error = max(abs(first-second) for first, second in zip(scores, expected))
    if max_error > 1e-12:
        raise ValueError("independent_arithmetic_mismatch")
    if reference.get("ranking_score_method") == EXACT_METHOD:
        ranking_scores = [parse_exact_score(value) for value in reference["scores_exact_decimal_sorted"]]
        if ranking_scores != exact_scores:
            raise ValueError("independent_exact_decimal_ranking_mismatch")
    else:
        ranking_scores = [ranking_grid_score(model, value)[0] for value in expected]
        if ranking_scores != scores:
            raise ValueError("independent_decimal_ranking_mismatch")
    mean = sum(scores) / len(scores)
    sd = math.sqrt(sum((score - mean)**2 for score in scores) / len(scores))
    if abs(mean-reference["mean"]) > 1e-12 or abs(sd-reference["population_sd"]) > 1e-12:
        raise ValueError("independent_moments_mismatch")
    # Compare the actual cache values; the shared rank comparison separately
    # canonicalizes roundoff on the fixed coefficients' decimal lattice.
    probes = {name: compare_raw_score(model,
        float(exact_scores[index]) if reference.get("ranking_score_method") == EXACT_METHOD else expected[index], reference,
        expected_sha256=args.expected_reference_sha256, population_label=reference["population_label"],
        raw_score_exact_decimal=reference["scores_exact_decimal_sorted"][index] if reference.get("ranking_score_method") == EXACT_METHOD else None)
        for name, index in (("cohort_minimum", 0), ("cohort_middle_observation", len(expected)//2), ("cohort_maximum", -1))}
    result = {"status": "independent_public_reference_arithmetic_passed", "reference_sha256": args.expected_reference_sha256,
              "loci_checked": len(seen), "members_checked": len(scores), "excluded_members": len(excluded),
              "decimal_max_absolute_error": max_error, "moments_checked": True,
              "distinct_scores_decimal": len(set(exact_scores)), "distribution_probes": probes,
              "distinct_scores_binary_float": len(set(expected)),
              "all_ranking_scores_equal_decimal_sum": True,
              "probe_scope": "construction_cohort_not_holdout_or_patients",
              "clinical_performance_evaluated": False, "sample_names_or_genotypes_exported": False}
    _atomic_write(args.output, result)
    print(json.dumps({key: value for key, value in result.items() if key != "distribution_probes"}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("model", "distribution", "fetch-manifest", "population-metadata", "output"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--expected-reference-sha256", required=True)
    run(parser.parse_args())
