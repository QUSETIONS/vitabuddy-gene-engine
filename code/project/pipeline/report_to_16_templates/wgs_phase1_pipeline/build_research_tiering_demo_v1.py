"""Real published model assets + SYNTHETIC callsets for engineering smoke tests.

Neither reference members nor targets are real people or a population sample.
The arbitrary 20/80 cuts exercise code paths, never establish medical grades.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
from pathlib import Path

from disease_algorithm_kernel_v1 import compute_research_score, validate_model_spec
from disease_research_tiering_v1 import SCHEMA as POLICY_SCHEMA
from pgs_reference_distribution_v1 import SCOPE, build_reference_distribution, model_binding
from run_research_scores_v1 import _atomic_write
from run_research_tiering_v1 import SCHEMA, run_research_tiering


def synthetic_sample(model, ordinal, *, extreme=None):
    calls = []
    for index, locus in enumerate(model["loci"]):
        # Deterministic test coverage, not a population simulator. This enumeration
        # explicitly does not estimate allele frequencies or linkage equilibrium.
        dosage = (ordinal // (3 ** (index % 5))) % 3
        if extreme is not None:
            dosage = (2 if locus["weight"] >= 0 else 0) if extreme == "high" else (0 if locus["weight"] >= 0 else 2)
        other = locus["alternate_allele"] if locus["effect_allele"] == locus["reference_allele"] else locus["reference_allele"]
        calls.append({"variant_id": locus["variant_id"],
            "reference_allele": locus["reference_allele"], "alternate_allele": locus["alternate_allele"],
            "genotype_alleles": [locus["effect_allele"]]*dosage + [other]*(2-dosage),
            "gq": 60, "depth": 30, "filter": "PASS", "qc_pass": True})
    return {"sample_id": f"SYNTHETIC_{ordinal}_{extreme or 'enumerated'}",
            "input_kind": "synthetic_test",
            "callset_sha256": hashlib.sha256(json.dumps(calls, sort_keys=True).encode()).hexdigest(),
            "genome_build": model["genome_build"], "calls": calls}


def demo_jobs(model):
    validate_model_spec(model)
    samples = [synthetic_sample(model, ordinal) for ordinal in range(243)]
    reference = build_reference_distribution(model, samples,
        population_label="synthetic_engineering_reference", input_kind="synthetic_test",
        source={"reference_id": "synthetic_enumeration_243", "reference_version": "1",
                "source_reference": "build_research_tiering_demo_v1.py; no real cohort",
                "population_selection_reference": "synthetic enumeration; not allele-frequency sampling"})
    ordered = sorted(samples, key=lambda sample: compute_research_score(model, sample)["raw_score"])
    policy = {"schema_version": POLICY_SCHEMA, "scope": SCOPE, "allow_user_delivery": False,
        "policy_id": "synthetic-smoke-20-80", "policy_version": "1", "binding": model_binding(model),
        "reference_sha256": reference["asset_sha256"], "population_label": reference["population_label"],
        "basis": "genetic_score_percentile", "endpoint": "genetic_score_rank",
        "low_upper_exclusive": 20, "high_lower_inclusive": 80, "minimum_reference_count": 243,
        "threshold_rationale": "Arbitrary 20/80 engineering cuts; not clinical or product thresholds.",
        "applicability": {"required_anatomy": [], "age_range": None}}
    profile = {"reference_population_label": reference["population_label"],
               "population_assignment_reference": "synthetic fixture only"}
    targets = [synthetic_sample(model, 1000, extreme="low"), ordered[len(ordered)//2],
               synthetic_sample(model, 1001, extreme="high")]
    missing = copy.deepcopy(targets[1])
    missing["calls"].pop()
    targets.append(missing)
    jobs = [{"model": model, "sample": target, "profile": profile, "policy": policy,
             "reference": reference} for target in targets]
    # Check the kernel against an independently expressed dosage formula.
    for target in targets[:3]:
        by_id = {call["variant_id"]: call for call in target["calls"]}
        expected = math.fsum(locus["weight"] * by_id[locus["variant_id"]]["genotype_alleles"].count(locus["effect_allele"])
                             for locus in model["loci"])
        if compute_research_score(model, target)["raw_score"] != expected:
            raise ValueError("independent_sum_mismatch")
    return jobs, reference


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-directory", required=True, type=Path,
                        help="Existing reviewed public-model delivery directory")
    parser.add_argument("--output-directory", required=True, type=Path)
    args = parser.parse_args(argv)
    models, jobs, references = [], [], {}
    for pgs_id in ("PGS005160", "PGS005163", "PGS004863"):
        path = args.model_directory / pgs_id / "model.json"
        raw = path.read_bytes()
        summary = json.loads((path.parent/"asset.summary.json").read_text())
        digest = hashlib.sha256(raw).hexdigest()
        if digest != summary["model_sha256"]:
            raise ValueError("public_model_file_hash_mismatch")
        model = json.loads(raw)
        if len(model["loci"]) != summary["full_model_loci"] or model["source_provenance"]["source_pgs_id"] != pgs_id:
            raise ValueError("public_model_identity_or_count_mismatch")
        model_jobs, reference = demo_jobs(model)
        jobs.extend(model_jobs)
        references[pgs_id] = reference
        models.append({"pgs_id": pgs_id, "condition_id": model["condition_id"],
                       "model_file_sha256": digest, "locus_count": len(model["loci"]),
                       "independent_sum_checked_for_synthetic_targets": True})
    result = run_research_tiering(jobs)
    args.output_directory.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(args.output_directory/"synthetic_jobs.json", {"schema_version": SCHEMA, "scope": SCOPE, "jobs": jobs})
    _atomic_write(args.output_directory/"synthetic_results.json", result)
    _atomic_write(args.output_directory/"engineering_acceptance.json", {
        "scope": SCOPE, "real_public_model_assets": models,
        "target_callsets_synthetic": True, "reference_cohorts_synthetic": True,
        "real_patient_scores_or_risk_grades_generated": False,
        "medical_thresholds_validated": False, "production_changed": False,
        "status_counts": result["status_counts"], "research_tier_counts": result["research_tier_counts"],
    })
    for pgs_id, reference in references.items():
        _atomic_write(args.output_directory/f"{pgs_id}.synthetic_reference.json", reference)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
