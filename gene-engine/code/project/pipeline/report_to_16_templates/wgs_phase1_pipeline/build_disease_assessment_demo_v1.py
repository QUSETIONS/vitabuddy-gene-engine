"""Published fixed weights, synthetic people/context/reference: engineering only."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path

from build_research_tiering_demo_v1 import synthetic_sample
from disease_assessment_v1 import SCHEMA as KNOWLEDGE_SCHEMA
from disease_research_tiering_v1 import SCHEMA as POLICY_SCHEMA
from pgs_reference_distribution_v1 import SCOPE, build_reference_distribution, canonical_digest, model_binding
from run_disease_assessment_v1 import SCHEMA, run_assessments
from run_research_scores_v1 import _atomic_write


def synthetic_knowledge(model, population):
    """No value here is epidemiological evidence for the named real disease."""
    return {"schema_version": KNOWLEDGE_SCHEMA, "scope": SCOPE, "allow_user_delivery": False,
        "binding": model_binding(model), "knowledge_id": "synthetic-context-fixture", "version": "1",
        "input_kind": "synthetic_test", "endpoint": "current_disease_signal_hint",
        "case_definition_id": "synthetic-case-not-real-epidemiology", "population_label": population,
        "region": "synthetic-region", "threshold_rationale": "Product hypotheses for engineering tests only; no medical validation.",
        "baseline": {"measure": "point_prevalence", "case_definition_id": "synthetic-case-not-real-epidemiology",
            "source_id": "synthetic-no-population-survey", "reference_population_id": "synthetic-fixture",
            "reference_prevalence": .01, "stratified_factors": ["age", "sex"],
            "strata": [{"stratum_id": f"synthetic-{sex}-{label}", "sex": sex, "age_range": ages, "prevalence": rate}
                for sex in ("female", "male")
                for label, ages, rate in (("younger", [18, 60], .006), ("older", [60, 86], .016))]},
        "lifestyle_factors": [{"factor_id": name, "correlation_group": group, "ratio": ratio,
            "measure": "adjusted_current_prevalence_ratio", "case_definition_id": "synthetic-case-not-real-epidemiology",
            "source_id": "synthetic-not-medical-evidence"}
            for name, group, ratio in (("smoking", "tobacco", 2.1), ("heavy_smoking", "tobacco", 1.5), ("inactivity", "activity", 1.5))]}


def build_jobs(model):
    samples = [synthetic_sample(model, i) for i in range(243)]
    low, high = synthetic_sample(model, 1000, extreme="low"), synthetic_sample(model, 1001, extreme="high")
    # Include the two extreme engineering callsets explicitly, without extrapolation.
    reference = build_reference_distribution(model, samples + [low, high],
        population_label="synthetic_engineering_reference", input_kind="synthetic_test",
        source={"reference_id": "synthetic-245", "reference_version": "1",
                "source_reference": "Deterministic test enumeration; not a real cohort.",
                "population_selection_reference": "Synthetic test members only; no allele frequency model."})
    knowledge = synthetic_knowledge(model, reference["population_label"])
    policy = {"schema_version": POLICY_SCHEMA, "scope": SCOPE, "allow_user_delivery": False,
        "policy_id": "synthetic-context-admission", "policy_version": "1", "binding": model_binding(model),
        "reference_sha256": reference["asset_sha256"], "population_label": reference["population_label"],
        "basis": "genetic_score_percentile", "endpoint": "genetic_score_rank",
        "low_upper_exclusive": 50, "high_lower_inclusive": 95, "minimum_reference_count": 245,
        "threshold_rationale": "Rank-admission contract; unified context rule is fixed by algorithm version, not these legacy rank-only cuts.",
        "applicability": {"required_anatomy": ["synthetic_target_organ"], "age_range": [18, 85]}}
    ordered = sorted(samples, key=lambda s: sum(
        locus["weight"] * call["genotype_alleles"].count(locus["effect_allele"])
        for locus, call in zip(model["loci"], s["calls"])))
    middle = ordered[len(ordered) // 2]
    profile = {"age": 40, "sex": "female", "region": "synthetic-region",
        "anatomy": {"synthetic_target_organ": True}, "reference_population_label": reference["population_label"],
        "population_assignment_reference": "synthetic-fixture-only",
        "lifestyle": {"smoking": False, "heavy_smoking": False, "inactivity": False}}
    jobs, labels = [], []
    for label, sample, age in (("low-path", low, 40), ("medium-path", middle, 70), ("high-path", high, 70),
                               ("missing-lifestyle", low, 40), ("organ-absent", middle, 40), ("missing-call", middle, 40)):
        job = {"model": model, "sample": copy.deepcopy(sample), "profile": copy.deepcopy(profile),
               "policy": policy, "reference": reference, "knowledge": knowledge,
               "knowledge_sha256": canonical_digest(knowledge)}
        job["profile"]["age"] = age
        if label == "missing-lifestyle":
            job["profile"]["lifestyle"] = {}
        elif label == "organ-absent":
            job["profile"]["anatomy"]["synthetic_target_organ"] = False
        elif label == "missing-call":
            job["sample"]["calls"].pop()
        jobs.append(job)
        labels.append(label)
    return jobs, labels


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--output-directory", type=Path, required=True)
    args = parser.parse_args(argv)
    paths = [
        "deliverables/其他疾病研究算分_20261001/公开模型/PGS005160/model.json",
        "deliverables/肺癌坐标映射修复_20261004/公开模型_v2/model.json",
        "deliverables/其他疾病研究算分_20261001/公开模型/PGS004863/model.json",
    ]
    jobs, evidence, labels = [], [], []
    for relative in paths:
        path = args.workspace / relative
        raw = path.read_bytes()
        model = json.loads(raw)
        summary = json.loads((path.parent / "asset.summary.json").read_text())
        sha = hashlib.sha256(raw).hexdigest()
        if sha != summary["model_sha256"] or len(model["loci"]) != summary["full_model_loci"]:
            raise ValueError("fixed_public_model_hash_or_count_mismatch")
        batch, names = build_jobs(model)
        jobs.extend(batch)
        labels.extend(names)
        evidence.append({"condition_id": model["condition_id"], "model_id": model["model_id"],
                         "model_file_sha256": sha, "locus_count": len(model["loci"])})
    result = run_assessments(jobs)
    result["test_case_labels"] = labels
    result["acceptance"] = {"public_model_assets": evidence, "patient_inputs_read": False,
        "reference_and_context_synthetic": True, "medical_grade_validation": False, "production_changed": False}
    args.output_directory.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(args.output_directory / "synthetic_jobs.json", {"schema_version": SCHEMA, "scope": SCOPE, "jobs": jobs})
    _atomic_write(args.output_directory / "synthetic_results.json", result)
    _atomic_write(args.output_directory / "engineering_acceptance.json", {
        **result["acceptance"], "scope": SCOPE, "status_counts": result["status_counts"],
        "research_tier_counts": result["research_tier_counts"], "case_count": len(jobs)})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
