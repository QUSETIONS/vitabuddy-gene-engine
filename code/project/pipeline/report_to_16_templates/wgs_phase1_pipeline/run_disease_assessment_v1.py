"""Private JSON batch runner for the unified PGS/context research assessment."""
from __future__ import annotations

import argparse
import json
from collections import Counter
from collections.abc import Mapping
from pathlib import Path

from disease_algorithm_kernel_v1 import DiseaseAlgorithmError
from disease_assessment_v1 import evaluate_disease_assessment
from pgs_reference_distribution_v1 import ReferenceDistributionError, SCOPE
from run_research_scores_v1 import _atomic_write

SCHEMA = "disease-assessment-batch-v1"


def run_assessments(jobs):
    if not isinstance(jobs, list) or not jobs:
        raise ReferenceDistributionError("assessment_jobs_missing")
    rows = []
    for job in jobs:
        if not isinstance(job, Mapping):
            raise ReferenceDistributionError("invalid_assessment_job")
        rows.append(evaluate_disease_assessment(
            job.get("model"), job.get("sample"), job.get("profile"), job.get("policy"),
            job.get("reference"), job.get("knowledge"), knowledge_sha256=job.get("knowledge_sha256")))
    return {"schema_version": SCHEMA, "scope": SCOPE, "job_count": len(rows),
            "status_counts": dict(Counter(row["status"] for row in rows)),
            "research_tier_counts": dict(Counter(row["research_tier"] for row in rows if row["research_tier"])),
            "allow_user_delivery": False, "contains_individual_research_results": True, "results": rows}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.jobs.resolve() == args.output.resolve():
        return 2
    try:
        bundle = json.loads(args.jobs.read_text(encoding="utf-8"))
        if not isinstance(bundle, Mapping) or bundle.get("schema_version") != SCHEMA or bundle.get("scope") != SCOPE:
            raise ReferenceDistributionError("invalid_assessment_bundle")
        _atomic_write(args.output, run_assessments(bundle.get("jobs")))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, DiseaseAlgorithmError, ReferenceDistributionError):
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
