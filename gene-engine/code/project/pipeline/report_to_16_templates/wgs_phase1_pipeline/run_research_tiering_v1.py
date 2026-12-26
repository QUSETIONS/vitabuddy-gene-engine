"""Separate batch/CLI entry for reference comparison and experimental ranks.

Production run_research_scores_v1 and frontend report contracts are unchanged.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from disease_algorithm_kernel_v1 import DiseaseAlgorithmError
from disease_research_tiering_v1 import evaluate_research_disease
from pgs_reference_distribution_v1 import ReferenceDistributionError, SCOPE
from run_research_scores_v1 import _atomic_write

SCHEMA = "research-tier-batch-v1"


def run_research_tiering(jobs: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    if not isinstance(jobs, list) or not jobs:
        raise ReferenceDistributionError("research_jobs_missing")
    results = []
    for job in jobs:
        if not isinstance(job, Mapping):
            raise ReferenceDistributionError("invalid_research_job")
        results.append(evaluate_research_disease(
            job.get("model"), job.get("sample"), job.get("profile"),
            job.get("policy"), job.get("reference"),
        ))
    return {
        "schema_version": SCHEMA, "scope": SCOPE, "job_count": len(results),
        "status_counts": dict(Counter(row["status"] for row in results)),
        "research_tier_counts": dict(Counter(row["research_tier"] for row in results if row["research_tier"])),
        "personal_tiering_enabled": False, "clinical_performance_evaluated": False,
        "contains_sample_identifiers": False, "results": results,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", required=True, type=Path, help="Research-only JSON job bundle")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    if args.jobs.resolve() == args.output.resolve():
        return 2
    try:
        bundle = json.loads(args.jobs.read_text(encoding="utf-8"))
        if not isinstance(bundle, Mapping) or bundle.get("schema_version") != SCHEMA or bundle.get("scope") != SCOPE:
            raise ReferenceDistributionError("research_bundle_schema_or_scope_mismatch")
        result = run_research_tiering(bundle.get("jobs"))
        _atomic_write(args.output, result)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ReferenceDistributionError, DiseaseAlgorithmError):
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
