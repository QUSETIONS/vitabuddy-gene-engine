"""Grade existing same-person controlled manifests in the data-owning server.

Private output retains raw scores, not genotypes. The transferable summary has
deidentified case-level experimental bands, not clinical risk or diagnoses.
"""
from __future__ import annotations

import argparse
from collections import Counter
from decimal import Decimal, localcontext
import hashlib
import json
import os
from pathlib import Path

from experimental_weight_grade_v1 import grade_weights_only, SCHEMA, SCOPE
from research_input_manifest_v1 import load_research_input_manifest
from run_research_scores_v1 import _atomic_write


def run(jobs, output_dir, progress=None):
    if not isinstance(jobs, list) or not jobs:
        raise ValueError("nonempty_jobs_required")
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise ValueError("output_must_be_new")
    rows, details, identity, seen = [], [], None, set()
    for job in jobs:
        path = Path(job["manifest_path"])
        sample, assets, verified_paths = load_research_input_manifest(path)
        if sample.get("input_kind") != "deidentified_research" or not sample.get("sample_id"):
            raise ValueError("real_deidentified_research_input_required")
        if identity is None:
            identity = sample["sample_id"]
        if identity != sample["sample_id"]:
            raise ValueError("all_jobs_must_belong_to_same_person")
        key = job["input_key"]
        section = sample[key]
        if section.get("sample_id") != identity or section.get("input_kind") not in (None, "deidentified_research"):
            raise ValueError("section_identity_or_kind_mismatch")
        # Existing controlled manifests declare input kind at the top level.
        # Inherit that verified provenance without changing stored calls.
        section = {**section, "input_kind": sample["input_kind"]}
        raw = assets[job["asset_id"]]
        digest = hashlib.sha256(raw).hexdigest()
        if digest != job["expected_model_sha256"]:
            raise ValueError("model_must_match_independently_pinned_binding")
        model = json.loads(raw)
        if model["condition_id"] != job["condition_id"] or model["condition_id"] in seen:
            raise ValueError("wrong_or_duplicate_condition")
        seen.add(model["condition_id"])
        result = grade_weights_only(model, section)
        checked = None
        if result["raw_score_exact_decimal"] is not None:
            calls = {call["variant_id"]: call for call in section["calls"]}
            with localcontext() as ctx:
                ctx.prec = 400
                expected = sum((Decimal(str(locus["weight"])) * calls[locus["variant_id"]]["genotype_alleles"].count(locus["effect_allele"]) for locus in model["loci"]), Decimal(0))
            checked = expected == Decimal(result["raw_score_exact_decimal"])
            if not checked:
                raise ValueError("independent_exact_recalculation_failed")
        details.append({"result": result, "source_manifest_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "model_file_sha256": digest, "verified_source_files": len(verified_paths),
            "independent_exact_sum_checked": checked})
        rows.append({"condition_id": model["condition_id"], "model_id": model["model_id"],
            "model_locus_count": len(model["loci"]), "input_call_count": len(section["calls"]),
            "qc_pass_call_count": sum(call.get("qc_pass") is True for call in section["calls"]),
            "status": result["status"], "experimental_weight_grade": result["experimental_weight_grade"],
            "experimental_grade_label": result["experimental_grade_label"],
            "algebraic_interval_index": result["algebraic_interval_index"],
            "not_rated_reasons": result.get("not_rated_reasons", []),
            "independent_exact_sum_checked": checked,
            "clinical_risk_fields_null": all(result[field] is None for field in ("tier", "risk_level", "absolute_risk", "current_diagnosis"))})
        if progress:
            progress({"condition_id": model["condition_id"], "source_hashes_verified": True,
                "status": result["status"], "completed_count": len(rows)})
    summary = {"schema_version": SCHEMA, "scope": SCOPE, "real_person_count": 1,
        "input_kind": "deidentified_research", "background_information_used": False,
        "case_level_derived_bands_included": True, "sample_identifiers_exported": False,
        "genotypes_exported": False, "raw_scores_exported": False, "results": rows,
        "model_count": len(rows), "experimental_grade_counts": dict(Counter(r["experimental_weight_grade"] for r in rows if r["experimental_weight_grade"])),
        "not_computed_count": sum(r["experimental_weight_grade"] is None for r in rows),
        "source_file_hash_verification_completed": True, "same_person_identity_verified": True,
        "clinical_validation_completed": False, "production_changed": False, "user_delivery_enabled": False}
    os.umask(0o077)
    output_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(output_dir / "results.private.json", {"schema_version": SCHEMA, "scope": SCOPE, "details": details})
    _atomic_write(output_dir / "summary.deidentified.json", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    bundle = json.loads(args.jobs.read_text())
    if bundle.get("scope") != SCOPE or bundle.get("schema_version") != SCHEMA:
        raise ValueError("experimental_input_contract_mismatch")
    run(bundle["jobs"], args.output_dir, progress=lambda row: print(json.dumps(row), flush=True))
    print(json.dumps({"completed": True, "summary_path": str(args.output_dir / "summary.deidentified.json")}), flush=True)


if __name__ == "__main__":
    main()
