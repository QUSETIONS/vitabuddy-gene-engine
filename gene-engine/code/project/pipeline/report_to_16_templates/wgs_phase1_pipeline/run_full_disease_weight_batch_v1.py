"""Run all admitted full disease models for one controlled source BAM.

Only isolated research artifacts; no adjusted weights, clinical grades or
patient genotypes exported. Each caller failure is recorded without aborting
the remaining disease models. Full inventory includes every unsupported item.
"""
import argparse
import contextlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from types import SimpleNamespace

from import_reviewed_pgs_asset_v1 import build as import_asset
from prepare_research_bam_input_v1 import file_sha256
from prepare_generic_research_bam_v2 import prepare
from repair_pgs_alt_alignment_v1 import run as repair_alignment
from run_experimental_weight_manifests_v1 import run as grade_manifests
from run_research_scores_v1 import _atomic_write

SOURCE_ASSETS = Path("/nfsdata_a40/.vitabuddy_wgs_sync/research_validation/disease_assets_20261005.E8gGdz")
PRIOR_GRADES = Path("/nfsdata_a40/.vitabuddy_wgs_sync/research_validation/weight_grade_real_20261005.NOdnwf")
SOURCE_ALIGNMENT = Path("/nfsdata_a40/.vitabuddy_wgs_sync/research_validation/all_rules_expansion_20261005.uKQAHo/executed_v1/alignment")
REFERENCE = Path("/nfsdata_a40/.vitabuddy_wgs_sync/organized_databases/v1/reference/GRCh38.fa")
DBSNP = Path("/nfsdata_a40/.vitabuddy_wgs_sync/derived_annotation_db/v1/dbsnp.id_geneinfo.vcf.gz")
FREEBAYES = Path("/tmp/vb_score_coordination_20261001.zihJup/freebayes-1.3.10-linux-amd64-static")


def model_input_key(spec):
    declared = spec.get("source_provenance", {}).get("source_pgs_id")
    match = re.fullmatch(r"(PGS[0-9]{6})-coordinated-GRCh38-v[0-9]+", spec.get("model_id", ""))
    if not match or (declared is not None and declared != match.group(1)):
        raise ValueError("source_PGS_identity_missing_or_conflicting")
    return match.group(1).lower()


def verify_reusable_alignment(directory, models, original, reference):
    provenance = json.loads((directory / "alignment.provenance.private.json").read_text())
    if Path(provenance["source_bam"]).resolve() != original.resolve():
        raise ValueError("alignment_belongs_to_other_source_BAM")
    if original.stat().st_size != provenance["source_bam_size"] or original.stat().st_mtime_ns != provenance["source_bam_mtime_ns"]:
        raise ValueError("alignment_source_BAM_stat_changed")
    hashes = [file_sha256(path) for path in models.values()]
    old_hashes = [source["sha256"] for source in provenance["source_models"]]
    if sorted(hashes) != sorted(old_hashes): raise ValueError("reused_alignment_must_cover_exact_same_complete_models")
    if file_sha256(reference) != provenance["reference_sha256"]:
        raise ValueError("reused_alignment_reference_changed")
    if file_sha256(directory / "targeted.altaware.bam") != provenance["output_BAM_sha256"]:
        raise ValueError("reused_alignment_BAM_hash_changed")
    if provenance.get("source_BAM_modified") is not False or provenance.get("shared_reference_modified") is not False:
        raise ValueError("isolated_unmodified_sources_required")
    return {"same_model_hash_multiset_verified": True, "output_BAM_hash_verified": True, "reference_hash_verified": True}


def assemble_inventory(inventory, rows, admissions):
    if len(inventory) != 66 or len({i["trait_id"] for i in inventory}) != 66:
        raise ValueError("all_66_unique_diseases_required")
    if sum(i["template"] == "健康风险" for i in inventory) != 35 or sum(i["template"] == "遗传病" for i in inventory) != 31:
        raise ValueError("expected_35_health_and_31_monogenic_items")
    health = {i["trait_id"] for i in inventory if i["template"] == "健康风险"}
    if set(rows) - health: raise ValueError("unexpected_execution_condition")
    all_rows = []
    for item in inventory:
        condition = item["trait_id"]
        if condition in rows:
            row = rows[condition]
            if any(key in row for key in ("sample_id", "calls", "raw_score", "raw_score_exact_decimal")):
                raise ValueError("private_genotypes_or_raw_score_in_export")
            if row.get("experimental_weight_grade") is not None and row.get("status") != "experimental_weight_band_computed":
                raise ValueError("grade_without_successful_full_score")
            all_rows.append({**item, **row})
        elif item["template"] == "健康风险":
            admission = next((a for a in admissions if a["condition_id"] == condition), None)
            all_rows.append({**item, "status": "model_not_executable", "real_calling_attempted": False,
                "experimental_weight_grade": None, "admission_failure": admission,
                "reason": "full_published_asset_not_yet_admitted_or_fixed_model_missing"})
        else:
            all_rows.append({**item, "status": "monogenic_not_run_in_PGS_batch", "real_calling_attempted": False,
                "experimental_weight_grade": None})
    return all_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--public-assets", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=32)
    parser.add_argument("--resume-verified-alignment", type=Path)
    args = parser.parse_args()
    if not 1 <= args.threads <= 32: raise ValueError("bounded_thread_count_required")
    os.umask(0o077)
    root = args.output_dir.resolve(); root.mkdir(mode=0o700, parents=True, exist_ok=False)
    def stage(name, **data):
        record = {"stage": name, "genotypes_included": False, **data}
        _atomic_write(root / "progress.json", record)
        print(json.dumps(record, ensure_ascii=False), flush=True)
    source = json.loads((SOURCE_ALIGNMENT / "alignment.provenance.private.json").read_text())
    original = Path(source["source_bam"])
    if original.stat().st_size != source["source_bam_size"] or original.stat().st_mtime_ns != source["source_bam_mtime_ns"]:
        raise ValueError("source_BAM_stat_changed_since_controlled_provenance")
    original_first = json.loads(Path("/tmp/vb_input_repair_20261001.sISzIW/RESEARCH_01/alignment.provenance.private.json").read_text())
    if Path(original_first["source_bam"]).resolve() != original.resolve():
        raise ValueError("selected_original_BAM_not_same_person_source")
    prior_jobs = json.loads((PRIOR_GRADES / "jobs.server.json").read_text())["jobs"]
    bindings = json.loads((args.public_assets / "model_bindings.public.json").read_text())
    source_paths = {}
    for job in prior_jobs:
        manifest = json.loads(Path(job["manifest_path"]).read_text())
        binding = next(a for a in manifest["assets"] if a["asset_id"] == job["asset_id"])
        path = Path(binding["path"])
        if not path.is_absolute(): path = Path(job["manifest_path"]).parent / path
        source_paths[job["condition_id"]] = path
    for path in (SOURCE_ASSETS / "admission").glob("*/model.json"):
        source_paths[json.loads(path.read_text())["condition_id"]] = path
    source_paths["neuroblastoma"] = Path("/nfsdata_a40/.vitabuddy_wgs_sync/research_validation/all_rules_expansion_20261005.uKQAHo/executed_v1/models/PGS002261/model.json")
    if set(source_paths) != set(bindings): raise ValueError("all_15_existing_bindings_must_be_resolved")
    for condition, path in source_paths.items():
        if file_sha256(path) != bindings[condition]["model_file_sha256"]:
            raise ValueError("existing_model_binding_mismatch:" + condition)
    admissions, endpoint_notes = [], {}
    reviews_path = args.public_assets / "reviews.json"
    reviews = json.loads(reviews_path.read_text())["models"]
    for review in reviews:
        condition, pgs = review["condition_id"], review["pgs_id"]
        stage("admitting_full_public_model", condition_id=condition)
        directory = root / "admission" / pgs
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                import_asset(SimpleNamespace(reviews=reviews_path, pgs_id=pgs,
                    asset=args.public_assets / "scoring_files" / (pgs + "_hmPOS_GRCh38.txt.gz"),
                    reference=REFERENCE, dbsnp=DBSNP,
                    registry=SOURCE_ASSETS / "config/health_risk_model_registry.json",
                    policy=SOURCE_ASSETS / "admission/PGS000087/catalog.policy.research.json",
                    output_dir=directory, indel_reviews=None))
            source_paths[condition] = directory / "model.json"
            endpoint_notes[condition] = {"published_endpoint": review["trait_reported"], "limited_endpoint": review["limited_endpoint"]}
            admissions.append({"condition_id": condition, "pgs_id": pgs, "admitted": True})
        except (ValueError, OSError, subprocess.SubprocessError) as error:
            admissions.append({"condition_id": condition, "pgs_id": pgs, "admitted": False, "public_error": type(error).__name__ + ":" + str(error)[:300]})
    _atomic_write(root / "admission.summary.public.json", {"receipts": admissions})
    models_dir = root / "models"; models_dir.mkdir(mode=0o700)
    models = {}
    for condition, source_path in source_paths.items():
        target = models_dir / (condition + ".json")
        shutil.copyfile(source_path, target)
        if file_sha256(target) != file_sha256(source_path): raise ValueError("model_copy_hash_mismatch")
        models[condition] = target
    stage("preparing_all_model_target_alignment", existing_models=15, model_count=len(models),
          total_model_loci=sum(len(json.loads(p.read_text())["loci"]) for p in models.values()))
    if args.resume_verified_alignment:
        verified = verify_reusable_alignment(args.resume_verified_alignment, models, original, REFERENCE)
        (root / "alignment").symlink_to(args.resume_verified_alignment.resolve(), target_is_directory=True)
        _atomic_write(root / "alignment.reuse.audit.json", verified)
        stage("verified_alignment_reused", **verified)
    else:
        repair_alignment(SimpleNamespace(bam=original, reference=REFERENCE,
            model=list(models.values()), output_dir=root / "alignment", threads=args.threads))
    rows, jobs = {}, []
    for index, (condition, model_path) in enumerate(models.items(), 1):
        spec = json.loads(model_path.read_text()); key = model_input_key(spec)
        directory = root / "inputs" / key
        stage("calling_complete_model", condition_id=condition, model_index=index, model_count=len(models))
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                prepare(SimpleNamespace(model=model_path, bam=root / "alignment/targeted.altaware.bam",
                    reference=REFERENCE, freebayes=FREEBAYES, output_dir=directory,
                    sample_id="RESEARCH_01", input_key=key, asset_id=key, require_alt_aware=True))
            prep = json.loads((directory / "preparation.summary.json").read_text())
            jobs.append({"condition_id": condition, "manifest_path": str(directory / "input-manifest.json"),
                "input_key": key, "asset_id": key, "expected_model_sha256": file_sha256(model_path)})
            rows[condition] = {"real_calling_attempted": True, "model_locus_count": len(spec["loci"]),
                "qualified_calls": prep["qualified_calls"], "call_failure_reason_counts": prep["call_failure_reason_counts"],
                **endpoint_notes.get(condition, {})}
        except (ValueError, OSError, subprocess.SubprocessError) as error:
            # Exception messages can contain source paths. Keep them private.
            _atomic_write(root / (condition + ".failure.private.json"), {"exception": type(error).__name__, "message": str(error)})
            rows[condition] = {"real_calling_attempted": True, "status": "caller_or_preparation_failed",
                "model_locus_count": len(spec["loci"]), "experimental_weight_grade": None,
                "failure_type": type(error).__name__, **endpoint_notes.get(condition, {})}
        _atomic_write(root / "calling.progress.deidentified.json", {"rows": rows, "completed": index, "total": len(models)})
    stage("scoring_all_completed_manifests", model_count=len(models), prepared_count=len(jobs))
    if jobs:
        scores = grade_manifests(jobs, root / "scores", progress=lambda data: stage("verified_model_score", **data))
        for row in scores["results"]: rows[row["condition_id"]].update(row)
    inventory = json.loads((args.public_assets / "all_disease_inventory.public.json").read_text())["items"]
    all_rows = assemble_inventory(inventory, rows, admissions)
    summary = {"schema_version": "full-disease-research-execution-v1", "scope": "experimental_score_bands_not_for_personal_risk_or_user_delivery",
        "real_person_count": 1, "source": "whole_original_BAM_selected_reads_realigned_for_full_admitted_target_union",
        "health_disease_count": 35, "monogenic_disease_count": 31, "resolved_models": len(models),
        "real_calling_attempted_count": len(rows), "computed_score_band_count": sum(r.get("experimental_weight_grade") is not None for r in rows.values()),
        "results": all_rows, "source_BAM_modified": False, "shared_reference_modified": False,
        "weights_changed": False, "loci_removed": 0, "personal_background_used": False,
        "raw_scores_exported": False, "genotypes_exported": False, "sample_identifiers_exported": False,
        "clinical_validation_completed": False, "user_delivery_enabled": False, "production_changed": False}
    _atomic_write(root / "full_disease_summary.deidentified.json", summary)
    stage("completed", model_count=len(models), computed_score_band_count=summary["computed_score_band_count"], full_inventory_count=66)


if __name__ == "__main__": main()
