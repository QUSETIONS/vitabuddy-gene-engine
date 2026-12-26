"""Admit and call every preselected alternative; never pick a favorable score."""
import argparse
import contextlib
import io
import json
import os
from pathlib import Path
import shutil
from types import SimpleNamespace

from import_reviewed_pgs_asset_v1 import build
from repair_pgs_alt_alignment_v1 import run as realign
from prepare_generic_research_bam_v2 import prepare
from run_experimental_weight_manifests_v1 import run as grade
from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write
from run_full_disease_weight_batch_v1 import REFERENCE, DBSNP, FREEBAYES, SOURCE_ASSETS, SOURCE_ALIGNMENT


def run(assets, output, threads):
    os.umask(0o077)
    output.mkdir(mode=0o700, parents=True, exist_ok=False)
    def progress(stage, **values):
        record = {"stage": stage, **values}
        _atomic_write(output / "progress.json", record)
        print(json.dumps(record), flush=True)
    source = json.loads((SOURCE_ALIGNMENT / "alignment.provenance.private.json").read_text())
    original = Path(source["source_bam"])
    if original.stat().st_size != source["source_bam_size"] or original.stat().st_mtime_ns != source["source_bam_mtime_ns"]:
        raise ValueError("original_source_BAM_stat_changed")
    reviews = json.loads((assets / "reviews.json").read_text())["models"]
    models, rows = {}, []
    for review in reviews:
        pgs = review["pgs_id"]
        progress("admitting", pgs_id=pgs)
        row = {"pgs_id": pgs, "condition_id": review["condition_id"], "published_endpoint": review["trait_reported"],
               "limited_endpoint": True, "admitted": False, "real_calling_attempted": False,
               "experimental_weight_grade": None}
        directory = output / "admission" / pgs
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                build(SimpleNamespace(reviews=assets / "reviews.json", pgs_id=pgs,
                      asset=assets / "scoring_files" / (pgs + "_hmPOS_GRCh38.txt.gz"), reference=REFERENCE, dbsnp=DBSNP,
                      registry=SOURCE_ASSETS / "config/health_risk_model_registry.json",
                      policy=SOURCE_ASSETS / "admission/PGS000087/catalog.policy.research.json", output_dir=directory,
                      indel_reviews=None))
            row.update(admitted=True, model_file_sha256=file_sha256(directory / "model.json"))
            models[pgs] = directory / "model.json"
        except Exception as error:
            row.update(status="model_not_admitted", public_error=type(error).__name__ + ":" + str(error)[:300])
        rows.append(row)
        _atomic_write(output / "admission.summary.public.json", {"results": rows})
    if models:
        progress("preparing_complete_original_BAM_targets", model_count=len(models))
        realign(SimpleNamespace(bam=original, reference=REFERENCE, model=list(models.values()),
                                output_dir=output / "alignment", threads=threads))
        for row in rows:
            pgs = row["pgs_id"]
            if pgs not in models:
                continue
            model = models[pgs]; directory = output / "inputs" / pgs
            row["real_calling_attempted"] = True
            row["model_locus_count"] = len(json.loads(model.read_text())["loci"])
            progress("calling_full_model", pgs_id=pgs)
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    prepare(SimpleNamespace(model=model, bam=output / "alignment/targeted.altaware.bam",
                            reference=REFERENCE, freebayes=FREEBAYES, output_dir=directory, sample_id="RESEARCH_01",
                            input_key=pgs.lower(), asset_id=pgs.lower(), require_alt_aware=True))
                prepared = json.loads((directory / "preparation.summary.json").read_text())
                row["call_failure_reason_counts"] = prepared["call_failure_reason_counts"]
                result = grade([{"condition_id": row["condition_id"], "manifest_path": str(directory / "input-manifest.json"),
                                 "input_key": pgs.lower(), "asset_id": pgs.lower(),
                                 "expected_model_sha256": file_sha256(model)}], output / "scores" / pgs)
                row.update(result["results"][0])
            except Exception as error:
                _atomic_write(output / (pgs + ".failure.private.json"), {"exception": type(error).__name__, "message": str(error)})
                row.update(status="caller_or_preparation_failed", failure_type=type(error).__name__)
            _atomic_write(output / "results.progress.deidentified.json", {"results": rows})
    summary = {"scope": "complete_alternative_models_not_parent_disease_risk", "real_person_count": 1,
               "selected_model_count": len(rows), "admitted_model_count": len(models),
               "complete_score_count": sum(r.get("experimental_weight_grade") is not None for r in rows),
               "same_original_BAM_source": True, "original_BAM_stat_unchanged":
               original.stat().st_size == source["source_bam_size"] and original.stat().st_mtime_ns == source["source_bam_mtime_ns"],
               "raw_scores_exported": False, "genotypes_exported": False, "background_used": False,
               "production_changed": False, "user_delivery_enabled": False, "results": rows}
    _atomic_write(output / "results.deidentified.json", summary)
    progress("completed", admitted_model_count=len(models), complete_score_count=summary["complete_score_count"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--assets", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--threads", type=int, default=32)
    a = p.parse_args()
    if not 1 <= a.threads <= 32:
        raise ValueError("bounded_thread_count_required")
    run(a.assets, a.output, a.threads)
