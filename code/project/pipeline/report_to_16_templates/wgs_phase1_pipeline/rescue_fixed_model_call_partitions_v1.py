"""Call every fixed-model locus in chromosome partitions, never score subsets."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import contextlib
import copy
import io
import json
import os
from pathlib import Path
import subprocess
from types import SimpleNamespace

from prepare_generic_research_bam_v2 import prepare
from prepare_research_bam_input_v1 import file_sha256
from run_experimental_weight_manifests_v1 import run as grade_manifests
from run_research_scores_v1 import _atomic_write


def merge_vcf_partitions(partitions):
    header, records, prior_coordinates = None, [], set()
    for lines in partitions:
        source_header = [line for line in lines if line.startswith("#")]
        if header is None: header = source_header
        elif [l for l in source_header if l.startswith("#CHROM")] != [l for l in header if l.startswith("#CHROM")]:
            raise ValueError("partition_VCF_sample_header_mismatch")
        current_coordinates = set()
        for line in lines:
            if line.startswith("#"): continue
            fields = line.split("\t"); key = (fields[0], int(fields[1]))
            if key in prior_coordinates: raise ValueError("overlapping_coordinate_across_partitions")
            # Native within-partition duplicate records stay unchanged. The
            # caller adapter already excludes ambiguous target calls; never
            # silently select one record or remove source evidence.
            current_coordinates.add(key); records.append(line)
        prior_coordinates.update(current_coordinates)
    return header or [], records


def partition_models(spec):
    groups = {}
    for locus in spec["loci"]:
        groups.setdefault(locus["variant_id"].split(":")[0], []).append(locus)
    parts = []
    for chrom, loci in sorted(groups.items(), key=lambda pair: int(pair[0])):
        part = copy.deepcopy(spec)
        part["loci"] = loci
        part["model_id"] += "-calling-partition-chr" + chrom
        part["use_status"] = "calling_partition_only_never_scored"
        part["evidence"]["research_use_authorized"] = False
        part["calling_partition"] = {"parent_model_id": spec["model_id"], "purpose": "locus_calls_only_no_subset_score", "chromosome": chrom}
        parts.append((chrom, part))
    if sorted(l["variant_id"] for _, p in parts for l in p["loci"]) != sorted(l["variant_id"] for l in spec["loci"]):
        raise ValueError("partitions_must_cover_full_model_exactly")
    return parts


def call_partition(args):
    chrom = args["chromosome"]
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            prepare(SimpleNamespace(model=Path(args["model"]), bam=Path(args["bam"]), reference=Path(args["reference"]),
                freebayes=Path(args["freebayes"]), output_dir=Path(args["output"]),
                sample_id="RESEARCH_01", input_key="calls_only", asset_id="calls_only", require_alt_aware=True))
        return {"chromosome": chrom, "completed": True}
    except (ValueError, OSError, subprocess.SubprocessError) as error:
        return {"chromosome": chrom, "completed": False, "error_type": type(error).__name__}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("model", "bam", "reference", "freebayes", "output-dir"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--expected-model-sha256", required=True)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--resume-partitions", action="store_true")
    args = p.parse_args(); os.umask(0o077)
    for field in ("model", "bam", "reference", "freebayes", "output_dir"):
        setattr(args, field, getattr(args, field).resolve())
    if not 1 <= args.workers <= 4: raise ValueError("bounded_worker_count_required")
    if file_sha256(args.model) != args.expected_model_sha256: raise ValueError("full_model_hash_mismatch")
    spec = json.loads(args.model.read_text())
    if file_sha256(args.reference) != spec["source_provenance"]["reference_sha256"]:
        raise ValueError("full_parent_model_reference_hash_mismatch")
    root = args.output_dir
    if args.resume_partitions:
        if not root.is_dir() or any((root / name).exists() for name in ("all_partition_calls.private.vcf", "sample.calls.json", "input-manifest.json", "scores", "rescue.summary.deidentified.json")):
            raise ValueError("resume_only_completed_calls_before_merge_or_score")
    else:
        root.mkdir(mode=0o700, parents=True, exist_ok=False)
    jobs = []
    for chrom, part in partition_models(spec):
        model_path = root / ("chr" + chrom + ".calls_only_model.json")
        if args.resume_partitions:
            if json.loads(model_path.read_text()) != part: raise ValueError("resumed_calling_partition_model_changed")
            commands = json.loads((root / ("chr" + chrom) / "commands.json").read_text())
            if commands["model_sha256"] != file_sha256(model_path) or commands["freebayes_binary_sha256"] != file_sha256(args.freebayes):
                raise ValueError("resumed_model_or_caller_changed")
            if commands["bam_size"] != args.bam.stat().st_size or commands["bam_mtime_ns"] != args.bam.stat().st_mtime_ns:
                raise ValueError("resumed_BAM_stat_changed")
        else:
            _atomic_write(model_path, part)
        jobs.append({"chromosome": chrom, "model": str(model_path), "bam": str(args.bam),
            "reference": str(args.reference), "freebayes": str(args.freebayes), "output": str(root / ("chr" + chrom))})
    if args.resume_partitions:
        receipts = json.loads((root / "partition.progress.json").read_text())["receipts"]
        if len(receipts) != len(jobs) or {r["chromosome"] for r in receipts} != {j["chromosome"] for j in jobs} or not all(r["completed"] for r in receipts):
            raise ValueError("all_partitions_must_have_completed_for_resume")
    else:
        receipts = []
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            pending = {pool.submit(call_partition, job): job for job in jobs}
            for future in as_completed(pending):
                receipts.append(future.result())
                _atomic_write(root / "partition.progress.json", {"receipts": receipts, "completed": len(receipts), "total": len(jobs)})
                print(json.dumps(receipts[-1]), flush=True)
    if not all(r["completed"] for r in receipts):
        _atomic_write(root / "rescue.summary.deidentified.json", {"condition_id": spec["condition_id"], "status": "caller_failed_in_partition", "receipts": receipts, "experimental_weight_grade": None})
        return
    calls, vcfs = [], []
    for job in jobs:
        directory = Path(job["output"])
        binding = json.loads((directory / "input-manifest.json").read_text())
        if file_sha256(directory / "sample.calls.json") != binding["sample"]["sha256"]:
            raise ValueError("partition_sample_file_changed")
        if file_sha256(directory / "target.calls.vcf") != binding["sources"][0]["callset"]["sha256"]:
            raise ValueError("partition_source_callset_changed")
        payload = json.loads((directory / "sample.calls.json").read_text())
        if payload["calls_only"]["callset_sha256"] != binding["sources"][0]["callset"]["sha256"] or payload["calls_only"]["reference_sha256"] != spec["source_provenance"]["reference_sha256"]:
            raise ValueError("partition_callset_or_reference_provenance_mismatch")
        calls.extend(payload["calls_only"]["calls"])
        vcfs.append((directory / "target.calls.vcf").read_text().splitlines())
    header, records = merge_vcf_partitions(vcfs)
    # All targets remain in the full parent model. Missing/QC-failed calls are
    # retained as such, and the original full-model kernel decides admission.
    merged_vcf = root / "all_partition_calls.private.vcf"
    merged_vcf.write_text("\n".join((header or []) + records) + "\n")
    call_hash, reference_hash = file_sha256(merged_vcf), file_sha256(args.reference)
    sample_path = root / "sample.calls.json"
    _atomic_write(sample_path, {"sample_id": "RESEARCH_01", "input_kind": "deidentified_research", "full_model": {
        "sample_id": "RESEARCH_01", "genome_build": spec["genome_build"], "calls": calls,
        "callset_sha256": call_hash, "reference_sha256": reference_hash,
        "qc_policy_reference": "same_freebayes_QC_full_target_set_chromosome_partitions",
        "allele_coordination_reference": str(args.model)}})
    manifest = root / "input-manifest.json"
    _atomic_write(manifest, {"schema_version": "research-input-manifest-v1", "data_kind": "deidentified_research", "deidentified": True,
        "sample": {"path": str(sample_path), "sha256": file_sha256(sample_path)},
        "assets": [{"asset_id": "full_model", "path": str(args.model), "sha256": args.expected_model_sha256}],
        "sources": [{"input_key": "full_model", "callset": {"path": str(merged_vcf), "sha256": call_hash},
            "reference": {"path": str(args.reference), "sha256": reference_hash}}]})
    summary = grade_manifests([{"manifest_path": str(manifest), "asset_id": "full_model", "input_key": "full_model",
        "expected_model_sha256": args.expected_model_sha256, "condition_id": spec["condition_id"]}], root / "scores")
    _atomic_write(root / "rescue.summary.deidentified.json", {"condition_id": spec["condition_id"], "receipts": receipts,
        "calling_method": "same_caller_and_QC_partitioned_by_chromosome_no_subset_score", "result": summary["results"][0]})


if __name__ == "__main__": main()
