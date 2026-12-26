"""Prepare generic fixed-model calls using a caller that emits reference GQ.

No missing-GQ imputation, partial score, clinical tier or model fitting.
Model assets and public coordinate derivatives must be bound independently.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
from collections import Counter
from pathlib import Path

from disease_algorithm_kernel_v1 import validate_model_spec
from prepare_research_bam_input_v1 import evaluate_record, file_sha256
from run_research_scores_v1 import _atomic_write

QC_REFERENCE = "freebayes-reference-GQ-research-v1:MAPQ20-BQ20-GQ20-DP10-exact-biallelic"


def trim_variant_pair(position, reference, alternate):
    """Remove shared padding without changing allele order or genotype indices."""
    while min(len(reference), len(alternate)) > 1 and reference[-1] == alternate[-1]:
        reference, alternate = reference[:-1], alternate[:-1]
    while min(len(reference), len(alternate)) > 1 and reference[0] == alternate[0]:
        reference, alternate, position = reference[1:], alternate[1:], position+1
    return position, reference, alternate


def coordinate_caller_record(fields, target, fetch):
    if len(fields) != 10 or "," in fields[4]:
        raise ValueError("not_single_sample_biallelic_record")
    chrom, position = fields[0].removeprefix("chr"), int(fields[1])
    reference, alternate = fields[3].upper(), fields[4].upper()
    if fetch(chrom, position, len(reference)) != reference:
        raise ValueError("caller_reference_sequence_mismatch")
    model_chrom, model_pos, _, _ = target["variant_id"].split(":")
    normalized = trim_variant_pair(position, reference, alternate)
    model = trim_variant_pair(int(model_pos), target["reference"], target["alternate"])
    if chrom != model_chrom or normalized != model:
        raise ValueError("caller_model_haplotype_pair_mismatch")
    # Keep the model's representation and the unchanged 0/1 genotype indices.
    result = list(fields)
    result[1], result[3], result[4] = model_pos, target["reference"], target["alternate"]
    return result


def target_index(spec):
    targets = {}
    for locus in spec["loci"]:
        chrom, position, ref, alt = locus["variant_id"].split(":")
        if (ref, alt) != (locus["reference_allele"], locus["alternate_allele"]):
            raise ValueError("model_variant_identity_mismatch")
        key = (chrom, int(position))
        if key in targets:
            raise ValueError("duplicate_model_coordinate")
        targets[key] = {"reference": ref, "alternate": alt, "variant_id": locus["variant_id"]}
    return targets


def merged_calling_regions(targets, padding=20):
    """Visit overlapping caller windows once, without dropping model targets.

    FreeBayes revisits variants when its BED windows overlap. Those repeated
    records can then look like ambiguous duplicate calls to the input adapter.
    Merging the windows prevents the cause; it does not select or deduplicate GT.
    """
    if type(padding) is not int or padding < 0:
        raise ValueError("invalid_calling_window_padding")
    regions = []
    for (chrom, pos), target in sorted(targets.items(), key=lambda item: (int(item[0][0]), item[0][1])):
        # Preserve the old window extents exactly; only their overlap changes.
        start, end = max(0, pos - 1 - padding), pos + len(target["reference"]) + padding
        if regions and regions[-1][0] == chrom and start <= regions[-1][2]:
            old_chrom, old_start, old_end = regions[-1]
            regions[-1] = (old_chrom, old_start, max(old_end, end))
        else:
            regions.append((chrom, start, end))
    return regions


def check_ALT_annotation(header, reference_lengths, require=False):
    expected = {name for name in reference_lengths if name.endswith("_alt")}
    marked = set()
    for line in header.splitlines():
        if line.startswith("@SQ\t"):
            tags = dict(item.split(":", 1) for item in line.split("\t")[1:])
            if "AH" in tags:
                marked.add(tags["SN"])
    missing = expected-marked
    if require and missing:
        raise ValueError("BAM_missing_ALT_aware_alignment_annotations")
    return {"reference_ALT_contig_count": len(expected), "BAM_marked_ALT_contig_count": len(expected & marked),
            "missing_ALT_annotation_count": len(missing), "ALT_aware_alignment_required": require}


def prepare(args):
    os.umask(0o077)
    input_key = getattr(args, "input_key", "coordinated")
    asset_id = getattr(args, "asset_id", "coordinated")
    if not all(re.fullmatch(r"[A-Za-z0-9_-]+", s) for s in (args.sample_id, input_key, asset_id)):
        raise ValueError("invalid_research_alias_or_binding_key")
    if input_key in {"sample_id", "input_kind"}:
        raise ValueError("reserved_input_key")
    spec = validate_model_spec(json.loads(args.model.read_text()))
    if spec["result_type"] != "research_raw_score" or spec["model_status"] != "research_only":
        raise ValueError("requires_research_raw_score_model")
    if spec["input_qc_policy"] != {"min_gq": 20, "min_depth": 10, "filter": "PASS"}:
        raise ValueError("unsupported_input_QC_policy")
    if spec["genome_build"] != "GRCh38":
        raise ValueError("unsupported_reference_build")
    reference_digest = file_sha256(args.reference)
    if spec.get("source_provenance", {}).get("reference_sha256") != reference_digest:
        raise ValueError("reference_not_bound_to_coordinated_model")
    targets = target_index(spec)
    root = args.output_dir.resolve()
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    ordered = sorted(targets, key=lambda key: (int(key[0]), key[1]))
    bed, vcf = root/"targets.bed", root/"public.targets.vcf"
    calling_regions = merged_calling_regions(targets)
    bed.write_text("".join(f"chr{c}\t{start}\t{end}\n" for c,start,end in calling_regions))
    header = ["##fileformat=VCFv4.2", "##reference=GRCh38"]
    for line in Path(str(args.reference)+".fai").read_text().splitlines():
        f = line.split("\t")
        header.append(f"##contig=<ID={f[0]},length={f[1]}>")
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    vcf.write_text("\n".join(header)+"\n"+"".join(
        f"chr{c}\t{p}\t.\t{targets[(c,p)]['reference']}\t{targets[(c,p)]['alternate']}\t.\t.\t.\n" for c,p in ordered))
    commands = []
    with (root/"commands.stderr.log").open("wb") as log:
        def run(command, **kwargs):
            commands.append(command)
            return subprocess.run(command, check=True, stderr=log, **kwargs)
        run(["samtools", "quickcheck", str(args.bam)])
        bam_header = run(["samtools", "view", "-H", str(args.bam)], stdout=subprocess.PIPE, text=True).stdout
        lengths = {}
        for line in bam_header.splitlines():
            if line.startswith("@SQ\t"):
                tags = dict(item.split(":", 1) for item in line.split("\t")[1:])
                lengths[tags["SN"]] = int(tags["LN"])
        reference_lengths = {line.split("\t")[0]: int(line.split("\t")[1])
                             for line in Path(str(args.reference)+".fai").read_text().splitlines()}
        alignment_check = check_ALT_annotation(bam_header, reference_lengths, getattr(args, "require_alt_aware", False))
        for chrom, _ in targets:
            if lengths.get("chr"+chrom) != reference_lengths.get("chr"+chrom):
                raise ValueError("bam_reference_sequence_length_mismatch")
        compressed = root/"public.targets.vcf.gz"
        with compressed.open("wb") as out:
            run(["bgzip", "-c", str(vcf)], stdout=out)
        run(["tabix", "-p", "vcf", str(compressed)])
        callset = root/"target.calls.vcf"
        with callset.open("w") as out:
            run([str(args.freebayes), "-f", str(args.reference), "-t", str(bed), "-@", str(compressed),
                 "--only-use-input-alleles", "--genotype-qualities", "--report-monomorphic", "--haplotype-length", "0",
                 "--min-mapping-quality", "20", "--min-base-quality", "20", "--ploidy", "2", str(args.bam)], stdout=out)
    records = {}
    for line in callset.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        key = (f[0].removeprefix("chr"), int(f[1]))
        records.setdefault(key, []).append(f)
    calls, failures = [], Counter()
    for key in ordered:
        rows = records.get(key, [])
        if len(rows) != 1:
            failures["missing_or_duplicate_target_record"] += 1
            continue
        def fetch(chrom, position, size):
            data = subprocess.check_output(["samtools", "faidx", str(args.reference), f"chr{chrom}:{position}-{position+size-1}"], text=True)
            return "".join(data.splitlines()[1:]).upper()
        try:
            coordinated = coordinate_caller_record(rows[0], targets[key], fetch)
        except ValueError:
            failures["caller_model_haplotype_pair_mismatch"] += 1
            continue
        call, reason = evaluate_record(coordinated, targets[key])
        if call is not None:
            call.update(variant_id=targets[key]["variant_id"], gq_source="freebayes_FORMAT_GQ")
            call.update(source_vcf_reference_allele=rows[0][3], source_vcf_alternate_allele=rows[0][4],
                        allele_coordination_method="reference_verified_common_padding_trim_allele_indices_preserved")
            calls.append(call)
        if reason:
            failures[reason] += 1
    callset_digest = file_sha256(callset)
    sample_path = root/"sample.calls.json"
    _atomic_write(sample_path, {"sample_id": args.sample_id, "input_kind": "deidentified_research",
        input_key: {"sample_id": args.sample_id, "genome_build": spec["genome_build"], "calls": calls,
        "callset_sha256": callset_digest, "reference_sha256": reference_digest,
        "qc_policy_reference": QC_REFERENCE, "allele_coordination_reference": str(args.model.resolve())}})
    _atomic_write(root/"input-manifest.json", {"schema_version": "research-input-manifest-v1",
        "data_kind": "deidentified_research", "deidentified": True,
        "sample": {"path": str(sample_path), "sha256": file_sha256(sample_path)},
        "assets": [{"asset_id": asset_id, "path": str(args.model.resolve()), "sha256": file_sha256(args.model)}],
        "sources": [{"input_key": input_key, "callset": {"path": str(callset), "sha256": callset_digest},
                     "reference": {"path": str(args.reference.resolve()), "sha256": reference_digest}}]})
    _atomic_write(root/"commands.json", {"commands": commands, "freebayes_binary_sha256": file_sha256(args.freebayes),
        "bam_size": args.bam.stat().st_size, "bam_mtime_ns": args.bam.stat().st_mtime_ns,
        "model_sha256": file_sha256(args.model), "qc_policy_reference": QC_REFERENCE,
        "scope": "research_input_preparation_not_clinical_validation"})
    summary = {"schema_version": "generic-research-bam-preparation-v2", "expected_model_loci": len(targets),
        "merged_calling_region_count": len(calling_regions), "calling_windows_overlap_removed": True,
        "derived_calls": len(calls), "qualified_calls": sum(c["qc_pass"] for c in calls),
        "call_failure_reason_counts": dict(failures), "complete_model_input": len(calls)==len(targets) and all(c["qc_pass"] for c in calls),
        "alignment_reference_check": alignment_check,
        "case_level_data_included": False, "sample_id_included": False, "personal_tiering_enabled": False}
    _atomic_write(root/"preparation.summary.json", summary)
    print(json.dumps(summary, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("model", "bam", "reference", "freebayes", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--input-key", default="coordinated")
    parser.add_argument("--asset-id", default="coordinated")
    parser.add_argument("--require-alt-aware", action="store_true")
    prepare(parser.parse_args())


if __name__ == "__main__":
    main()
