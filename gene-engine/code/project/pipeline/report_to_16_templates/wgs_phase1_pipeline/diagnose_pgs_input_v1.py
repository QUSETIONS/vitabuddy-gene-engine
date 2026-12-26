"""Read-only locus-level diagnosis of failed fixed PGS inputs in their owner environment.

No inferred genotypes, quality-threshold changes, score updates or BAM rewrites.
Detailed QC tables stay private. Only aggregated counts are printed.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write

DEFAULT_EXCLUDED = 0x704  # UNMAP, SECONDARY, QCFAIL, DUP; same default as samtools depth.


def anchor_observation(fields, position):
    """Return coverage/quality metadata, never nucleotide or read identity."""
    if len(fields) < 11:
        raise ValueError("invalid_SAM_record")
    flag, start, mapq = int(fields[1]), int(fields[3]), int(fields[4])
    cigar = fields[5]
    if cigar == "*":
        return {"category": "unmapped_or_no_cigar", "excluded_flag": bool(flag & DEFAULT_EXCLUDED)}
    pieces = re.findall(r"([0-9]+)([MIDNSHP=X])", cigar)
    if "".join(n+op for n,op in pieces) != cigar:
        raise ValueError("invalid_CIGAR")
    reference, query = start, 0
    common = {"mapq": mapq, "excluded_flag": bool(flag & DEFAULT_EXCLUDED),
              "supplementary": bool(flag & 0x800), "has_SA": any(t.startswith("SA:") for t in fields[11:]),
              "has_XA": any(t.startswith("XA:") for t in fields[11:])}
    for number, op in pieces:
        size = int(number)
        if op in "M=X":
            if reference <= position < reference+size:
                offset = query+position-reference
                qualities = fields[10]
                quality = None if qualities == "*" else ord(qualities[offset])-33 if offset < len(qualities) else None
                if quality is not None and not 0 <= quality <= 93:
                    raise ValueError("invalid_base_quality")
                return {**common, "category": "aligned_base", "baseq": quality}
            reference += size
            query += size
        elif op in "DN":
            if reference <= position < reference+size:
                return {**common, "category": "deletion_gap" if op == "D" else "reference_skip"}
            reference += size
        elif op in "IS":
            query += size
        # H and P consume neither reference nor query bases.
    return {**common, "category": "outside_aligned_reference_span"}


def summarize_observations(observations):
    result = Counter()
    for observed in observations:
        result["overlapping_alignment_records"] += 1
        category = observed["category"]
        result[category] += 1
        if category != "aligned_base":
            continue
        if observed["excluded_flag"]:
            result["base_alignments_excluded_by_default_flags"] += 1
            continue
        result["usable_base_alignments_BQ0_MQ0"] += 1
        mq, bq = observed["mapq"] >= 20, observed["baseq"] is not None and observed["baseq"] >= 20
        result["pass_MQ20_only"] += mq
        result["pass_BQ20_only"] += bq
        result["pass_MQ20_BQ20"] += mq and bq
        result["mapq_zero"] += observed["mapq"] == 0
        result["alternative_alignment_tag"] += observed["has_XA"] or observed["has_SA"]
    return dict(result)


def classify_failure(counts, call):
    if counts.get("usable_base_alignments_BQ0_MQ0", 0) == 0:
        if counts.get("deletion_gap", 0) or counts.get("reference_skip", 0):
            return "no_anchor_base_with_CIGAR_gap_records"
        if counts.get("aligned_base", 0):
            return "all_anchor_base_alignments_excluded_by_flags"
        return "no_anchor_base_alignment"
    if counts.get("pass_MQ20_BQ20", 0) == 0:
        if counts.get("pass_MQ20_only", 0) == 0:
            return "no_MQ20_anchor_base"
        if counts.get("pass_BQ20_only", 0) == 0:
            return "no_BQ20_anchor_base"
        return "MQ_BQ_pass_on_different_records_no_joint_pass"
    if call is None:
        return "caller_missing_despite_joint_quality_coverage"
    low_dp = call.get("depth", 0) < 10
    low_gq = call.get("gq", 0) < 20
    if low_dp and low_gq:
        return "low_DP_and_GQ"
    if low_dp:
        return "low_DP"
    if low_gq:
        return "low_GQ"
    return "other_failed_call_requires_review"


def reference_context_hint(context, identifier, reference_sha256):
    if context["reference_sha256"] != reference_sha256:
        raise ValueError("reference_context_does_not_match_callset_reference")
    matches=[r for r in context["model_locus_ALT_context"] if r["variant_id"]==identifier]
    if not matches:
        return {"hint":"no_overlapping_ALT_alignment_in_audited_asset", "not_sample_deletion_evidence":True}
    placements=matches[0]["ALT_placements"]
    statuses={p["status"] for p in placements}
    return {"hint":"no_direct_ALT_base_correspondence" if statuses=={"primary_position_in_ALT_alignment_gap"}
            else "direct_ALT_correspondence_present_requires_coordinate_and_allele_review",
            "overlapping_ALT_alignment_count":len(placements), "not_sample_deletion_evidence":True}


def inspect_vcf(path, targets):
    header = subprocess.check_output(["bcftools", "view", "-h", str(path)], text=True)
    formats = re.findall(r"^##FORMAT=<ID=([^,>]+)", header, re.M)
    sample_count = len(next(l for l in header.splitlines() if l.startswith("#CHROM")).split("\t"))-9
    rows = []
    for target in targets:
        c,p,ref,alt = target.split(":")
        data = subprocess.check_output(["bcftools", "view", "-H", "-r", f"chr{c}:{p}-{p}", str(path)], text=True)
        match_count = 0
        has_callable_qc = False
        for line in data.splitlines():
            f = line.split("\t")
            if int(f[1]) != int(p) or (f[3], f[4]) != (ref,alt):
                continue
            match_count += 1
            if len(f) == 10:
                fields = dict(zip(f[8].split(":"), f[9].split(":")))
                has_callable_qc |= all(fields.get(key, ".") not in {"", "."} for key in ("GT", "DP", "GQ"))
        rows.append({"variant_id": target, "exact_record_count": match_count,
                     "record_has_GT_DP_GQ": has_callable_qc})
    return {"path": str(path.resolve()), "size": path.stat().st_size, "format_fields": formats,
            "sample_count": sample_count, "records": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("batch-dir", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--model-dir", type=Path, action="append", required=True)
    parser.add_argument("--bam", action="append", required=True)
    parser.add_argument("--existing-vcf", action="append", default=[])
    parser.add_argument("--reference-context", type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
    reference_context=json.loads(args.reference_context.read_text()) if args.reference_context else None
    if reference_context and reference_context.get("schema_version")!="PGS-reference-context-audit-v1":
        raise ValueError("invalid_reference_context_schema")
    vcfs = {}
    for binding in args.existing_vcf:
        alias, _, path = binding.partition("=")
        vcfs.setdefault(alias, []).append(Path(path))
    summary_rows = []
    for binding in args.bam:
        alias, separator, path = binding.partition("=")
        if not separator or not re.fullmatch(r"RESEARCH_[A-Za-z0-9_-]+", alias):
            raise ValueError("invalid_research_alias")
        bam = Path(path)
        header = subprocess.check_output(["samtools", "view", "-H", str(bam)], text=True)
        programs = [dict(t.split(":",1) for t in l.split("\t")[1:]) for l in header.splitlines() if l.startswith("@PG\t")]
        failed = []
        conditions = {}
        for model_dir in args.model_dir:
            spec = json.loads((model_dir/"model.json").read_text())
            key = spec["source_provenance"]["source_pgs_id"].lower()
            sample = json.loads((args.batch_dir/alias/key/"sample.calls.json").read_text())
            if sample["sample_id"] != alias or sample[key]["sample_id"] != alias:
                raise ValueError("sample_alias_mismatch")
            calls = {c["variant_id"]: c for c in sample[key]["calls"]}
            reason_counts = Counter()
            for locus in spec["loci"]:
                identifier = locus["variant_id"]
                call = calls.get(identifier)
                if call is not None and call["qc_pass"]:
                    continue
                chrom,pos,ref,alt = identifier.split(":")
                region = f"chr{chrom}:{pos}-{pos}"
                records = subprocess.check_output(["samtools", "view", str(bam), region], text=True)
                counts = summarize_observations(anchor_observation(l.split("\t"), int(pos)) for l in records.splitlines())
                reason = classify_failure(counts, call)
                # Read identity, sequences and genotype alleles are deliberately not persisted.
                detail = {"condition_id": spec["condition_id"], "variant_id": identifier, "counts": counts,
                    "call_present": call is not None, "call_DP": call.get("depth") if call else None,
                    "call_GQ": call.get("gq") if call else None, "diagnosis": reason}
                if reference_context:
                    detail["reference_context"]=reference_context_hint(reference_context,identifier,
                        sample[key]["reference_sha256"])
                failed.append(detail)
                reason_counts[reason] += 1
            conditions[spec["condition_id"]] = dict(reason_counts)
        existing = [inspect_vcf(vcf, sorted({r["variant_id"] for r in failed})) for vcf in vcfs.get(alias, [])]
        private = {"schema_version": "pgs-input-diagnosis-v1", "scope": "private_QC_diagnostic_no_genotypes_or_scores",
            "bam_path": str(bam.resolve()), "bam_size": bam.stat().st_size,
            "bam_mtime_ns": bam.stat().st_mtime_ns, "bam_programs": programs,
            "failed_loci": failed, "existing_vcfs": existing}
        _atomic_write(args.output_dir/(alias+".diagnosis.private.json"), private)
        summary_rows.append({"failed_locus_count": len(failed), "condition_diagnoses": conditions,
            "existing_vcf_count": len(existing),
            "existing_vcfs_with_any_exact_record": sum(any(r["exact_record_count"] for r in v["records"]) for v in existing),
            "existing_vcf_exact_record_occurrences": sum(sum(r["exact_record_count"] for r in v["records"]) for v in existing),
            "existing_vcf_QC_complete_record_count": sum(sum(r["record_has_GT_DP_GQ"] for r in v["records"]) for v in existing)})
        if reference_context:
            summary_rows[-1]["reference_context_hint_counts"]=dict(Counter(
                r["reference_context"]["hint"] for r in failed))
    summary = {"schema_version": "pgs-input-diagnosis-summary-v1", "rows": summary_rows,
               "case_level_data_included": False, "sample_id_included": False,
               "genotypes_included": False, "personal_tiering_enabled": False}
    _atomic_write(args.output_dir/"diagnosis.summary.json", summary)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
