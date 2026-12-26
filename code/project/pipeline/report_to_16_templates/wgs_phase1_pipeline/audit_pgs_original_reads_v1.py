"""Read-only original/selected/repaired read audit in the data-owning server.

Private read names and SAM payloads remain in owner memory/files. Reports
contain counts only. Regional evidence is never called exhaustive FASTQ QC.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import shlex
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

from audit_pgs_remaining_inputs_v1 import compare_primary_read_payloads
from diagnose_pgs_input_v1 import anchor_observation, summarize_observations
from run_research_scores_v1 import _atomic_write
from prepare_research_bam_input_v1 import file_sha256


def anchor_base(fields, position):
    """Return a base in owner memory only, following all CIGAR operations."""
    observed = anchor_observation(fields, position)
    if (observed["category"] != "aligned_base" or observed["excluded_flag"]
            or observed["mapq"] < 20 or observed["baseq"] is None or observed["baseq"] < 20):
        return None
    reference, query = int(fields[3]), 0
    for number, op in re.findall(r"([0-9]+)([MIDNSHP=X])", fields[5]):
        size = int(number)
        if op in "M=X":
            if reference <= position < reference+size:
                offset = query+position-reference
                if offset >= len(fields[9]):
                    raise ValueError("CIGAR_sequence_length_inconsistent")
                return fields[9][offset].upper()
            reference += size
            query += size
        elif op in "DN":
            reference += size
        elif op in "IS":
            query += size
    raise ValueError("anchor_CIGAR_traversals_disagree")


def summarize_base_evidence(sam, position, allowed):
    counts, templates = Counter(), defaultdict(list)
    for line in sam.splitlines():
        fields = line.split("\t")
        base = anchor_base(fields, position)
        if base is None:
            continue
        counts["quality_passing_base_records"] += 1
        counts["non_model_base_records"] += base not in allowed
        templates[fields[0]].append(base)
    counts["quality_passing_template_count"] = len(templates)
    counts["templates_with_disagreeing_base_records"] = sum(len(set(v)) > 1 for v in templates.values())
    return dict(counts)


def primary_identity(line):
    fields = line.split("\t")
    if len(fields) < 11:
        raise ValueError("invalid_SAM_record")
    flag = int(fields[1])
    if flag & 0x900:
        return None
    mate = flag & 0xC0
    if not flag & 1 or mate not in (0x40, 0x80):
        raise ValueError("ambiguous_primary_read_identity")
    return fields[0], mate


def union_primary_sam(chunks):
    rows = {}
    for chunk in chunks:
        for line in chunk.splitlines():
            key = primary_identity(line)
            if key is None:
                continue
            if key in rows and rows[key] != line:
                raise ValueError("conflicting_duplicate_primary_alignment")
            rows[key] = line
    return "\n".join(rows.values()), {key[0] for key in rows}


def fastq_prefix_check(path):
    with (gzip.open(path, "rb") if str(path).endswith(".gz") else path.open("rb")) as handle:
        name, sequence, plus, quality = (handle.readline().rstrip(b"\r\n") for _ in range(4))
    if not name.startswith(b"@") or not plus.startswith(b"+") or not sequence or len(sequence) != len(quality):
        raise ValueError("original_FASTQ_prefix_invalid")
    return {"file_exists": True, "prefix_record_valid": True,
            "full_gzip_or_all_reads_validated": False, "size_bytes": path.stat().st_size}


def run(args):
    os.umask(0o077)
    args.output_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
    model = json.loads(args.model.read_text())
    model_hash = file_sha256(args.model)
    key = model["source_provenance"]["source_pgs_id"].lower()
    public_counts = defaultdict(Counter)
    retention = Counter()
    inventory = Counter()
    private_rows = []
    for index, source_dir in enumerate(sorted(args.repair_root.glob("RESEARCH_*")), 1):
        if not source_dir.is_dir():
            continue
        _atomic_write(args.output_dir/"progress.json", {"stage": "indexed_original_and_repaired_views",
                                                      "input_ordinal": index})
        alias = source_dir.name
        provenance = json.loads((source_dir/"alignment.provenance.private.json").read_text())
        original = Path(provenance["source_bam"])
        repaired, selected = source_dir/"targeted.altaware.bam", source_dir/"selected.templates.bam"
        stat = original.stat()
        if (stat.st_size, stat.st_mtime_ns) != (provenance["source_bam_size"], provenance["source_bam_mtime_ns"]):
            raise ValueError("original_BAM_stat_changed_since_repair")
        if provenance["reference_sha256"] != model["source_provenance"]["reference_sha256"]:
            raise ValueError("repair_reference_not_bound_to_model")
        header = subprocess.check_output(["samtools", "view", "-H", str(original)], text=True)
        fq_paths = set()
        for line in header.splitlines():
            if line.startswith("@PG\t"):
                for tag in line.split("\t"):
                    if tag.startswith("CL:"):
                        fq_paths.update(Path(t) for t in shlex.split(tag[3:])
                                        if t.endswith((".fq.gz", ".fastq.gz", ".fq", ".fastq")))
        fq_checks = []
        for path in sorted(fq_paths):
            if not path.is_absolute() or not path.is_file():
                fq_checks.append({"path": str(path), "file_exists": False})
                continue
            check = fastq_prefix_check(path)
            fq_checks.append({"path": str(path), **check})
            inventory["original_FASTQ_files_found"] += 1
            inventory["original_FASTQ_prefixes_valid"] += 1
            inventory["original_FASTQ_compressed_bytes"] += check["size_bytes"]
        inventory["original_BAM_files_found"] += 1
        call_dir = args.batch_dir/alias/key
        manifest = json.loads((call_dir/"input-manifest.json").read_text())
        if (len(manifest["assets"]) != 1 or manifest["assets"][0]["sha256"] != model_hash
                or file_sha256(Path(manifest["assets"][0]["path"])) != model_hash):
            raise ValueError("callset_not_bound_to_current_model")
        sample_path = Path(manifest["sample"]["path"])
        if file_sha256(sample_path) != manifest["sample"]["sha256"]:
            raise ValueError("callset_sample_hash_mismatch")
        sample = json.loads(sample_path.read_text())
        if (sample["sample_id"] != alias or sample[key]["sample_id"] != alias
                or sample[key]["reference_sha256"] != model["source_provenance"]["reference_sha256"]):
            raise ValueError("callset_identity_or_reference_mismatch")
        calls = {c["variant_id"]: c for c in sample[key]["calls"]}
        if len(calls) != len(sample[key]["calls"]) or not set(calls) <= {l["variant_id"] for l in model["loci"]}:
            raise ValueError("duplicate_or_extra_current_call")
        failed = [l for l in model["loci"] if not calls.get(l["variant_id"], {}).get("qc_pass", False)]
        original_chunks = []
        locus_rows = []
        for locus in failed:
            identifier = locus["variant_id"]
            chrom, position, _, _ = identifier.split(":")
            pos = int(position)
            original_sam = subprocess.check_output(["samtools", "view", str(original),
                                                   f"chr{chrom}:{max(1,pos-1000)}-{pos+1000}"], text=True)
            repaired_sam = subprocess.check_output(["samtools", "view", str(repaired),
                                                   f"chr{chrom}:{max(1,pos-1000)}-{pos+1000}"], text=True)
            original_chunks.append(original_sam)
            summaries = []
            for sam in (original_sam, repaired_sam):
                summaries.append(summarize_observations(anchor_observation(line.split("\t"), pos)
                                                       for line in sam.splitlines()))
            a, b = summaries
            evidence = summarize_base_evidence(repaired_sam, pos,
                                               {locus["reference_allele"], locus["alternate_allele"]})
            c = public_counts[identifier]
            c["failed_input_count"] += 1
            c["original_joint_quality_anchor_records"] += a.get("pass_MQ20_BQ20", 0)
            c["repaired_joint_quality_anchor_records"] += b.get("pass_MQ20_BQ20", 0)
            c["original_usable_anchor_records"] += a.get("usable_base_alignments_BQ0_MQ0", 0)
            c["repaired_usable_anchor_records"] += b.get("usable_base_alignments_BQ0_MQ0", 0)
            c["original_inputs_without_usable_anchor"] += a.get("usable_base_alignments_BQ0_MQ0", 0) == 0
            c["repaired_inputs_without_usable_anchor"] += b.get("usable_base_alignments_BQ0_MQ0", 0) == 0
            c.update(evidence)
            locus_rows.append({"variant_id": identifier, "original_anchor_observations": a,
                               "repaired_anchor_observations": b,
                               "repaired_base_evidence": evidence,
                               "original_to_repaired_regional_payloads": compare_primary_read_payloads(original_sam, repaired_sam)})
        union, names = union_primary_sam(original_chunks)
        names_path = args.output_dir/(alias+".read_names.private.txt")
        names_path.write_text("\n".join(sorted(names))+"\n")
        _atomic_write(args.output_dir/"progress.json", {"stage": "checking_selected_and_repaired_read_retention",
                                                      "input_ordinal": index, "seed_template_count": len(names)})
        comparisons = {}
        for label, path in (("selected", selected), ("repaired", repaired)):
            sam = subprocess.check_output(["samtools", "view", "-N", str(names_path), "-F", "0x900", str(path)], text=True)
            comparison = compare_primary_read_payloads(union, sam)
            comparisons[label] = comparison
            retention[label+"_original_regional_primary_reads"] += comparison["original_primary_reads"]
            retention[label+"_original_regional_reads_missing"] += comparison["reads_only_in_original"]
            retention[label+"_shared_payload_mismatches"] += comparison["shared_payload_mismatches"]
        private_rows.append({"alias": alias, "original_BAM_path": str(original), "original_FASTQ_checks": fq_checks,
                             "failed_loci": locus_rows, "read_retention": comparisons})
    _atomic_write(args.output_dir/"read.audit.private.json", private_rows)
    summary = {"schema_version": "PGS-original-read-audit-v1", "condition_id": model["condition_id"],
               "model_sha256": model_hash,
               "input_count": len(private_rows), "source_inventory_counts": dict(inventory),
               "failed_locus_aggregate_counts": {k: dict(v) for k, v in sorted(public_counts.items())},
               "read_retention_counts": dict(retention), "case_level_data_included": False,
               "sample_id_included": False, "genotypes_included": False, "read_payloads_included": False,
               "raw_scores_included": False, "original_source_paths_included": False,
               "exhaustive_original_FASTQ_search": False, "scoring_inputs_changed": False,
               "scope": "indexed_failed_locus_flanks_plus_selected_read_retention_not_full_FASTQ_audit"}
    _atomic_write(args.output_dir/"read.audit.summary.json", summary)
    _atomic_write(args.output_dir/"progress.json", {"stage": "completed", "input_count": len(private_rows)})
    print(json.dumps(summary, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("model", "repair-root", "batch-dir", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
