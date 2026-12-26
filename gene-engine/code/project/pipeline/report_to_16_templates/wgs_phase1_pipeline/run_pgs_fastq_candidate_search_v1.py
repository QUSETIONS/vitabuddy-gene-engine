"""Controlled full-file candidate search, not exhaustive locus-read admission.

Exact high-complexity flanking seeds select candidates regardless of allele.
Raw files are scanned to EOF; unrelated/changed/errorful sequence can still be
missed by the defined search rule. Novel pairs are private research candidates.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import shlex
import subprocess
import time
from collections import Counter
from pathlib import Path

from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write


def canonical_seed(sequence):
    return min(sequence, sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1])


def high_complexity(sequence):
    if not re.fullmatch("[ACGT]{31}", sequence):
        return False
    counts = Counter(sequence)
    entropy = -sum((n/31)*math.log2(n/31) for n in counts.values())
    return (entropy >= 1.3 and len({sequence[i:i+3] for i in range(29)}) >= 10
            and not re.search(r"(A{11}|C{11}|G{11}|T{11})", sequence))


def flanking_seeds(sequence, anchor_index):
    if not 0 <= anchor_index < len(sequence):
        raise ValueError("anchor_outside_reference_window")
    return {canonical_seed(sequence[i:i+31]) for i in range(len(sequence)-30)
            if not i <= anchor_index < i+31 and high_complexity(sequence[i:i+31])}


def paired_FASTQ_paths(header):
    found = []
    for line in header.splitlines():
        if not line.startswith("@PG\t"):
            continue
        for tag in line.split("\t"):
            if not tag.startswith("CL:"):
                continue
            tokens = shlex.split(tag[3:])
            if len(tokens) < 2 or Path(tokens[0]).name != "bwa" or tokens[1] != "mem":
                continue
            paths = [Path(t) for t in tokens if t.endswith((".fq.gz", ".fastq.gz"))]
            if len(paths) == 2:
                found.append(paths)
    if len(found) != 1 or found[0][0] == found[0][1] or not all(p.is_absolute() and p.is_file() for p in found[0]):
        raise ValueError("requires_unique_existing_paired_FASTQ_source_command")
    return found[0]


def run(args):
    os.umask(0o077)
    args.output_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
    spec = json.loads(args.model.read_text())
    reference_hash = file_sha256(args.reference)
    if spec["source_provenance"]["reference_sha256"] != reference_hash:
        raise ValueError("seed_reference_not_bound_to_model")
    loci = {r["variant_id"]: r for r in spec["loci"]}
    seeds, rows = {}, []
    if not 1 <= len(args.target) <= 63 or len(set(args.target)) != len(args.target):
        raise ValueError("requires_unique_requested_model_targets")
    for index, identifier in enumerate(args.target):
        if identifier not in loci:
            raise ValueError("search_target_not_in_fixed_model")
        chrom, pos, ref, alt = identifier.split(":")
        if len(ref) != 1 or len(alt) != 1:
            raise ValueError("flanking_candidate_search_initially_supports_SNV_targets")
        pos = int(pos); start = max(1, pos-2000)
        data = subprocess.check_output(["samtools", "faidx", str(args.reference),
                                        f"chr{chrom}:{start}-{pos+2000}"], text=True)
        sequence = "".join(data.splitlines()[1:]).upper()
        if sequence[pos-start] != ref:
            raise ValueError("search_target_reference_mismatch")
        candidates = flanking_seeds(sequence, pos-start)
        if len(candidates) < 100:
            raise ValueError("insufficient_high_complexity_flanking_seeds")
        for seed in candidates:
            seeds[seed] = seeds.get(seed, 0) | (1<<index)
        rows.append({"target_index": index, "variant_id": identifier, "flank_bp": 2000,
                     "distinct_canonical_seeds": len(candidates), "anchor_overlapping_seeds_excluded": True})
    initial_path = args.output_dir/"public.initial.flanking.seeds.tsv"
    initial_path.write_text("".join(f"{seed}\t{mask}\n" for seed, mask in sorted(seeds.items())))
    frequency_path = args.output_dir/"public.reference.seed.frequency.tsv"
    _atomic_write(args.output_dir/"progress.aggregate.json", {"stage": "checking_full_reference_seed_specificity"})
    frequency_check = subprocess.check_output([str(args.scanner), "--count-reference-seeds", str(initial_path),
                                              str(args.reference), str(frequency_path)], text=True)
    counts = {s: (int(p),int(t)) for s,p,t in (line.split("\t") for line in frequency_path.read_text().splitlines())}
    if set(counts) != set(seeds):
        raise ValueError("incomplete_reference_seed_frequency_check")
    seeds = {s:mask for s,mask in seeds.items() if counts[s][0] == 1 and counts[s][1] <= 16}
    for row in rows:
        row["retained_primary_unique_seeds"] = sum(bool(mask & (1<<row["target_index"])) for mask in seeds.values())
        if row["retained_primary_unique_seeds"] < 100:
            raise ValueError("insufficient_reference_specific_flanking_seeds")
    seed_path = args.output_dir/"public.flanking.seeds.tsv"
    seed_path.write_text("".join(f"{seed}\t{mask}\n" for seed, mask in sorted(seeds.items())))
    _atomic_write(args.output_dir/"search.policy.public.json", {"schema_version": "flanking-FASTQ-search-policy-v1",
        "model_sha256": file_sha256(args.model), "reference_sha256": reference_hash,
        "seeds_sha256": file_sha256(seed_path), "scanner_binary_sha256": file_sha256(args.scanner),
        "targets": rows, "seed_length": 31, "minimum_distinct_seeds_in_one_read": 2,
        "either_mate_can_trigger_selection": True, "both_original_mates_retained": True,
        "entropy_min": 1.3, "distinct_trimers_min": 10, "maximum_homopolymer_bp": 10,
        "requires_single_non_ALT_reference_occurrence": True, "maximum_all_reference_occurrences": 16,
        "reference_frequency_audit": json.loads(frequency_check),
        "reference_frequency_sha256": file_sha256(frequency_path), "no_genotype_or_scoring_admission": True,
        "search_rule_can_miss_divergent_or_low_complexity_sequences": True})
    processes, logs, source_stats, private = [], [], [], []
    for directory in sorted(args.repair_root.glob("RESEARCH_*")):
        if not directory.is_dir():
            continue
        provenance = json.loads((directory/"alignment.provenance.private.json").read_text())
        original = Path(provenance["source_bam"])
        if (original.stat().st_size, original.stat().st_mtime_ns) != (provenance["source_bam_size"], provenance["source_bam_mtime_ns"]):
            raise ValueError("original_source_BAM_stat_changed")
        header = subprocess.check_output(["samtools", "view", "-H", str(original)], text=True)
        fastqs = paired_FASTQ_paths(header)
        excluded = directory/"selected.read_names.private.txt"
        if not excluded.is_file():
            raise ValueError("prior_selected_template_names_missing")
        source_stats.extend((p, p.stat().st_size, p.stat().st_mtime_ns) for p in fastqs)
        output = args.output_dir/directory.name
        log = (args.output_dir/(directory.name+".search.private.log")).open("wb")
        logs.append(log)
        command = [str(args.scanner), str(seed_path), str(excluded), *map(str, fastqs), str(output)]
        private.append({"alias": directory.name, "source_FASTQ_paths": list(map(str, fastqs)),
                        "prior_selection_names": str(excluded), "command": command})
        processes.append((subprocess.Popen(command, stdout=log, stderr=log), output))
    _atomic_write(args.output_dir/"source.provenance.private.json", private)
    if len(processes) != 3:
        raise ValueError("requires_three_existing_controlled_inputs_for_this_execution")
    while any(process.poll() is None for process, _ in processes):
        progress = []
        for process, output in processes:
            path = output/"progress.json"
            if path.exists():
                progress.append(json.loads(path.read_text()))
        _atomic_write(args.output_dir/"progress.aggregate.json", {"stage": "scanning_original_FASTQ",
            "input_count": len(processes), "active_processes": sum(p.poll() is None for p, _ in processes),
            "paired_records_scanned": sum(r["paired_records_scanned"] for r in progress),
            "compressed_bytes_read": sum(r["compressed_bytes_read"] for r in progress),
            "compressed_bytes_total": sum(size for _, size, _ in source_stats),
            "novel_candidate_pairs": sum(r["novel_candidate_pairs"] for r in progress),
            "case_level_data_included": False, "sample_id_included": False})
        time.sleep(10)
    for log in logs:
        log.close()
    if any(p.returncode != 0 for p, _ in processes):
        raise ValueError("candidate_search_failed_private_logs_retained_no_complete_summary")
    if any((p.stat().st_size, p.stat().st_mtime_ns) != (size, mtime) for p, size, mtime in source_stats):
        raise ValueError("source_FASTQ_stat_changed_during_search")
    summaries = [json.loads((output/"search.summary.json").read_text()) for _, output in processes]
    fields = ("paired_records_scanned", "candidate_pairs", "candidate_pairs_previously_selected",
              "novel_candidate_pairs", "compressed_bytes_total")
    summary = {"schema_version": "PGS-FASTQ-candidate-search-aggregate-v1", "input_count": len(summaries),
               **{field: sum(r[field] for r in summaries) for field in fields},
               "source_FASTQ_file_count": len(source_stats), "all_sources_read_to_EOF": True,
               "full_sequence_search_within_defined_seed_rule": True,
               "all_possible_locus_reads_found": False, "new_candidates_aligned_or_admitted": False,
               "case_level_data_included": False, "sample_id_included": False,
               "genotypes_included": False, "raw_scores_included": False, "original_sources_modified": False}
    _atomic_write(args.output_dir/"search.aggregate.summary.json", summary)
    _atomic_write(args.output_dir/"progress.aggregate.json", {"stage": "completed", **summary})
    print(json.dumps(summary, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("model", "reference", "repair-root", "scanner", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--target", action="append", required=True)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
