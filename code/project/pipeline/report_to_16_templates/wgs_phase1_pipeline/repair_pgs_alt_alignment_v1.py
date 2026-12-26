"""Isolated BWA ALT-aware stage-1 re-alignment of selected reads with both mates.

Keep the complete original reference and indexes. Never remap only against a
small locus reference and never overwrite shared assets or original BAMs.
The output is a targeted research BAM, not a replacement full-genome BAM.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import subprocess
from collections import Counter
from pathlib import Path

from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write


def read_fai(path):
    result = {}
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) < 2 or fields[0] in result or int(fields[1]) < 1:
            raise ValueError("invalid_reference_index")
        result[fields[0]] = int(fields[1])
    return result


def selection_regions(lengths, specs, padding=2000):
    """All ALT contigs plus all requested primary loci with flanks."""
    if padding < 500:
        raise ValueError("insufficient_target_flanks")
    regions = {name: [(0,size)] for name,size in lengths.items() if name.endswith("_alt")}
    if not regions:
        raise ValueError("reference_has_no_explicit_ALT_contigs")
    for spec in specs:
        for locus in spec["loci"]:
            if "variant_id" in locus:
                chrom, position, reference, alternate = locus["variant_id"].split(":")
            else:
                # EA-only scores identify a locus without inventing an OA/ALT.
                chrom, position, reference = locus["chromosome"], locus["position"], locus["reference_allele"]
            name, pos = "chr"+chrom, int(position)
            if name not in lengths or not 1 <= pos <= lengths[name]:
                raise ValueError("model_coordinate_outside_reference")
            regions.setdefault(name,[]).append((max(0,pos-1-padding),min(lengths[name],pos+len(reference)+padding)))
    merged = []
    for name in lengths:
        current = []
        for start,end in sorted(regions.get(name,[])):
            if current and start <= current[-1][1]:
                current[-1] = (current[-1][0], max(end,current[-1][1]))
            else:
                current.append((start,end))
        merged.extend((name,start,end) for start,end in current)
    return merged


def restoration_record_metadata(fields):
    """Count restoration hazards without returning sequence or read identity."""
    if len(fields) < 11:
        raise ValueError("invalid_selected_SAM_record")
    flag = int(fields[1])
    return {"selected_primary_records": 1, "hard_clipped_records": int("H" in fields[5]),
            "duplicate_flagged_records": int(bool(flag & 0x400)),
            "QC_failed_flagged_records": int(bool(flag & 0x200)),
            "missing_sequence_records": int(fields[9] == "*"),
            "missing_base_quality_records": int(fields[10] == "*")}


def validate_restoration_counts(counts):
    if not counts.get("selected_primary_records"):
        raise ValueError("no_selected_primary_reads")
    if any(counts.get(key, 0) for key in (
            "hard_clipped_records", "duplicate_flagged_records", "QC_failed_flagged_records",
            "missing_sequence_records", "missing_base_quality_records")):
        # BAM-to-FASTQ cannot restore hard-clipped bases or retain these flags.
        # Do not turn excluded reads into newly callable observations.
        raise ValueError("BAM_to_FASTQ_restoration_requires_original_FASTQ_or_flag_preserving_workflow")
    return dict(counts)


def audit_restoration_bam(bam, stderr=None):
    counts = Counter()
    with subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE,
                          stderr=stderr, text=True) as process:
        for line in process.stdout:
            counts.update(restoration_record_metadata(line.rstrip("\n").split("\t")))
        if process.wait() != 0:
            raise ValueError("selected_read_restoration_audit_failed")
    return validate_restoration_counts(counts)


def run(args):
    os.umask(0o077)
    root = args.output_dir.resolve()
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    original = args.reference.resolve()
    lengths = read_fai(Path(str(original)+".fai"))
    alt_names = [name for name in lengths if name.endswith("_alt")]
    isolated = root/"reference"
    isolated.mkdir(mode=0o700)
    prefix = isolated/"GRCh38.fa"
    for suffix in ("", ".fai", ".ann", ".amb", ".pac", ".bwt", ".sa"):
        source = Path(str(original)+suffix)
        if not source.is_file():
            raise ValueError("missing_original_reference_or_BWA_index")
        Path(str(prefix)+suffix).symlink_to(source)
    # BWA 0.7.17 bns_restore() reads the first field of .alt to set is_alt;
    # stage 1 ignores ALT-to-reference coordinates. No lift-over is fabricated.
    alt_path = Path(str(prefix)+".alt")
    alt_path.write_text("\n".join(alt_names)+"\n")
    specs = [json.loads(p.read_text()) for p in args.model]
    if any(s["genome_build"] != "GRCh38" for s in specs):
        raise ValueError("model_build_mismatch")
    digest = file_sha256(original)
    if any(s["source_provenance"]["reference_sha256"] != digest for s in specs):
        raise ValueError("model_reference_digest_mismatch")
    bed = root/"selection.regions.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c,s,e in selection_regions(lengths,specs)))
    commands = []
    def stage(name, **counts):
        _atomic_write(root/"progress.json", {"stage": name, "case_level_data_included": False, **counts})
    with (root/"commands.stderr.log").open("wb") as log:
        def execute(command, **kwargs):
            commands.append(command)
            return subprocess.run(command, check=True, stderr=log, **kwargs)
        stage("collecting_target_and_ALT_read_names")
        command = ["samtools", "view", "-M", "-L", str(bed), "-F", "0x900", str(args.bam)]
        commands.append(command)
        names = set()
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log, text=True) as process:
            for line in process.stdout:
                names.add(line.split("\t",1)[0])
            if process.wait() != 0:
                raise ValueError("indexed_seed_read_collection_failed")
        if not names:
            raise ValueError("no_seed_reads")
        qnames = root/"selected.read_names.private.txt"
        qnames.write_text("\n".join(sorted(names))+"\n")
        count = len(names)
        del names
        stage("fetching_all_selected_templates_and_mates", selected_template_count=count)
        source_bam = root/"selected.templates.bam"
        # One whole-BAM pass fetches both mates, including unmapped mates. No
        # sequence is reconstructed from ALT coordinates or genotype guesses.
        execute(["samtools", "view", "-@", str(args.threads), "-N", str(qnames), "-F", "0x900", "-b",
                 "-o", str(source_bam), str(args.bam)])
        stage("checking_BAM_to_FASTQ_restoration_safety", selected_template_count=count)
        commands.append(["samtools", "view", str(source_bam)])
        restoration_qc = audit_restoration_bam(source_bam, stderr=log)
        _atomic_write(root/"read_restoration.summary.json", restoration_qc)
        stage("restoring_paired_FASTQ", selected_template_count=count)
        fq1,fq2,single,other = (root/name for name in ("reads_1.private.fq.gz","reads_2.private.fq.gz","single.private.fq.gz","other.private.fq.gz"))
        collate = ["samtools", "collate", "-@", str(args.threads), "-O", "-u", str(source_bam)]
        fastq = ["samtools", "fastq", "-@", str(args.threads), "-n", "-1", str(fq1), "-2", str(fq2),
                 "-s", str(single), "-0", str(other), "-"]
        commands.extend([collate,fastq])
        with subprocess.Popen(collate, stdout=subprocess.PIPE, stderr=log) as upstream:
            execute(fastq, stdin=upstream.stdout)
            upstream.stdout.close()
            if upstream.wait() != 0:
                raise ValueError("mate_collation_failed")
        def nonempty(path):
            with gzip.open(path,"rb") as stream:
                return bool(stream.read(1))
        stage("ALT_aware_full_reference_alignment", selected_template_count=count)
        def align(arguments, output):
            bwa = ["bwa", "mem", "-t", str(args.threads), "-K", "100000000", str(prefix), *map(str,arguments)]
            sort = ["samtools", "sort", "-@", "4", "-m", "1G", "-o", str(output), "-"]
            commands.extend([bwa,sort])
            with subprocess.Popen(bwa, stdout=subprocess.PIPE, stderr=log) as upstream:
                execute(sort, stdin=upstream.stdout)
                upstream.stdout.close()
                if upstream.wait() != 0:
                    raise ValueError("ALT_aware_alignment_failed")
        pieces = []
        if nonempty(fq1) != nonempty(fq2):
            raise ValueError("unbalanced_paired_FASTQ")
        if nonempty(fq1):
            paired = root/"paired.altaware.bam"
            align([fq1,fq2],paired)
            pieces.append(paired)
        for input_path in (single,other):
            if nonempty(input_path):
                output = root/(input_path.name+".bam")
                align([input_path],output)
                pieces.append(output)
        if not pieces:
            raise ValueError("restored_FASTQ_has_no_reads")
        repaired = root/"targeted.altaware.bam"
        if len(pieces)==1:
            pieces[0].rename(repaired)
        else:
            execute(["samtools", "merge", "-@", str(args.threads), str(repaired), *map(str,pieces)])
        execute(["samtools", "index", "-@", "4", str(repaired)])
        execute(["samtools", "quickcheck", str(repaired)])
        header = execute(["samtools", "view", "-H", str(repaired)], stdout=subprocess.PIPE, text=True).stdout
        loaded = sum(l.startswith("@SQ") and "\tAH:*" in l for l in header.splitlines())
        if loaded != len(alt_names):
            raise ValueError("BWA_did_not_load_expected_ALT_labels")
    provenance = {"schema_version": "targeted-ALT-aware-realignment-v1", "scope": "targeted_research_BAM_not_full_genome_replacement",
        "source_bam": str(args.bam.resolve()), "source_bam_size": args.bam.stat().st_size,
        "source_bam_mtime_ns": args.bam.stat().st_mtime_ns, "reference_sha256": digest,
        "ALT_labels_sha256": file_sha256(alt_path), "reference_contig_count": len(lengths),
        "ALT_label_count": len(alt_names), "selected_template_count": count,
        "source_models": [{"path": str(p.resolve()), "sha256": file_sha256(p)} for p in args.model],
        "read_restoration_QC": restoration_qc,
        "commands": commands, "ALT_postprocessing_stage2_applied": False, "shared_reference_modified": False,
        "source_BAM_modified": False, "output_BAM_sha256": file_sha256(repaired)}
    _atomic_write(root/"alignment.provenance.private.json", provenance)
    summary = {"reference_contig_count": len(lengths), "ALT_labels_loaded": loaded,
        "selected_template_count": count, "targeted_BAM_quickcheck_passed": True,
        "source_BAM_modified": False, "shared_reference_modified": False,
        "case_level_data_included": False, "personal_tiering_enabled": False}
    _atomic_write(root/"alignment.summary.json", summary)
    stage("completed", **summary)
    print(json.dumps(summary, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "bam", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--model", type=Path, action="append", required=True)
    parser.add_argument("--threads", type=int, default=16)
    args = parser.parse_args()
    if not 1 <= args.threads <= 32:
        parser.error("threads must be between 1 and 32")
    run(args)


if __name__ == "__main__":
    main()
