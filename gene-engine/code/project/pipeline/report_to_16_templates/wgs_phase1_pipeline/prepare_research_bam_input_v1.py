"""Prepare controlled BAM-derived calls for a pinned research scoring asset.

Initial input adapter: PGS002294 GRCh38. Only reference-verified SNVs are
called. Indels remain missing until separately coordinated, so this adapter
does not make an incomplete PRS computable. No genotypes or scores go to stdout.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
from collections import Counter
from pathlib import Path

from pgs002294_research import _parse_catalog_score
from run_research_scores_v1 import _atomic_write

QC_REFERENCE = "research-bam-input-v1:MAPQ20-BQ20-GQ20-DP10-biallelic-called-SNV"


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def select_snv_targets(loci, fetch):
    targets, reasons = {}, Counter()
    for key, locus in loci.items():
        effect, other = locus["effect"], locus["other"]
        if len(effect) != 1 or len(other) != 1:
            reasons["indel_coordination_pending"] += 1
            continue
        reference = fetch(*key, 1).upper()
        if reference not in {effect, other}:
            reasons["reference_mismatch"] += 1
            continue
        targets[key] = {"reference": reference, "alternate": other if reference == effect else effect}
    return targets, dict(reasons)


def evaluate_record(fields, target):
    """Evaluate fresh caller output under an explicit research QC policy.

    Caller FILTER='.' means unassessed. It is not inherited as PASS. We
    independently evaluate GT, GQ, DP and allele identity here, and record both
    raw and evaluated filters in the derived call JSON.
    """
    if len(fields) != 10:
        return None, "invalid_record_or_multiple_samples"
    ref, alt = fields[3].upper(), fields[4].upper()
    if (ref, alt) != (target["reference"], target["alternate"]):
        return None, "allele_pair_mismatch"
    if fields[6] not in {".", "PASS"}:
        return None, "caller_filter_failed"
    values = dict(zip(fields[8].split(":"), fields[9].split(":")))
    gt = re.split(r"[/|]", values.get("GT", ""))
    if len(gt) != 2 or any(a not in {"0", "1"} for a in gt):
        return None, "missing_or_non_biallelic_genotype"
    try:
        depth, gq = int(values.get("DP", ".")), float(values.get("GQ", "."))
    except ValueError:
        return None, "missing_or_invalid_dp_gq"
    if depth < 0 or not math.isfinite(gq) or not 0 <= gq <= 999:
        return None, "invalid_dp_gq"
    qualified = depth >= 10 and gq >= 20
    return {
        "chrom": fields[0].removeprefix("chr"), "position": int(fields[1]),
        "reference_allele": ref, "alternate_allele": alt,
        "genotype_alleles": [(ref, alt)[int(a)] for a in gt],
        "filter": "PASS" if qualified else "RESEARCH_LOW_QC", "qc_pass": qualified,
        "raw_caller_filter": fields[6], "depth": depth, "gq": gq,
        "qc_evaluation": "independent_explicit_research_policy_not_inherited_filter",
    }, None if qualified else "depth_or_gq_below_threshold"


def prepare(args):
    os.umask(0o077)
    root = args.output_dir.resolve()
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    asset, ref, bam = args.asset.resolve(), args.reference.resolve(), args.bam.resolve()
    loci = _parse_catalog_score(asset.read_bytes())
    if not re.fullmatch(r"[A-Za-z0-9_-]+", args.sample_id):
        raise ValueError("invalid_research_sample_alias")
    commands = []
    with (root / "commands.stderr.log").open("wb") as log:
        def run(command, **kwargs):
            commands.append(command)
            return subprocess.run(command, check=True, stderr=log, **kwargs)

        run(["samtools", "quickcheck", str(bam)])
        header = run(["samtools", "view", "-H", str(bam)], capture_output=False,
                     stdout=subprocess.PIPE, text=True).stdout
        lengths = {}
        for line in header.splitlines():
            if line.startswith("@SQ\t"):
                tags = dict(item.split(":", 1) for item in line.split("\t")[1:])
                lengths[tags["SN"]] = int(tags["LN"])
        fai = Path(str(ref) + ".fai")
        reference_lengths = {line.split("\t")[0]: int(line.split("\t")[1]) for line in fai.read_text().splitlines()}
        if reference_lengths.get("chr1") != 248956422:
            raise ValueError("reference_not_expected_GRCh38_chr_naming")
        for chrom, _ in loci:
            name = "chr" + chrom
            if lengths.get(name) != reference_lengths.get(name):
                raise ValueError("bam_reference_sequence_length_mismatch")

        def fetch(chrom, pos, size):
            data = run(["samtools", "faidx", str(ref), f"chr{chrom}:{pos}-{pos+size-1}"],
                       stdout=subprocess.PIPE, text=True).stdout
            return "".join(data.splitlines()[1:])

        targets, blocked = select_snv_targets(loci, fetch)
        if not targets:
            raise ValueError("no_reference_verified_snv_targets")
        ordered = sorted(targets, key=lambda key: (int(key[0]), key[1]))
        bed = root / "targets.bed"
        bed.write_text("".join(f"chr{c}\t{p-1}\t{p}\n" for c, p in ordered))
        alleles = root / "alleles.tsv"
        alleles.write_text("".join(f"chr{c}\t{p}\t{targets[(c,p)]['reference']},{targets[(c,p)]['alternate']}\n" for c,p in ordered))
        compressed = root / "alleles.tsv.gz"
        with compressed.open("wb") as out:
            run(["bgzip", "-c", str(alleles)], stdout=out)
        run(["tabix", "-s", "1", "-b", "2", "-e", "2", str(compressed)])
        pileup, callset = root / "pileup.bcf", root / "target.calls.vcf.gz"
        run(["bcftools", "mpileup", "-f", str(ref), "-R", str(bed), "-q", "20", "-Q", "20",
             "-d", "1000", "-a", "FORMAT/DP,FORMAT/AD", "-Ob", "-o", str(pileup), str(bam)])
        run(["bcftools", "call", "-m", "-C", "alleles", "-T", str(compressed), "--ploidy", "2",
             "-a", "FORMAT/GQ", "-A", "-Oz", "-o", str(callset), str(pileup)])
        raw = run(["bcftools", "view", "-H", str(callset)], stdout=subprocess.PIPE, text=True).stdout
        records = {}
        for line in raw.splitlines():
            fields = line.split("\t")
            key = (fields[0].removeprefix("chr"), int(fields[1]))
            records.setdefault(key, []).append(fields)
        calls, failures = [], Counter()
        for key in ordered:
            rows = records.get(key, [])
            if len(rows) != 1:
                failures["missing_or_duplicate_target_record"] += 1
                continue
            call, reason = evaluate_record(rows[0], targets[key])
            if call is not None:
                calls.append(call)
            if reason:
                failures[reason] += 1
        reference_digest, callset_digest = file_sha256(ref), file_sha256(callset)
        sample = {"sample_id": args.sample_id, "input_kind": "deidentified_research", "prs111": {
            "sample_id": args.sample_id, "genome_build": "GRCh38", "calls": calls,
            "callset_sha256": callset_digest, "reference_sha256": reference_digest,
            "qc_policy_reference": QC_REFERENCE,
            "allele_coordination_reference": "reference-verified-SNV-only-indels-excluded:commands.json",
        }}
        sample_path = root / "sample.calls.json"
        _atomic_write(sample_path, sample)
        _atomic_write(root / "input-manifest.json", {
            "schema_version": "research-input-manifest-v1", "data_kind": "deidentified_research", "deidentified": True,
            "sample": {"path": str(sample_path), "sha256": file_sha256(sample_path)},
            "assets": [{"asset_id": "prs111", "path": str(asset), "sha256": file_sha256(asset)}],
            "sources": [{"input_key": "prs111", "callset": {"path": str(callset), "sha256": callset_digest},
                         "reference": {"path": str(ref), "sha256": reference_digest}}],
        })
        _atomic_write(root / "commands.json", {"commands": commands, "bam_path": str(bam),
            "bam_size": bam.stat().st_size, "bam_mtime_ns": bam.stat().st_mtime_ns,
            "bam_reference_sequence_lengths_checked": True,
            "reference_sha256": reference_digest, "qc_policy_reference": QC_REFERENCE,
            "scope": "research_input_preparation_not_clinical_validation"})
        summary = {"schema_version": "research-bam-preparation-v1", "scope": "research_only",
            "case_level_data_included": False, "sample_id_included": False,
            "expected_model_loci": len(loci), "reference_verified_snv_targets": len(targets),
            "derived_calls": len(calls), "qualified_calls": sum(c["qc_pass"] for c in calls),
            "blocked_locus_reason_counts": blocked, "call_failure_reason_counts": dict(failures),
            "complete_model_input": len(calls) == len(loci) and all(c["qc_pass"] for c in calls),
            "personal_tiering_enabled": False}
        _atomic_write(root / "preparation.summary.json", summary)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--asset", type=Path, required=True)
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--sample-id", required=True, help="Research alias, not a personal identifier")
    parser.add_argument("--output-dir", type=Path, required=True, help="New private directory in the owning environment")
    args = parser.parse_args(argv)
    try:
        summary = prepare(args)
    except (ValueError, OSError, subprocess.CalledProcessError):
        print(json.dumps({"status": "preparation_failed", "case_level_data_included": False}))
        return 2
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
