#!/usr/bin/env python3
"""Audit PGS locus availability without calculating or exporting a personal score.

The input VCF is variant-only and may have unfiltered calls. A missing record is
not a homozygous-reference genotype. Output contains aggregate counts only.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import statistics
import subprocess
import urllib.request
from collections import Counter
from pathlib import Path


DEFAULT_SCORE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS002294/"
    "ScoringFiles/Harmonized/PGS002294_hmPOS_GRCh38.txt.gz"
)
REVIEWED_SCORE_SHA256 = "fb644977fb43c7d014da21f989703c4c983b237dafb7202ea995f0ed023d6e28"


def load_score(data: bytes, *, expected_id: str = "PGS002294") -> tuple[dict[tuple[str, str], list[tuple[str, str]]], dict]:
    raw = gzip.decompress(data).decode("utf-8")
    comments = [line for line in raw.splitlines() if line.startswith("#")]
    if f"#pgs_id={expected_id}" not in comments or "#HmPOS_build=GRCh38" not in comments:
        raise ValueError("score ID or harmonized genome build mismatch")
    reader = csv.DictReader((line for line in raw.splitlines() if line and not line.startswith("#")), delimiter="\t")
    if not {"hm_chr", "hm_pos", "effect_allele", "other_allele"}.issubset(reader.fieldnames or []):
        raise ValueError("harmonized score columns missing")
    loci: dict[tuple[str, str], list[tuple[str, str]]] = {}
    unpositioned = 0
    row_count = 0
    for row in reader:
        row_count += 1
        chrom, position = row["hm_chr"], row["hm_pos"]
        if not chrom or not position or not position.isdecimal():
            unpositioned += 1
            continue
        alleles = (row["effect_allele"].upper(), row["other_allele"].upper())
        if not all(re.fullmatch(r"[ACGT]+", allele) for allele in alleles):
            raise ValueError("non-ACGT score allele requires separate harmonization")
        loci.setdefault((chrom.removeprefix("chr"), position), []).append(alleles)
    stated_count = next((int(line.split("=", 1)[1]) for line in comments if line.startswith("#variants_number=")), None)
    if stated_count != row_count:
        raise ValueError("score row count differs from catalog metadata")
    return loci, {
        "score_id": expected_id,
        "score_file_sha256": hashlib.sha256(data).hexdigest(),
        "score_rows": row_count,
        "score_loci": len(loci),
        "unpositioned_score_rows": unpositioned,
    }


def audit_vcf(path: Path, loci: dict[tuple[str, str], list[tuple[str, str]]]) -> dict:
    counters: Counter[str] = Counter()
    seen: set[tuple[str, str]] = set()
    genotype_labels: Counter[str] = Counter()
    reference_build = "unknown"
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##reference="):
                reference_build = "GRCh38" if "GRCh38" in line else "other_or_unknown"
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            key = (fields[0].removeprefix("chr"), fields[1])
            score_alleles = loci.get(key)
            if not score_alleles:
                continue
            seen.add(key)
            counters["score_loci_with_variant_record"] += 1
            if fields[6] == ".":
                counters["record_filter_not_applied"] += 1
            elif fields[6] == "PASS":
                counters["record_filter_pass"] += 1
            else:
                counters["record_filter_other"] += 1
            vcf_alleles = {fields[3].upper(), *(part.upper() for part in fields[4].split(","))}
            if any(set(pair).issubset(vcf_alleles) for pair in score_alleles):
                counters["alleles_match_score"] += 1
            else:
                counters["alleles_mismatch_score"] += 1
            genotype = fields[9].split(":", 1)[0]
            genotype_labels["missing_gt" if "." in genotype else "gt_present"] += 1
    return {
        "vcf_reference_build": reference_build,
        "score_loci_with_variant_record": len(seen),
        "score_loci_without_variant_record": len(loci) - len(seen),
        "record_filter_not_applied": counters["record_filter_not_applied"],
        "record_filter_pass": counters["record_filter_pass"],
        "record_filter_other": counters["record_filter_other"],
        "alleles_match_score": counters["alleles_match_score"],
        "alleles_mismatch_score": counters["alleles_mismatch_score"],
        "gt_present": genotype_labels["gt_present"],
        "missing_gt": genotype_labels["missing_gt"],
        "interpretation": "variant-only VCF; absent records are not reference genotypes; FILTER '.' is not PASS; no PRS or risk tier computed",
    }


def audit_bam_positions(
    bam: Path, reference: Path, samtools: Path,
    loci: dict[tuple[str, str], list[tuple[str, str]]],
) -> dict:
    """Indexed one-position-at-a-time read-depth screen, not genotype calling."""
    depths: list[int] = []
    probe_errors = 0
    for chrom, position in loci:
        region = f"chr{chrom}:{position}-{position}"
        try:
            result = subprocess.run(
                [str(samtools), "mpileup", "-f", str(reference), "-r", region,
                 "-q", "20", "-Q", "20", str(bam)],
                capture_output=True, text=True, timeout=15, check=True,
            )
            rows = [line.split("\t") for line in result.stdout.splitlines() if line]
            depths.append(int(rows[0][3]) if len(rows) == 1 and len(rows[0]) >= 4 else 0)
        except (OSError, ValueError, subprocess.CalledProcessError, subprocess.TimeoutExpired):
            probe_errors += 1
    return {
        "bam_positions_screened": len(depths),
        "bam_probe_errors": probe_errors,
        "bam_positions_with_reads": sum(value > 0 for value in depths),
        "bam_positions_without_reads": sum(value == 0 for value in depths),
        "bam_depth_min": min(depths) if depths else None,
        "bam_depth_median": statistics.median(depths) if depths else None,
        "bam_depth_max": max(depths) if depths else None,
        "bam_screen_scope": "one-position samtools mpileup; minimum mapping/base quality 20; exploratory depth only, no genotype or clinical QC",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--score-url", default=DEFAULT_SCORE_URL)
    parser.add_argument("--score-file", type=Path)
    parser.add_argument("--bam", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--samtools", type=Path)
    args = parser.parse_args()
    if args.score_file:
        score_bytes = args.score_file.read_bytes()
    else:
        if args.score_url != DEFAULT_SCORE_URL:
            raise ValueError("only the reviewed PGS002294 Catalog URL is accepted")
        with urllib.request.urlopen(args.score_url, timeout=20) as response:
            score_bytes = response.read()
        if hashlib.sha256(score_bytes).hexdigest() != REVIEWED_SCORE_SHA256:
            raise ValueError("Catalog scoring file changed; review harmonization before continuing")
    loci, metadata = load_score(score_bytes)
    result = {**metadata, **audit_vcf(args.vcf, loci)}
    if args.bam:
        if not args.reference or not args.samtools:
            raise ValueError("--bam requires --reference and --samtools")
        result.update(audit_bam_positions(args.bam, args.reference, args.samtools, loci))
    print(json.dumps(result, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
