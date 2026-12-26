#!/usr/bin/env python3
"""Research-only constrained-SNV callability check for PGS002294.

Run on the BAM host. Outputs aggregate QC counts only, never sample genotypes,
PRS values, absolute risks, or report grades. In particular, constrained SNP
calls do not resolve the score's own indels or overlapping complex variants.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import statistics
import subprocess
import tempfile
import urllib.request
from pathlib import Path


SCORE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS002294/"
    "ScoringFiles/Harmonized/PGS002294_hmPOS_GRCh38.txt.gz"
)
SCORE_SHA256 = "fb644977fb43c7d014da21f989703c4c983b237dafb7202ea995f0ed023d6e28"


def load_score(data: bytes) -> tuple[dict[tuple[str, int], tuple[str, str]], set[tuple[str, int]]]:
    if hashlib.sha256(data).hexdigest() != SCORE_SHA256:
        raise ValueError("scoring file digest mismatch")
    text = gzip.decompress(data).decode("utf-8")
    if not all(marker in text for marker in ("#pgs_id=PGS002294", "#variants_number=111", "#HmPOS_build=GRCh38")):
        raise ValueError("scoring file metadata mismatch")
    rows = csv.DictReader(
        (line for line in io.StringIO(text) if line.strip() and not line.startswith("#")),
        delimiter="\t",
    )
    loci: dict[tuple[str, int], tuple[str, str]] = {}
    non_snv: set[tuple[str, int]] = set()
    for row in rows:
        chrom = (row.get("hm_chr") or "").removeprefix("chr")
        pos = row.get("hm_pos") or ""
        effect = (row.get("effect_allele") or "").upper()
        other = (row.get("other_allele") or "").upper()
        if not chrom.isdecimal() or not 1 <= int(chrom) <= 22 or not pos.isdecimal():
            raise ValueError("unpositioned score locus")
        if effect == other or not effect or not other or not set(effect + other) <= set("ACGT"):
            raise ValueError("unsupported score alleles")
        key = (chrom, int(pos))
        if key in loci:
            raise ValueError("duplicate score coordinate")
        loci[key] = (effect, other)
        if len(effect) != 1 or len(other) != 1:
            non_snv.add(key)
    if len(loci) != 111:
        raise ValueError("expected 111 score loci")
    return loci, non_snv


def read_conflicts(path: Path, expected_sample_id: str) -> set[tuple[str, int]]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("sample_id") != expected_sample_id or payload.get("score_file_sha256") != SCORE_SHA256:
        raise ValueError("review file sample or scoring file mismatch")
    return {
        (str(row["chrom"]).removeprefix("chr"), int(row["pos"]))
        for row in payload["per_locus_review_only"]
        if row.get("status") == "ambiguous_multiple_records"
    }


def reference_allele(reference: Path, samtools: Path, chrom: str, pos: int) -> str:
    result = subprocess.run(
        [str(samtools), "faidx", str(reference), f"chr{chrom}:{pos}-{pos}"],
        text=True, capture_output=True, check=True, timeout=20,
    )
    lines = result.stdout.splitlines()
    if len(lines) != 2 or len(lines[1]) != 1 or lines[1].upper() not in "ACGT":
        raise ValueError("reference base is unavailable")
    return lines[1].upper()


def summarize_vcf(vcf_text: str, loci: dict[tuple[str, int], tuple[str, str]],
                  non_snv: set[tuple[str, int]],
                  conflicts: set[tuple[str, int]]) -> dict[str, int | float | str | None]:
    seen: set[tuple[str, int]] = set()
    counts = {
        "positions_emitted": 0, "duplicate_positions": 0, "overlapping_complex_excluded": 0,
        "reference_calls": 0, "reference_calls_with_gq": 0, "reference_calls_dp10_gq20": 0,
        "reference_calls_alt_dot": 0,
        "nonreference_calls": 0, "nonreference_calls_with_gq": 0,
        "nonreference_calls_dp10_gq20": 0,
        "missing_or_invalid_calls": 0, "filter_dot": 0, "allele_mismatches": 0,
    }
    depths: list[int] = []
    for line in vcf_text.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 10:
            raise ValueError("invalid constrained VCF row")
        chrom, pos, _, ref, alt, _, filt, _, fmt, sample = fields[:10]
        key = (chrom.removeprefix("chr"), int(pos))
        if key not in loci or key in non_snv:
            raise ValueError("off-panel call")
        if key in seen:
            counts["duplicate_positions"] += 1
            continue
        seen.add(key)
        counts["positions_emitted"] += 1
        if key in conflicts:
            counts["overlapping_complex_excluded"] += 1
            continue
        values = dict(zip(fmt.split(":"), sample.split(":")))
        gt = values.get("GT", ".").replace("|", "/")
        gq = values.get("GQ", ".")
        dp = values.get("DP", ".")
        other_allele = next((allele for allele in loci[key] if allele != ref.upper()), None)
        if ref.upper() not in loci[key] or other_allele is None or (
            alt.upper() != other_allele and not (alt == "." and gt == "0/0")
        ):
            counts["allele_mismatches"] += 1
            continue
        good_qc = dp.isdecimal() and int(dp) >= 10 and gq.isdecimal() and int(gq) >= 20
        if filt == ".":
            counts["filter_dot"] += 1
        if dp.isdecimal():
            depths.append(int(dp))
        if gt == "0/0":
            counts["reference_calls"] += 1
            counts["reference_calls_with_gq"] += gq.isdecimal()
            counts["reference_calls_dp10_gq20"] += good_qc
            counts["reference_calls_alt_dot"] += alt == "."
        elif gt in {"0/1", "1/0", "1/1"}:
            counts["nonreference_calls"] += 1
            counts["nonreference_calls_with_gq"] += gq.isdecimal()
            counts["nonreference_calls_dp10_gq20"] += good_qc
        else:
            counts["missing_or_invalid_calls"] += 1
    return {
        **counts,
        "expected_positions": len(loci),
        "score_indel_positions_excluded": len(non_snv),
        "snp_positions_targeted": len(loci) - len(non_snv),
        "positions_missing": len(loci) - len(non_snv) - len(seen),
        "nonconflict_depth_median": statistics.median(depths) if depths else None,
        "scope": "research_only_constrained_snp_calls_not_clinical_qc_or_risk_grade",
    }


def run_calls(args: argparse.Namespace, loci: dict[tuple[str, int], tuple[str, str]]) -> str:
    with tempfile.TemporaryDirectory(prefix="pgs002294_constrained_") as directory:
        work = Path(directory)
        target = work / "alleles.tsv"
        bed = work / "positions.bed"
        target_lines: list[str] = []
        bed_lines: list[str] = []
        for (chrom, pos), alleles in sorted(loci.items(), key=lambda item: (int(item[0][0]), item[0][1])):
            ref = reference_allele(args.reference, args.samtools, chrom, pos)
            if len(alleles[0]) != 1 or len(alleles[1]) != 1:
                continue
            if ref not in alleles:
                raise ValueError("reference and score alleles disagree")
            alt = alleles[0] if alleles[1] == ref else alleles[1]
            target_lines.append(f"chr{chrom}\t{pos}\t{ref},{alt}\n")
            bed_lines.append(f"chr{chrom}\t{pos - 1}\t{pos}\n")
        target.write_text("".join(target_lines), encoding="ascii")
        bed.write_text("".join(bed_lines), encoding="ascii")
        compressed = work / "alleles.tsv.gz"
        with compressed.open("wb") as output:
            subprocess.run([str(args.bgzip), "-c", str(target)], stdout=output, check=True, timeout=30)
        subprocess.run([str(args.tabix), "-s", "1", "-b", "2", "-e", "2", str(compressed)],
                       check=True, capture_output=True, timeout=30)
        mpileup = [str(args.bcftools), "mpileup", "-Ou", "-f", str(args.reference),
                   "-R", str(bed), "-q", "20", "-Q", "20", "-d", "1000",
                   "-a", "FORMAT/DP,FORMAT/AD", str(args.bam)]
        caller = [str(args.bcftools), "call", "-m", "-C", "alleles", "-T", str(compressed),
                  "--ploidy", "2", "-a", "GQ", "-Ov", "-"]
        with subprocess.Popen(mpileup, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as pile:
            assert pile.stdout is not None
            called = subprocess.run(caller, stdin=pile.stdout, capture_output=True,
                                    text=True, timeout=180, check=False)
            pile.stdout.close()
            pile_error = pile.stderr.read().decode("utf-8", errors="replace") if pile.stderr else ""
            pile.wait(timeout=20)
        if pile.returncode or called.returncode:
            raise RuntimeError(f"constrained calling failed: mpileup={pile.returncode}; "
                               f"call={called.returncode}; {pile_error[-300:]} {called.stderr[-300:]}")
        return called.stdout


def main() -> None:
    parser = argparse.ArgumentParser()
    for name in ("bam", "reference", "review", "bcftools", "samtools", "bgzip", "tabix"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--sample-id", required=True)
    args = parser.parse_args()
    with urllib.request.urlopen(SCORE_URL, timeout=40) as response:
        loci, non_snv = load_score(response.read())
    conflicts = read_conflicts(args.review, args.sample_id)
    if not conflicts <= set(loci):
        raise ValueError("review conflicts outside pinned score")
    summary = summarize_vcf(run_calls(args, loci), loci, non_snv, conflicts)
    summary["review_conflict_positions"] = len(conflicts)
    summary["review_conflicts_in_score_indels"] = len(conflicts & non_snv)
    summary["review_conflicts_in_targeted_snvs"] = len(conflicts - non_snv)
    print(json.dumps({"sample_id": args.sample_id, "score_id": "PGS002294",
                      "score_file_sha256": SCORE_SHA256, **summary}, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
