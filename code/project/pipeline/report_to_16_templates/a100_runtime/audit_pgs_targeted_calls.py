#!/usr/bin/env python3
"""Research-only PGS002294 targeted genotype callability audit.

Runs on the sample host. Never computes a polygenic score or risk category.
The aggregate JSON printed to stdout contains no per-locus genotypes.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import statistics
import subprocess
import tempfile
import urllib.request
from collections import Counter
from pathlib import Path

from audit_pgs_input_readiness import DEFAULT_SCORE_URL, REVIEWED_SCORE_SHA256, load_score


def inspect_calls(vcf_text: str, loci: dict[tuple[str, str], list[tuple[str, str]]]) -> tuple[dict, list[dict]]:
    seen: set[tuple[str, str]] = set()
    row_index: dict[tuple[str, str], int] = {}
    summary: Counter[str] = Counter()
    rows: list[dict] = []
    for line in vcf_text.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 10:
            raise ValueError("malformed targeted VCF row")
        chrom, pos, _, ref, alt, qual, filt, _, fmt, sample = fields[:10]
        key = (chrom.removeprefix("chr"), pos)
        # Exclude any off-target caller row, but require every requested site.
        if key not in loci:
            summary["off_target_caller_rows"] += 1
            continue
        format_keys, sample_values = fmt.split(":"), sample.split(":")
        if len(format_keys) != len(sample_values):
            raise ValueError("malformed genotype fields")
        values = dict(zip(format_keys, sample_values))
        gt = values.get("GT", ".")
        dp_raw = values.get("DP", ".")
        dp = int(dp_raw) if dp_raw.isdecimal() else None
        gq_raw = values.get("GQ", ".")
        gq = int(gq_raw) if gq_raw.isdecimal() else None
        alleles = [ref.upper()] + ([] if alt == "." else [a.upper() for a in alt.split(",")])
        allele_sets = [set(pair) for pair in loci[key]]
        score_alleles = set().union(*allele_sets)
        # A biallelic reference-only call is usable for callability, but it
        # does not establish a score dosage without separate model validation.
        model_alleles_covered = score_alleles.issubset(set(alleles))
        called = gt in {"0/0", "0/1", "1/0", "1/1"} and dp is not None and dp > 0
        if gt in {"0|0", "0|1", "1|0", "1|1"} and dp is not None and dp > 0:
            called = True
        if not called:
            status = "no_usable_diploid_call"
        elif len(alleles) > 2:
            status = "multiallelic_needs_review"
        elif not model_alleles_covered and gt not in {"0/0", "0|0"}:
            status = "score_allele_mismatch"
        elif not model_alleles_covered:
            status = "reference_only_needs_model_review"
        else:
            status = "diploid_call_needs_qc"
        record = {"ref": ref, "alt": alt, "gt": gt, "dp": dp, "ad": values.get("AD"),
                  "gq": gq, "qual": qual, "filter": filt, "status": status,
                  "kind": "snv_or_reference" if len(ref) == 1 and all(len(a) == 1 for a in alleles)
                  else "indel_or_complex"}
        if key in seen:
            prior = rows[row_index[key]]
            if record not in prior["records"]:
                prior["records"].append(record)
                prior["status"] = "ambiguous_multiple_records"
                summary["additional_distinct_caller_rows"] += 1
            else:
                summary["identical_duplicate_caller_rows"] += 1
            continue
        seen.add(key)
        row_index[key] = len(rows)
        rows.append({"chrom": chrom, "pos": int(pos), "status": status, "records": [record]})
    if len(seen) != len(loci):
        raise ValueError(f"targeted caller emitted {len(seen)}/{len(loci)} positions")
    for row in rows:
        summary[row["status"]] += 1
        summary["caller_filter_dot" if all(r["filter"] == "." for r in row["records"])
                else "caller_filter_other"] += 1
        if len(row["records"]) > 1:
            kinds = "+".join(sorted({r["kind"] for r in row["records"]}))
            summary[f"ambiguity_kind:{kinds}"] += 1
    unique = [row["records"][0] for row in rows if len(row["records"]) == 1]
    depths = [record["dp"] for record in unique if record["dp"] is not None]
    qualities = [record["gq"] for record in unique if record["gq"] is not None]
    aggregate = {"positions": len(loci), **{k: v for k, v in summary.items() if v},
                 "unique_record_depth_median": statistics.median(depths) if depths else None,
                 "unique_record_depth_min": min(depths) if depths else None,
                 "unique_record_gq_present": len(qualities),
                 "unique_record_gq_median": statistics.median(qualities) if qualities else None,
                 "unique_record_gq_min": min(qualities) if qualities else None}
    return aggregate, rows


def call_positions(bcftools: Path, bam: Path, reference: Path, loci: dict) -> str:
    if any(not chrom.isdecimal() or not 1 <= int(chrom) <= 22 for chrom, _ in loci):
        raise ValueError("this audit accepts autosomal score loci only")
    with tempfile.TemporaryDirectory(prefix="pgs002294_call_") as directory:
        regions = Path(directory) / "regions.bed"
        regions.write_text("".join(
            f"chr{chrom}\t{int(pos)-1}\t{pos}\n"
            for chrom, pos in sorted(loci, key=lambda item: (int(item[0]), int(item[1])))
        ), encoding="ascii")
        mpileup = [str(bcftools), "mpileup", "-Ou", "-f", str(reference),
                   "-R", str(regions), "-q", "20", "-Q", "20", "-d", "1000",
                   "-a", "FORMAT/DP,FORMAT/AD", str(bam)]
        caller = [str(bcftools), "call", "-m", "--ploidy", "2", "-a", "FORMAT/GQ", "-Ov", "-"]
        with subprocess.Popen(mpileup, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as pile:
            result = subprocess.run(caller, stdin=pile.stdout, capture_output=True,
                                    text=True, timeout=180, check=False)
            assert pile.stdout is not None
            pile.stdout.close()
            stderr = pile.stderr.read().decode("utf-8", errors="replace") if pile.stderr else ""
            pile.wait(timeout=10)
        if pile.returncode or result.returncode:
            raise RuntimeError(f"targeted call failed: mpileup={pile.returncode}; call={result.returncode}; "
                               f"stderr={stderr[-400:]} {result.stderr[-400:]}")
        return result.stdout


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--bam", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--bcftools", required=True, type=Path)
    parser.add_argument("--review-json", required=True, type=Path)
    args = parser.parse_args()
    if not args.sample_id.startswith("EAC") or not args.sample_id[3:].isdecimal():
        raise ValueError("unexpected sample ID")
    with urllib.request.urlopen(DEFAULT_SCORE_URL, timeout=30) as response:
        score_bytes = response.read()
    if hashlib.sha256(score_bytes).hexdigest() != REVIEWED_SCORE_SHA256:
        raise ValueError("score file changed; stop for re-review")
    loci, metadata = load_score(score_bytes)
    if len(loci) != 111:
        raise ValueError("expected exactly 111 distinct loci")
    vcf = call_positions(args.bcftools, args.bam, args.reference, loci)
    summary, rows = inspect_calls(vcf, loci)
    result = {"sample_id": args.sample_id, **metadata, **summary,
              "workflow": "bcftools mpileup -q20 -Q20 -d1000 -R BED; call -m --ploidy 2 -a FORMAT/GQ",
              "interpretation": "research-only callability; no PRS, absolute risk, or grade"}
    output = {**result, "per_locus_review_only": rows}
    target = args.review_json
    target.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    if target.exists():
        raise FileExistsError(target)
    with open(target, "x", encoding="utf-8", opener=lambda path, flags: os.open(path, flags, 0o600)) as handle:
        json.dump(output, handle, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
