"""Audit indexed personal VCFs against fixed models; never infer or score calls.

Only aggregate availability/QC counts leave this process. A missing variant row
is not a reference-homozygous genotype. PL is not substituted for DP or GQ.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

from disease_algorithm_kernel_v1 import validate_model_spec


def inspect_header(header):
    formats = re.findall(r"^##FORMAT=<ID=([^,>]+)", header, re.M)
    columns = [line.split("\t") for line in header.splitlines() if line.startswith("#CHROM\t")]
    if len(columns) != 1 or len(columns[0]) < 8:
        raise ValueError("invalid_vcf_header")
    columns = columns[0]
    if len(columns) > 8 and (columns[8] != "FORMAT" or len(columns) < 10):
        raise ValueError("invalid_vcf_sample_columns")
    return {"formats": formats, "samples": columns[9:],
            "references": re.findall(r"^##reference=(.+)$", header, re.M),
            "contigs": re.findall(r"^##contig=<ID=([^,>]+)", header, re.M)}


def _numeric(value):
    try:
        result = float(value)
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) and result >= 0 else None


def audit_records(model, records, sample_index=0):
    spec = validate_model_spec(model)
    by_position = defaultdict(list)
    for line in records.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) <= 9 + sample_index:
            raise ValueError("malformed_personal_vcf_row")
        by_position[(fields[0].removeprefix("chr"), fields[1])].append(fields)
    counts = Counter()
    for locus in spec["loci"]:
        chrom, pos, ref, alt = locus["variant_id"].split(":")
        rows = by_position.get((chrom.removeprefix("chr"), pos), [])
        if not rows:
            counts["position_absent_not_reference_genotype"] += 1
            continue
        counts["positions_present"] += 1
        exact = [r for r in rows if r[3].upper() == ref and r[4].upper() == alt]
        if not exact:
            counts["exact_alleles_unavailable"] += 1
            continue
        if len(rows) != 1:
            counts["multiple_records_require_review"] += 1
            continue
        counts["exact_biallelic_records"] += 1
        row = exact[0]
        keys, values = row[8].split(":"), row[9 + sample_index].split(":")
        if len(keys) != len(values) or len(set(keys)) != len(keys):
            counts["malformed_format"] += 1
            continue
        call = dict(zip(keys, values))
        failures = []
        if call.get("GT") not in {"0/0", "0/1", "1/0", "1/1", "0|0", "0|1", "1|0", "1|1"}:
            failures.append("missing_or_invalid_diploid_gt")
        for field, limit, label in (("DP", spec["input_qc_policy"]["min_depth"], "depth"),
                                    ("GQ", spec["input_qc_policy"]["min_gq"], "gq")):
            number = _numeric(call.get(field))
            if number is None:
                failures.append("missing_personal_" + label)
            elif number < limit:
                failures.append(label + "_below_threshold")
        if row[6] != spec["input_qc_policy"]["filter"]:
            failures.append("filter_not_pass")
        if failures:
            counts.update(failures)
        else:
            counts["records_meeting_format_qc"] += 1
    qualified = counts["records_meeting_format_qc"]
    return {"condition_id": spec["condition_id"], "model_id": spec["model_id"],
            "model_loci": len(spec["loci"]), "records_meeting_format_qc": qualified,
            "all_loci_meet_format_qc": qualified == len(spec["loci"]),
            "counts": dict(counts), "score_computed": False,
            "provenance_build_and_identity_admitted": False}


def audit_vcf(vcf, models, *, bcftools="bcftools", expected_sample_id=None):
    # Index/contig failures are hard failures, never empty availability results.
    header = inspect_header(subprocess.run([bcftools, "view", "-h", str(vcf)],
        check=True, capture_output=True, text=True, timeout=60).stdout)
    if len(header["samples"]) != 1:
        raise ValueError("audit_requires_one_explicit_personal_sample")
    positions = set()
    for model in models:
        for locus in validate_model_spec(model)["loci"]:
            chrom, pos, _, _ = locus["variant_id"].split(":")
            if chrom in header["contigs"]:
                actual = chrom
            elif "chr" + chrom in header["contigs"]:
                actual = "chr" + chrom
            else:
                raise ValueError("model_contig_missing_from_vcf_header")
            positions.add((actual, int(pos)))
    with tempfile.TemporaryDirectory(prefix="vcf_availability_") as directory:
        bed = Path(directory) / "positions.bed"
        bed.write_text("".join(f"{chrom}\t{pos-1}\t{pos}\n" for chrom, pos in sorted(positions)))
        records = subprocess.run([bcftools, "view", "-H", "-R", str(bed), str(vcf)],
            check=True, capture_output=True, text=True, timeout=120).stdout
    return {"schema_version": "individual-vcf-availability-audit-v1",
            "personal_sample_columns": len(header["samples"]),
            "sample_label_matches_expected_id": header["samples"][0] == expected_sample_id,
            "format_fields": header["formats"],
            "missing_required_format_declarations": sorted({"GT", "DP", "GQ"} - set(header["formats"])),
            "conditions": [audit_records(model, records) for model in models],
            "background_status": "deferred_by_request", "allow_user_delivery": False,
            "genotypes_included": False, "individual_scores_or_percentiles_included": False,
            "sample_identifiers_included": False,
            "note": "Availability audit only; build, reference and source identity still require binding."}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--model", required=True, action="append", type=Path)
    parser.add_argument("--expected-sample-id")
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    os.umask(0o077)
    report = audit_vcf(args.vcf, [json.loads(p.read_text()) for p in args.model],
                       bcftools=args.bcftools, expected_sample_id=args.expected_sample_id)
    with args.output.open("x") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=2)
    print(json.dumps(report, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
