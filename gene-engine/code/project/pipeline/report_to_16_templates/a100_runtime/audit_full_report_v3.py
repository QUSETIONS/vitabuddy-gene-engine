"""Stream a full VitaBuddy rich report and emit aggregate annotation statistics.

This is a research audit, not a clinical variant classifier. No variant-level
or patient-identifying data are written to stdout.
"""

from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import subprocess


FIELDS = {
    "ClinVar_Significance", "ClinVar_ReviewStatus", "Filter", "Genotype",
    "AF", "AF_eas", "PopulationFrequencySource", "GeneSymbol",
    "CHROM", "POS", "REF", "ALT",
    "ID", "ClinVar_Disease", "ClinVar_DiseaseIDs", "ReadDepth", "CallQuality",
}
PATHOGENIC_LABELS = {"pathogenic", "likely_pathogenic"}


def allele_balance_review_flag(genotype: str | None, ref_count: int, alt_count: int) -> bool:
    """Exploratory heterozygous SNV flag; never a clinical genotype decision."""
    if genotype not in {"0/1", "1/0", "0|1", "1|0"}:
        return False
    total = ref_count + alt_count
    return total >= 10 and (alt_count / total < 0.20 or alt_count / total > 0.80)


def pileup_base_counts(bases: str, reference: str, alternate: str) -> dict[str, int]:
    """Count SNV observations in samtools pileup's read-bases column."""
    counts: Counter[str] = Counter()
    index = 0
    while index < len(bases):
        base = bases[index]
        if base == "^":
            index += 2  # next character encodes mapping quality, not a base
        elif base == "$":
            index += 1
        elif base in "+-":
            index += 1
            number_end = index
            while number_end < len(bases) and bases[number_end].isdigit():
                number_end += 1
            if number_end == index:
                raise ValueError("pileup indel has no length")
            index = number_end + int(bases[index:number_end])
        elif base in ".,":
            counts["ref_forward" if base == "." else "ref_reverse"] += 1
            index += 1
        elif base.upper() in "ACGTN":
            if base.upper() == alternate.upper():
                counts["alt_forward" if base.isupper() else "alt_reverse"] += 1
            elif base.upper() == reference.upper():
                counts["ref_forward" if base.isupper() else "ref_reverse"] += 1
            else:
                counts["other_base"] += 1
            index += 1
        else:
            # deletion placeholders or reference skips are not SNV support.
            counts["other_symbol"] += 1
            index += 1
    return dict(counts)


def probe_bam_candidates(
    candidate_keys: set[tuple], bam_path: Path, reference_path: Path, samtools: Path,
    candidate_records: dict[tuple, dict] | None = None,
) -> dict:
    """Independent read-level screen; never a clinical confirmation or PASS gate."""
    summary = Counter()
    for chrom, position, ref, alt in sorted(candidate_keys):
        if len(ref) != 1 or len(alt) != 1 or alt.upper() not in "ACGT":
            summary["indel_or_multiallelic_not_probed"] += 1
            if candidate_records is not None:
                candidate_records[(chrom, position, ref, alt)]["pileup"] = {"status": "not_probed_non_snv"}
            continue
        command = [
            str(samtools), "mpileup", "-f", str(reference_path),
            "-r", f"{chrom}:{position}-{position}", "-q", "20", "-Q", "20", str(bam_path),
        ]
        try:
            result = subprocess.run(command, capture_output=True, text=True, timeout=30, check=True)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError):
            summary["probe_error"] += 1
            if candidate_records is not None:
                candidate_records[(chrom, position, ref, alt)]["pileup"] = {"status": "probe_error"}
            continue
        rows = [line.split("\t") for line in result.stdout.splitlines() if line]
        if len(rows) != 1 or len(rows[0]) < 5:
            summary["no_usable_pileup_row"] += 1
            if candidate_records is not None:
                candidate_records[(chrom, position, ref, alt)]["pileup"] = {"status": "no_usable_row"}
            continue
        row = rows[0]
        summary["snv_probed"] += 1
        if row[2].upper() != ref.upper():
            summary["reference_base_mismatch"] += 1
            if candidate_records is not None:
                candidate_records[(chrom, position, ref, alt)]["pileup"] = {"status": "reference_base_mismatch"}
            continue
        observed = pileup_base_counts(row[4], ref, alt)
        alt_count = observed.get("alt_forward", 0) + observed.get("alt_reverse", 0)
        ref_count = observed.get("ref_forward", 0) + observed.get("ref_reverse", 0)
        if candidate_records is not None:
            candidate_records[(chrom, position, ref, alt)]["pileup"] = {
                "status": "observed_not_confirmed", "depth_mq20_bq20": int(row[3]),
                "alt_fraction_ref_alt_only": round(alt_count / (alt_count + ref_count), 4)
                if alt_count + ref_count else None,
                "alt_forward": observed.get("alt_forward", 0),
                "alt_reverse": observed.get("alt_reverse", 0),
                "ref_forward": observed.get("ref_forward", 0),
                "ref_reverse": observed.get("ref_reverse", 0),
            }
        if int(row[3]) < 10:
            summary["pileup_depth_below_10"] += 1
        if alt_count == 0:
            summary["zero_alt_observations"] += 1
        elif not observed.get("alt_forward") or not observed.get("alt_reverse"):
            summary["alt_on_one_strand_only"] += 1
        if alt_count + ref_count != int(row[3]):
            summary["pileup_non_ref_alt_symbols_present"] += 1
    return {
        "scope": "SNV screen only; samtools mpileup minimum mapping/base quality 20; not clinical validation",
        "counts": dict(summary),
    }


def audit(
    path: Path, vcf_path: Path | None = None, *, bam_path: Path | None = None,
    reference_path: Path | None = None, samtools: Path | None = None,
    review_output: Path | None = None,
) -> dict:
    counts = Counter()
    significance = Counter()
    review = Counter()
    filters = Counter()
    sources = Counter()
    candidate_reviews = Counter()
    candidate_keys = set()
    candidate_records: dict[tuple, dict] = {}
    in_variants = False
    record: dict = {}

    def consume() -> None:
        if not record:
            return
        counts["report_variant_records"] += 1
        sig = str(record.get("ClinVar_Significance") or "").strip().lower()
        rev = str(record.get("ClinVar_ReviewStatus") or "").strip().lower()
        filt = str(record.get("Filter") or "")
        significance[sig or "missing"] += 1
        review[rev or "missing"] += 1
        filters[filt or "missing"] += 1
        sources[str(record.get("PopulationFrequencySource") or "missing")] += 1
        if record.get("AF_eas") is None:
            counts["af_eas_missing"] += 1
        if not record.get("GeneSymbol"):
            counts["gene_symbol_missing"] += 1
        if sig in PATHOGENIC_LABELS:
            counts["exact_p_lp_annotations"] += 1
            key = tuple(record.get(field) for field in ("CHROM", "POS", "REF", "ALT"))
            candidate_keys.add(key)
            candidate_records[key] = {
                "variant": {field: record.get(field) for field in ("CHROM", "POS", "REF", "ALT", "ID")},
                "gene": record.get("GeneSymbol"),
                "genotype": record.get("Genotype"),
                "clinvar": {field: record.get(field) for field in (
                    "ClinVar_Significance", "ClinVar_Disease", "ClinVar_DiseaseIDs", "ClinVar_ReviewStatus"
                )},
                "frequency": {field: record.get(field) for field in ("AF", "AF_eas", "PopulationFrequencySource")},
                "rich_report_quality": {field: record.get(field) for field in ("Filter", "CallQuality", "ReadDepth")},
            }
            candidate_reviews[rev or "missing"] += 1
            if record.get("AF_eas") is None:
                counts["p_lp_af_eas_missing"] += 1
            if rev in {"reviewed_by_expert_panel", "practice_guideline"}:
                counts["p_lp_expert_or_guideline_annotation"] += 1
            if rev in {"criteria_provided,_multiple_submitters,_no_conflicts", "criteria_provided_multiple_submitters_no_conflicts"}:
                counts["p_lp_multi_submitter_annotation"] += 1
        elif "pathogenic" in sig:
            counts["other_pathogenic_text_annotations"] += 1
        record.clear()

    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if not in_variants:
                if line == '  "variants": [\n':
                    in_variants = True
                continue
            if line == "  ]\n":
                consume()
                break
            if line in {"    },\n", "    }\n"}:
                consume()
                continue
            if not line.startswith('      "'):
                continue
            separator = line.find('": ', 7)
            if separator < 0:
                continue
            key = line[7:separator]
            if key in FIELDS:
                value = line[separator + 3:].rstrip().rstrip(",")
                record[key] = json.loads(value)
    if not in_variants:
        raise ValueError("variants array not found")
    result = {
        "audit_scope": "annotation inventory only; no clinical validation or personal risk estimate",
        "counts": dict(counts),
        "significance": dict(significance.most_common(25)),
        "p_lp_review_status": dict(candidate_reviews),
        "filter": dict(filters),
        "population_frequency_source": dict(sources),
    }
    if vcf_path is not None:
        vcf_filters = Counter()
        candidate_filters = Counter()
        candidate_qual_below_20 = 0
        candidate_depth_below_10 = 0
        candidate_missing_depth = 0
        candidate_vcf_het_balance_flags = 0
        found = set()
        with gzip.open(vcf_path, "rt") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t", 8)
                if len(fields) < 8:
                    continue
                chrom, pos, _, ref, alt, qual, filter_label, info = fields[:8]
                vcf_filters[filter_label] += 1
                key = (chrom, int(pos), ref, alt)
                if key not in candidate_keys:
                    continue
                found.add(key)
                candidate_filters[filter_label] += 1
                if key in candidate_records:
                    dp4_text = next((entry[4:] for entry in info.split(";") if entry.startswith("DP4=")), None)
                    dp4 = None
                    if dp4_text is not None:
                        try:
                            parsed = [int(value) for value in dp4_text.split(",")]
                            if len(parsed) == 4 and all(value >= 0 for value in parsed):
                                dp4 = parsed
                        except ValueError:
                            pass
                    ref_count = sum(dp4[:2]) if dp4 is not None else 0
                    alt_count = sum(dp4[2:]) if dp4 is not None else 0
                    if dp4 is not None and allele_balance_review_flag(
                        candidate_records[key].get("genotype"), ref_count, alt_count
                    ):
                        candidate_vcf_het_balance_flags += 1
                    candidate_records[key]["source_vcf_quality"] = {
                        "filter": filter_label, "qual": None if qual == "." else float(qual),
                        "info_depth": next((int(entry[3:]) for entry in info.split(";") if entry.startswith("DP=")), None),
                        "dp4_ref_forward_reverse_alt_forward_reverse": dp4,
                        "dp4_alt_fraction_ref_alt_only": round(alt_count / (alt_count + ref_count), 4)
                        if dp4 is not None and alt_count + ref_count else None,
                    }
                if qual == "." or float(qual) < 20:
                    candidate_qual_below_20 += 1
                depth = next((entry[3:] for entry in info.split(";") if entry.startswith("DP=")), None)
                if depth is None:
                    candidate_missing_depth += 1
                elif int(depth) < 10:
                    candidate_depth_below_10 += 1
        result["vcf_quality_crosscheck"] = {
            "all_vcf_filter": dict(vcf_filters),
            "p_lp_matched_in_vcf": len(found),
            "p_lp_filter": dict(candidate_filters),
            "p_lp_qual_missing_or_below_20": candidate_qual_below_20,
            "p_lp_depth_below_10": candidate_depth_below_10,
            "p_lp_depth_missing": candidate_missing_depth,
            "p_lp_heterozygous_dp4_allele_balance_review_flags": candidate_vcf_het_balance_flags,
        }
    if bam_path is not None:
        if reference_path is None or samtools is None:
            raise ValueError("--bam requires --reference and --samtools")
        result["bam_candidate_screen"] = probe_bam_candidates(
            candidate_keys, bam_path, reference_path, samtools, candidate_records
        )
    if review_output is not None:
        if vcf_path is None or bam_path is None:
            raise ValueError("review output requires both VCF and BAM crosschecks")
        queue = []
        flag_counts = Counter()
        for key in sorted(candidate_records):
            item = candidate_records[key]
            source_qc = item.get("source_vcf_quality", {})
            pileup = item.get("pileup", {})
            flags = []
            if source_qc.get("filter") != "PASS":
                flags.append("vcf_filter_not_pass")
            if source_qc.get("qual") is None or source_qc["qual"] < 20:
                flags.append("site_qual_below_20_or_missing_exploratory")
            if source_qc.get("info_depth") is None or source_qc["info_depth"] < 10:
                flags.append("info_depth_below_10_or_missing_exploratory")
            dp4 = source_qc.get("dp4_ref_forward_reverse_alt_forward_reverse")
            if dp4 is not None and allele_balance_review_flag(item.get("genotype"), sum(dp4[:2]), sum(dp4[2:])):
                flags.append("vcf_heterozygous_dp4_allele_balance_outside_0.20_0.80_exploratory")
            if pileup.get("status") != "observed_not_confirmed":
                flags.append("pileup_not_observed")
            else:
                if pileup["depth_mq20_bq20"] < 10:
                    flags.append("pileup_depth_below_10_exploratory")
                if pileup["alt_forward"] + pileup["alt_reverse"] == 0:
                    flags.append("zero_alt_pileup")
                elif not pileup["alt_forward"] or not pileup["alt_reverse"]:
                    flags.append("alt_one_strand_only_exploratory")
                if allele_balance_review_flag(
                    item.get("genotype"), pileup["ref_forward"] + pileup["ref_reverse"],
                    pileup["alt_forward"] + pileup["alt_reverse"],
                ):
                    flags.append("pileup_heterozygous_allele_balance_outside_0.20_0.80_exploratory")
            item["technical_flags"] = flags
            flag_counts.update(flags)
            item["finding_status"] = "annotation_candidate_not_clinically_interpreted"
            item["review_needed"] = [
                "validated_variant_call_qc", "condition_concordance", "gene_disease_validity",
                "inheritance_and_phase", "clinical_review", "independent_confirmation_if_indicated",
            ]
            queue.append(item)
        payload = {
            "purpose": "restricted clinical review queue; not a report and not for frontend upload",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "source_report": str(path), "source_vcf": str(vcf_path), "source_bam": str(bam_path),
            "candidate_count": len(queue), "candidates": queue,
            "allele_balance_screen_scope": "Heterozygous SNV with >=10 ref+alt reads; 0.20-0.80 is an exploratory review range, not a validated pass/fail threshold",
        }
        review_output.parent.mkdir(mode=0o700, exist_ok=True)
        descriptor = os.open(review_output, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, ensure_ascii=False, indent=2)
            handle.write("\n")
        result["restricted_review_queue"] = {
            "path": str(review_output), "candidate_count": len(queue), "not_for_upload": True,
            "technical_flag_counts": dict(flag_counts),
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("report", type=Path)
    parser.add_argument("--vcf", type=Path)
    parser.add_argument("--bam", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--samtools", type=Path)
    parser.add_argument("--review-output", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(
        args.report, args.vcf, bam_path=args.bam, reference_path=args.reference,
        samtools=args.samtools, review_output=args.review_output,
    ), ensure_ascii=False, indent=2))
