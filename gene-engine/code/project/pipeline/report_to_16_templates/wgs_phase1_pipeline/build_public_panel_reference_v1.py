"""Research reference from exact public phased GTs; never fabricate DP or GQ.

Input grain is public sample x fixed model locus. All loci must exist exactly
once in one panel release; a missing/invalid call excludes the entire member.
This is an observed hard-call distribution, not clinical or ancestry validation.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

from audit_pgs_public_panel_v1 import exact_panel_match, panel_reference_header, population_map, phased_allele_counts
from disease_algorithm_kernel_v1 import validate_model_spec
from pgs_exact_arithmetic_v1 import EXACT_METHOD, exact_additive_score, parse_exact_score
from pgs_reference_distribution_v1 import (
    PUBLIC_PANEL_METHOD, SCHEMA, SCOPE, ReferenceDistributionError, _moments,
    canonical_digest, model_binding, text, validate_reference_distribution,
)
from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write
from fetch_public_pgs_panel_v1 import RELEASES


def reviewed_release_policy(fetch, quality_text):
    configs = [(key, config) for key, config in RELEASES.items() if config["version"] == fetch["reference_version"]]
    if len(configs) != 1:
        raise ValueError("unreviewed_panel_release")
    key, config = configs[0]
    if (fetch["source_collection_url"] != config["base"] or
        Path(fetch["release_quality_document_path"]).name != config["document"]):
        raise ValueError("release_source_or_document_mismatch")
    statements = {
        "2022": ["Filtering criteria applied prior to phasing to all variant types:", "FILTER=PASS."],
        "2019": ["calling directly against GRCh38", "restricted to biallelic SNVs and INDELs", "phasing"],
        "phase3_2021": ["CrossMap", "0.5.4", "multiple hits", "REF allele matches ALT allele"],
    }[key]
    if any(statement not in quality_text for statement in statements):
        raise ValueError("release_quality_statement_not_verified")
    return {"release": key, "document": config["document"],
            "allow_filter_dot": key == "2022", "accepted_filters": ["PASS", "."] if key == "2022" else ["PASS"]}


def reviewed_panel_header(header, chrom, expected_length, release, records):
    """Resolve the documented official phase3 header/data prefix discrepancy.

    Preserve every record, coordinate and allele. The original unprefixed header
    must prove the same fixed GRCh38 contig length. Only a bare auto-added chr
    declaration may be omitted from the metadata check, not conflicting lengths.
    """
    if release != "phase3_2021":
        return panel_reference_header(header, chrom, expected_length)
    if not records or {row[0] for row in records} != {chrom}:
        raise ValueError("official_phase3_record_contig_mismatch")
    source_header = "\n".join(line for line in header.splitlines() if line != f"##contig=<ID={chrom}>")
    result = panel_reference_header(source_header, chrom, expected_length)
    if result["panel_contig_name"] != chrom.removeprefix("chr") or not result["contig_length_verified"]:
        raise ValueError("official_phase3_prefix_proof_missing")
    return {**result, "active_record_contig_name": chrom,
            "source_header_data_prefix_mismatch": True, "coordinates_or_genotypes_rewritten": False}


def require_scoring_scope(fetch, availability_only=False):
    if not availability_only and (fetch.get("all_model_targets_selected") is False or
                                   fetch.get("all_model_chromosomes_selected") is False):
        raise ValueError("bounded_probe_cannot_build_reference")


def inspect_panel_targets(spec, panels, metadata):
    """Audit every target even when one ambiguous/absent target blocks scoring."""
    targets = {row["variant_id"]: {"variant_id": row["variant_id"], "exact_records": 0,
        "same_position_biallelic_records": 0, "multiallelic_target_records": 0,
        "observed_same_position_alleles": [], "exact_record_filter_counts": {}, "aggregate_calls": []}
        for row in validate_model_spec(spec)["loci"]}
    for panel in panels:
        selected = [i for i, name in enumerate(panel["samples"]) if name in metadata and metadata[name][1] == "EAS"]
        for fields in panel["records"]:
            if len(fields) != 9+len(panel["samples"]):
                raise ValueError("panel_sample_column_count_mismatch")
            for key, row in targets.items():
                c, pos, ref, alt = key.split(":")
                if fields[0].removeprefix("chr") != c or fields[1] != pos:
                    continue
                pair = {"REF": fields[3], "ALT": fields[4]}
                if pair not in row["observed_same_position_alleles"]:
                    row["observed_same_position_alleles"].append(pair)
                row["same_position_biallelic_records"] += fields[3] == ref and bool(re.fullmatch(r"[ACGT]+", fields[4]))
                row["multiallelic_target_records"] += fields[3] == ref and "," in fields[4] and alt in fields[4].split(",")
                if exact_panel_match(fields, key):
                    row["exact_records"] += 1
                    row["exact_record_filter_counts"][fields[6]] = row["exact_record_filter_counts"].get(fields[6], 0)+1
                    row["aggregate_calls"].append(phased_allele_counts(fields, selected))
    for row in targets.values():
        row["status"] = ("ambiguous_multiallelic_representation" if row["multiallelic_target_records"] else
            "duplicate_or_split_same_position" if row["same_position_biallelic_records"] > 1 else
            "exact_target_present" if row["exact_records"] == 1 else "exact_target_absent")
    rows = list(targets.values())
    return {"model_target_count": len(rows), "status_counts": dict(Counter(row["status"] for row in rows)),
            "exact_targets_present": sum(row["exact_records"] == 1 for row in rows), "targets": rows,
            "sample_names_or_genotypes_exported": False, "partial_score_generated": False}


def scope_availability_to_fetch(availability, fetch):
    """Do not call unqueried loci absent when a download was a bounded probe."""
    regions = []
    for subset in fetch["subsets"]:
        for value in subset["regions"].split(","):
            match = re.fullmatch(r"(?:chr)?([0-9]+):([0-9]+)-([0-9]+)", value)
            if not match or match[1] != subset["chromosome"] or not 1 <= int(match[2]) <= int(match[3]):
                raise ValueError("invalid_fetch_regions")
            regions.append((match[1], int(match[2]), int(match[3])))
    rows = [row for row in availability["targets"] if any(
        row["variant_id"].split(":")[0] == chrom and start <= int(row["variant_id"].split(":")[1]) <= end
        for chrom, start, end in regions)]
    if not rows:
        raise ValueError("no_model_targets_in_fetch_regions")
    return {**availability, "targets": rows, "audited_target_count": len(rows),
        "model_targets_outside_audited_windows": availability["model_target_count"]-len(rows),
        "status_counts": dict(Counter(row["status"] for row in rows)),
        "exact_targets_present": sum(row["exact_records"] == 1 for row in rows),
        "scope": "downloaded_windows_availability_only_no_scores"}


def score_panel_records(spec, panels, metadata, *, super_population="EAS", allow_release_filter_dot=False, exact_decimal=False):
    """Pure validated arithmetic; returns aggregate results, never member calls."""
    model = validate_model_spec(spec)
    if model["result_type"] != "research_raw_score" or model["model_status"] not in {"research_only", "approved"}:
        raise ValueError("public_panel_model_not_research_raw_score")
    if not (model["evidence"].get("research_use_authorized") is True or model["evidence"].get("license_cleared") is True):
        raise ValueError("public_panel_model_research_use_not_authorized")
    if model["genome_build"] != "GRCh38":
        raise ValueError("unsupported_public_panel_model_build")
    loci = {row["variant_id"]: row for row in model["loci"]}
    matches = {key: [] for key in loci}
    roster = None
    selected = None
    population_counts = None
    content_hash = hashlib.sha256()
    filters = Counter()
    positions = Counter()
    for panel in panels:
        names = panel["samples"]
        if not names or any(not isinstance(name, str) or not name for name in names) or len(set(names)) != len(names):
            raise ValueError("missing_or_duplicate_panel_samples")
        if roster is None:
            roster = set(names)
            selected = sorted(name for name in names if name in metadata and metadata[name][1] == super_population)
            population_counts = Counter(metadata[name][0] for name in selected)
        elif set(names) != roster:
            raise ValueError("panel_sample_roster_mismatch")
        indices = [names.index(name) for name in selected]
        for fields in panel["records"]:
            if len(fields) != 9 + len(names):
                raise ValueError("panel_sample_column_count_mismatch")
            for key, locus in loci.items():
                c, pos, ref, alt = key.split(":")
                same_position = fields[0].removeprefix("chr") == c and fields[1] == pos
                if same_position and fields[3] == ref and re.fullmatch(r"[ACGT]+", fields[4]):
                    positions[key] += 1
                if same_position and fields[3] == ref and "," in fields[4] and alt in fields[4].split(","):
                    raise ValueError("multiallelic_target_requires_review")
                if not exact_panel_match(fields, key):
                    continue
                if fields[6] != "PASS" and not (allow_release_filter_dot is True and fields[6] == "."):
                    raise ValueError("panel_target_filter_not_pass")
                filters[fields[6]] += 1
                formats = fields[8].split(":")
                if formats.count("GT") != 1 or len(formats) != len(set(formats)):
                    raise ValueError("missing_or_ambiguous_panel_GT_field")
                gi = formats.index("GT")
                calls = []
                for index in indices:
                    values = fields[9 + index].split(":")
                    gt = values[gi] if gi < len(values) else "."
                    if "." in gt:
                        calls.append((None, "missing_GT"))
                    elif not re.fullmatch(r"[01]\|[01]", gt):
                        calls.append((None, "unsupported_or_unphased_GT"))
                    else:
                        # Direction is exact REF/ALT, including negative weights.
                        code = "0" if locus["effect_allele"] == ref else "1"
                        calls.append((gt.count(code), None))
                matches[key].append(calls)
                content_hash.update(canonical_digest({"variant_id": key, "members": selected, "calls": calls}).encode())
    availability = {key: len(rows) for key, rows in matches.items()}
    if any(count > 1 for count in positions.values()):
        raise ValueError("multiple_same_position_biallelic_records_require_review")
    if any(count != 1 for count in availability.values()):
        error = ValueError("model_targets_missing_or_duplicate")
        error.availability = availability
        raise error
    if not selected:
        raise ValueError("no_metadata_selected_reference_members")
    scores = []
    exact_scores = []
    exclusions = Counter()
    for i in range(len(selected)):
        reasons = sorted({matches[key][0][i][1] for key in loci if matches[key][0][i][1] is not None})
        if reasons:
            exclusions[";".join(reasons)] += 1
            continue
        scores.append(math.fsum(locus["weight"] * matches[key][0][i][0] for key, locus in loci.items()))
        if exact_decimal:
            exact_scores.append(exact_additive_score(model, {key: matches[key][0][i][0] for key in loci}))
    if len(scores) < 2:
        raise ValueError("insufficient_complete_public_reference_members")
    scores.sort()
    mean, sd = _moments(scores)
    result = {"scores_sorted": scores, "mean": mean, "population_sd": sd,
            "input_count": len(selected), "sample_count": len(scores),
            "excluded_count": len(selected) - len(scores), "excluded_reason_counts": dict(sorted(exclusions.items())),
            "input_manifest_sha256": content_hash.hexdigest(),
            "panel_sample_count": len(roster), "metadata_unmapped_count": sum(name not in metadata for name in roster),
            "selected_population_counts": dict(sorted(population_counts.items())),
            "complete_locus_count": len(loci), "target_exact_record_counts": availability,
            "target_record_filter_counts": dict(filters),
            "sample_roster_sha256": canonical_digest(sorted(selected))}
    if exact_decimal:
        result["ranking_score_method"] = EXACT_METHOD
        result["scores_exact_decimal_sorted"] = sorted(exact_scores, key=parse_exact_score)
    return result


def make_public_reference(spec, aggregate, *, population_label, source, provenance):
    """Seal reviewed panel checks; external digest must still be pinned by caller."""
    fields = ("scores_sorted", "mean", "population_sd", "input_count", "sample_count", "excluded_count", "excluded_reason_counts", "input_manifest_sha256")
    asset = {"schema_version": SCHEMA, "scope": SCOPE, "binding": model_binding(spec),
             "population_label": text(population_label, "population_label"),
             "source": {field: text(source.get(field), field) for field in (
                 "reference_id", "reference_version", "source_reference", "population_selection_reference")},
             "input_kind": "public_reference", "synthetic": False,
             "reference_input_method": PUBLIC_PANEL_METHOD, "public_panel_qc": provenance,
             "percentile_method": "empirical_midrank", "normal_cdf_used": False,
             "clinical_calibration_evaluated": False, **{field: aggregate[field] for field in fields}}
    if aggregate.get("ranking_score_method") == EXACT_METHOD:
        asset["ranking_score_method"] = EXACT_METHOD
        asset["scores_exact_decimal_sorted"] = aggregate["scores_exact_decimal_sorted"]
    asset["asset_sha256"] = canonical_digest(asset)
    return validate_reference_distribution(spec, asset, expected_sha256=asset["asset_sha256"], population_label=population_label)


def run(args):
    output = args.output_dir.resolve()
    output.mkdir(mode=0o700, parents=True, exist_ok=False)
    spec = json.loads(args.model.read_text())
    fetch = json.loads(args.fetch_manifest.read_text())
    require_scoring_scope(fetch, getattr(args, "availability_only", False))
    if fetch["model_file_sha256"] != file_sha256(args.model):
        raise ValueError("fetch_model_file_mismatch")
    quality_document = Path(fetch["release_quality_document_path"])
    if file_sha256(quality_document) != fetch["release_quality_document_sha256"]:
        raise ValueError("release_quality_document_hash_mismatch")
    # This named release explicitly documents filtering before phasing. Its
    # exported '.' is preserved, never relabelled PASS or inherited by targets.
    quality_text = (subprocess.check_output(["pdftotext", str(quality_document), "-"], text=True)
                    if quality_document.suffix == ".pdf" else quality_document.read_text())
    release_policy = reviewed_release_policy(fetch, quality_text)
    digest = file_sha256(args.reference)
    if digest != spec["source_provenance"]["reference_sha256"]:
        raise ValueError("model_reference_fasta_hash_mismatch")
    lengths = {row[0]: int(row[1]) for row in (line.split() for line in Path(str(args.reference) + ".fai").read_text().splitlines())}
    metadata = population_map(args.population_metadata.read_text())
    panels = []
    headers = []
    for subset in fetch["subsets"]:
        path = Path(subset["subset_path"])
        for key, file in (("subset_sha256", path), ("subset_index_sha256", Path(str(path) + ".tbi"))):
            if file_sha256(file) != subset[key]:
                raise ValueError("public_subset_hash_mismatch")
        if subset["source_index_md5_verified"] is not True:
            raise ValueError("unchecked_panel_source_index")
        header = subprocess.check_output(["bcftools", "view", "-h", str(path)], text=True)
        chrom = "chr" + subset["chromosome"]
        names = next(line for line in header.splitlines() if line.startswith("#CHROM\t")).split("\t")[9:]
        records = [line.split("\t") for line in subprocess.check_output(["bcftools", "view", "-H", str(path)], text=True).splitlines()]
        if not records:
            raise ValueError("empty_panel_subset")
        headers.append(reviewed_panel_header(header, chrom, lengths.get(chrom), release_policy["release"], records))
        panels.append({"samples": names, "records": records})
    for locus in spec["loci"]:
        c, p, ref, _ = locus["variant_id"].split(":")
        sequence = subprocess.check_output(["samtools", "faidx", str(args.reference), f"chr{c}:{p}-{int(p)+len(ref)-1}"], text=True)
        if "".join(sequence.splitlines()[1:]).upper() != ref:
            raise ValueError("target_REF_does_not_match_fixed_fasta")
    try:
        availability = {**inspect_panel_targets(spec, panels, metadata),
            "condition_id": spec["condition_id"], "model_id": spec["model_id"],
            "model_file_sha256": file_sha256(args.model), "reference_fasta_sha256": digest,
            "fetch_manifest_sha256": file_sha256(args.fetch_manifest),
            "population_metadata_sha256": file_sha256(args.population_metadata),
            "reference_version": fetch["reference_version"], "source_collection_url": fetch["source_collection_url"]}
        if getattr(args, "availability_only", False):
            availability = scope_availability_to_fetch(availability, fetch)
        _atomic_write(output / "target.availability.json", availability)
        if getattr(args, "availability_only", False):
            print(json.dumps({"status": "bounded_availability_audited_no_scores", "audited_targets": availability["audited_target_count"],
                              "exact_targets_present": availability["exact_targets_present"]}))
            return
        aggregate = score_panel_records(spec, panels, metadata, allow_release_filter_dot=release_policy["allow_filter_dot"],
                                       exact_decimal=getattr(args, "exact_decimal_ranking", False))
    except ValueError as error:
        _atomic_write(output / "availability.failure.json", {"status": "reference_not_built", "reason": str(error), "exact_record_counts": getattr(error, "availability", {}), "partial_score_generated": False})
        raise
    quality = {"reference_fasta_sha256": digest, "model_file_sha256": file_sha256(args.model),
               "population_metadata_sha256": file_sha256(args.population_metadata), "fetch_manifest_sha256": file_sha256(args.fetch_manifest),
               "all_model_loci_exact": True, "target_ref_verified": True, "sample_roster_consistent": True,
               "all_source_indices_checksum_verified": True, "complete_locus_count": aggregate["complete_locus_count"],
               "dp_gq_fabricated": False, "source_method_equivalence_verified": False, "relationship_filter_evaluated": False,
               "release_quality_document_sha256": fetch["release_quality_document_sha256"],
               "accepted_release_filters": release_policy["accepted_filters"], "filter_dot_relabelled_as_PASS": False,
               "target_record_filter_counts": aggregate["target_record_filter_counts"],
               "release_quality_reference": fetch["source_collection_url"] + release_policy["document"]}
    release = release_policy["release"]
    if release == "phase3_2021":
        quality["source_official_coordinate_conversion"] = "NYGC_CrossMap_0.5.4_GRCh37_to_GRCh38"
        quality["coordinate_conversion_performed_by_us"] = False
        quality["source_header_data_prefix_mismatch_recorded"] = True
    asset = make_public_reference(spec, aggregate, population_label=f"1000G_phase3_metadata_EAS_{release}_hardcalls",
        source={"reference_id": {"2022": "1000G-high-coverage-phase3-metadata-EAS", "2019": "1000G-GRCh38-direct-2019-phase3-metadata-EAS",
                                 "phase3_2021": "1000G-phase3-NYGC-CrossMap-2021-EAS"}[release], "reference_version": fetch["reference_version"],
                "source_reference": fetch["source_collection_url"], "population_selection_reference": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"}, provenance=quality)
    _atomic_write(output / "reference.distribution.json", asset)
    _atomic_write(output / "reference.audit.json", {"status": "reference_built_research_only", "condition_id": spec["condition_id"],
        "model_id": spec["model_id"], "reference_sha256": asset["asset_sha256"], "aggregate": {key: value for key, value in aggregate.items() if key not in {"scores_sorted", "scores_exact_decimal_sorted"}},
        "quality": quality, "headers": headers, "sample_names_or_genotypes_exported": False,
        "tier": None, "absolute_risk": None, "current_diagnosis": None})
    print(json.dumps({"status": "reference_built_research_only", "loci": aggregate["complete_locus_count"], "reference_count": asset["sample_count"]}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("model", "fetch-manifest", "reference", "population-metadata", "output-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--exact-decimal-ranking", action="store_true", help="Preserve full stored coefficient precision for empirical ranking.")
    parser.add_argument("--availability-only", action="store_true", help="Audit only targets in downloaded windows, never create scores or a reference.")
    run(parser.parse_args())
