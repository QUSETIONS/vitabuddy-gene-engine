"""Audit public phased-panel target availability; never impute or score people.

An overlapping symbolic SV is not the requested SNP. An absent panel allele
must not become a reference genotype. Nearby marker counts are not LD evidence
or an accuracy validation. Public sample genotype strings stay in process memory.
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
import os
from pathlib import Path
import re
import subprocess

from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write


def population_map(text):
    lines = [line.split() for line in text.splitlines() if line.strip()]
    if not lines or lines[0][:3] != ["sample", "pop", "super_pop"]:
        raise ValueError("unknown_population_metadata_schema")
    rows = {}
    for fields in lines[1:]:
        if len(fields) < 3 or fields[0] in rows:
            raise ValueError("incomplete_or_duplicate_population_metadata")
        rows[fields[0]] = (fields[1], fields[2])
    return rows


def panel_reference_header(header, chrom, expected_length):
    """Resolve only chr-prefix aliases; never guess missing build evidence."""
    if type(expected_length) is not int or expected_length < 1:
        raise ValueError("panel_contig_not_in_fixed_reference")
    candidates = []
    for line in header.splitlines():
        match = re.fullmatch(r"##contig=<ID=([^,>]+)(.*)>",line)
        if match and match[1] in {chrom,chrom.removeprefix("chr")}:
            candidates.append((match[1],match[2]))
    if len(candidates) != 1:
        raise ValueError("missing_or_ambiguous_panel_contig_header")
    name,attributes = candidates[0]
    length = re.search(r",length=(\d+)(?:,|$)",attributes)
    source_reference = next((line[12:] for line in header.splitlines() if line.startswith("##reference=")),None)
    known_reference = "ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
    if length:
        if int(length[1]) != expected_length:
            raise ValueError("panel_contig_reference_length_mismatch")
    elif source_reference != known_reference:
        raise ValueError("missing_panel_length_and_unrecognized_reference")
    return {"panel_contig_name":name,"contig_length_verified":bool(length),
            "source_reference_uri":source_reference,"whole_panel_build_identity_verified":False}


def require_observed_region(records):
    if records < 1:
        raise ValueError("empty_region_query_not_evidence_of_target_absence")


def phased_allele_counts(fields, indices):
    """Count biallelic diploid panel calls, without returning individual calls."""
    result = Counter(selected_samples=len(indices))
    formats = fields[8].split(":")
    if "GT" not in formats:
        return {**dict(result), "GT_field_absent": True}
    gt_index = formats.index("GT")
    for index in indices:
        values = fields[9+index].split(":")
        gt = values[gt_index] if gt_index < len(values) else "."
        if "." in gt:
            result["missing_samples"] += 1
        elif re.fullmatch(r"[01]\|[01]", gt):
            result["phased_diploid_samples"] += 1
            result["alternate_allele_count"] += gt.count("1")
            result["called_alleles"] += 2
        elif re.fullmatch(r"[01]/[01]", gt):
            result["unphased_diploid_samples"] += 1
        else:
            result["unsupported_genotype_samples"] += 1
    denominator = result["called_alleles"]
    result = dict(result)
    result["alternate_allele_frequency"] = result.get("alternate_allele_count", 0)/denominator if denominator else None
    return result


def exact_panel_match(fields, variant_id):
    chrom, pos, ref, alt = variant_id.split(":")
    return (fields[0].removeprefix("chr") == chrom and fields[1] == pos
            and fields[3] == ref and fields[4] == alt)


def overlapping_symbolic_record(fields, variant_id):
    chrom, pos, _, _ = variant_id.split(":")
    if fields[0].removeprefix("chr") != chrom or not fields[4].startswith("<"):
        return False
    end = next((v[4:] for v in fields[7].split(";") if v.startswith("END=")), None)
    return end is not None and end.isdecimal() and int(fields[1]) <= int(pos) <= int(end)


def target_result(variant_id, matches, symbolic_overlaps, same_position_records=0, multiallelic_matches=0):
    if len(matches) > 1:
        status = "duplicate_exact_panel_records_do_not_use"
    elif multiallelic_matches:
        status = "multiallelic_target_representation_requires_review_do_not_use"
    elif not matches:
        status = "no_exact_biallelic_target_record_do_not_infer_reference"
    else:
        status = "exact_record_present_requires_imputation_validation"
    return {"variant_id": variant_id, "status": status, "exact_matching_records": len(matches),
            "overlapping_symbolic_SV_records_not_substitutes": symbolic_overlaps,
            "same_start_position_records": same_position_records,
            "matching_allele_in_multiallelic_records": multiallelic_matches,
            "aggregate_panel_calls": matches[0] if len(matches) == 1 else None,
            "personal_genotype_or_sample_deletion_inferred": False,
            "imputation_accuracy_established": False}


def run(args):
    os.umask(0o077)
    output = args.output_dir.resolve()
    output.mkdir(mode=0o700, parents=True, exist_ok=False)
    specs = [json.loads(path.read_text()) for path in args.model]
    digest = file_sha256(args.reference)
    if any(spec["genome_build"] != "GRCh38" or
           spec["source_provenance"]["reference_sha256"] != digest for spec in specs):
        raise ValueError("model_reference_binding_mismatch")
    lengths = {fields[0]:int(fields[1]) for fields in
               (line.split("\t") for line in Path(str(args.reference)+".fai").read_text().splitlines())}
    metadata = population_map(args.population_metadata.read_text())
    windows = []
    for file, region in zip(args.panel, args.region):
        match = re.fullmatch(r"(chr[0-9]+):(\d+)-(\d+)", region)
        if not match or int(match[2]) > int(match[3]):
            raise ValueError("invalid_public_panel_region")
        chrom, start, end = match[1], int(match[2]), int(match[3])
        header = subprocess.check_output(["bcftools", "view", "-h", str(file)], text=True)
        reference_header = panel_reference_header(header,chrom,lengths.get(chrom))
        samples = next(line for line in header.splitlines() if line.startswith("#CHROM\t")).split("\t")[9:]
        if not samples or len(samples) != len(set(samples)):
            raise ValueError("missing_or_duplicate_panel_sample_columns")
        selected = [i for i,sample in enumerate(samples) if sample in metadata and metadata[sample][1] == args.super_population]
        population_counts = Counter(metadata[samples[i]][0] for i in selected)
        loci = {locus["variant_id"]:locus for spec in specs for locus in spec["loci"]
                if locus["variant_id"].split(":")[0] == chrom.removeprefix("chr")
                and start <= int(locus["variant_id"].split(":")[1]) <= end}
        matches = {key:[] for key in loci}
        overlaps = Counter()
        same_positions = Counter()
        multiallelic_matches = Counter()
        counters = Counter()
        panel_region = f"{reference_header['panel_contig_name']}:{start}-{end}"
        command = ["bcftools", "view", "-H", "-r", panel_region, str(file)]
        with (output/f"{chrom}.stderr.log").open("w") as log:
            with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log, text=True) as process:
                for line in process.stdout:
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) != 9+len(samples):
                        raise ValueError("panel_record_sample_column_mismatch")
                    counters["overlapping_records"] += 1
                    for key in loci:
                        c,p,ref,alt = key.split(":")
                        if fields[0].removeprefix("chr") == c and fields[1] == p:
                            same_positions[key] += 1
                            multiallelic_matches[key] += fields[3] == ref and "," in fields[4] and alt in fields[4].split(",")
                        overlaps[key] += overlapping_symbolic_record(fields, key)
                        if exact_panel_match(fields, key):
                            counts = phased_allele_counts(fields, selected)
                            matches[key].append({"filter_reported":fields[6], **counts})
                    if not (start <= int(fields[1]) <= end and re.fullmatch("[ACGT]",fields[3])
                            and re.fullmatch("[ACGT]",fields[4]) and fields[3] != fields[4]):
                        continue
                    counters["biallelic_SNVs_starting_in_window"] += 1
                    counts = phased_allele_counts(fields, selected)
                    af = counts.get("alternate_allele_frequency")
                    if (selected and counts.get("phased_diploid_samples",0)/len(selected) >= .95
                            and counts.get("unphased_diploid_samples",0) == 0
                            and counts.get("unsupported_genotype_samples",0) == 0
                            and af is not None and .01 <= af <= .99):
                        counters["common_phased_SNV_context_markers_MAF_ge_0_01"] += 1
                process.stdout.close()
                if process.wait():
                    raise ValueError("public_panel_region_reader_failed")
        require_observed_region(counters["overlapping_records"])
        targets = [target_result(key, matches[key], overlaps[key], same_positions[key], multiallelic_matches[key]) for key in loci]
        for target in targets:
            c,p,ref,_ = target["variant_id"].split(":")
            fetched = subprocess.check_output(["samtools","faidx",str(args.reference),f"chr{c}:{p}-{int(p)+len(ref)-1}"],text=True)
            if "".join(fetched.splitlines()[1:]).upper() != ref:
                raise ValueError("model_locus_reference_sequence_mismatch")
        windows.append({"region":region,"public_subset_sha256":file_sha256(file),
                        "public_subset_index_sha256":file_sha256(Path(str(file)+".tbi")),
                        "panel_samples":len(samples),"metadata_mapped_samples":sum(s in metadata for s in samples),
                        "metadata_unmapped_samples":sum(s not in metadata for s in samples),
                        "selected_super_population":args.super_population,
                        "selected_metadata_mapped_samples":len(selected),"selected_population_counts":dict(population_counts),
                        **reference_header,
                        "window_counts":dict(counters),"targets":targets})
    summary = {"schema_version":"public-PGS-panel-availability-v1", "reference_sha256":digest,
               "model_asset_sha256":[file_sha256(path) for path in args.model],
               "population_metadata_sha256":file_sha256(args.population_metadata),
               "source_collection_url":args.source_collection_url,"windows":windows,
               "scope":"bounded_public_regions_not_complete_panel_or_personal_imputation",
               "sample_names_or_genotypes_included":False,"LD_or_imputation_accuracy_established":False,
               "personal_scores_or_risk_generated":False,"missing_loci_filled":False}
    _atomic_write(output/"panel.availability.summary.json",summary)
    print(json.dumps({"public_panel_audit_completed":True,"windows":len(windows),
                      "exact_model_targets":sum(t["exact_matching_records"] == 1 for w in windows for t in w["targets"])}))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("reference","population-metadata","output-dir"):
        parser.add_argument("--"+name,type=Path,required=True)
    for name in ("model","panel"):
        parser.add_argument("--"+name,type=Path,action="append",required=True)
    parser.add_argument("--region",action="append",required=True)
    parser.add_argument("--super-population",default="EAS")
    parser.add_argument("--source-collection-url",required=True)
    args=parser.parse_args()
    if len(args.panel) != len(args.region):parser.error("one bounded region required per local panel subset")
    run(args)


if __name__ == "__main__":main()
