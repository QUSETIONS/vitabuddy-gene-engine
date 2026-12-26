"""Build source-coordinate indel reviews from pinned public files, not people.

Source GRCh37 GT and target GRCh38 GT must have identical complete phased
calls in a consistent roster. The local haplotypes, not the rsID spelling,
establish the effect-allele identity. Output contains no sample names or GT.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path

from import_reviewed_pgs_asset_v1 import parse_reviewed_asset
from indel_haplotype_review_v1 import review_mapping
from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write


def public_record(path, chromosome, position, alleles):
    header = subprocess.check_output(["bcftools", "view", "-h", str(path)], text=True)
    roster = next(s for s in header.splitlines() if s.startswith("#CHROM\t")).split("\t")[9:]
    if len(roster) != len(set(roster)) or not roster:
        raise ValueError("public_probe_duplicate_or_empty_roster")
    region = f"{chromosome}:{position}-{position}"
    lines = subprocess.check_output(["bcftools", "view", "-H", "-r", region, str(path)], text=True).splitlines()
    matches = []
    for line in lines:
        fields = line.split("\t")
        if fields[0] != str(chromosome) or int(fields[1]) != position or len(fields) != 9 + len(roster):
            continue
        if set(fields[3:5]) != set(alleles) or "," in fields[4]:
            continue
        if fields[6] != "PASS":
            raise ValueError("public_probe_requires_PASS")
        formats = fields[8].split(":")
        if formats.count("GT") != 1:
            raise ValueError("public_probe_requires_unique_GT_format")
        index = formats.index("GT")
        calls = {}
        for name, cell in zip(roster, fields[9:]):
            gt = cell.split(":")[index]
            if not re.fullmatch(r"[01]\|[01]", gt):
                raise ValueError("public_probe_requires_complete_phased_diploid_calls")
            calls[name] = tuple(int(v) for v in gt.split("|"))
        matches.append(({"position": position, "reference": fields[3], "alternate": fields[4]}, calls))
    if len(matches) != 1:
        raise ValueError("public_probe_target_missing_or_duplicate")
    return matches[0]


def compare_public_calls(source_record, target_record, source_calls, target_calls, correspondence, effect):
    if set(source_calls) != set(target_calls):
        raise ValueError("public_probe_source_target_roster_mismatch")
    source_alleles = (source_record["reference"], source_record["alternate"])
    target_alleles = (target_record["reference"], target_record["alternate"])
    mismatches = 0
    for name, gt in source_calls.items():
        source_dosage = sum(source_alleles[code] == effect for code in gt)
        target_dosage = sum(target_alleles[code] == correspondence["effect_allele"] for code in target_calls[name])
        mismatches += source_dosage != target_dosage
    if mismatches:
        raise ValueError("public_probe_source_target_effect_dosage_mismatch")
    return {"compared_public_members": len(source_calls), "effect_dosage_mismatch_count": mismatches,
            "sample_names_or_genotypes_exported": False}


def run(args):
    config = json.loads(args.inputs.read_text())
    reviews = json.loads(args.reviews.read_text())
    review = next(r for r in reviews["models"] if r["pgs_id"] == args.pgs_id)
    _, rows = parse_reviewed_asset(args.asset.read_bytes(), review)
    indels = {r["rsID"]: r for r in rows if len(r["effect_allele"]) != len(r["other_allele"])}
    if set(config["indels"]) != set(indels):
        raise ValueError("must_review_all_source_indels_exactly_once")
    results = {}
    for rsid, row in indels.items():
        inputs = config["indels"][rsid]
        sequence_file, mapping_file = (Path(inputs[key]) for key in ("source_sequence_json", "mapping_json"))
        sequence_data = json.loads(sequence_file.read_text())
        mappings = json.loads(mapping_file.read_text())["mappings"]
        if len(mappings) != 1:
            raise ValueError("source_context_requires_single_mapping")
        mapping = mappings[0]
        original, mapped = mapping["original"], mapping["mapped"]
        expected_id = f"chromosome:GRCh37:{row['chr_name']}:{original['start']}:{original['end']}:1"
        if sequence_data["id"] != expected_id:
            raise ValueError("source_sequence_response_identity_mismatch")
        source_context = {"genome_build": "GRCh37", "chromosome": row["chr_name"],
                          "start": original["start"], "sequence": sequence_data["seq"].upper()}
        seq = subprocess.check_output(["samtools", "faidx", str(args.reference),
            f"chr{row['hm_chr']}:{mapped['start']}-{mapped['end']}"], text=True)
        target_context = {"genome_build": "GRCh38", "chromosome": row["hm_chr"],
                          "start": mapped["start"], "sequence": "".join(seq.splitlines()[1:]).upper()}
        source_file, target_file = Path(inputs["source_vcf"]), Path(inputs["target_vcf"])
        source_record, source_calls = public_record(source_file, row["chr_name"], int(row["chr_position"]),
                                                   (row["effect_allele"], row["other_allele"]))
        expected = inputs["target_record"]
        target_record, target_calls = public_record(target_file, "chr"+row["hm_chr"], expected["position"],
                                                   (expected["reference"], expected["alternate"]))
        if target_record != expected:
            raise ValueError("target_public_record_orientation_mismatch")
        receipt = review_mapping(row, source_context, target_context, mapping, source_record, target_record)
        receipt["public_call_comparison"] = compare_public_calls(source_record, target_record, source_calls,
            target_calls, receipt["allele_correspondence"], row["effect_allele"])
        receipt["merge_receipts"] = [json.loads(Path(p).read_text()) for p in inputs.get("merge_receipt_json", [])]
        receipt["public_file_evidence"] = {"source_vcf_sha256": file_sha256(source_file),
            "source_vcf_index_sha256": file_sha256(Path(str(source_file)+".tbi")),
            "target_vcf_sha256": file_sha256(target_file),
            "target_vcf_index_sha256": file_sha256(Path(str(target_file)+".tbi")),
            "source_sequence_json_sha256": file_sha256(sequence_file), "mapping_json_sha256": file_sha256(mapping_file),
            "source_url": inputs["source_url"], "target_url": inputs["target_url"],
            "source_sequence_url": inputs["source_sequence_url"], "mapping_url": inputs["mapping_url"],
            "source_reference_method": "GRCh37_1000G_Phase3_v5b_public_GT",
            "target_reference_method": "NYGC_Phase3_GRCh38_CrossMap_2021_public_GT"}
        results[rsid] = receipt
    result = {"schema_version": "reviewed-source-indels-v1", "source_pgs_id": args.pgs_id,
        "source_score_sha256": file_sha256(args.asset), "reference_fasta_sha256": file_sha256(args.reference),
        "inputs_sha256": file_sha256(args.inputs), "reviews": results,
        "clinical_validation": False, "personal_tiering_enabled": False, "weights_changed": False}
    args.output_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(args.output_dir/"indel.reviews.json", result)
    print(json.dumps({"reviewed_indels": len(results), "both_alleles_haplotype_verified": True,
                      "public_comparison_members": [r["public_call_comparison"]["compared_public_members"] for r in results.values()]}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "reviews", "asset", "reference", "output-dir"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--pgs-id", required=True)
    run(parser.parse_args())
