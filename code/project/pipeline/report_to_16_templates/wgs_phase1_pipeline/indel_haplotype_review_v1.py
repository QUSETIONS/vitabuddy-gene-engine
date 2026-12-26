"""Prove original and mapped indel allele identity using local haplotypes.

An rsID or matching allele strings alone cannot resolve a repeat indel. This
module only supports an explicit forward, one-to-one, unchanged-reference
window. Complex liftover, reference switches and absent alleles fail closed.
No genotypes are inferred and no coefficients are fitted.
"""
from __future__ import annotations

import re


def _dna(value):
    if not isinstance(value, str) or not re.fullmatch("[ACGT]+", value):
        raise ValueError("review_requires_explicit_uppercase_DNA")
    return value


def allele_haplotype(context, record, allele):
    seq = _dna(context["sequence"])
    start = context["start"]
    pos = record["position"]
    ref = _dna(record["reference"])
    allele = _dna(allele)
    if isinstance(start, bool) or isinstance(pos, bool) or not isinstance(start, int) or not isinstance(pos, int):
        raise ValueError("review_requires_integer_one_based_coordinates")
    offset = pos - start
    if offset < 15 or offset + len(ref) > len(seq) - 15:
        raise ValueError("insufficient_review_context_flanks")
    if seq[offset:offset + len(ref)] != ref:
        raise ValueError("review_record_REF_mismatch")
    if allele not in {ref, record["alternate"]}:
        raise ValueError("review_allele_not_in_record")
    return seq[:offset] + allele + seq[offset + len(ref):]


def review_mapping(row, source, target, mapping, source_record, target_record):
    if source["genome_build"] != "GRCh37" or target["genome_build"] != "GRCh38":
        raise ValueError("unsupported_source_target_build_pair")
    original, mapped = mapping["original"], mapping["mapped"]
    for context, region in ((source, original), (target, mapped)):
        if type(region["strand"]) is not int or region["strand"] != 1 or str(region["seq_region_name"]) != str(context["chromosome"]):
            raise ValueError("complex_or_reverse_mapping_requires_separate_review")
        if region["assembly"] != context["genome_build"] or region["start"] != context["start"]:
            raise ValueError("mapping_context_mismatch")
        if region["end"] - region["start"] + 1 != len(context["sequence"]):
            raise ValueError("mapping_context_length_mismatch")
    if str(row["chr_name"]) != str(source["chromosome"]) or str(row["hm_chr"]) != str(target["chromosome"]):
        raise ValueError("source_row_chromosome_mismatch")
    if source["chromosome"] != target["chromosome"] or source["sequence"] != target["sequence"]:
        raise ValueError("changed_reference_window_requires_separate_review")
    if source_record["position"] != int(row["chr_position"]):
        raise ValueError("source_panel_position_mismatch")
    if {source_record["reference"], source_record["alternate"]} != {row["effect_allele"], row["other_allele"]}:
        raise ValueError("source_panel_allele_pair_mismatch")
    if len(source_record["reference"]) == len(source_record["alternate"]):
        raise ValueError("review_requires_indel")
    target_alleles = (target_record["reference"], target_record["alternate"])
    if target_alleles[0] == target_alleles[1]:
        raise ValueError("target_alleles_not_distinct")
    target_haplotypes = {a: allele_haplotype(target, target_record, a) for a in target_alleles}
    correspondence = {}
    for label in ("effect_allele", "other_allele"):
        haplotype = allele_haplotype(source, source_record, row[label])
        matches = [a for a, sequence in target_haplotypes.items() if sequence == haplotype]
        if len(matches) != 1:
            raise ValueError("source_target_haplotype_not_uniquely_equivalent")
        correspondence[label] = matches[0]
    if correspondence["effect_allele"] == correspondence["other_allele"]:
        raise ValueError("allele_correspondence_not_bijective")
    return {"schema_version": "source-indel-haplotype-review-v1", "source_row": dict(row),
            "source_context": dict(source), "target_context": dict(target), "mapping": mapping,
            "source_record": dict(source_record), "target_record": dict(target_record),
            "allele_correspondence": correspondence, "both_alleles_haplotype_verified": True,
            "weights_changed": False, "genotypes_inferred": False}


def validate_review(row, receipt, fetch, records):
    if receipt.get("schema_version") != "source-indel-haplotype-review-v1" or receipt.get("source_row") != row:
        raise ValueError("indel_review_source_row_mismatch")
    source, target = receipt["source_context"], receipt["target_context"]
    if fetch(str(target["chromosome"]), target["start"], len(target["sequence"])) != target["sequence"]:
        raise ValueError("indel_review_fixed_FASTA_mismatch")
    verified = review_mapping(row, source, target, receipt["mapping"], receipt["source_record"], receipt["target_record"])
    if verified["allele_correspondence"] != receipt.get("allele_correspondence"):
        raise ValueError("indel_review_correspondence_tampered")
    aliases = set()
    for merge in receipt.get("merge_receipts", []):
        if str(merge.get("refsnp_id")) != row["rsID"].removeprefix("rs"):
            raise ValueError("indel_merge_receipt_wrong_source_ID")
        aliases.update("rs" + str(s) for s in merge.get("merged_snapshot_data", {}).get("merged_into", []))
    # A catalog hm_rsID is not proof of a dbSNP merge. Only the original ID
    # and explicit official merge receipts may identify target candidates.
    allowed_ids = {row["rsID"], *aliases}
    expected = allele_haplotype(target, receipt["target_record"], receipt["target_record"]["alternate"])
    matches = []
    for record in records:
        if not allowed_ids.intersection(record["id"].split(";")):
            continue
        for alternate in record["alternates"]:
            candidate = {"position": record["position"], "reference": record["reference"], "alternate": alternate}
            try:
                haplotype = allele_haplotype(target, candidate, alternate)
            except ValueError:
                continue
            if haplotype == expected:
                matches.append(candidate)
    if not matches:
        raise ValueError("indel_review_has_no_original_ID_or_verified_merge_candidate")
    result = dict(receipt["target_record"])
    result["effect_allele"] = verified["allele_correspondence"]["effect_allele"]
    return result
