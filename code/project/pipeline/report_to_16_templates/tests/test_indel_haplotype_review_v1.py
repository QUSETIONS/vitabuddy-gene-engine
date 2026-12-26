import copy
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from indel_haplotype_review_v1 import allele_haplotype, review_mapping, validate_review
from import_reviewed_pgs_asset_v1 import coordinate_rows
from build_public_indel_reviews_v1 import compare_public_calls


def fixture(chrom="6"):
    if chrom == "6":
        seq = "CAGTAACATTTTGTACAGGTTTAGCCCAGGAGCGTGTACCA"
        source_start, target_start = 117784638, 117463475
        source_pos, target_pos = 117784658, 117463495
        effect, other, rsid = "T", "TTG", "rs5879422"
    else:
        seq = "ACCTGGCCATTTTTGCCTCTCTTTTTTTTATTATAAATGCA"
        source_start, target_start = 33422468, 33422470
        source_pos, target_pos = 33422488, 33422490
        effect, other, rsid = "C", "CT", "rs35201538"
    row = {"rsID": rsid, "chr_name": chrom, "chr_position": str(source_pos),
           "hm_chr": chrom, "hm_pos": str(target_pos), "hm_rsID": "rs1554261495" if chrom == "6" else rsid,
           "effect_allele": effect, "other_allele": other, "effect_weight": "0.086" if chrom == "6" else "0.095"}
    source = {"genome_build": "GRCh37", "chromosome": chrom, "start": source_start, "sequence": seq}
    target = {"genome_build": "GRCh38", "chromosome": chrom, "start": target_start, "sequence": seq}
    mapping = {"original": {"assembly": "GRCh37", "seq_region_name": chrom, "strand": 1,
                            "start": source_start, "end": source_start+len(seq)-1},
               "mapped": {"assembly": "GRCh38", "seq_region_name": chrom, "strand": 1,
                          "start": target_start, "end": target_start+len(seq)-1}}
    before = {"position": source_pos, "reference": effect, "alternate": other}
    after = {"position": target_pos, "reference": effect, "alternate": other}
    return row, source, target, mapping, before, after


@pytest.mark.parametrize("chrom", ["6", "9"])
def test_source_and_target_both_alleles_proven(chrom):
    receipt = review_mapping(*fixture(chrom))
    assert receipt["both_alleles_haplotype_verified"]
    assert receipt["allele_correspondence"]["effect_allele"] == receipt["source_row"]["effect_allele"]


@pytest.mark.parametrize("chrom", ["6", "9"])
def test_old_wrong_indel_mapping_rejected_despite_matching_strings(chrom):
    args = list(fixture(chrom))
    if chrom == "6":
        args[-1]["position"] -= 1
    else:
        args[-1].update(reference="CT", alternate="C")
    with pytest.raises(ValueError, match="haplotype"):
        review_mapping(*args)


def test_haplotype_equivalent_rotation_supported_not_one_base_guess():
    args = list(fixture())
    args[-1] = {"position": 117463496, "reference": "T", "alternate": "TGT"}
    receipt = review_mapping(*args)
    assert receipt["allele_correspondence"] == {"effect_allele": "T", "other_allele": "TGT"}


@pytest.mark.parametrize("change", ["strand", "boolean_strand", "length", "reference", "source_position", "source_pair", "build"])
def test_complex_mappings_and_wrong_source_fail(change):
    args = copy.deepcopy(list(fixture()))
    if change == "strand":
        args[3]["mapped"]["strand"] = -1
    elif change == "boolean_strand":
        args[3]["mapped"]["strand"] = True
    elif change == "length":
        args[3]["mapped"]["end"] += 1
    elif change == "reference":
        args[2]["sequence"] = "G" + args[2]["sequence"][1:]
    elif change == "source_position":
        args[4]["position"] += 1
    elif change == "source_pair":
        args[0]["other_allele"] = "TGT"
    else:
        args[1]["genome_build"] = "GRCh38"
    with pytest.raises(ValueError):
        review_mapping(*args)


def test_original_ID_and_verified_merge_required_not_catalog_hm_ID():
    receipt = review_mapping(*fixture())
    row = receipt["source_row"]
    seq, start = receipt["target_context"]["sequence"], receipt["target_context"]["start"]
    fetch = lambda c, p, n: seq[p-start:p-start+n]
    correct = {"id": "rs1305046", "position": 117463495, "reference": "T", "alternates": ["TTG"]}
    with pytest.raises(ValueError, match="verified_merge"):
        validate_review(row, receipt, fetch, [correct])
    receipt["merge_receipts"] = [{"refsnp_id": "5879422", "merged_snapshot_data": {"merged_into": ["1305046"]}}]
    result = validate_review(row, receipt, fetch, [correct])
    assert result["position"] == 117463495
    wrong = {"id": "rs1554261495", "position": 117463494, "reference": "T", "alternates": ["TTG"]}
    with pytest.raises(ValueError):
        validate_review(row, receipt, fetch, [wrong])


def test_multiallelic_dbSNP_repeat_candidate_uses_haplotype_not_short_strings():
    receipt = review_mapping(*fixture("9"))
    row = receipt["source_row"]
    seq, start = receipt["target_context"]["sequence"], receipt["target_context"]["start"]
    fetch = lambda c, p, n: seq[p-start:p-start+n]
    record = {"id": row["rsID"], "position": 33422490, "reference": "CT", "alternates": ["C", "CTT"]}
    result = validate_review(row, receipt, fetch, [record])
    assert result == {"position": 33422490, "reference": "C", "alternate": "CT", "effect_allele": "C"}
    with pytest.raises(ValueError):
        validate_review(row, receipt, fetch, [{**record, "alternates": ["C"]}])


def test_importer_blocks_unreviewed_indels_and_binds_reviewed_effect_and_weight():
    receipt = review_mapping(*fixture("9"))
    row = receipt["source_row"]
    seq, start = receipt["target_context"]["sequence"], receipt["target_context"]["start"]
    fetch = lambda c, p, n: seq[p-start:p-start+n]
    lookup = lambda c, p: [{"id": row["rsID"], "position": 33422490, "reference": "CT", "alternates": ["C", "CTT"]}]
    with pytest.raises(ValueError, match="review_required"):
        coordinate_rows([row], fetch, lookup)
    loci, crosswalk = coordinate_rows([row], fetch, lookup, indel_reviews={row["rsID"]: receipt})
    assert loci[0]["variant_id"] == "9:33422490:C:CT"
    assert loci[0]["effect_allele"] == "C" and loci[0]["weight"] == 0.095
    assert crosswalk[0]["source_weight_text"] == "0.095"


def test_receipt_correspondence_and_fixed_reference_are_rechecked():
    receipt = review_mapping(*fixture("9"))
    row = receipt["source_row"]
    with pytest.raises(ValueError, match="FASTA"):
        validate_review(row, receipt, lambda c, p, n: "G"*n, [])
    receipt["allele_correspondence"]["effect_allele"] = "CT"
    with pytest.raises(ValueError, match="tampered"):
        validate_review(row, receipt, lambda c, p, n: receipt["target_context"]["sequence"], [])


def test_public_dosage_comparison_cannot_hide_missing_roster_or_wrong_calls():
    _, _, _, _, before, after = fixture("9")
    source = {"public-fixture-a": (0, 1), "public-fixture-b": (0, 0)}
    correspondence = {"effect_allele": "C", "other_allele": "CT"}
    assert compare_public_calls(before, after, source, source, correspondence, "C")["effect_dosage_mismatch_count"] == 0
    with pytest.raises(ValueError, match="roster"):
        compare_public_calls(before, after, source, {}, correspondence, "C")
    with pytest.raises(ValueError, match="dosage_mismatch"):
        compare_public_calls(before, after, source, {**source, "public-fixture-b": (1, 1)}, correspondence, "C")
