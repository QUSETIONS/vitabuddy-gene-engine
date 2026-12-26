import gzip
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from collect_disease_gap_round3_v1 import audit_weights, mapping_candidate


def source(**changes):
    return {"rsid": "rs1", "CHR": "1", "BP": "10", "EA": "A", "OA": "G", "BETA": "-0.123000", **changes}


def mapping(assembly, position, **changes):
    return {"assembly_name": assembly, "seq_region_name": "1", "strand": 1,
            "start": position, "end": position, "allele_string": "A/G/T", **changes}


def check(row=None, old=None, new=None):
    return mapping_candidate(row or source(), {"mappings": old if old is not None else [mapping("GRCh37", 10)]},
                             {"mappings": new if new is not None else [mapping("GRCh38", 20)]})


def test_exact_pair_in_multiallelic_mapping_keeps_original_direction_and_text():
    result = check()
    assert result["status"] == "paired_forward_snv_coordinate_candidate"
    assert result["target_position"] == 20
    assert result["effect_allele"] == "A"
    assert result["effect_weight_text"] == "-0.123000"
    assert not result["coordinate_verified"] and not result["registered"]


@pytest.mark.parametrize("new", [[], [mapping("GRCh38", 20, strand=-1)],
    [mapping("GRCh38", 20, allele_string="C/T")], [mapping("GRCh37", 20)],
    [mapping("GRCh38", 20), mapping("GRCh38", 21)]])
def test_missing_strand_flip_complement_wrong_build_and_ambiguity_are_not_admitted(new):
    assert check(new=new)["status"] == "mapping_absent_ambiguous_or_source_pair_not_confirmed"


def test_source_position_must_match_original_not_just_rsid():
    assert check(old=[mapping("GRCh37", 11)])["status"] == "mapping_absent_ambiguous_or_source_pair_not_confirmed"


def test_indel_is_not_silently_normalized_or_dropped():
    result = check(source(EA="AT", OA="A"))
    assert result["status"] == "complex_allele_requires_two_assembly_haplotype_review"
    assert result["source"]["EA"] == "AT" and not result["registered"]


def test_weight_audit_checks_entire_file_and_finite_weights(tmp_path):
    path = tmp_path / "score.gz"
    with gzip.open(path, "wt") as stream:
        stream.write("#pgs_id=PGS999999\n#variants_number=3\n#HmPOS_build=GRCh38\n"
            "rsID\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos\n"
            "rs1\tA\tG\t0.1\t1\t10\nrs1\tA\tG\tNaN\t1\t10\nrs2\tC\tT\tInfinity\tX\t20\n")
    result = audit_weights(path)
    assert result["actual_variant_rows"] == 3 and result["row_count_matches"]
    assert result["nonfinite_or_invalid_weights"] == 2
    assert result["duplicate_encoded_sites"] == 1
    assert result["structural_flags"]["non_autosomal_rows"] == 1
    assert not result["rule_registered"]
