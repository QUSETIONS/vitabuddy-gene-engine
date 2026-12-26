import gzip
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from collect_disease_materials_round4_v1 import audit_author_weights, literal_insertion_check, primary_forward_spdi


def source(**changes):
    return {"CHR": "9", "BP": "28996018", "EA": "T", "OA": "TAA", "BETA": "-0.03000", **changes}


def placement(**changes):
    return {"assembly": "GRCh37.p13", "sequence": "NC_000009.11", "alleles": [
        {"seq_id": "NC_000009.11", "position": 28996018, "deleted_sequence": "", "inserted_sequence": s}
        for s in ("", "GA", "TA")], **changes}


def test_literal_allele_disagreement_does_not_fix_source_or_prove_source_error():
    row = source()
    result = literal_insertion_check(row, [placement()])
    assert result["status"] == "literal_source_insertion_not_confirmed"
    assert result["source_literal_insertion"] == "AA"
    assert not result["source_error_proven"] and not result["registered"]
    assert not result["source_weight_changed"] and row["BETA"] == "-0.03000"


@pytest.mark.parametrize("entries", [[], [placement(assembly="GRCh38.p14")], [placement(sequence="NC_000001.10")]])
def test_absent_wrong_assembly_or_wrong_chromosome_is_not_negative_evidence(entries):
    assert literal_insertion_check(source(), entries)["status"] == "source_assembly_primary_chromosome_unavailable"


def test_literal_match_is_not_full_haplotype_or_model_validation():
    result = literal_insertion_check(source(OA="TGA"), [placement()])
    assert result["status"] == "literal_source_insertion_in_refsnp"
    assert not result["full_haplotype_verified"] and not result["registered"]


def record(**annot_changes):
    return {"primary_snapshot_data": {"placements_with_allele": [{"seq_id": "NC_000009.11",
        "placement_annot": {"is_aln_opposite_orientation": False, "is_mismatch": False,
            "seq_type": "refseq_chromosome", "seq_id_traits_by_assembly": [
                {"assembly_name": "GRCh37.p13", "is_chromosome": True, "is_alt": False, "is_patch": False}], **annot_changes},
        "alleles": [{"allele": {"spdi": a}} for a in placement()["alleles"]]}]}}


@pytest.mark.parametrize("changes", [{"is_aln_opposite_orientation": True}, {"is_mismatch": True},
    {"seq_type": "refseq_contig"}, {"seq_id_traits_by_assembly": [
        {"assembly_name": "GRCh37.p13", "is_chromosome": True, "is_alt": True}]}])
def test_refsnp_rejects_reverse_mismatch_contig_and_alt_records(changes):
    assert primary_forward_spdi(record(**changes)) == []


def test_spdi_preserves_zero_based_boundary_and_alternative_alleles():
    result = primary_forward_spdi(record())
    assert len(result) == 1
    assert result[0]["alleles"] == placement()["alleles"]


def test_author_weight_audit_uses_exact_prscs_column_and_all_rows(tmp_path):
    path = tmp_path / "weights.gz"
    with gzip.open(path, "wt") as stream:
        stream.write("CHROM dbSNPID POS EA OA MAF PRSCS_auto\n"
                     "1 rs1 10 A G .2 -0.0100\n1 rs1 10 A G .2 NaN\nX rs2 20 C T .1 Infinity\n")
    result = audit_author_weights(path, "PRSCS_auto", "dbSNPID")
    assert result["actual_rows"] == 3 and result["invalid_rows"] == 2
    assert result["duplicate_encoded_sites"] == 1 and result["chromosome_counts"]["X"] == 1
    assert result["example_source_rows"][0]["PRSCS_auto"] == "-0.0100"
    assert not result["reference_sequence_verified"] and not result["model_registered"]


def test_missing_author_other_allele_is_not_reconstructed(tmp_path):
    path = tmp_path / "weights.gz"
    with gzip.open(path, "wt") as stream:
        stream.write("CHROM ID POS EA BETA\n1 rs1 10 A .2\n")
    with pytest.raises(ValueError, match="unexpected_author_weight_schema"):
        audit_author_weights(path, "BETA", "ID")


def test_rejected_pdf_response_is_quarantined_recoverably_and_idempotently(tmp_path):
    from finalize_disease_materials_round4_v1 import quarantine_rejected_responses
    path = tmp_path / "source.pdf"
    content = b"<html>checking your browser</html>"
    path.write_bytes(content)
    (tmp_path / "论文与补充材料回执.json").write_text(json.dumps([
        {"file": "source.pdf", "status": "not_accepted_source", "error": "not_pdf"}]))
    first = quarantine_rejected_responses(tmp_path)
    second = quarantine_rejected_responses(tmp_path)
    assert first == second == {"not_accepted_source": 1}
    assert not path.exists()
    assert (tmp_path / "rejected_responses/source.pdf.response.html").read_bytes() == content


def test_same_ncbi_sequence_identifier_must_be_shared_by_all_alleles():
    data = record()
    data["primary_snapshot_data"]["placements_with_allele"][0]["alleles"][0]["allele"]["spdi"]["seq_id"] = "NC_000001.10"
    with pytest.raises(ValueError, match="refsnp_spdi_sequence_identity_mismatch"):
        primary_forward_spdi(data)
