import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from collect_all_disease_materials_v5 import BOOK_QUERIES, PREFERRED, audit_association_tsv
import complete_disease_materials_v5 as complete


def tsv(tmp_path, body):
    p = tmp_path / "association.tsv"
    p.write_text("assay.name\tscaffold\tposition\teffect_allele\tother_allele\teffect\tstderr\tpvalue\n" + body)
    return p


def test_all_template_groups_are_counted_without_dropping_difficult_items():
    assert len(BOOK_QUERIES) == 31 and len(PREFERRED) == 30
    assert {"ocd", "dyslexia", "gallbladder_cancer", "als", "restless_legs_syndrome"}.isdisjoint(PREFERRED)
    assert set(BOOK_QUERIES) <= set(complete.MEDLINE_SCOPES)
    assert complete.MEDLINE_SCOPES["congenital_diarrhea"] == []


def test_associations_keep_repeats_indels_X_and_protective_effects_not_a_model(tmp_path):
    p = tsv(tmp_path, "rs1\tchr1\t10\tA\tG\t-.01000\t.02\t.000001\n" * 2
            + "rs2\tchrX\t20\tAT\tA\t.2\t.02\t.1\n")
    r = audit_association_tsv(p)
    assert r["actual_rows"] == 3 and r["invalid_rows"] == 0
    assert r["duplicate_encoded_rows"] == 1 and r["complex_allele_rows"] == 1 and r["non_autosomal_rows"] == 1
    assert not r["is_fixed_pgs_model"] and not r["LD_independence_established"] and not r["model_registered"]


@pytest.mark.parametrize("effect,se,pval,pos,ea,oa", [
    ("NaN", ".1", ".1", "10", "A", "G"), ("Infinity", ".1", ".1", "10", "A", "G"),
    (".2", "0", ".1", "10", "A", "G"), (".2", ".1", "-1", "10", "A", "G"),
    (".2", ".1", "2", "10", "A", "G"), (".2", ".1", ".1", "0", "A", "G"),
    (".2", ".1", ".1", "10", "A", "A")])
def test_invalid_association_fields_never_become_valid_zero(tmp_path, effect, se, pval, pos, ea, oa):
    p = tsv(tmp_path, f"rs1\tchr1\t{pos}\t{ea}\t{oa}\t{effect}\t{se}\t{pval}\n")
    assert audit_association_tsv(p)["invalid_rows"] == 1


def test_missing_association_schema_rejected(tmp_path):
    p = tmp_path / "a.tsv"
    p.write_text("SNP\tBETA\nrs1\t.2\n")
    with pytest.raises(ValueError, match="unexpected_association_schema"):
        audit_association_tsv(p)


def fake_ocd_tables(change=None):
    main, joint = [], []
    for i in range(30):
        m = {"SNP": f"rs{i+1}", "CHR": 1, "BP": i+10, "A1A2": "T/C", "OR": .95}
        j = {"SNP": f"rs{i+1}", "Chr": 1, "bp": i+10, "refA": "T", "b": -.05, "bJ": -.07}
        main.append({"source_cells": m, "source_row": i+3})
        joint.append({"source_cells": j, "source_row": i+3})
    if change:
        joint[0]["source_cells"].update(change)
    return {"rows": main, "notes": ["hg19"]}, {"rows": joint, "notes": ["joint"]}


def test_ocd_preserves_marginal_and_joint_effects_separately_no_grade(tmp_path, monkeypatch):
    p = tmp_path / "ocd/2025_supplementary_tables.xlsx"
    p.parent.mkdir(); p.write_bytes(b"fixture")
    a, b = fake_ocd_tables()
    monkeypatch.setattr(complete, "read_workbook_table", lambda p, s, *_: a if s.startswith("2 ") else b)
    r = complete.derive_ocd(tmp_path)
    assert len(r["variants"]) == 30
    assert r["variants"][0]["source_marginal_beta"] == -.05
    assert r["variants"][0]["source_joint_beta"] == -.07
    assert not r["registered"] and not r["is_original_validated_fixed_PGS"]


@pytest.mark.parametrize("change", [{"refA": "C"}, {"bp": 11}, {"bJ": float("nan")}])
def test_ocd_table_join_rejects_allele_position_and_nonfinite_errors(tmp_path, monkeypatch, change):
    p = tmp_path / "ocd/2025_supplementary_tables.xlsx"
    p.parent.mkdir(); p.write_bytes(b"fixture")
    a, b = fake_ocd_tables(change)
    monkeypatch.setattr(complete, "read_workbook_table", lambda p, s, *_: a if s.startswith("2 ") else b)
    with pytest.raises(ValueError):
        complete.derive_ocd(tmp_path)


def test_full_file_manifest_detects_modified_or_new_files(tmp_path):
    (tmp_path / "data.json").write_text("{}"); complete.seal_artifacts(tmp_path)
    assert complete.verify_manifest(tmp_path)["files"] == 1
    (tmp_path / "data.json").write_text("[]")
    with pytest.raises(ValueError, match="hash_mismatch"):
        complete.verify_manifest(tmp_path)
    (tmp_path / "data.json").write_text("{}"); (tmp_path / "extra.txt").write_text("x")
    with pytest.raises(ValueError, match="file_set_mismatch"):
        complete.verify_manifest(tmp_path)
    with pytest.raises(ValueError, match="sealed_output_is_immutable"):
        complete.seal_artifacts(tmp_path)


def test_material_file_is_not_a_registered_or_risk_complete_algorithm():
    item = {"material_status": "full_candidate_weight_file_in_workspace", "existing_binding": None,
            "audit": {"structural_flags": {"missing_other_rows": 12}}, "scope_note": "只适用于CLL亚型"}
    text = complete.gaps_for_health(item)
    assert "12条" in text and "CLL" in text and "未接入" in text and "等级阈值" in text


def test_missing_fixed_model_retains_reason_instead_of_low_risk():
    text = complete.gaps_for_health({"material_status": "association_material_found_fixed_score_still_missing",
        "existing_binding": None, "scope_note": "原始关联"})
    assert "缺作者已验证固定评分" in text and "低风险" not in text
