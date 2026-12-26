"""Prepare five full published assets for isolated research, not clinical risk."""
import argparse
import json
from pathlib import Path
import shutil

from import_reviewed_pgs_asset_v1 import parse_reviewed_asset
from run_research_scores_v1 import _atomic_write

SELECTED = {
    "renal_cancer": ("PGS004245", "Kidney cancer", False),
    "major_depressive_disorder": ("PGS004591", "Major depressive disorder", False),
    "narcolepsy": ("PGS000757", "Narcolepsy", True),
    "lymphoma": ("PGS004248", "Non-Hodgkin's lymphoma", True),
    "leukemia": ("PGS003453", "Chronic lymphocytic leukemia", True),
}


def prepare(workspace, output):
    if output.exists(): raise ValueError("output_must_be_new")
    materials = json.loads((workspace / "deliverables/疾病全量材料核查_第五批_20261005/健康疾病35项_全量材料核查.json").read_text())["items"]
    by_id = {item["trait_id"]: item for item in materials}
    reviews, inventory = [], []
    for condition, (pgs, endpoint, limited) in SELECTED.items():
        item = by_id[condition]; meta = item["audit"]["metadata"]
        if item["score_id"] != pgs or meta["trait_reported"] != endpoint:
            raise ValueError("selected_published_endpoint_changed")
        review = {"condition_id": condition, "pgs_id": pgs, "source_sha256": item["sha256"],
            "trait_reported": endpoint, "trait_efo": meta["trait_efo"],
            "variants_number": int(meta["variants_number"]), "weight_type": meta["weight_type"],
            "doi": item["publication_doi"], "population_label": "published_source_population_target_applicability_unassigned",
            "research_use_authorized": True, "commercial_license_cleared": False,
            "rights_note": "Isolated user-authorized research arithmetic only; no production or clinical risk; commercial terms unresolved.",
            "endpoint_note": "Published endpoint retained: " + endpoint + "; limited subtype where noted; never a current diagnosis.",
            "limited_endpoint": limited, "catalog_url": item["source_url"]}
        if pgs == "PGS000757": review["weight_adapter"] = "explicit_unit_weights"
        raw = Path(item["source_path"]).read_bytes()
        parse_reviewed_asset(raw, review)
        reviews.append(review)
    output.mkdir(mode=0o700, parents=True)
    (output / "scoring_files").mkdir()
    for review in reviews:
        shutil.copyfile(Path(by_id[review["condition_id"]]["source_path"]), output / "scoring_files" / (review["pgs_id"] + "_hmPOS_GRCh38.txt.gz"))
    _atomic_write(output / "reviews.json", {"schema_version": "reviewed-pgs-research-assets-v1", "models": reviews})
    _atomic_write(output / "model_bindings.public.json", json.loads((workspace / "deliverables/疾病模型实际接入_20261005/model_bindings.public.json").read_text()))
    for item in materials:
        inventory.append({"trait_id": item["trait_id"], "name_cn": item["name_cn"], "template": "健康风险",
            "material_status": item["material_status"], "score_id": item.get("score_id"),
            "structural_flags": item.get("audit", {}).get("structural_flags", {}),
            "fixed_model_bound_before_run": bool(item["existing_binding"]), "scope_note": item.get("scope_note", "")})
    genetics = json.loads((workspace / "deliverables/疾病全量材料核查_第五批_20261005/遗传病31项_材料总索引.json").read_text())["items"]
    for item in genetics:
        rule_path = workspace / "deliverables/疾病模型实际接入_20261005/monogenic_panels" / (item["trait_id"] + ".rule.json")
        inventory.append({"trait_id": item["trait_id"], "name_cn": item["name_cn"], "template": "遗传病",
            "fixed_rule_available": rule_path.exists(), "reason": "monogenic_rules_are_not_PGS_weights; controlled_variant_calls_needed"})
    if len(inventory) != 66: raise ValueError("full_disease_inventory_must_have_66_rows")
    _atomic_write(output / "all_disease_inventory.public.json", {"items": inventory, "patient_data_included": False})
    return reviews


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps({"prepared_models": len(prepare(args.workspace, args.output))}))
