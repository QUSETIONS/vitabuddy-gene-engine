"""Prepare hash-pinned public disease assets, never patient inputs or risk labels."""
import argparse
import gzip
import hashlib
import json
import shutil
from pathlib import Path

SELECTION = {
    "PGS000087": ("thyroid_cancer", "Thyroid cancer"),
    "PGS004601": ("prostate_cancer", "Prostate cancer"),
    "PGS001774": ("parkinsons_disease", "Parkinson's disease"),
    "PGS001807": ("bladder_cancer", "Bladder cancer"),
    "PGS003450": ("multiple_myeloma", "Multiple myeloma"),
    "PGS000386": ("pancreatic_cancer", "Pancreatic cancer"),
    "PGS000362": ("laryngeal_cancer", "Cancer of larynx"),
    "PGS000410": ("melanoma", "Melanomas of skin (diagnosis or history)"),
    "PGS000654": ("multiple_myeloma", "Multiple myeloma"),
}


def prepare(workspace, output):
    from import_reviewed_pgs_asset_v1 import parse_reviewed_asset
    output.mkdir(parents=True, exist_ok=True)
    assets = output / "scoring_files"
    assets.mkdir(exist_ok=True)
    models = []
    for pgs, (condition, expected_trait) in SELECTION.items():
        filename = pgs + "_hmPOS_GRCh38.txt.gz"
        candidates = [workspace / "deliverables/缺口批量取数_20261005/pgs/scoring_files" / filename,
                      workspace / "analysis/risk-data-collection-20260927/raw/pgs/scoring_files" / filename]
        source = next((p for p in candidates if p.is_file()), None)
        if source is None:
            raise ValueError("missing_full_source_asset:" + pgs)
        raw = source.read_bytes()
        metadata = dict(line.lstrip("#").split("=", 1) for line in gzip.decompress(raw).decode().splitlines()
                        if line.startswith("#") and "=" in line)
        if metadata["trait_reported"] != expected_trait:
            raise ValueError("reviewed_endpoint_changed:" + pgs)
        doi = metadata["citation"].split("doi:")[1]
        review = {"condition_id": condition, "pgs_id": pgs, "source_sha256": hashlib.sha256(raw).hexdigest(),
                  "trait_reported": expected_trait, "trait_efo": metadata["trait_efo"],
                  "variants_number": int(metadata["variants_number"]), "weight_type": metadata["weight_type"],
                  "doi": doi, "population_label": "published_source_population_target_applicability_unassigned",
                  "research_use_authorized": True, "commercial_license_cleared": False,
                  "rights_note": "Controlled research only. Upstream and author terms require separate commercial clearance.",
                  "catalog_url": "https://www.pgscatalog.org/score/" + pgs + "/",
                  "endpoint_note": "Published endpoint preserved. Historical diagnosis and inherited susceptibility are not current diagnosis; no probability or personal tier.",
                  "identifier_policy": "explicit_harmonized_coordinate_pair_unique_dbSNP"}
        if metadata["weight_type"] == "NR":
            if doi != "10.1016/j.ajhg.2020.08.025":
                raise ValueError("unreviewed_NR_method")
            review.update(weight_adapter="reviewed_published_additive_opaque_units",
                          published_additive_method_reviewed=True, method_source_url="https://doi.org/" + doi,
                          method_note="Published weighted-sum method, original coefficients unchanged; Catalog NR retained as opaque units, never relabeled beta/logOR.")
        parse_reviewed_asset(raw, review)
        target = assets / filename
        if target.exists() and target.read_bytes() != raw:
            raise ValueError("refuse_overwrite_changed_source_asset")
        if not target.exists():
            shutil.copyfile(source, target)
        models.append(review)
    result = {"schema_version": "reviewed-pgs-research-assets-v1", "review_date": "2026-10-05",
              "scope": "complete_fixed_public_disease_assets_no_patient_or_personal_grading", "models": models}
    (output / "reviews.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = prepare(args.workspace, args.output)
    print(json.dumps({"models_prepared": len(result["models"]),
                      "distinct_conditions": len(set(m["condition_id"] for m in result["models"])),
                      "full_loci": sum(m["variants_number"] for m in result["models"]), "patient_data_read": False}))
