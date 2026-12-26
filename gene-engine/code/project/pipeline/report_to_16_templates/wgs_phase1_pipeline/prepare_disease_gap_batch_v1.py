"""Pin all selected complete alternatives before seeing individual scores."""
import argparse
import gzip
import hashlib
import json
import shutil
from pathlib import Path

from import_reviewed_pgs_asset_v1 import parse_reviewed_asset
from run_research_scores_v1 import _atomic_write

SELECTION = [
    ("PGS000081", "oral_cancer", "缺口批量取数_20261005", "Oral cavity and pharyngeal cancers"),
    ("PGS003448", "leukemia", "疾病材料第四批_20261005", "Acute lymphoblastic leukemia"),
    ("PGS003454", "lymphoma", "疾病材料第四批_20261005", "Diffuse large B-cell lymphoma"),
    ("PGS003455", "lymphoma", "疾病材料第四批_20261005", "Follicular lymphoma"),
    ("PGS003451", "lymphoma", "疾病材料第四批_20261005", "Marginal zone lymphoma"),
    ("PGS000650", "leukemia", "缺口批量取数_20261005", "Lymphoid leukemia, chronic"),
    ("PGS000649", "leukemia", "缺口批量取数_20261005", "Lymphoid leukemia, chronic"),
]


def prepare(workspace, output):
    if output.exists():
        raise ValueError("output_must_be_new")
    reviews, sources = [], []
    for pgs, condition, folder, endpoint in SELECTION:
        path = workspace / "deliverables" / folder / "pgs/scoring_files" / (pgs + "_hmPOS_GRCh38.txt.gz")
        raw = path.read_bytes()
        metadata = dict(line.lstrip("#").split("=", 1) for line in gzip.decompress(raw).decode().splitlines()
                        if line.startswith("#") and "=" in line)
        if metadata["pgs_id"] != pgs or metadata["trait_reported"] != endpoint:
            raise ValueError("selected_endpoint_changed")
        doi = metadata["citation"].split("doi:", 1)[1].strip()
        review = {"condition_id": condition, "pgs_id": pgs, "source_sha256": hashlib.sha256(raw).hexdigest(),
                  "trait_reported": endpoint, "trait_efo": metadata["trait_efo"],
                  "variants_number": int(metadata["variants_number"]), "weight_type": metadata["weight_type"],
                  "doi": doi, "population_label": "published_source_target_applicability_unassigned",
                  "research_use_authorized": True, "commercial_license_cleared": False,
                  "rights_note": "Isolated controlled research; commercial and clinical use not cleared.",
                  "endpoint_note": "Full published endpoint only; never the entire parent template category.",
                  "limited_endpoint": True, "catalog_url": "https://www.pgscatalog.org/score/" + pgs + "/"}
        if pgs in {"PGS000649", "PGS000650"}:
            if doi != "10.1016/j.ajhg.2020.08.025":
                raise ValueError("opaque_model_method_identity_changed")
            review.update(weight_adapter="reviewed_published_additive_opaque_units",
                          published_additive_method_reviewed=True, method_source_url="https://doi.org/" + doi,
                          identifier_policy="explicit_harmonized_coordinate_pair_unique_dbSNP")
        parse_reviewed_asset(raw, review)
        reviews.append(review); sources.append(path)
    output.mkdir(mode=0o700, parents=True)
    (output / "scoring_files").mkdir(mode=0o700)
    for path in sources:
        shutil.copyfile(path, output / "scoring_files" / path.name)
    _atomic_write(output / "reviews.json", {"schema_version": "reviewed-pgs-research-assets-v1", "models": reviews,
                                           "selected_before_personal_results": True})
    return reviews


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workspace", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    print(json.dumps({"prepared_complete_alternative_models": len(prepare(a.workspace, a.output))}))
