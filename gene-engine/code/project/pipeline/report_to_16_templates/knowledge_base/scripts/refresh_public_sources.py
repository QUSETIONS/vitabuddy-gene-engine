#!/usr/bin/env python3
"""Refresh attribution-preserving, non-personal public knowledge-base snapshots."""

from __future__ import annotations

import concurrent.futures
import csv
import datetime as dt
import json
import io
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT.parent / "wgs_phase1_pipeline" / "config" / "health_risk_model_registry.json"
DOWNLOADS = ROOT / "downloads"
DERIVED = ROOT / "derived"
CLINGEN_URL = "https://search.clinicalgenome.org/kb/gene-validity/download"
PGS_TRAIT_URL = "https://www.pgscatalog.org/rest/trait/search?term={}"
PGS_METADATA_BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/pgs_all_metadata_{}.csv"
PGS_METADATA_TABLES = {
    "scores": "pgs_all_metadata_scores.csv",
    "performance_metrics": "pgs_all_metadata_performance_metrics.csv",
    "evaluation_sample_sets": "pgs_all_metadata_evaluation_sample_sets.csv",
    "score_development_samples": "pgs_all_metadata_score_development_samples.csv",
    "publications": "pgs_all_metadata_publications.csv",
    "efo_traits": "pgs_all_metadata_efo_traits.csv",
    "cohorts": "pgs_all_metadata_cohorts.csv",
}
USER_AGENT = "VitaBuddy-Public-Knowledge-Index/1.0 (research; contact project maintainer)"

# Search aliases are exact ontology labels to look for, not fuzzy disease joins.
ALIASES = {
    "lung_cancer": ["lung cancer", "lung carcinoma"],
    "gastric_cancer": ["gastric cancer", "stomach cancer"],
    "liver_cancer": ["liver cancer", "hepatocellular carcinoma"],
    "colorectal_cancer": ["colorectal cancer", "colon cancer", "rectal cancer"],
    "esophageal_cancer": ["esophageal cancer", "esophagus cancer"],
    "pancreatic_cancer": ["pancreatic cancer", "pancreatic carcinoma"],
    "thyroid_cancer": ["thyroid cancer", "thyroid carcinoma"],
    "breast_cancer": ["breast cancer", "breast carcinoma", "female breast carcinoma"],
    "prostate_cancer": ["prostate cancer", "prostate carcinoma"],
    "nasopharyngeal_cancer": ["nasopharyngeal cancer", "nasopharyngeal carcinoma"],
    "laryngeal_cancer": ["laryngeal cancer", "laryngeal carcinoma"],
    "oral_cancer": ["oral cancer", "oral cavity cancer"],
    "renal_cancer": ["renal cancer", "kidney cancer", "renal cell carcinoma"],
    "bladder_cancer": ["bladder cancer", "bladder carcinoma"],
    "melanoma": ["melanoma", "cutaneous melanoma"],
    "neuroblastoma": ["neuroblastoma"],
    "lymphoma": ["lymphoma", "non-hodgkin lymphoma", "hodgkin lymphoma"],
    "leukemia": ["leukemia", "leukaemia"],
    "multiple_myeloma": ["multiple myeloma"],
    "gallbladder_cancer": ["gallbladder cancer", "gallbladder carcinoma"],
    "alzheimers_disease": ["alzheimer disease", "alzheimer's disease"],
    "parkinsons_disease": ["parkinson disease", "parkinson's disease"],
    "schizophrenia": ["schizophrenia"],
    "bipolar_disorder": ["bipolar disorder"],
    "major_depressive_disorder": ["major depressive disorder", "major depression"],
    "anxiety_disorder": ["anxiety disorder"],
    "ocd": ["obsessive-compulsive disorder", "obsessive compulsive disorder"],
    "autism": ["autism", "autism spectrum disorder"],
    "adhd": ["attention deficit hyperactivity disorder", "adhd"],
    "epilepsy": ["epilepsy"],
    "migraine": ["migraine", "migraine disorder"],
    "dyslexia": ["dyslexia", "developmental dyslexia"],
    "narcolepsy": ["narcolepsy"],
    "restless_legs_syndrome": ["restless legs syndrome"],
    "als": ["amyotrophic lateral sclerosis", "als"],
}


def get_text(url: str) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=45) as response:
        return response.read().decode("utf-8")


def fetch_pgs_alias(alias: str) -> dict:
    url = PGS_TRAIT_URL.format(urllib.parse.quote(alias, safe=""))
    last_error = None
    for attempt in range(3):
        try:
            payload = json.loads(get_text(url))
            norm = alias.casefold().strip()
            exact = [
                row for row in payload.get("results", [])
                if str(row.get("label", "")).casefold().strip() == norm
            ]
            return {
                "query_alias": alias,
                "query_url": url,
                "exact_traits": [
                    {
                        "trait_id": row.get("id"),
                        "trait_label": row.get("label"),
                        "associated_pgs_ids": sorted(set(row.get("associated_pgs_ids") or [])),
                    }
                    for row in exact
                ],
            }
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            last_error = str(exc)
            time.sleep(1.5 * (attempt + 1))
    return {"query_alias": alias, "query_url": url, "error": last_error, "exact_traits": []}


def refresh_pgs_index(registry: dict, retrieved_at: str) -> tuple[dict, list[dict]]:
    tasks = [(disease_id, alias) for disease_id in registry["inventory"]
             for alias in ALIASES.get(disease_id, [disease_id.replace("_", " ")])]
    results: dict[tuple[str, str], dict] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        future_map = {pool.submit(fetch_pgs_alias, alias): (disease_id, alias)
                      for disease_id, alias in tasks}
        for future in concurrent.futures.as_completed(future_map):
            results[future_map[future]] = future.result()

    diseases = []
    score_rows: dict[str, dict] = {}
    for disease_id in registry["inventory"]:
        aliases = ALIASES.get(disease_id, [disease_id.replace("_", " ")])
        searches = [results[(disease_id, alias)] for alias in aliases]
        trait_map = {}
        for search in searches:
            for trait in search["exact_traits"]:
                trait_id = trait.get("trait_id") or trait["trait_label"]
                existing = trait_map.setdefault(trait_id, {
                    **trait, "matched_aliases": [],
                })
                existing["matched_aliases"].append(search["query_alias"])
                for pgs_id in trait["associated_pgs_ids"]:
                    score_rows.setdefault(pgs_id, {"pgs_id": pgs_id, "trait_ids": set()})
                    score_rows[pgs_id]["trait_ids"].add(trait_id)
        traits = sorted(trait_map.values(), key=lambda row: (row.get("trait_label") or "").casefold())
        ids = sorted({pgs_id for row in traits for pgs_id in row["associated_pgs_ids"]})
        diseases.append({
            "condition_id": disease_id,
            "search_aliases": aliases,
            "exact_trait_match_count": len(traits),
            "unique_associated_pgs_id_count": len(ids),
            "associated_pgs_ids": ids,
            "matched_traits": traits,
            "search_errors": [row for row in searches if row.get("error")],
            "status": "discovery_only_not_model_reviewed",
        })

    score_index = [
        {"pgs_id": pgs_id, "matched_condition_trait_ids": sorted(row["trait_ids"]),
         "metadata_url": f"https://www.pgscatalog.org/rest/score/{pgs_id}/"}
        for pgs_id, row in sorted(score_rows.items())
    ]
    return ({
        "dataset_id": "vitabuddy_pgs_trait_candidate_index",
        "retrieved_at": retrieved_at,
        "source": "PGS Catalog REST API trait/search",
        "source_url": "https://www.pgscatalog.org/rest/",
        "method": "Exact matched ontology label for each declared disease alias; PGS IDs deduplicated within each condition.",
        "caution": "Counts are discovery leads, not approved or validated models. Parent/child traits are not merged unless explicitly queried. Score-level license, ancestry, weight file, phenotype, independent validation and platform compatibility remain to be reviewed.",
        "conditions": diseases,
        "unique_score_index": score_index,
    }, [
        {"condition_id": row["condition_id"], "exact_trait_match_count": row["exact_trait_match_count"],
         "unique_associated_pgs_id_count": row["unique_associated_pgs_id_count"],
         "associated_pgs_ids": ";".join(row["associated_pgs_ids"]), "status": row["status"]}
        for row in diseases
    ])


def refresh_clingen(retrieved_at: str) -> tuple[Path, list[dict[str, str]]]:
    raw = get_text(CLINGEN_URL)
    snapshot_date = dt.datetime.fromisoformat(retrieved_at.replace("Z", "+00:00")).date().isoformat()
    destination = DOWNLOADS / f"clingen_gene_disease_validity_{snapshot_date}.csv"
    destination.write_text(raw, encoding="utf-8")
    records = []
    for row in csv.reader(io.StringIO(raw)):
        if row and row[0] == "GENE SYMBOL":
            header = row
            break
    else:
        raise ValueError("Could not find the ClinGen gene-disease validity header")
    for row in csv.reader(io.StringIO(raw)):
        if len(row) == len(header) and row[0] not in {"GENE SYMBOL", "+++++++++++"}:
            if row[1].startswith("HGNC:"):
                records.append(dict(zip(header, row)))
    normalized = DOWNLOADS / f"clingen_gene_disease_validity_normalized_{snapshot_date}.csv"
    with normalized.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        writer.writerows(records)
    return normalized, records


def download_pgs_metadata() -> dict[str, list[dict[str, str]]]:
    tables = {}
    for table_name, filename in PGS_METADATA_TABLES.items():
        url = PGS_METADATA_BASE.format(table_name)
        raw = get_text(url)
        (DOWNLOADS / filename).write_text(raw, encoding="utf-8")
        tables[table_name] = list(csv.DictReader(io.StringIO(raw)))
    return tables


def write_pgs_candidate_tables(pgs_payload: dict, tables: dict[str, list[dict[str, str]]]) -> dict:
    score_ids = {row["pgs_id"] for row in pgs_payload["unique_score_index"]}
    score_rows = [row for row in tables["scores"] if row.get("Polygenic Score (PGS) ID") in score_ids]
    performance_rows = [row for row in tables["performance_metrics"] if row.get("Evaluated Score") in score_ids]
    sample_rows = [row for row in tables["evaluation_sample_sets"] if row.get("Polygenic Score (PGS) ID") in score_ids]

    def save_csv(name: str, rows: list[dict[str, str]]) -> None:
        if not rows:
            return
        fields = list(rows[0].keys())
        with (DERIVED / name).open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    save_csv("pgs_score_candidates.csv", score_rows)
    save_csv("pgs_score_performance.csv", performance_rows)
    save_csv("pgs_score_evaluation_samples.csv", sample_rows)
    return {
        "matched_score_metadata_rows": len(score_rows),
        "matched_performance_rows": len(performance_rows),
        "matched_evaluation_sample_rows": len(sample_rows),
        "scores_with_explicit_license_field": sum(bool(row.get("License/Terms of Use")) for row in score_rows),
    }


def main() -> None:
    DOWNLOADS.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)
    registry = json.loads(REGISTRY.read_text(encoding="utf-8"))
    retrieved_at = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")

    clingen_path, clingen_rows = refresh_clingen(retrieved_at)
    pgs_payload, rows = refresh_pgs_index(registry, retrieved_at)
    (DERIVED / "pgs_trait_candidates.json").write_text(
        json.dumps(pgs_payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    with (DERIVED / "pgs_trait_candidates.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    pgs_metadata = download_pgs_metadata()
    pgs_candidate_summary = write_pgs_candidate_tables(pgs_payload, pgs_metadata)

    print(json.dumps({
        "clingen_snapshot": str(clingen_path.relative_to(ROOT)),
        "conditions_indexed": len(pgs_payload["conditions"]),
        "unique_pgs_ids": len(pgs_payload["unique_score_index"]),
        "clingen_gene_disease_rows": len(clingen_rows),
        "pgs_candidate_metadata": pgs_candidate_summary,
        "pgs_index": "derived/pgs_trait_candidates.json",
        "license_note": "IHME and CC BY-NC-ND cancer article data were not downloaded or copied.",
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
