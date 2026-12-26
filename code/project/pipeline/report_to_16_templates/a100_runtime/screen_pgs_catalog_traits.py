#!/usr/bin/env python3
"""Bounded PGS Catalog metadata discovery; not model selection or validation."""

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


TEMPLATE = Path(__file__).resolve().parents[3] / "frontend/src/data/gene-report/健康风险.json"
SPECIAL = {
    "alzheimers_disease": "Alzheimer disease",
    "ocd": "obsessive compulsive disorder",
    "adhd": "attention deficit hyperactivity disorder",
    "als": "amyotrophic lateral sclerosis",
    "autism": "autism spectrum disorder",
}


def main():
    template = json.loads(TEMPLATE.read_text(encoding="utf-8"))["health_risk"]
    traits = [t for category in template["categories"] for t in category["traits"]]
    if len(traits) != 35:
        raise ValueError(f"expected 35 current template traits, got {len(traits)}")
    for i, trait in enumerate(traits):
        tid = trait["trait_id"]
        if tid == "breast_cancer":
            continue  # previously reviewed in depth
        term = SPECIAL.get(tid, tid.replace("_", " "))
        url = "https://www.pgscatalog.org/rest/trait/search?" + urllib.parse.urlencode(
            {"term": term, "exact": 1, "limit": 50})
        try:
            with urllib.request.urlopen(url, timeout=20) as response:
                data = json.load(response)
            results = data.get("results", [])
            exact = [item for item in results if item.get("label", "").casefold() == term.casefold()]
            ids = sorted({score for item in exact for score in item.get("associated_pgs_ids", [])})
            output = {"trait_id": tid, "query": term, "catalog_total": data.get("count"),
                      "retrieved": len(results), "exact_ontology_labels": [x.get("id") for x in exact],
                      "exact_label_associated_score_count": len(ids),
                      "pagination_complete": data.get("next") is None,
                      "scope": "catalog metadata only; no model selected"}
        except Exception as exc:
            output = {"trait_id": tid, "query": term, "error": type(exc).__name__,
                      "scope": "catalog metadata only; no model selected"}
        print(json.dumps(output, ensure_ascii=False), flush=True)
        if i < len(traits) - 1:
            time.sleep(0.7)


if __name__ == "__main__":
    main()
