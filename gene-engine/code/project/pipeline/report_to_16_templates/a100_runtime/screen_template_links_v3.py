"""Conservative, non-clinical links from review candidates to template topics.

Only explicit named aliases are screened. No match is a diagnosis, and no
unmatched candidate is a negative result. Output stays in the restricted queue.
"""

from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import os
from pathlib import Path


def suggested_links(candidate: dict) -> list[dict]:
    gene = str(candidate.get("gene") or "").upper()
    disease = str(candidate.get("clinvar", {}).get("ClinVar_Disease") or "")
    names = {part.strip().lower().replace("_", " ") for part in disease.split("|")}
    links = []
    if gene == "ATP7B" and "wilson disease" in names:
        links.append({
            "template": "遗传性疾病", "trait_id": "wilson_disease",
            "screen_type": "exact_named_condition_candidate",
            "boundary": "Condition name matches; inheritance, phase, call quality and clinical review remain unverified.",
        })
    if gene == "GJB2" and names & {"monogenic hearing loss", "nonsyndromic deafness"}:
        links.append({
            "template": "遗传性疾病", "trait_id": "congenital_deafness",
            "screen_type": "broader_hearing_condition_candidate",
            "boundary": "Hearing-related annotation is broader than the template; phenotype and inheritance must be reviewed.",
        })
    return links


def screen(queue_path: Path) -> dict:
    source = json.loads(queue_path.read_text(encoding="utf-8"))
    if source.get("purpose") != "restricted clinical review queue; not a report and not for frontend upload":
        raise ValueError("unexpected input queue contract")
    suggestions = []
    kinds = Counter()
    for candidate in source.get("candidates", []):
        if candidate.get("finding_status") != "annotation_candidate_not_clinically_interpreted":
            raise ValueError("candidate is not in review-only state")
        for link in suggested_links(candidate):
            kinds[link["screen_type"]] += 1
            suggestions.append({"variant": candidate.get("variant"), "suggestion": link})
    return {
        "purpose": "restricted name-based template review hints; not a diagnosis or report",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "source_queue": str(queue_path),
        "total_candidates": len(source.get("candidates", [])),
        "suggestion_count": len(suggestions),
        "suggestion_types": dict(kinds),
        "unmatched_count": len(source.get("candidates", [])) - len({json.dumps(x["variant"], sort_keys=True) for x in suggestions}),
        "unmatched_meaning": "No safe direct name link; not benign and not a negative test.",
        "suggestions": suggestions,
    }


def write_exclusive(path: Path, payload: dict) -> None:
    descriptor = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--queue", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = screen(args.queue)
    write_exclusive(args.output, result)
    print(json.dumps({
        "output": str(args.output), "candidate_count": result["total_candidates"],
        "suggestion_count": result["suggestion_count"],
        "suggestion_types": result["suggestion_types"], "not_for_upload": True,
    }, ensure_ascii=False))
