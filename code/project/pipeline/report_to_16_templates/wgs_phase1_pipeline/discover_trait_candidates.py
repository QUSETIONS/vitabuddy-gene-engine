from __future__ import annotations

import argparse
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Tuple

from pipeline_utils import TEXT_READ_ENCODING, ensure_dir, flatten_to_text, is_called_alt_variant, load_json, normalize_variant, stream_variants, write_json

VALUE_SPLIT_RE = re.compile(r"\s+\|\s+|;")
GENERIC_PATTERNS = (
    "disease models",
    "experimental",
    "animal",
    "somatic",
    "protein level",
    "baseline",
    "adjusted for",
    "sex score",
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Discover trait candidates from a report JSON and keyword map.")
    parser.add_argument("--report-json", required=True, help="Path to 10010_report.json")
    parser.add_argument("--keyword-map", required=True, help="Path to template_keyword_map.json")
    parser.add_argument("--output", required=True, help="Path to candidate discovery JSON output")
    return parser


def split_values(raw_text: Any) -> List[str]:
    text = flatten_to_text(raw_text)
    if not text:
        return []
    return [part.strip() for part in VALUE_SPLIT_RE.split(text) if part.strip()]


def normalize_slug(value: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")
    return slug or "unknown_trait"


def infer_templates(term: str, keyword_map: Dict[str, List[str]]) -> List[str]:
    lowered = term.lower()
    matched: List[str] = []
    for keyword, template_names in keyword_map.items():
        if keyword.lower() in lowered:
            for template_name in template_names:
                if template_name not in matched:
                    matched.append(template_name)
    return matched


def is_generic_term(term: str) -> bool:
    lowered = term.lower()
    return any(pattern in lowered for pattern in GENERIC_PATTERNS)


def rank_candidate_sources(per_source_counts: Dict[str, int]) -> int:
    score = 0
    if per_source_counts.get("omim_phenotypes", 0):
        score += 3
    if per_source_counts.get("gwas_traits", 0):
        score += 2
    if per_source_counts.get("pharmgkb_phenotypes", 0):
        score += 1
    if per_source_counts.get("ctd_disease_names", 0):
        score += 1
    return score


def main() -> None:
    args = build_parser().parse_args()
    keyword_map = load_json(Path(args.keyword_map))
    output_path = Path(args.output)
    ensure_dir(output_path.parent)

    source_fields = ["gwas_traits", "ctd_disease_names", "omim_phenotypes", "pharmgkb_phenotypes"]
    field_counters = {field: Counter() for field in source_fields}
    term_sources: Dict[str, Counter[str]] = defaultdict(Counter)

    for raw_index, raw_variant in enumerate(stream_variants(Path(args.report_json))):
        variant = normalize_variant(raw_variant, raw_index)
        if not is_called_alt_variant(variant):
            continue
        for field in source_fields:
            for term in split_values(variant.get(field)):
                field_counters[field][term] += 1
                term_sources[term][field] += 1

    candidate_rows: List[Dict[str, Any]] = []
    for term, per_source_counter in term_sources.items():
        if is_generic_term(term):
            continue
        templates = infer_templates(term, keyword_map)
        if not templates:
            continue
        total_count = sum(per_source_counter.values())
        source_score = rank_candidate_sources(dict(per_source_counter))
        if total_count < 8 and source_score < 3:
            continue
        candidate_rows.append(
            {
                "trait_term": term,
                "trait_id_suggestion": normalize_slug(term),
                "candidate_templates": templates,
                "total_annotation_hits": total_count,
                "source_counts": dict(sorted(per_source_counter.items())),
                "source_score": source_score,
            }
        )

    candidate_rows.sort(
        key=lambda row: (
            -row["source_score"],
            -row["total_annotation_hits"],
            row["trait_term"].lower(),
        )
    )

    top_terms_by_source = {
        field: [
            {"term": term, "count": count, "candidate_templates": infer_templates(term, keyword_map)}
            for term, count in counter.most_common(50)
            if not is_generic_term(term)
        ]
        for field, counter in field_counters.items()
    }

    payload = {
        "report_path": str(Path(args.report_json)),
        "keyword_map_path": str(Path(args.keyword_map)),
        "source_fields": source_fields,
        "candidate_count": len(candidate_rows),
        "top_terms_by_source": top_terms_by_source,
        "candidate_traits": candidate_rows[:200],
    }
    write_json(output_path, payload)
    print(f"Wrote {output_path}")


if __name__ == "__main__":
    main()
