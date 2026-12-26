from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List

from pipeline_utils import ensure_dir, load_json, write_json


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Summarize template evidence files into compact stats.")
    parser.add_argument("--input-dir", required=True, help="Directory containing template_evidence/*.json")
    parser.add_argument("--output-dir", required=True, help="Directory for summary outputs")
    return parser


def summarize_file(path: Path) -> Dict[str, Any]:
    payload = load_json(path)
    variants: List[Dict[str, Any]] = payload.get("variants", [])
    genes = sorted({variant.get("gene") for variant in variants if variant.get("gene")})
    rsids = sorted({variant.get("rsid") for variant in variants if variant.get("rsid")})
    evidence_counter = Counter()
    for variant in variants:
        evidence_counter.update(variant.get("evidence_sources", []))
    return {
        "template_name": payload.get("template_name", path.stem),
        "variant_count": len(variants),
        "gene_count": len(genes),
        "genes": genes,
        "rsid_count": len(rsids),
        "rsids": rsids,
        "evidence_types": dict(sorted(evidence_counter.items())),
    }


def main() -> None:
    args = build_parser().parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    ensure_dir(output_dir)

    all_summaries = []
    for evidence_file in sorted(input_dir.glob("*.json")):
        summary = summarize_file(evidence_file)
        all_summaries.append(summary)
        write_json(output_dir / evidence_file.name, summary)

    write_json(
        output_dir / "summary_index.json",
        {
            "template_count": len(all_summaries),
            "templates": all_summaries,
        },
    )
    print(f"Wrote {len(all_summaries)} template summaries to {output_dir}")


if __name__ == "__main__":
    main()
