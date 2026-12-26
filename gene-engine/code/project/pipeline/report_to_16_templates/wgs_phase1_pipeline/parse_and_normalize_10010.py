from __future__ import annotations

import argparse
import json
from pathlib import Path

from pipeline_utils import (
    ensure_dir,
    has_interpretation_signal,
    is_called_alt_variant,
    normalize_variant,
    stream_variants,
    write_json,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Stream, normalize, and prefilter large variant files into a stable JSONL table.")
    parser.add_argument("--input", required=True, help="Path to the source JSON report.")
    parser.add_argument("--output-dir", required=True, help="Directory for normalized outputs.")
    parser.add_argument(
        "--keep-all",
        action="store_true",
        help="Keep every called-ALT variant instead of requiring an interpretation signal.",
    )
    parser.add_argument(
        "--include-uncalled",
        action="store_true",
        help="Audit-only: also retain 0/0 and missing genotypes. Never use this output for personal reports.",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    input_path = Path(args.input)
    output_dir = Path(args.output_dir)
    ensure_dir(output_dir)

    jsonl_path = output_dir / "variants.jsonl"
    stats_path = output_dir / "variants_stats.json"

    scanned_variant_count = 0
    retained_variant_count = 0
    sample_dropped_variant_ids = []
    uncalled_variant_count = 0

    with jsonl_path.open("w", encoding="utf-8") as handle:
        for raw_index, raw_variant in enumerate(stream_variants(input_path)):
            scanned_variant_count += 1
            normalized_record = normalize_variant(raw_variant, raw_index)
            if not args.include_uncalled and not is_called_alt_variant(normalized_record):
                uncalled_variant_count += 1
                if len(sample_dropped_variant_ids) < 20:
                    sample_dropped_variant_ids.append(normalized_record["variant_id"])
                continue
            keep_record = args.keep_all or has_interpretation_signal(normalized_record)
            if not keep_record:
                if len(sample_dropped_variant_ids) < 20:
                    sample_dropped_variant_ids.append(normalized_record["variant_id"])
                continue
            handle.write(json.dumps(normalized_record, ensure_ascii=False) + "\n")
            retained_variant_count += 1

    write_json(
        stats_path,
        {
            "input_file": str(input_path),
            "scanned_variant_count": scanned_variant_count,
            "retained_variant_count": retained_variant_count,
            "dropped_variant_count": scanned_variant_count - retained_variant_count,
            "uncalled_or_reference_variant_count": uncalled_variant_count,
            "sample_genotype_policy": "include_uncalled_audit_only" if args.include_uncalled else "called_alt_only",
            "prefilter_mode": "all_called_alt" if args.keep_all else "called_alt_with_interpretation_signal",
            "sample_dropped_variant_ids": sample_dropped_variant_ids,
            "output_jsonl": str(jsonl_path),
        },
    )
    print(f"Scanned {scanned_variant_count} variants and retained {retained_variant_count} to {jsonl_path}")


if __name__ == "__main__":
    main()
