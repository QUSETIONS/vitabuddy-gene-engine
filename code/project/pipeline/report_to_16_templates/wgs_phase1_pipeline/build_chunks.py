from __future__ import annotations

import argparse
from pathlib import Path

from pipeline_utils import ensure_dir, read_jsonl, write_json, write_jsonl


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Split normalized variants JSONL into fixed-size chunks.")
    parser.add_argument("--input", required=True, help="Path to variants.jsonl")
    parser.add_argument("--output-dir", required=True, help="Directory for chunk files")
    parser.add_argument("--chunk-size", type=int, default=5000, help="Variants per chunk")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    input_path = Path(args.input)
    output_dir = Path(args.output_dir)
    ensure_dir(output_dir)

    records = list(read_jsonl(input_path))
    manifest = []

    for chunk_index, start in enumerate(range(0, len(records), args.chunk_size), start=1):
        chunk_records = records[start : start + args.chunk_size]
        chunk_name = f"chunk_{chunk_index:04d}.jsonl"
        chunk_path = output_dir / chunk_name
        write_jsonl(chunk_path, chunk_records)
        manifest.append(
            {
                "chunk_id": chunk_index,
                "chunk_file": str(chunk_path),
                "start_record_index": start,
                "end_record_index": start + len(chunk_records) - 1,
                "record_count": len(chunk_records),
                "status": "ready",
            }
        )

    manifest_path = output_dir / "chunk_manifest.json"
    write_json(
        manifest_path,
        {
            "input_file": str(input_path),
            "total_variants": len(records),
            "chunk_size": args.chunk_size,
            "chunk_count": len(manifest),
            "chunks": manifest,
        },
    )
    print(f"Wrote {len(manifest)} chunks to {output_dir}")


if __name__ == "__main__":
    main()
