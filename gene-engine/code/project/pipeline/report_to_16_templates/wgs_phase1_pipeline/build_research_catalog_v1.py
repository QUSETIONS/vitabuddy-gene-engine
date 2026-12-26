"""Build a research catalog for every registry condition without reading sample data."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from disease_algorithm_kernel_v1 import ModelSpecError
from research_catalog_v1 import build_research_catalog_from_registry
from run_research_scores_v1 import _atomic_write


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", required=True, type=Path)
    parser.add_argument("--policy", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        if args.output.resolve() in {args.registry.resolve(), args.policy.resolve()}:
            raise ModelSpecError("output_would_overwrite_catalog_input")
        registry = json.loads(args.registry.read_text(encoding="utf-8"))
        policy = json.loads(args.policy.read_text(encoding="utf-8"))
        _atomic_write(args.output, build_research_catalog_from_registry(registry, policy))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ModelSpecError):
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
