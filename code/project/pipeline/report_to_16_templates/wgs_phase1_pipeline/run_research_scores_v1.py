"""Batch runner for research-only disease genetic scores.

This orchestrator never converts a raw score into a percentile, probability, or
user tier. Missing assets and unapproved plugins become explicit not-rated rows;
only malformed model specifications or corrupted assets are hard failures.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import tempfile
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

try:
    from disease_algorithm_kernel_v1 import (
        DiseaseAlgorithmError,
        ModelSpecError,
        not_rated_result,
    )
except ModuleNotFoundError:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from disease_algorithm_kernel_v1 import (
        DiseaseAlgorithmError,
        ModelSpecError,
        not_rated_result,
    )

from disease_research_adapters_v1 import AdapterAssetError, score_research_adapter, validate_research_input
from disease_algorithm_kernel_v1 import SampleInputError
from research_catalog_v1 import build_research_catalog_from_registry
from research_input_manifest_v1 import load_research_input_manifest, ResearchManifestError

RUNNER_SCHEMA_VERSION = "research-score-runner-v1"
SCOPE = "research_only_not_for_personal_tiering"


class ResearchRunnerError(ValueError):
    """The batch catalog or asset binding is unsafe."""


def _text(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ResearchRunnerError(f"missing_{field}")
    return value.strip()


def _asset_hash(asset: bytes) -> str:
    return hashlib.sha256(asset).hexdigest()


def _not_rated(plugin: Mapping[str, Any], reason: str) -> dict[str, Any]:
    result = not_rated_result(plugin, [reason])
    result["registry_condition_id"] = plugin.get("registry_condition_id", plugin.get("condition_id"))
    result["model_id"] = plugin.get("model_id")
    result["adapter_id"] = plugin.get("adapter_id")
    return result


def _score_with_adapter(plugin: Mapping[str, Any], sample: Mapping[str, Any], assets: Mapping[str, bytes]) -> dict[str, Any]:
    if plugin.get("plugin_state") != "research_only":
        return _not_rated(plugin, str(plugin.get("not_rated_reason") or "not_rated_model_unapproved"))
    adapter = _text(plugin.get("adapter_id"), "adapter_id")
    if adapter == "apoe":
        return _not_rated(plugin, "not_rated_apoe_adapter_requires_target_call_review")
    if adapter not in {"generic_additive", "pgs002294", "ckb_prs4"}:
        return _not_rated(plugin, "not_rated_adapter_not_registered")
    asset_id = plugin.get("asset_id")
    if not isinstance(asset_id, str) or asset_id not in assets:
        return _not_rated(plugin, "not_rated_missing_score_asset")
    asset = assets[asset_id]
    if not isinstance(asset, bytes):
        return _not_rated(plugin, "not_rated_invalid_score_asset")
    expected_hash = plugin.get("score_asset_sha256")
    if not isinstance(expected_hash, str) or _asset_hash(asset) != expected_hash:
        raise ResearchRunnerError(f"score_asset_hash_mismatch:{asset_id}")
    sample_section = sample.get(str(plugin.get("input_key") or asset_id))
    if not isinstance(sample_section, Mapping):
        return _not_rated(plugin, "not_rated_input_incomplete")
    try:
        validate_research_input(sample_section, sample["sample_id"])
        return score_research_adapter(plugin, sample_section, asset)
    except SampleInputError as error:
        reason = "not_rated_input_incomplete" if "missing" in str(error) or "incomplete" in str(error) else "not_rated_input_or_qc_failure"
        result = _not_rated(plugin, reason)
        result["input_error_code"] = str(error)
        return result


def run_research_scores(catalog: Mapping[str, Any], sample: Mapping[str, Any], assets: Mapping[str, bytes], *, detail: bool = False, registry: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Run all catalog plugins for one de-identified sample."""
    if not isinstance(catalog, Mapping) or catalog.get("schema_version") != "disease-algorithm-catalog-v1":
        raise ResearchRunnerError("catalog_schema_version_mismatch")
    if catalog.get("registry_passthrough") is True:
        if registry is None:
            raise ResearchRunnerError("registry_passthrough_requires_registry")
        catalog = build_research_catalog_from_registry(registry, catalog)
    policy = catalog.get("policy", {})
    if not isinstance(policy, Mapping) or any(policy.get(key) is True for key in ("allow_user_tiering", "allow_percentile", "allow_absolute_risk")):
        raise ResearchRunnerError("unsupported_personal_risk_policy")
    if not isinstance(sample, Mapping):
        raise ResearchRunnerError("sample_not_object")
    _text(sample.get("sample_id"), "sample_id")
    plugins = catalog.get("plugins")
    if not isinstance(plugins, list) or not plugins:
        raise ResearchRunnerError("plugins_missing_or_empty")
    rows: list[dict[str, Any]] = []
    hard_failures: list[str] = []
    seen: set[str] = set()
    for plugin in plugins:
        if not isinstance(plugin, Mapping):
            raise ResearchRunnerError("invalid_plugin")
        plugin_id = _text(plugin.get("condition_id"), "condition_id")
        if plugin_id in seen:
            raise ResearchRunnerError("duplicate_plugin_id")
        seen.add(plugin_id)
        try:
            result = _score_with_adapter(plugin, sample, assets)
        except (ModelSpecError, ResearchRunnerError, AdapterAssetError) as error:
            hard_failures.append(f"{plugin['condition_id']}:{error}")
            continue
        except DiseaseAlgorithmError:
            result = _not_rated(plugin, "not_rated_input_or_qc_failure")
        rows.append(result)
    if hard_failures:
        raise ResearchRunnerError(";".join(hard_failures))
    status_counts = Counter(row["status"] for row in rows)
    reason_counts = Counter(reason for row in rows for reason in row.get("not_rated_reasons", []))
    summary = {
        "runner_schema_version": RUNNER_SCHEMA_VERSION,
        "scope": SCOPE,
        "plugin_count": len(rows),
        "condition_count": len({row["registry_condition_id"] for row in rows}),
        "status_counts": dict(sorted(status_counts.items())),
        "scored_research_only_count": status_counts["scored_research_only"],
        "not_rated_count": status_counts["not_rated"],
        "not_rated_reason_counts": dict(sorted(reason_counts.items())),
        "input_kind": sample.get("input_kind", "unspecified"),
        "clinical_performance_evaluated": False,
        "personal_tiering_enabled": False,
        "case_level_data_included": detail,
        "sample_id_included": False,
        "results": rows if detail else None,
    }
    return summary


def _atomic_write(path: Path, data: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, prefix=f".{path.name}.", delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
        os.replace(temporary, path)
        os.chmod(path, 0o600)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", required=True, type=Path)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--sample", type=Path)
    inputs.add_argument("--input-manifest", type=Path)
    parser.add_argument("--registry", type=Path)
    parser.add_argument("--catalog-output", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--detail-output", type=Path)
    parser.add_argument("--asset", action="append", default=[], metavar="ID=PATH")
    args = parser.parse_args(argv)
    try:
        catalog = json.loads(args.catalog.read_text(encoding="utf-8"))
        if not isinstance(catalog, Mapping):
            raise ResearchRunnerError("catalog_not_object")
        input_paths = [args.catalog]
        if catalog.get("registry_passthrough") is True:
            registry_path = args.registry or args.catalog.parent / _text(catalog.get("source_registry"), "source_registry")
            registry = json.loads(registry_path.read_text(encoding="utf-8"))
            catalog = build_research_catalog_from_registry(registry, catalog)
            input_paths.append(registry_path)
        elif args.registry:
            raise ResearchRunnerError("registry_requires_passthrough_catalog")
        if args.input_manifest:
            if args.asset:
                raise ResearchRunnerError("manifest_assets_cannot_be_overridden")
            sample, assets, manifest_paths = load_research_input_manifest(args.input_manifest)
            input_paths.extend(manifest_paths)
        else:
            sample = json.loads(args.sample.read_text(encoding="utf-8"))
            input_paths.append(args.sample)
            assets = {}
            for binding in args.asset:
                if "=" not in binding:
                    raise ResearchRunnerError("asset_binding_requires_ID_equals_PATH")
                asset_id, path = binding.split("=", 1)
                if asset_id in assets:
                    raise ResearchRunnerError("duplicate_asset_binding")
                assets[_text(asset_id, "asset_id")] = Path(path).read_bytes()
                input_paths.append(Path(path))
        outputs = [p.resolve() for p in (args.output, args.detail_output, args.catalog_output) if p]
        if len(set(outputs)) != len(outputs) or set(outputs) & {p.resolve() for p in input_paths}:
            raise ResearchRunnerError("output_paths_collide_with_inputs_or_each_other")
        summary = run_research_scores(catalog, sample, assets, detail=bool(args.detail_output))
        aggregate = {**summary, "results": None, "case_level_data_included": False}
        _atomic_write(args.output, aggregate)
        if args.detail_output:
            _atomic_write(args.detail_output, summary)
        if args.catalog_output:
            _atomic_write(args.catalog_output, catalog)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ResearchRunnerError, ResearchManifestError, ModelSpecError):
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
