"""Normalize reviewed assets and coordinated calls into the shared additive kernel."""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Mapping
from typing import Any

from disease_algorithm_kernel_v1 import (
    ModelSpecError, SampleInputError, admit_result, validate_model_spec,
)


class AdapterAssetError(ValueError):
    """A bound asset or adapter declaration is inconsistent."""


def validate_research_input(sample: Mapping[str, Any], sample_id: str) -> None:
    if sample.get("sample_id") != sample_id:
        raise SampleInputError("sample_section_identity_mismatch")
    for field in ("callset_sha256", "reference_sha256"):
        if not isinstance(sample.get(field), str) or not re.fullmatch(r"[0-9a-f]{64}", sample[field]):
            raise SampleInputError("missing_or_invalid_" + field)
    for field in ("qc_policy_reference", "allele_coordination_reference"):
        if not isinstance(sample.get(field), str) or not sample[field].strip():
            raise SampleInputError("missing_" + field)


def _coordinated_model(plugin: Mapping[str, Any], loci: Mapping, sample: Mapping[str, Any], build: str) -> tuple[dict, dict]:
    if sample.get("genome_build") != build:
        raise SampleInputError("genome_build_mismatch")
    calls = sample.get("calls")
    if not isinstance(calls, list):
        raise SampleInputError("calls_not_list")
    index = {}
    for call in calls:
        if not isinstance(call, Mapping):
            raise SampleInputError("invalid_call")
        chrom = str(call.get("chrom", "")).removeprefix("chr")
        pos = call.get("position")
        if not chrom.isdecimal() or isinstance(pos, bool) or not isinstance(pos, int) or pos < 1:
            raise SampleInputError("invalid_call_coordinate")
        key = (chrom, pos)
        if key in index:
            raise SampleInputError("duplicate_call")
        index[key] = call
    if set(index) != set(loci):
        raise SampleInputError("call_set_incomplete_or_extra")
    model_loci, normalized_calls = [], []
    for (chrom, pos), locus in loci.items():
        call = index[(chrom, pos)]
        ref, alt = call.get("reference_allele"), call.get("alternate_allele")
        if not isinstance(ref, str) or not isinstance(alt, str) or ref == alt or {ref.upper(), alt.upper()} != {locus["effect"], locus["other"]}:
            raise SampleInputError("call_alleles_mismatch")
        variant_id = f"{chrom}:{pos}:{ref.upper()}:{alt.upper()}"
        model_loci.append({"variant_id": variant_id, "reference_allele": ref,
                           "alternate_allele": alt, "effect_allele": locus["effect"],
                           "weight": locus.get("weight", locus.get("beta"))})
        normalized_calls.append({**call, "variant_id": variant_id})
    spec = {
        "schema_version": "disease-algorithm-model-v1",
        "condition_id": plugin["condition_id"], "model_id": plugin["model_id"],
        "model_version": plugin["model_version"], "result_type": "research_raw_score",
        "model_kind": "research_pgs", "model_status": "research_only",
        "outcome": plugin.get("registry_condition_id", plugin["condition_id"]),
        "population_label": plugin.get("population_label", "research_asset_population"),
        "genome_build": build, "use_status": "research_only_not_for_personal_tiering",
        "weight_semantics": "additive_diploid", "missing_policy": "require_all",
        "score_asset_sha256": plugin["score_asset_sha256"],
        "input_qc_policy": {"min_gq": 20, "min_depth": 10, "filter": "PASS"},
        "evidence": {"external_validation": False, "calibration": False,
                     "population_applicability": False, "threshold_review": False,
                     "license_cleared": plugin.get("research_use_authorized") is True},
        "loci": model_loci,
    }
    return spec, {**sample, "calls": normalized_calls}


def score_research_adapter(plugin: Mapping[str, Any], sample: Mapping[str, Any], asset: bytes) -> dict[str, Any]:
    adapter = plugin["adapter_id"]
    digest = hashlib.sha256(asset).hexdigest()
    if not isinstance(plugin.get("score_asset_sha256"), str) or digest != plugin["score_asset_sha256"]:
        raise AdapterAssetError("score_asset_hash_mismatch")
    if adapter == "generic_additive":
        try:
            spec = json.loads(asset)
        except (UnicodeDecodeError, json.JSONDecodeError) as error:
            raise AdapterAssetError("invalid_generic_model_asset") from error
        spec = validate_model_spec(spec)
        if spec["result_type"] != "research_raw_score" or spec["model_status"] != "research_only":
            raise AdapterAssetError("generic_asset_must_be_research_raw_score")
        for field in ("condition_id", "model_id", "model_version"):
            if spec[field] != plugin.get(field):
                raise AdapterAssetError("generic_asset_plugin_identity_mismatch")
        if "model_spec" in plugin and validate_model_spec(plugin["model_spec"]) != spec:
            raise AdapterAssetError("inline_model_differs_from_asset")
        if spec.get("score_asset_sha256") not in {None, digest}:
            raise AdapterAssetError("generic_model_digest_mismatch")
        spec["score_asset_sha256"] = digest
        normalized_sample = sample
    elif adapter in {"pgs002294", "ckb_prs4"}:
        expected_model = "PGS002294" if adapter == "pgs002294" else "CKB_2025_BREAST_PRS4"
        if plugin.get("model_id") != expected_model or plugin.get("registry_condition_id", plugin["condition_id"]) != "breast_cancer":
            raise AdapterAssetError("adapter_model_or_condition_mismatch")
        if plugin.get("research_use_authorized") is not True:
            raise SampleInputError("research_asset_use_not_authorized")
        try:
            if adapter == "pgs002294":
                from pgs002294_research import _parse_catalog_score
                loci, build = _parse_catalog_score(asset), "GRCh38"
            else:
                from ckb_prs4_breast_research import _read_score
                loci, build = _read_score(asset), "GRCh37"
        except ValueError as error:
            raise AdapterAssetError("pinned_score_asset_parse_failure") from error
        spec, normalized_sample = _coordinated_model(plugin, loci, sample, build)
    else:
        raise AdapterAssetError("adapter_not_registered")
    result = admit_result(spec, normalized_sample)
    result["registry_condition_id"] = plugin.get("registry_condition_id", plugin["condition_id"])
    result["adapter_id"] = adapter
    if result["status"] == "scored_research_only":
        result["provenance"]["adapter_id"] = adapter
    return result
