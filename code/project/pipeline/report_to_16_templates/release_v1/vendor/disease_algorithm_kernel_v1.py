"""Generic, fail-closed disease genetic algorithm kernel.

The kernel separates reusable computation from disease-specific evidence. It can
reproduce a research raw score when a complete additive model and qualified calls
are supplied. It never turns an unapproved or uncalibrated model into a personal
tier or absolute probability.
"""

from __future__ import annotations

import hashlib
import math
import re
from collections.abc import Mapping, Sequence
from typing import Any
from pgs_exact_arithmetic_v1 import EXACT_METHOD, exact_additive_score

MODEL_SCHEMA_VERSION = "disease-algorithm-model-v1"
RESULT_SCHEMA_VERSION = "disease-algorithm-result-v1"
CATALOG_SCHEMA_VERSION = "disease-algorithm-catalog-v1"
RESULT_TYPES = {"research_raw_score", "relative_genetic_risk", "absolute_disease_risk", "current_diagnosis"}
MODEL_STATUSES = {"research_only", "approved", "unreviewed", "not_rated"}
WEIGHT_SEMANTICS = {"additive_diploid"}
# Asset-specific revocations are data, not disease-specific scoring rules.
# These coordinate bindings were disproved against original GRCh37 alleles
# and both local haplotypes on 2026-10-04. Renaming the model cannot admit them.
REVOKED_COORDINATE_BINDINGS = {
    ("PGS005163", "95683dea1a6e751c383d4474b149afb297a7420bc17a0f54cf7d84b483214fe9"):
        {"9:33422490:CT:C", "6:117463494:T:TTG"},
}
NOT_RATED_CODES = {
    "not_rated_invalid_model_spec",
    "not_rated_input_incomplete",
    "not_rated_missing_qc",
    "not_rated_population_mismatch",
    "not_rated_missing_calibration",
    "not_rated_license_or_evidence",
    "not_rated_model_unapproved",
    "not_rated_boundary_crossing",
}


class DiseaseAlgorithmError(ValueError):
    """Base error for invalid model or sample input."""


class ModelSpecError(DiseaseAlgorithmError):
    """The disease plugin declaration is invalid."""


class SampleInputError(DiseaseAlgorithmError):
    """The sample cannot be scored under the model declaration."""


def _text(value: Any, field: str, error_type: type[Exception] = ModelSpecError) -> str:
    if not isinstance(value, str) or not value.strip():
        raise error_type(f"missing_{field}")
    return value.strip()


def _number(value: Any, field: str, *, low: float, high: float, error_type: type[Exception] = ModelSpecError) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise error_type(f"invalid_{field}")
    result = float(value)
    if not math.isfinite(result) or not low <= result <= high:
        raise error_type(f"invalid_{field}")
    return result


def _bool_field(container: Mapping[str, Any], field: str, *, error_type: type[Exception] = ModelSpecError) -> bool:
    if not isinstance(container.get(field), bool):
        raise error_type(f"missing_or_invalid_{field}")
    return bool(container[field])


def _validation_flags(spec: Mapping[str, Any]) -> dict[str, bool]:
    flags = spec.get("evidence")
    if not isinstance(flags, Mapping):
        raise ModelSpecError("missing_evidence")
    result = {
        "external_validation": _bool_field(flags, "external_validation"),
        "calibration": _bool_field(flags, "calibration"),
        "population_applicability": _bool_field(flags, "population_applicability"),
        "threshold_review": _bool_field(flags, "threshold_review"),
        "license_cleared": _bool_field(flags, "license_cleared"),
    }
    if "research_use_authorized" in flags:
        result["research_use_authorized"] = _bool_field(flags, "research_use_authorized")
    return result


def validate_model_spec(spec: Mapping[str, Any]) -> dict[str, Any]:
    """Validate and return a normalized model declaration."""
    if not isinstance(spec, Mapping):
        raise ModelSpecError("model_spec_not_object")
    if spec.get("schema_version") != MODEL_SCHEMA_VERSION:
        raise ModelSpecError("model_schema_version_mismatch")
    normalized = dict(spec)
    for field in ("condition_id", "model_id", "model_version", "outcome", "population_label", "genome_build", "use_status"):
        _text(spec.get(field), field)
    result_type = _text(spec.get("result_type"), "result_type")
    if result_type not in RESULT_TYPES:
        raise ModelSpecError("unsupported_result_type")
    status = _text(spec.get("model_status"), "model_status")
    if status not in MODEL_STATUSES:
        raise ModelSpecError("unsupported_model_status")
    weight_semantics = _text(spec.get("weight_semantics"), "weight_semantics")
    if weight_semantics not in WEIGHT_SEMANTICS:
        raise ModelSpecError("unsupported_weight_semantics")
    missing_policy = _text(spec.get("missing_policy"), "missing_policy")
    if missing_policy != "require_all":
        raise ModelSpecError("unsafe_missing_policy")
    qc = spec.get("input_qc_policy")
    if not isinstance(qc, Mapping):
        raise ModelSpecError("missing_input_qc_policy")
    _number(qc.get("min_gq"), "min_gq", low=0, high=999)
    _number(qc.get("min_depth"), "min_depth", low=1, high=1_000_000)
    if qc.get("filter") != "PASS":
        raise ModelSpecError("unsafe_filter_policy")
    flags = _validation_flags(spec)
    normalized["evidence"] = flags
    loci = spec.get("loci", [])
    if not isinstance(loci, list):
        raise ModelSpecError("loci_not_list")
    seen: set[str] = set()
    normalized_loci = []
    for locus in loci:
        if not isinstance(locus, Mapping):
            raise ModelSpecError("invalid_locus")
        variant_id = _text(locus.get("variant_id"), "variant_id")
        if variant_id in seen:
            raise ModelSpecError("duplicate_model_locus")
        seen.add(variant_id)
        reference = _text(locus.get("reference_allele"), "reference_allele").upper()
        alternate = _text(locus.get("alternate_allele"), "alternate_allele").upper()
        effect = _text(locus.get("effect_allele"), "effect_allele").upper()
        if reference == alternate or effect not in {reference, alternate}:
            raise ModelSpecError("invalid_locus_alleles")
        if not all(re.fullmatch(r"[ACGT]+", allele) for allele in (reference, alternate)):
            raise ModelSpecError("invalid_locus_alleles")
        weight = _number(locus.get("weight"), "weight", low=-100, high=100)
        normalized_loci.append({**locus, "reference_allele": reference, "alternate_allele": alternate, "effect_allele": effect, "weight": weight})
    if result_type in {"research_raw_score", "relative_genetic_risk"} and not normalized_loci:
        raise ModelSpecError("research_model_has_no_loci")
    normalized["loci"] = normalized_loci
    source = spec.get("source_provenance", {})
    if isinstance(source, Mapping):
        source_key = (source.get("source_pgs_id"), source.get("source_score_sha256"))
        revoked = REVOKED_COORDINATE_BINDINGS.get(source_key, set()) if all(isinstance(v, str) for v in source_key) else set()
        if revoked.intersection(seen):
            raise ModelSpecError("revoked_source_coordinate_binding_requires_reviewed_new_asset")
    if status == "approved" and not all(flags[k] for k in (
        "external_validation", "calibration", "population_applicability", "threshold_review", "license_cleared"
    )):
        raise ModelSpecError("approved_model_missing_evidence_gate")
    return normalized


def _sample_hash(value: Any, field: str) -> str:
    return _text(value, field, SampleInputError)


def validate_sample_input(sample: Mapping[str, Any], spec: Mapping[str, Any]) -> dict[str, Mapping[str, Any]]:
    """Validate exact call coverage and return calls indexed by variant ID."""
    if not isinstance(sample, Mapping):
        raise SampleInputError("sample_not_object")
    _sample_hash(sample.get("sample_id"), "sample_id")
    _sample_hash(sample.get("callset_sha256"), "callset_sha256")
    if sample.get("genome_build") != spec["genome_build"]:
        raise SampleInputError("genome_build_mismatch")
    calls = sample.get("calls")
    if not isinstance(calls, list):
        raise SampleInputError("calls_not_list")
    index: dict[str, Mapping[str, Any]] = {}
    for call in calls:
        if not isinstance(call, Mapping):
            raise SampleInputError("invalid_call")
        variant_id = _text(call.get("variant_id"), "variant_id", SampleInputError)
        if variant_id in index:
            raise SampleInputError("duplicate_call")
        index[variant_id] = call
    expected = {locus["variant_id"] for locus in spec["loci"]}
    if set(index) != expected:
        raise SampleInputError("call_set_incomplete_or_extra")
    qc = spec["input_qc_policy"]
    for locus in spec["loci"]:
        call = index[locus["variant_id"]]
        if call.get("qc_pass") is not True or call.get("filter") != qc["filter"]:
            raise SampleInputError("call_qc_failed")
        if _number(call.get("gq"), "gq", low=0, high=999, error_type=SampleInputError) < qc["min_gq"]:
            raise SampleInputError("gq_below_threshold")
        if _number(call.get("depth"), "depth", low=0, high=1_000_000, error_type=SampleInputError) < qc["min_depth"]:
            raise SampleInputError("depth_below_threshold")
        ref = _text(call.get("reference_allele"), "reference_allele", SampleInputError).upper()
        alt = _text(call.get("alternate_allele"), "alternate_allele", SampleInputError).upper()
        if (ref, alt) != (locus["reference_allele"], locus["alternate_allele"]):
            raise SampleInputError("call_alleles_mismatch")
        genotype = call.get("genotype_alleles")
        if not isinstance(genotype, list) or len(genotype) != 2 or any(
            not isinstance(allele, str) or allele.upper() not in {ref, alt} for allele in genotype
        ):
            raise SampleInputError("invalid_diploid_genotype")
        dosage = sum(allele.upper() == locus["effect_allele"] for allele in genotype)
        if "dosage" in call:
            if isinstance(call["dosage"], bool) or not isinstance(call["dosage"], int) or call["dosage"] != dosage:
                raise SampleInputError("dosage_mismatch")
    return index


def _readiness_reasons(spec: Mapping[str, Any], sample: Mapping[str, Any] | None) -> list[str]:
    reasons: list[str] = []
    flags = spec["evidence"]
    if spec["model_status"] not in {"approved", "research_only"}:
        reasons.append("not_rated_model_unapproved")
    research_execution = (
        spec["result_type"] == "research_raw_score"
        and spec["model_status"] == "research_only"
        and spec["use_status"] == "research_only_not_for_personal_tiering"
        and flags.get("research_use_authorized") is True
    )
    if not flags["license_cleared"] and not research_execution:
        reasons.append("not_rated_license_or_evidence")
    if spec["result_type"] in {"absolute_disease_risk", "current_diagnosis"}:
        if not flags["calibration"]:
            reasons.append("not_rated_missing_calibration")
        if not flags["external_validation"] or not flags["population_applicability"]:
            reasons.append("not_rated_population_mismatch")
        if not flags["threshold_review"]:
            reasons.append("not_rated_boundary_crossing")
    if sample is not None:
        try:
            validate_sample_input(sample, spec)
        except SampleInputError as error:
            reasons.append("not_rated_input_incomplete" if "incomplete" in str(error) or "missing" in str(error) else "not_rated_missing_qc")
    return list(dict.fromkeys(reasons))


def compute_research_score(spec: Mapping[str, Any], sample: Mapping[str, Any], *, include_exact_decimal: bool = False) -> dict[str, Any]:
    """Compute an additive research score with no percentile or risk tier."""
    normalized = validate_model_spec(spec)
    if normalized["result_type"] not in {"research_raw_score", "relative_genetic_risk"}:
        raise DiseaseAlgorithmError("result_type_not_research_score")
    if normalized["model_status"] not in {"research_only", "approved"}:
        raise DiseaseAlgorithmError("model_not_approved_for_scoring")
    calls = validate_sample_input(sample, normalized)
    score = math.fsum(
        locus["weight"] * sum(
            allele.upper() == locus["effect_allele"]
            for allele in calls[locus["variant_id"]]["genotype_alleles"]
        )
        for locus in normalized["loci"]
    )
    result = {
        "result_schema_version": RESULT_SCHEMA_VERSION,
        "condition_id": normalized["condition_id"],
        "result_type": normalized["result_type"],
        "status": "scored_research_only",
        "scope": "research_only_not_for_personal_tiering",
        "raw_score": score,
        "locus_count": len(normalized["loci"]),
        "model_id": normalized["model_id"],
        "model_version": normalized["model_version"],
        "score_asset_sha256": normalized.get("score_asset_sha256"),
        "genome_build": normalized["genome_build"],
        "tier": None,
        "percentile": None,
        "absolute_risk": None,
        "provenance": {
            "callset_sha256": sample.get("callset_sha256"),
            "reference_sha256": sample.get("reference_sha256"),
            "qc_policy_reference": sample.get("qc_policy_reference"),
            "allele_coordination_reference": sample.get("allele_coordination_reference"),
        },
    }
    if include_exact_decimal:
        dosages = {locus["variant_id"]: sum(allele.upper() == locus["effect_allele"]
            for allele in calls[locus["variant_id"]]["genotype_alleles"]) for locus in normalized["loci"]}
        result["raw_score_exact_decimal"] = exact_additive_score(normalized, dosages)
        result["exact_score_method"] = EXACT_METHOD
    return result


def not_rated_result(spec: Mapping[str, Any], reasons: Sequence[str]) -> dict[str, Any]:
    normalized = dict(spec)
    return {
        "result_schema_version": RESULT_SCHEMA_VERSION,
        "condition_id": normalized.get("condition_id"),
        "result_type": normalized.get("result_type"),
        "status": "not_rated",
        "not_rated_reasons": list(dict.fromkeys(reasons)),
        "tier": None,
        "percentile": None,
        "absolute_risk": None,
        "raw_score": None,
        "scope": "not_rated_research_or_clinical_boundary",
    }


def admit_result(spec: Mapping[str, Any], sample: Mapping[str, Any] | None = None, *, include_exact_decimal: bool = False) -> dict[str, Any]:
    """Return a typed research result or a fail-closed not-rated result."""
    try:
        normalized = validate_model_spec(spec)
    except ModelSpecError:
        return not_rated_result(spec, ["not_rated_invalid_model_spec"])
    reasons = _readiness_reasons(normalized, sample)
    if reasons:
        return not_rated_result(normalized, reasons)
    if normalized["result_type"] in {"absolute_disease_risk", "current_diagnosis"}:
        return not_rated_result(normalized, ["not_rated_boundary_crossing"])
    if sample is None:
        return not_rated_result(normalized, ["not_rated_input_incomplete"])
    try:
        return compute_research_score(normalized, sample, include_exact_decimal=include_exact_decimal)
    except SampleInputError as error:
        code = "not_rated_input_incomplete" if "incomplete" in str(error) else "not_rated_missing_qc"
        return not_rated_result(normalized, [code])


def audit_model_readiness(spec: Mapping[str, Any], sample: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Return aggregate readiness information without personal result fields."""
    try:
        normalized = validate_model_spec(spec)
    except ModelSpecError as error:
        return {"status": "fail", "condition_id": spec.get("condition_id") if isinstance(spec, Mapping) else None, "errors": ["not_rated_invalid_model_spec"], "detail": str(error)}
    reasons = _readiness_reasons(normalized, sample)
    return {
        "status": "pass" if not reasons else "not_ready",
        "condition_id": normalized["condition_id"],
        "model_id": normalized["model_id"],
        "model_status": normalized["model_status"],
        "result_type": normalized["result_type"],
        "reasons": reasons,
        "locus_count": len(normalized["loci"]),
        "clinical_performance_evaluated": normalized["evidence"]["external_validation"],
        "calibration_evaluated": normalized["evidence"]["calibration"],
        "personal_tiering_enabled": normalized["model_status"] == "approved" and all(normalized["evidence"].values()),
    }


def build_catalog_from_registry(registry: Mapping[str, Any], catalog_policy: Mapping[str, Any]) -> dict[str, Any]:
    """Map every registry condition to a plugin readiness state without weights."""
    if not isinstance(registry, Mapping) or not isinstance(registry.get("inventory"), Mapping):
        raise ModelSpecError("registry_inventory_missing")
    if registry.get("schema_version") != "health-risk-model-registry-v2":
        raise ModelSpecError("registry_schema_version_mismatch")
    if not isinstance(catalog_policy, Mapping) or catalog_policy.get("schema_version") != CATALOG_SCHEMA_VERSION:
        raise ModelSpecError("catalog_schema_version_mismatch")
    conditions = []
    for condition_id, entry in registry["inventory"].items():
        relative = entry.get("relative_genetic_risk", {}) if isinstance(entry, Mapping) else {}
        absolute = entry.get("absolute_risk", {}) if isinstance(entry, Mapping) else {}
        if isinstance(relative, Mapping) and relative.get("status") == "research_candidate_only":
            state = "research_only"
            reason = "research_candidate_requires_external_validation_and_calibration"
        elif isinstance(relative, Mapping) and relative.get("status") == "catalog_associations_unreviewed":
            state = "not_rated_model_unreviewed"
            reason = "catalog_association_not_a_selected_model"
        elif isinstance(absolute, Mapping) and absolute.get("status") == "no_approved_model_found_in_repository":
            state = "not_rated_no_model"
            reason = "no_approved_absolute_or_relative_model"
        else:
            state = "not_rated"
            reason = "model_evidence_gate_incomplete"
        conditions.append({"condition_id": condition_id, "plugin_state": state, "reason": reason, "result_type": "relative_genetic_risk" if state == "research_only" else "not_rated"})
    return {"schema_version": CATALOG_SCHEMA_VERSION, "source_registry_schema": registry.get("schema_version"), "approved_model_count": 0, "conditions": conditions}
