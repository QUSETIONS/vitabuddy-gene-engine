"""Empirical reference comparisons, isolated from the production risk pipeline.

Reference members must be scored by the same hard-call kernel and full model.
No normal-CDF approximation, frequency-derived synthetic genotypes, imputation,
partial scores, or disease-probability conversion is performed here.
"""
from __future__ import annotations

import hashlib
import json
import math
from bisect import bisect_left, bisect_right
from collections import Counter
from collections.abc import Mapping, Sequence
from decimal import Decimal, localcontext
from typing import Any

from disease_algorithm_kernel_v1 import admit_result, validate_model_spec
from pgs_exact_arithmetic_v1 import EXACT_METHOD, parse_exact_score

SCHEMA = "pgs-reference-distribution-v1"
SCOPE = "research_only_not_for_user_delivery"
METHOD = "complete_diploid_hard_calls_v1"
PUBLIC_PANEL_METHOD = "public_phased_gt_release_v1"


class ReferenceDistributionError(ValueError):
    """The reference cannot be bound to this model or population."""


def canonical_digest(value: Any) -> str:
    try:
        raw = json.dumps(value, sort_keys=True, separators=(",", ":"),
                         ensure_ascii=False, allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as error:
        raise ReferenceDistributionError("noncanonical_asset") from error
    return hashlib.sha256(raw).hexdigest()


def finite_number(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ReferenceDistributionError(f"invalid_{name}")
    result = float(value)
    if not math.isfinite(result):
        raise ReferenceDistributionError(f"invalid_{name}")
    return result


def text(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ReferenceDistributionError(f"missing_{name}")
    return value.strip()


def model_binding(spec: Mapping[str, Any]) -> dict[str, Any]:
    normalized = validate_model_spec(spec)
    # Locus order is not part of the additive model, but QC and all its evidence
    # metadata are pinned. A changed policy requires a new reference asset.
    normalized["loci"] = sorted(normalized["loci"], key=lambda row: row["variant_id"])
    return {
        "condition_id": normalized["condition_id"],
        "model_id": normalized["model_id"],
        "model_version": normalized["model_version"],
        "genome_build": normalized["genome_build"],
        "outcome": normalized["outcome"],
        "locus_count": len(normalized["loci"]),
        "input_method": METHOD,
        "model_spec_sha256": canonical_digest(normalized),
    }


def _moments(scores: list[float]) -> tuple[float, float]:
    try:
        mean = math.fsum(scores) / len(scores)
        sd = math.sqrt(math.fsum((score - mean) ** 2 for score in scores) / len(scores))
    except (OverflowError, ValueError) as error:
        raise ReferenceDistributionError("nonfinite_reference_moments") from error
    if not math.isfinite(mean) or not math.isfinite(sd) or sd <= 0:
        raise ReferenceDistributionError("degenerate_reference_distribution")
    return mean, sd


def ranking_grid_score(spec: Mapping[str, Any], score: float) -> tuple[float, str]:
    """Remove binary roundoff only on the fixed weights' additive decimal grid.

    This is not a fixed number of display decimals or a fuzzy tie window. The
    grid follows the declared coefficients. Refuse comparison if float precision
    cannot safely distinguish its grid points, or the score is not on that grid.
    """
    weights = [finite_number(locus["weight"], "weight") for locus in spec["loci"]]
    quantum = Decimal(1).scaleb(min(Decimal(str(weight)).as_tuple().exponent for weight in weights))
    budget = 2 * math.fsum(math.ulp(weight) for weight in weights) + math.ulp(score)
    if Decimal(str(budget)) >= quantum / 4:
        raise ReferenceDistributionError("score_precision_insufficient_for_model_grid")
    with localcontext() as context:
        context.prec = 350
        adjusted = float(Decimal(str(score)).quantize(quantum))
    if abs(adjusted-score) > budget:
        raise ReferenceDistributionError("score_not_on_fixed_weight_grid")
    return adjusted, str(quantum)


def _exact_score(value):
    try:
        return parse_exact_score(value)
    except ValueError as error:
        raise ReferenceDistributionError(str(error)) from error


def _check_exact_float_agreement(spec, exact, score):
    minimum_exponent = min(Decimal(str(locus["weight"])).as_tuple().exponent for locus in spec["loci"])
    if exact.as_tuple().exponent < minimum_exponent:
        raise ReferenceDistributionError("exact_score_not_on_fixed_weight_grid")
    represented = float(exact)
    if not math.isfinite(represented):
        raise ReferenceDistributionError("nonfinite_exact_score")
    budget = 2 * math.fsum(math.ulp(float(locus["weight"])) for locus in spec["loci"]) + math.ulp(score)
    if abs(represented-score) > budget:
        raise ReferenceDistributionError("exact_and_float_scores_disagree")


def build_reference_distribution(
    spec: Mapping[str, Any], samples: Sequence[Mapping[str, Any]], *,
    population_label: str, source: Mapping[str, Any], input_kind: str,
) -> dict[str, Any]:
    """Build a content-addressed research reference from qualified full callsets.

    `source` identifies a reviewed cohort, not an automatic ancestry assignment.
    Public phased panels without per-call DP/GQ must use a separately reviewed
    adapter; inventing DP/GQ values to satisfy this hard-call contract is unsafe.
    """
    binding = model_binding(spec)
    population = text(population_label, "population_label")
    if input_kind not in {"public_reference", "synthetic_test"}:
        raise ReferenceDistributionError("reference_input_kind_not_allowed")
    if not isinstance(source, Mapping):
        raise ReferenceDistributionError("reference_source_missing")
    provenance = {field: text(source.get(field), field) for field in (
        "reference_id", "reference_version", "source_reference", "population_selection_reference",
    )}
    if not isinstance(samples, Sequence) or isinstance(samples, (str, bytes)) or not samples:
        raise ReferenceDistributionError("reference_samples_missing")
    scores: list[float] = []
    rejected: Counter[str] = Counter()
    seen: set[str] = set()
    manifests = []
    for sample in samples:
        if not isinstance(sample, Mapping):
            raise ReferenceDistributionError("invalid_reference_member")
        if sample.get("input_kind") != input_kind:
            raise ReferenceDistributionError("reference_member_input_kind_mismatch")
        identifier = text(sample.get("sample_id"), "reference_member_id")
        if identifier in seen:
            raise ReferenceDistributionError("duplicate_reference_member")
        seen.add(identifier)
        manifests.append({"member_id": identifier, "input_sha256": canonical_digest(sample)})
        result = admit_result(spec, sample)
        if result["status"] != "scored_research_only":
            rejected[";".join(result.get("not_rated_reasons", ["reference_member_not_admitted"]))] += 1
            continue
        scores.append(finite_number(result["raw_score"], "raw_score"))
    if len(scores) < 2:
        raise ReferenceDistributionError("insufficient_qualified_reference_members")
    scores.sort()
    mean, sd = _moments(scores)
    asset = {
        "schema_version": SCHEMA, "scope": SCOPE, "binding": binding,
        "population_label": population, "source": provenance,
        "input_kind": input_kind, "synthetic": input_kind == "synthetic_test",
        "input_manifest_sha256": canonical_digest(sorted(manifests, key=lambda row: row["member_id"])),
        "input_count": len(samples), "sample_count": len(scores),
        "excluded_count": len(samples) - len(scores),
        "excluded_reason_counts": dict(sorted(rejected.items())),
        "scores_sorted": scores, "mean": mean, "population_sd": sd,
        "percentile_method": "empirical_midrank", "normal_cdf_used": False,
        "clinical_calibration_evaluated": False,
    }
    return {**asset, "asset_sha256": canonical_digest(asset)}


def validate_reference_distribution(
    spec: Mapping[str, Any], reference: Mapping[str, Any], *,
    expected_sha256: str, population_label: str,
) -> dict[str, Any]:
    """Validate both an externally pinned digest and the internal asset digest."""
    if not isinstance(reference, Mapping) or reference.get("schema_version") != SCHEMA:
        raise ReferenceDistributionError("reference_schema_mismatch")
    asset = {key: value for key, value in reference.items() if key != "asset_sha256"}
    digest = canonical_digest(asset)
    if digest != reference.get("asset_sha256") or digest != expected_sha256:
        raise ReferenceDistributionError("reference_hash_mismatch")
    if reference.get("scope") != SCOPE or reference.get("binding") != model_binding(spec):
        raise ReferenceDistributionError("reference_model_binding_mismatch")
    kind = reference.get("input_kind")
    if kind not in {"public_reference", "synthetic_test"} or type(reference.get("synthetic")) is not bool or reference["synthetic"] != (kind == "synthetic_test"):
        raise ReferenceDistributionError("reference_input_kind_not_allowed")
    provenance = reference.get("source")
    if not isinstance(provenance, Mapping):
        raise ReferenceDistributionError("reference_source_missing")
    for field in ("reference_id", "reference_version", "source_reference", "population_selection_reference"):
        text(provenance.get(field), field)
    text(reference.get("input_manifest_sha256"), "input_manifest_sha256")
    if reference.get("clinical_calibration_evaluated") is not False:
        raise ReferenceDistributionError("reference_cannot_assert_clinical_calibration")
    reference_method = reference.get("reference_input_method", METHOD)
    if reference_method == PUBLIC_PANEL_METHOD:
        if kind != "public_reference":
            raise ReferenceDistributionError("public_panel_cannot_be_synthetic")
        qc = reference.get("public_panel_qc")
        if not isinstance(qc, Mapping):
            raise ReferenceDistributionError("public_panel_qc_missing")
        for field in ("reference_fasta_sha256", "model_file_sha256", "population_metadata_sha256", "fetch_manifest_sha256", "release_quality_document_sha256"):
            value = qc.get(field)
            if not isinstance(value, str) or len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
                raise ReferenceDistributionError("public_panel_provenance_hash_missing")
        for key in ("all_model_loci_exact", "target_ref_verified", "sample_roster_consistent", "all_source_indices_checksum_verified"):
            if qc.get(key) is not True:
                raise ReferenceDistributionError("public_panel_qc_incomplete")
        if type(qc.get("complete_locus_count")) is not int or qc["complete_locus_count"] != model_binding(spec)["locus_count"]:
            raise ReferenceDistributionError("public_panel_locus_count_mismatch")
        fixed_reference = spec.get("source_provenance", {}).get("reference_sha256")
        if fixed_reference is not None and qc["reference_fasta_sha256"] != fixed_reference:
            raise ReferenceDistributionError("public_panel_fixed_reference_hash_mismatch")
        for key in ("dp_gq_fabricated", "source_method_equivalence_verified", "relationship_filter_evaluated", "filter_dot_relabelled_as_PASS"):
            if qc.get(key) is not False:
                raise ReferenceDistributionError("public_panel_unsupported_quality_claim")
        filters = qc.get("accepted_release_filters")
        pass_only_versions = {"20190312_biallelic_SNV_and_INDEL", "phase3_crossmap_GRCh38_07302021"}
        pass_only_release = filters == ["PASS"] and reference.get("source", {}).get("reference_version") in pass_only_versions
        if filters != ["PASS", "."] and not pass_only_release:
            raise ReferenceDistributionError("public_panel_release_filter_policy_mismatch")
        if reference.get("source", {}).get("reference_version") in pass_only_versions and not pass_only_release:
            raise ReferenceDistributionError("public_panel_release_must_require_PASS")
        filter_counts = qc.get("target_record_filter_counts")
        if not isinstance(filter_counts, Mapping) or any(key not in set(filters) or type(n) is not int or n < 0 for key, n in filter_counts.items()) or sum(filter_counts.values()) != qc["complete_locus_count"]:
            raise ReferenceDistributionError("public_panel_filter_counts_mismatch")
        text(qc.get("release_quality_reference"), "release_quality_reference")
    elif reference_method != METHOD:
        raise ReferenceDistributionError("reference_input_method_unknown")
    if reference.get("population_label") != text(population_label, "population_label"):
        raise ReferenceDistributionError("reference_population_mismatch")
    if reference.get("percentile_method") != "empirical_midrank" or reference.get("normal_cdf_used") is not False:
        raise ReferenceDistributionError("reference_percentile_method_mismatch")
    scores = reference.get("scores_sorted")
    if not isinstance(scores, list) or len(scores) < 2:
        raise ReferenceDistributionError("reference_scores_missing")
    scores = [finite_number(score, "reference_score") for score in scores]
    if scores != sorted(scores) or type(reference.get("sample_count")) is not int or len(scores) != reference["sample_count"]:
        raise ReferenceDistributionError("reference_count_or_order_mismatch")
    for key in ("input_count", "excluded_count"):
        if type(reference.get(key)) is not int or reference[key] < 0:
            raise ReferenceDistributionError("reference_count_or_order_mismatch")
    if reference["input_count"] != len(scores) + reference["excluded_count"]:
        raise ReferenceDistributionError("reference_count_or_order_mismatch")
    reasons = reference.get("excluded_reason_counts")
    if not isinstance(reasons, Mapping) or any(type(n) is not int or n < 0 for n in reasons.values()) or sum(reasons.values()) != reference["excluded_count"]:
        raise ReferenceDistributionError("reference_exclusion_counts_mismatch")
    mean, sd = _moments(scores)
    if mean != finite_number(reference.get("mean"), "reference_mean") or sd != finite_number(reference.get("population_sd"), "reference_sd"):
        raise ReferenceDistributionError("reference_moments_mismatch")
    exact_method = reference.get("ranking_score_method")
    if exact_method is not None or "scores_exact_decimal_sorted" in reference:
        if reference_method != PUBLIC_PANEL_METHOD or exact_method != EXACT_METHOD:
            raise ReferenceDistributionError("unsupported_exact_ranking_method")
        exact_strings = reference.get("scores_exact_decimal_sorted")
        if not isinstance(exact_strings, list) or len(exact_strings) != len(scores):
            raise ReferenceDistributionError("exact_reference_count_mismatch")
        exact_scores = [_exact_score(value) for value in exact_strings]
        if exact_scores != sorted(exact_scores):
            raise ReferenceDistributionError("exact_reference_order_mismatch")
        for value, score in zip(exact_scores, scores):
            _check_exact_float_agreement(spec, value, score)
    return dict(reference)


def compare_raw_score(
    spec: Mapping[str, Any], raw_score: float, reference: Mapping[str, Any], *,
    expected_sha256: str, population_label: str,
    raw_score_exact_decimal: str | None = None,
) -> dict[str, Any]:
    """Compare an already QC-validated score. Callers must not invent that score."""
    asset = validate_reference_distribution(spec, reference, expected_sha256=expected_sha256,
                                             population_label=population_label)
    score = finite_number(raw_score, "raw_score")
    scores = asset["scores_sorted"]
    # New public-panel references use explicit decimal-grid tie handling. Do
    # not silently migrate historical hard-call/synthetic reference policies;
    # their comparison method remains visible and needs separate validation.
    public_grid = asset.get("reference_input_method") == PUBLIC_PANEL_METHOD
    exact_ranking = asset.get("ranking_score_method") == EXACT_METHOD
    ranking_exact_text = None
    if exact_ranking:
        if raw_score_exact_decimal is None:
            raise ReferenceDistributionError("exact_target_score_required")
        ranking_score = _exact_score(raw_score_exact_decimal)
        _check_exact_float_agreement(spec, ranking_score, score)
        ranking_exact_text = raw_score_exact_decimal
        quantum = None
        ranking_scores = [_exact_score(value) for value in asset["scores_exact_decimal_sorted"]]
    elif public_grid:
        ranking_score, quantum = ranking_grid_score(spec, score)
        ranking_scores = [ranking_grid_score(spec, value)[0] for value in scores]
    else:
        ranking_score, quantum, ranking_scores = score, None, scores
    left, right = bisect_left(ranking_scores, ranking_score), bisect_right(ranking_scores, ranking_score)
    n = len(scores)
    z = (score - asset["mean"]) / asset["population_sd"]
    if not math.isfinite(z):
        raise ReferenceDistributionError("nonfinite_standardized_score")
    return {
        "status": "compared_research_only", "scope": SCOPE,
        "raw_score": score, "z_score": z,
        "ranking_score": float(ranking_score), "ranking_grid_quantum": quantum,
        "ranking_score_exact_decimal": ranking_exact_text,
        "ranking_method": EXACT_METHOD if exact_ranking else "empirical_midrank_on_fixed_weight_decimal_grid" if public_grid else "empirical_midrank_binary_float_legacy",
        "binary_roundoff_adjusted": float(ranking_score) != score,
        "percentile": 100 * (left + (right - left) / 2) / n,
        "percentile_tie_range": [100 * left / n, 100 * right / n],
        "percentile_resolution": 100 / n,
        "reference_count": n, "reference_population": population_label,
        "reference_sha256": expected_sha256, "reference_synthetic": asset["synthetic"],
        "below_count": left, "equal_count": right - left, "above_count": n - right,
        "outside_observed_range": ranking_score < ranking_scores[0] or ranking_score > ranking_scores[-1],
        "clinical_calibration_evaluated": False,
        "reference_input_method": asset.get("reference_input_method", METHOD),
        "source_method_equivalence_verified": asset.get("public_panel_qc", {}).get("source_method_equivalence_verified"),
        "tier": None, "absolute_risk": None, "current_diagnosis": None,
    }
