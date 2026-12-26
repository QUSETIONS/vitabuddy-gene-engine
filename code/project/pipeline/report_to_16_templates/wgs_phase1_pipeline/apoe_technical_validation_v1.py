"""Technical validation audit for the research-only AD APOE WGS prototype.

This module validates the deterministic hand-off from already-called APOE target
loci to diplotype and internal G points. It deliberately consumes a de-identified
case manifest and emits aggregate metrics only; it does not read FASTQ/BAM/VCF,
estimate disease risk, or produce a clinical accuracy claim.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import tempfile
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

try:
    from ad_genetic_weight_design_v1 import score_ad_apoe_weight_v1
except ModuleNotFoundError:  # Support direct CLI/importlib execution from outside this directory.
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from ad_genetic_weight_design_v1 import score_ad_apoe_weight_v1

SCHEMA_VERSION = "apoe-technical-validation-manifest-v1"
REPORT_SCHEMA_VERSION = "apoe-technical-validation-report-v1"
REFERENCE_BUILD = "GRCh38"
STATUSES = {"interpretable", "not_interpretable"}
CONTROL_CLASSES = {
    "known_reference",
    "negative_control",
    "boundary_low_depth",
    "boundary_ambiguous",
}
SOURCE_TYPES = {"synthetic", "reference_material", "remote_aggregate"}
DEPTH_BINS = {"<10", "10-19", ">=20"}
DIPLOTYPES = (
    "e2/e2",
    "e2/e3",
    "e2/e4",
    "e3/e3",
    "e3/e4",
    "e4/e4",
)

DEFAULT_CONFIG: dict[str, Any] = {
    "schema_version": "apoe-technical-validation-config-v1",
    "required_diplotypes": list(DIPLOTYPES),
    "minimum_independent_controls_per_diplotype": 1,
    "engineering_target_independent_controls_per_diplotype": 3,
    "minimum_known_reference_diplotype_concordance": 1.0,
    "minimum_known_reference_g_concordance": 1.0,
    "minimum_repeatability": 1.0,
    "accepted_depth_bin": ">=20",
    "reject_interpretable_boundary_controls": True,
}


class ValidationInputError(ValueError):
    """Raised when a manifest cannot be safely audited."""


def _canonical_json(value: Any) -> bytes:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")


def _rate(numerator: int, denominator: int) -> float | None:
    return None if denominator == 0 else numerator / denominator


def _nonempty_text(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValidationInputError(f"invalid_{field}")
    return value.strip()


def _canonical_diplotype(value: Any, field: str) -> str:
    try:
        result = score_ad_apoe_weight_v1(_nonempty_text(value, field))
    except (TypeError, ValueError):
        raise ValidationInputError(f"invalid_{field}") from None
    return str(result["diplotype"])


def _optional_diplotype(value: Any, field: str) -> str | None:
    if value is None:
        return None
    return _canonical_diplotype(value, field)


def _integer_or_none(value: Any, field: str) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValidationInputError(f"invalid_{field}")
    return value


def _load_config(config: Mapping[str, Any] | None) -> dict[str, Any]:
    merged = dict(DEFAULT_CONFIG)
    if config is not None:
        if not isinstance(config, Mapping):
            raise ValidationInputError("invalid_config")
        merged.update(config)
    required = merged.get("required_diplotypes")
    if not isinstance(required, list) or not required:
        raise ValidationInputError("invalid_required_diplotypes")
    canonical_required = []
    for value in required:
        canonical = _canonical_diplotype(value, "required_diplotype")
        if canonical not in canonical_required:
            canonical_required.append(canonical)
    merged["required_diplotypes"] = canonical_required
    for name in (
        "minimum_independent_controls_per_diplotype",
        "engineering_target_independent_controls_per_diplotype",
    ):
        value = merged.get(name)
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValidationInputError(f"invalid_{name}")
    for name in (
        "minimum_known_reference_diplotype_concordance",
        "minimum_known_reference_g_concordance",
        "minimum_repeatability",
    ):
        value = merged.get(name)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 <= value <= 1:
            raise ValidationInputError(f"invalid_{name}")
    accepted_depth = merged.get("accepted_depth_bin")
    if accepted_depth not in DEPTH_BINS:
        raise ValidationInputError("invalid_accepted_depth_bin")
    return merged


def _validate_case(case: Any, index: int) -> dict[str, Any]:
    if not isinstance(case, Mapping):
        raise ValidationInputError(f"invalid_case_{index}")
    case_id = _nonempty_text(case.get("case_id"), "case_id")
    control_class = _nonempty_text(case.get("control_class"), "control_class")
    if control_class not in CONTROL_CLASSES:
        raise ValidationInputError(f"invalid_control_class_{index}")
    source_type = _nonempty_text(case.get("source_type"), "source_type")
    if source_type not in SOURCE_TYPES:
        raise ValidationInputError(f"invalid_source_type_{index}")
    batch_id = _nonempty_text(case.get("batch_id"), "batch_id")
    platform_id = _nonempty_text(case.get("platform_id"), "platform_id")
    replicate_group = _nonempty_text(case.get("replicate_group"), "replicate_group")
    depth_bin = _nonempty_text(case.get("depth_bin"), "depth_bin")
    if depth_bin not in DEPTH_BINS:
        raise ValidationInputError(f"invalid_depth_bin_{index}")
    observed_status = _nonempty_text(case.get("observed_status"), "observed_status")
    if observed_status not in STATUSES:
        raise ValidationInputError(f"invalid_observed_status_{index}")
    expected = _optional_diplotype(case.get("expected_diplotype"), "expected_diplotype")
    observed = _optional_diplotype(case.get("observed_diplotype"), "observed_diplotype")
    observed_g = _integer_or_none(case.get("observed_G"), "observed_G")
    failure_code = case.get("failure_code")
    if failure_code is not None:
        failure_code = _nonempty_text(failure_code, "failure_code")
    if observed_status == "interpretable":
        if observed is None or observed_g is None:
            raise ValidationInputError(f"interpretable_case_missing_result_{index}")
        if observed_g < 0 or observed_g > 3:
            raise ValidationInputError(f"invalid_observed_G_{index}")
        if failure_code is not None:
            raise ValidationInputError(f"interpretable_case_has_failure_{index}")
    else:
        if observed is not None or observed_g is not None:
            raise ValidationInputError(f"not_interpretable_case_has_result_{index}")
        if failure_code is None:
            raise ValidationInputError(f"not_interpretable_case_missing_failure_{index}")
    if control_class == "known_reference" and expected is None:
        raise ValidationInputError(f"known_reference_missing_expected_{index}")
    if control_class != "known_reference" and expected is not None:
        raise ValidationInputError(f"non_reference_has_expected_{index}")
    return {
        "case_id": case_id,
        "control_class": control_class,
        "source_type": source_type,
        "batch_id": batch_id,
        "platform_id": platform_id,
        "replicate_group": replicate_group,
        "depth_bin": depth_bin,
        "observed_status": observed_status,
        "expected_diplotype": expected,
        "observed_diplotype": observed,
        "observed_G": observed_g,
        "failure_code": failure_code,
    }


def _empty_stratum() -> dict[str, int]:
    return {"total": 0, "interpretable": 0, "not_interpretable": 0}


def _stratified_counts(cases: Sequence[Mapping[str, Any]], field: str) -> dict[str, dict[str, int]]:
    output: dict[str, dict[str, int]] = {}
    for case in cases:
        label = str(case[field])
        counts = output.setdefault(label, _empty_stratum())
        counts["total"] += 1
        counts["interpretable" if case["observed_status"] == "interpretable" else "not_interpretable"] += 1
    return output


def _repeatability(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    groups: dict[str, list[Mapping[str, Any]]] = defaultdict(list)
    for case in cases:
        groups[str(case["replicate_group"])].append(case)
    eligible = [rows for rows in groups.values() if len(rows) >= 2]
    concordant = 0
    for rows in eligible:
        signatures = {
            (row["observed_status"], row["observed_diplotype"], row["observed_G"])
            for row in rows
        }
        if len(signatures) == 1:
            concordant += 1
    return {
        "replicate_group_count": len(groups),
        "eligible_replicate_group_count": len(eligible),
        "concordant_replicate_group_count": concordant,
        "repeatability": _rate(concordant, len(eligible)),
    }


def audit_manifest(manifest: Mapping[str, Any], config: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Audit a de-identified APOE validation manifest and return aggregate data only."""
    if not isinstance(manifest, Mapping):
        raise ValidationInputError("invalid_manifest")
    if manifest.get("schema_version") != SCHEMA_VERSION:
        raise ValidationInputError("schema_version_mismatch")
    if manifest.get("reference_build") != REFERENCE_BUILD:
        raise ValidationInputError("reference_build_mismatch")
    cases_raw = manifest.get("cases")
    if not isinstance(cases_raw, list) or not cases_raw:
        raise ValidationInputError("cases_missing_or_empty")
    settings = _load_config(config)
    cases = [_validate_case(case, index) for index, case in enumerate(cases_raw)]
    case_ids = [case["case_id"] for case in cases]
    if len(case_ids) != len(set(case_ids)):
        raise ValidationInputError("duplicate_case_id")

    known = [case for case in cases if case["control_class"] == "known_reference"]
    accepted_known = [case for case in known if case["depth_bin"] == settings["accepted_depth_bin"]]
    expected_counts = Counter(case["expected_diplotype"] for case in known)
    accepted_diplotype_matches = sum(
        case["observed_status"] == "interpretable"
        and case["observed_diplotype"] == case["expected_diplotype"]
        for case in accepted_known
    )
    accepted_g_matches = sum(
        case["observed_status"] == "interpretable"
        and case["observed_G"] == score_ad_apoe_weight_v1(case["expected_diplotype"])["genetic_points_G"]
        for case in accepted_known
    )
    observed_g_consistent = sum(
        case["observed_status"] == "interpretable"
        and case["observed_G"] == score_ad_apoe_weight_v1(case["observed_diplotype"])["genetic_points_G"]
        for case in cases
    )
    unexpected_boundary_interpretable = sum(
        case["control_class"] in {"negative_control", "boundary_low_depth", "boundary_ambiguous"}
        and case["observed_status"] == "interpretable"
        for case in cases
    )
    failure_codes = Counter(case["failure_code"] for case in cases if case["failure_code"])
    repeatability = _repeatability(cases)
    independent_groups: dict[str, set[str]] = defaultdict(set)
    for case in known:
        independent_groups[str(case["expected_diplotype"])].add(str(case["replicate_group"]))
    missing_diplotypes = [
        diplotype for diplotype in settings["required_diplotypes"]
        if len(independent_groups.get(diplotype, set())) < settings["minimum_independent_controls_per_diplotype"]
    ]
    below_target_diplotypes = [
        diplotype for diplotype in settings["required_diplotypes"]
        if len(independent_groups.get(diplotype, set()))
        < settings["engineering_target_independent_controls_per_diplotype"]
    ]

    errors: Counter[str] = Counter()
    warnings: Counter[str] = Counter()
    if missing_diplotypes:
        errors["required_diplotype_coverage_missing"] += len(missing_diplotypes)
    if not accepted_known:
        errors["no_accepted_known_reference"] += 1
    if _rate(accepted_diplotype_matches, len(accepted_known)) is None or _rate(
        accepted_diplotype_matches, len(accepted_known)
    ) < settings["minimum_known_reference_diplotype_concordance"]:
        errors["known_reference_diplotype_concordance_below_threshold"] += 1
    if _rate(accepted_g_matches, len(accepted_known)) is None or _rate(
        accepted_g_matches, len(accepted_known)
    ) < settings["minimum_known_reference_g_concordance"]:
        errors["known_reference_g_concordance_below_threshold"] += 1
    observed_interpretable_count = sum(case["observed_status"] == "interpretable" for case in cases)
    if observed_interpretable_count and observed_g_consistent < observed_interpretable_count:
        errors["observed_g_mapping_inconsistent"] += 1
    if settings["reject_interpretable_boundary_controls"] and unexpected_boundary_interpretable:
        errors["boundary_control_interpretable"] += unexpected_boundary_interpretable
    if repeatability["repeatability"] is None or repeatability["repeatability"] < settings["minimum_repeatability"]:
        errors["repeatability_below_threshold"] += 1
    if below_target_diplotypes:
        warnings["engineering_target_not_reached"] += len(below_target_diplotypes)

    status = "fail" if errors else "warning" if warnings else "pass"
    accepted_interpretable = sum(case["observed_status"] == "interpretable" for case in accepted_known)
    report = {
        "report_schema_version": REPORT_SCHEMA_VERSION,
        "audit_type": "technical_chain_validation_not_clinical_performance",
        "reference_build": REFERENCE_BUILD,
        "case_level_data_included": False,
        "case_level_identifiers_included": False,
        "total_case_count": len(cases),
        "known_reference_count": len(known),
        "accepted_known_reference_count": len(accepted_known),
        "accepted_known_reference_interpretable_count": accepted_interpretable,
        "interpretable_case_count": sum(case["observed_status"] == "interpretable" for case in cases),
        "not_interpretable_case_count": sum(case["observed_status"] == "not_interpretable" for case in cases),
        "expected_diplotype_counts": {key: expected_counts.get(key, 0) for key in settings["required_diplotypes"]},
        "independent_replicate_group_counts": {
            key: len(independent_groups.get(key, set())) for key in settings["required_diplotypes"]
        },
        "missing_required_diplotypes": missing_diplotypes,
        "below_engineering_target_diplotypes": below_target_diplotypes,
        "known_reference_diplotype_concordance": {
            "numerator": accepted_diplotype_matches,
            "denominator": len(accepted_known),
            "rate": _rate(accepted_diplotype_matches, len(accepted_known)),
        },
        "known_reference_g_concordance": {
            "numerator": accepted_g_matches,
            "denominator": len(accepted_known),
            "rate": _rate(accepted_g_matches, len(accepted_known)),
        },
        "observed_g_mapping_consistency": {
            "numerator": observed_g_consistent,
            "denominator": sum(case["observed_status"] == "interpretable" for case in cases),
            "rate": _rate(observed_g_consistent, sum(case["observed_status"] == "interpretable" for case in cases)),
        },
        "repeatability": repeatability,
        "failure_code_counts": dict(sorted(failure_codes.items())),
        "strata": {
            "batch": _stratified_counts(cases, "batch_id"),
            "platform": _stratified_counts(cases, "platform_id"),
            "depth_bin": _stratified_counts(cases, "depth_bin"),
        },
        "quality_gate": {
            "status": status,
            "errors": dict(sorted(errors.items())),
            "warnings": dict(sorted(warnings.items())),
            "clinical_performance_evaluated": False,
            "absolute_risk_evaluated": False,
        },
    }
    return report


def load_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        raise ValidationInputError("manifest_read_error") from None
    if not isinstance(value, dict):
        raise ValidationInputError("manifest_not_object")
    return value


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, prefix=f".{path.name}.", delete=False) as handle:
        temporary = Path(handle.name)
        try:
            handle.write(text)
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise
    os.replace(temporary, path)
    os.chmod(path, 0o600)


def write_report(report: Mapping[str, Any], output: Path, summary_tsv: Path | None = None) -> None:
    _atomic_write_text(output, json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    if summary_tsv is not None:
        summary_tsv.parent.mkdir(parents=True, exist_ok=True)
        gate = report.get("quality_gate", {})
        rows = [
            ("quality_gate", "status", gate.get("status"), "", ""),
            ("cases", "total", report.get("total_case_count"), "", ""),
            ("cases", "interpretable", report.get("interpretable_case_count"), "", ""),
            ("cases", "not_interpretable", report.get("not_interpretable_case_count"), "", ""),
        ]
        for name in ("known_reference_diplotype_concordance", "known_reference_g_concordance", "observed_g_mapping_consistency"):
            metric = report.get(name, {})
            rows.append(("concordance", name, metric.get("numerator"), metric.get("denominator"), metric.get("rate")))
        text = []
        writer_file = tempfile.NamedTemporaryFile("w", encoding="utf-8", newline="", dir=summary_tsv.parent, prefix=f".{summary_tsv.name}.", delete=False)
        temporary = Path(writer_file.name)
        try:
            writer = csv.writer(writer_file, delimiter="\t", lineterminator="\n")
            writer.writerow(("scope", "metric", "numerator", "denominator", "rate"))
            writer.writerows(rows)
        finally:
            writer_file.close()
        os.replace(temporary, summary_tsv)
        os.chmod(summary_tsv, 0o600)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--summary-tsv", type=Path)
    parser.add_argument("--config", type=Path)
    args = parser.parse_args(argv)
    try:
        manifest_bytes = args.manifest.read_bytes()
        manifest = json.loads(manifest_bytes.decode("utf-8"))
        config = load_json(args.config) if args.config else None
        report = audit_manifest(manifest, config)
        report["manifest_sha256"] = hashlib.sha256(manifest_bytes).hexdigest()
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValidationInputError):
        report = {
            "report_schema_version": REPORT_SCHEMA_VERSION,
            "audit_type": "technical_chain_validation_not_clinical_performance",
            "case_level_data_included": False,
            "quality_gate": {
                "status": "fail",
                "errors": {"manifest_invalid": 1},
                "warnings": {},
                "clinical_performance_evaluated": False,
                "absolute_risk_evaluated": False,
            },
        }
        write_report(report, args.output, args.summary_tsv)
        return 2
    write_report(report, args.output, args.summary_tsv)
    return 0 if report["quality_gate"]["status"] != "fail" else 1


if __name__ == "__main__":
    raise SystemExit(main())
