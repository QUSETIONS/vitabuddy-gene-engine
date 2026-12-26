"""Research-only breast-cancer PRS reproduction and input audit.

This module compares strict raw-score calculators without enabling percentile,
tier, absolute-risk, or user-report output. It consumes de-identified research
records and emits aggregate audit metrics only.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import tempfile
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

try:
    from wgs_phase1_pipeline import ckb_prs4_breast_research as ckb
    from wgs_phase1_pipeline import pgs002294_research as pgs
except ModuleNotFoundError:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import ckb_prs4_breast_research as ckb
    import pgs002294_research as pgs

SCHEMA_VERSION = "breast-cancer-research-validation-manifest-v1"
REPORT_SCHEMA_VERSION = "breast-cancer-research-validation-report-v1"
SCOPE = "research_raw_score_only_not_personal_tiering"
ASSET_IDS = ("prs111", "ckb_prs4")


class ResearchValidationInputError(ValueError):
    """The research manifest or score asset cannot be safely audited."""


def _text(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ResearchValidationInputError(f"missing_{field}")
    return value.strip()


def _finite(value: Any, field: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ResearchValidationInputError(f"invalid_{field}")
    result = float(value)
    if not math.isfinite(result):
        raise ResearchValidationInputError(f"invalid_{field}")
    return result


def _asset_provenance(asset_id: str) -> dict[str, Any]:
    if asset_id == "prs111":
        return {"score_id": pgs.SCORE_ID, "score_file_sha256": pgs.SCORE_SHA256, "genome_build": "GRCh38", "scope": SCOPE, "locus_count": 111, "pending_harmonization_count": 0}
    if asset_id == "ckb_prs4":
        return {"score_id": "CKB_2025_BREAST_PRS4", "score_file_sha256": ckb.SCORE_FILE_SHA256, "genome_build": "GRCh37", "scope": SCOPE, "locus_count": ckb.EXPECTED_ROWS, "confirmed_snp_count": 60, "pending_harmonization_count": 6}
    raise ResearchValidationInputError("unknown_score_asset")


def _failure_code(error: Exception) -> str:
    message = str(error).lower()
    if "missing" in message:
        return "missing_or_incomplete_calls"
    if "duplicate" in message:
        return "duplicate_call_or_locus"
    if "filter" in message or "unqualified" in message:
        return "call_filter_or_qc_failure"
    if any(token in message for token in ("allele", "coordinate", "build", "grch37", "grch38", "liftover")):
        return "build_or_allele_mismatch"
    if "digest" in message or "score" in message or "column" in message:
        return "score_asset_contract_failure"
    if "depth" in message or "quality" in message or "gq" in message:
        return "call_quality_failure"
    return "input_contract_failure"


def _score_asset(asset_id: str, asset_bytes: bytes, sample: Mapping[str, Any], *, min_gq: float, min_depth: float) -> dict[str, Any]:
    if asset_id == "prs111":
        return pgs.score_pgs002294_research(asset_bytes, sample, min_gq=min_gq, min_depth=min_depth, qc_policy_reference="breast-cancer-research-validation-v1")
    if asset_id == "ckb_prs4":
        return ckb.score_ckb_prs4_research(asset_bytes, sample, min_gq=min_gq, min_depth=min_depth, qc_policy_reference="breast-cancer-research-validation-v1")
    raise ResearchValidationInputError("unknown_score_asset")


def audit_manifest(manifest: Mapping[str, Any], *, assets: Mapping[str, bytes], min_gq: float = 20, min_depth: float = 10, selected_assets: Sequence[str] = ASSET_IDS) -> dict[str, Any]:
    """Audit strict research scores and return aggregate results only."""
    if not isinstance(manifest, Mapping) or manifest.get("schema_version") != SCHEMA_VERSION:
        raise ResearchValidationInputError("schema_version_mismatch")
    samples = manifest.get("samples")
    if not isinstance(samples, list) or not samples:
        raise ResearchValidationInputError("samples_missing_or_empty")
    selected = tuple(dict.fromkeys(selected_assets))
    if not selected or any(asset not in ASSET_IDS for asset in selected):
        raise ResearchValidationInputError("invalid_selected_assets")
    threshold_gq = _finite(min_gq, "minimum_gq")
    threshold_depth = _finite(min_depth, "minimum_depth")
    if threshold_gq < 1 or threshold_depth < 1:
        raise ResearchValidationInputError("invalid_qc_threshold")
    for asset_id in selected:
        if asset_id not in assets or not isinstance(assets[asset_id], bytes):
            raise ResearchValidationInputError(f"missing_{asset_id}_asset")

    outcomes = {asset_id: Counter() for asset_id in selected}
    failure_counts = {asset_id: Counter() for asset_id in selected}
    for sample_index, sample in enumerate(samples):
        if not isinstance(sample, Mapping):
            raise ResearchValidationInputError(f"invalid_sample_{sample_index}")
        _text(sample.get("sample_id"), "sample_id")
        _text(sample.get("source_type"), "source_type")
        for asset_id in selected:
            section = sample.get(asset_id)
            if not isinstance(section, Mapping):
                outcomes[asset_id]["failed"] += 1
                failure_counts[asset_id]["missing_asset_input"] += 1
                continue
            try:
                if section.get("sample_id") != sample.get("sample_id"):
                    raise ResearchValidationInputError("sample_id_binding_mismatch")
                _score_asset(asset_id, assets[asset_id], section, min_gq=threshold_gq, min_depth=threshold_depth)
            except Exception as error:
                outcomes[asset_id]["failed"] += 1
                failure_counts[asset_id][_failure_code(error)] += 1
            else:
                outcomes[asset_id]["scored"] += 1

    asset_reports = {}
    for asset_id in selected:
        total = len(samples)
        scored = outcomes[asset_id]["scored"]
        failed = outcomes[asset_id]["failed"]
        asset_reports[asset_id] = {
            "provenance": _asset_provenance(asset_id),
            "sample_count": total,
            "scored_count": scored,
            "failed_count": failed,
            "complete_input_rate": scored / total if total else None,
            "failure_code_counts": dict(sorted(failure_counts[asset_id].items())),
            "status": "pass" if failed == 0 else "warning" if scored else "fail",
        }

    any_failure = any(report["status"] == "fail" for report in asset_reports.values())
    any_warning = any(report["status"] == "warning" for report in asset_reports.values())
    return {
        "report_schema_version": REPORT_SCHEMA_VERSION,
        "audit_type": "breast_cancer_research_score_validation_not_clinical_performance",
        "scope": SCOPE,
        "selected_asset_ids": list(selected),
        "case_level_data_included": False,
        "case_level_identifiers_included": False,
        "tier": None,
        "absolute_risk": None,
        "clinical_performance_evaluated": False,
        "assets": asset_reports,
        "comparison": {"common_successful_sample_count_not_reported": True, "ranking_or_correlation_not_calculated": True, "reason": "No case-level score outputs are exported by this audit."},
        "quality_gate": {"status": "fail" if any_failure else "warning" if any_warning else "pass", "errors": {asset_id: report["failure_code_counts"] for asset_id, report in asset_reports.items() if report["status"] == "fail"}, "warnings": {asset_id: report["failure_code_counts"] for asset_id, report in asset_reports.items() if report["status"] == "warning"}},
        "thresholds": {"minimum_gq": threshold_gq, "minimum_depth": threshold_depth, "policy_reference": "breast-cancer-research-validation-v1"},
    }


def load_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        raise ResearchValidationInputError("manifest_read_error") from None
    if not isinstance(value, dict):
        raise ResearchValidationInputError("manifest_not_object")
    return value


def _atomic_write(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, prefix=f".{path.name}.", delete=False) as handle:
        temporary = Path(handle.name)
        handle.write(content)
    os.replace(temporary, path)
    os.chmod(path, 0o600)


def write_report(report: Mapping[str, Any], output: Path) -> None:
    _atomic_write(output, json.dumps(report, ensure_ascii=False, indent=2) + "\n")


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--prs111-score", type=Path)
    parser.add_argument("--ckb-prs4-score", type=Path)
    parser.add_argument("--min-gq", type=float, default=20)
    parser.add_argument("--min-depth", type=float, default=10)
    args = parser.parse_args(argv)
    assets = {}
    if args.prs111_score:
        assets["prs111"] = args.prs111_score.read_bytes()
    if args.ckb_prs4_score:
        assets["ckb_prs4"] = args.ckb_prs4_score.read_bytes()
    selected = tuple(asset for asset in ASSET_IDS if asset in assets)
    if not selected:
        report = {"report_schema_version": REPORT_SCHEMA_VERSION, "audit_type": "breast_cancer_research_score_validation_not_clinical_performance", "scope": SCOPE, "case_level_data_included": False, "case_level_identifiers_included": False, "tier": None, "absolute_risk": None, "quality_gate": {"status": "fail", "errors": {"missing_score_asset": 1}, "warnings": {}}}
        write_report(report, args.output)
        return 2
    try:
        manifest_bytes = args.manifest.read_bytes()
        manifest = json.loads(manifest_bytes.decode("utf-8"))
        report = audit_manifest(manifest, assets=assets, min_gq=args.min_gq, min_depth=args.min_depth, selected_assets=selected)
        report["manifest_sha256"] = hashlib.sha256(manifest_bytes).hexdigest()
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ResearchValidationInputError):
        report = {"report_schema_version": REPORT_SCHEMA_VERSION, "audit_type": "breast_cancer_research_score_validation_not_clinical_performance", "scope": SCOPE, "case_level_data_included": False, "case_level_identifiers_included": False, "tier": None, "absolute_risk": None, "quality_gate": {"status": "fail", "errors": {"manifest_invalid": 1}, "warnings": {}}}
        write_report(report, args.output)
        return 2
    write_report(report, args.output)
    return 0 if report["quality_gate"]["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
