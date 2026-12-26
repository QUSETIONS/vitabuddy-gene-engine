"""Publication gate for the 16 evidence-bounded JSON reports."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from evidence_level import parse_alt_dosage


ELEVATED = "elevated_genetic_evidence"
MODERATE = "moderate_genetic_evidence"
INSUFFICIENT = "insufficient_for_high_risk_call"

QUALIFIED_LOW_RISK_PHRASES = (
    "不代表低风险",
    "不能说明低风险",
    "不等于低风险",
    "不显示为低风险",
    "不得解释为低风险",
    "不能解释为低风险",
)

DISPLAY_VARIANT_IDENTIFIER_KEYS = ("gene", "rsid", "variant")
DISPLAY_VARIANT_INVALID_VALUES = {"", "n/a", "na", "unknown", "null", "未知基因", "未检出具体变异位点"}


def _integer(value: Any) -> int:
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


def _has_displayable_variant_identifier(variant: Mapping[str, Any]) -> bool:
    return any(
        str(variant.get(key) or "").strip().lower() not in DISPLAY_VARIANT_INVALID_VALUES
        for key in DISPLAY_VARIANT_IDENTIFIER_KEYS
    )


def audit_filled_templates(payload: Mapping[str, Any], expected_template_count: int = 16) -> dict[str, Any]:
    errors: list[dict[str, Any]] = []
    warnings: list[dict[str, Any]] = []
    templates = payload.get("templates", [])
    if not isinstance(templates, list):
        templates = []
    if len(templates) != expected_template_count:
        errors.append({"code": "template_count_mismatch", "expected": expected_template_count, "actual": len(templates)})

    item_count = 0
    for template in templates:
        if not isinstance(template, Mapping):
            errors.append({"code": "invalid_template_object"})
            continue
        template_name = str(template.get("template_name") or "")
        items = template.get("items", [])
        if not isinstance(items, list) or not items:
            errors.append({"code": "empty_template", "template": template_name})
            continue
        item_count += len(items)
        for item in items:
            if not isinstance(item, Mapping):
                errors.append({"code": "invalid_item_object", "template": template_name})
                continue
            trait_id = str(item.get("trait_id") or "")
            context = {"template": template_name, "trait_id": trait_id}
            for field in (
                "current_label",
                "level_algorithm_version",
                "scientific_interpretation",
                "reporting_boundary",
                "knowledge_base_validation",
                "evidence_traceability",
            ):
                if not item.get(field):
                    errors.append({"code": "required_field_missing", "field": field, **context})

            label = str(item.get("current_label") or "")
            trace = item.get("evidence_traceability") or {}
            decision = trace.get("decision_summary") if isinstance(trace, Mapping) else {}
            if not isinstance(decision, Mapping):
                decision = {}
            high_count = _integer(decision.get("high_confidence_direct_hit_count"))
            moderate_count = _integer(decision.get("moderate_direct_hit_count"))
            valid_gwas = _integer(decision.get("valid_gwas_locus_count"))

            if item.get("fill_method") == "bridge_overlap_bounded" and label in {ELEVATED, MODERATE}:
                errors.append({"code": "bridge_illegal_promotion", "label": label, **context})
            if label == ELEVATED and high_count < 1:
                errors.append({"code": "elevated_without_high_confidence_direct_evidence", **context})
            if label == MODERATE and moderate_count < 1:
                errors.append({"code": "moderate_without_sufficient_evidence", **context})

            combined_text = " ".join(
                str(item.get(field) or "")
                for field in ("template_item_conclusion", "template_item_explanation", "customer_summary", "level")
            )
            normalized_claim_text = combined_text
            for phrase in QUALIFIED_LOW_RISK_PHRASES:
                normalized_claim_text = normalized_claim_text.replace(phrase, "")
            if label == INSUFFICIENT and "低风险" in normalized_claim_text:
                errors.append({"code": "insufficient_mislabeled_as_low_risk", **context})

            displayed_variants = item.get("detected_variants_for_user")
            if isinstance(displayed_variants, list):
                for index, variant in enumerate(displayed_variants):
                    variant_context = {"index": index, **context}
                    if not isinstance(variant, Mapping):
                        errors.append({"code": "display_variant_invalid_object", **variant_context})
                        continue
                    if not _has_displayable_variant_identifier(variant):
                        errors.append({"code": "display_variant_missing_identifier", **variant_context})
                    source_preview = variant.get("source_chain_preview")
                    if not isinstance(source_preview, list) or not source_preview:
                        errors.append({"code": "display_variant_missing_source_chain", **variant_context})

            key_variant_count = _integer(trace.get("key_evidence_variant_count")) if isinstance(trace, Mapping) else 0
            if key_variant_count > 0 and isinstance(displayed_variants, list) and not displayed_variants:
                errors.append({"code": "key_evidence_not_displayable", "key_variant_count": key_variant_count, **context})

            previews = trace.get("key_variants_preview", []) if isinstance(trace, Mapping) else []
            if isinstance(previews, list):
                for variant in previews:
                    if not isinstance(variant, Mapping):
                        continue
                    evaluation = variant.get("evidence_evaluation") or {}
                    if not isinstance(evaluation, Mapping):
                        evaluation = {}
                    if evaluation.get("decision") in {"high_confidence_direct_evidence", "moderate_direct_evidence"}:
                        if not variant.get("genotype"):
                            errors.append({"code": "decisive_variant_missing_genotype", "variant_id": variant.get("variant_id"), **context})
                        elif not parse_alt_dosage(variant.get("genotype")):
                            errors.append({"code": "decisive_variant_alt_not_called", "variant_id": variant.get("variant_id"), **context})
                        if not variant.get("source_chain"):
                            errors.append({"code": "decisive_variant_missing_source_chain", "variant_id": variant.get("variant_id"), **context})

            validation = item.get("knowledge_base_validation")
            if not isinstance(validation, Mapping) or not str(validation.get("verdict") or "").strip():
                errors.append({"code": "knowledge_base_validation_verdict_missing", **context})
            elif validation.get("verdict") not in {"pass", "manual_review", "warning", "reject", "downgrade"}:
                errors.append({"code": "knowledge_base_validation_verdict_unknown", "verdict": validation.get("verdict"), **context})
            elif validation.get("verdict") != "pass":
                warnings.append({"code": "knowledge_base_validation_not_passed", "verdict": validation.get("verdict"), **context})

    return {
        "publishable": not errors,
        "expected_template_count": expected_template_count,
        "actual_template_count": len(templates),
        "item_count": item_count,
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors,
        "warnings": warnings,
    }
