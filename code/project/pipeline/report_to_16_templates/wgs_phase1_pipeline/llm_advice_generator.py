from __future__ import annotations

import hashlib
import json
import re
import textwrap
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from llm_controlled_evidence import (
    ControlledLLMClient,
    merge_usage,
    resolve_controlled_llm_api_key,
)


def _safe_text(value: Any) -> str:
    return "" if value is None else str(value).strip()


def _safe_int(value: Any) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return 0


def _shorten(value: Any, limit: int = 360) -> str:
    text = _safe_text(value).replace("\r", " ").replace("\n", " ")
    if len(text) <= limit:
        return text
    return text[: limit - 1].rstrip() + "…"


def _usage_with_calls(usage: Mapping[str, Any] | None, call_count: int) -> dict[str, int]:
    merged = merge_usage(dict(usage or {}))
    merged["llm_call_count"] = call_count
    return merged


def _source_preview(value: Any) -> str:
    if isinstance(value, list) and value:
        return _shorten(value[0], 120)
    return _shorten(value, 120)


def _variant_cards(item: Mapping[str, Any], max_variants: int = 1) -> list[dict[str, Any]]:
    rows = item.get("detected_variants_for_user") or []
    if not isinstance(rows, list):
        return []
    cards: list[dict[str, Any]] = []
    for index, row in enumerate(rows, start=1):
        if len(cards) >= max_variants:
            break
        if not isinstance(row, Mapping):
            continue
        identifiers = [_safe_text(row.get(key)) for key in ("gene", "rsid", "variant")]
        source_preview = row.get("source_chain_preview", [])
        if not any(value and value.lower() not in {"n/a", "na", "unknown", "未知基因"} for value in identifiers):
            continue
        if not isinstance(source_preview, list) or not source_preview:
            continue
        cards.append(
            {
                "evidence_id": f"v{index}",
                "current_label": _safe_text(item.get("current_label")),
                "gene": _safe_text(row.get("gene")),
                "rsid": _safe_text(row.get("rsid")),
                "genotype": _safe_text(row.get("genotype")),
                "variant": _safe_text(row.get("variant")),
                "evidence_role": _safe_text(row.get("evidence_role")),
                "causality_level": _safe_text(row.get("causality_level")),
                "source": _source_preview(row.get("source_chain_preview", [])),
                "why_it_matters": _shorten(row.get("why_it_matters"), 120),
            }
        )
    return cards


def _stable_fingerprint(payload: Mapping[str, Any]) -> str:
    blob = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()[:24]


def _load_cache(cache_path: Path) -> dict[str, Any] | None:
    if not cache_path.exists():
        return None
    try:
        payload = json.loads(cache_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return payload if isinstance(payload, dict) else None


def _write_cache(cache_path: Path, payload: Mapping[str, Any]) -> None:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def _card_allowed_values(card: Mapping[str, Any]) -> tuple[set[str], set[str], set[str]]:
    variants = card.get("variants") or []
    allowed_evidence_ids: set[str] = set()
    allowed_genes: set[str] = set()
    allowed_rsids: set[str] = set()
    if isinstance(variants, list):
        for variant in variants:
            if not isinstance(variant, Mapping):
                continue
            evidence_id = _safe_text(variant.get("evidence_id"))
            gene = _safe_text(variant.get("gene"))
            rsid = _safe_text(variant.get("rsid"))
            if evidence_id:
                allowed_evidence_ids.add(evidence_id)
            if gene:
                allowed_genes.add(gene.upper())
            if rsid:
                allowed_rsids.add(rsid.lower())
    return allowed_evidence_ids, allowed_genes, allowed_rsids


def _validate_generated_advice_row(
    row: Mapping[str, Any],
    card_by_key: Mapping[str, Mapping[str, Any]],
) -> tuple[bool, list[str]]:
    item_key = _safe_text(row.get("item_key"))
    card = card_by_key.get(item_key)
    if card is None:
        return False, ["item_key_not_in_request"]

    reasons: list[str] = []
    allowed_evidence_ids, allowed_genes, allowed_rsids = _card_allowed_values(card)
    evidence_ids = row.get("evidence_ids_used") or []
    if not isinstance(evidence_ids, list):
        reasons.append("evidence_ids_used_not_list")
        evidence_ids = []
    normalized_evidence_ids = {_safe_text(value) for value in evidence_ids if _safe_text(value)}
    if allowed_evidence_ids and not normalized_evidence_ids:
        reasons.append("missing_evidence_ids_used")
    unexpected_evidence_ids = sorted(normalized_evidence_ids - allowed_evidence_ids)
    if unexpected_evidence_ids:
        reasons.append("unexpected_evidence_ids:" + ",".join(unexpected_evidence_ids[:5]))

    text_fields = " ".join(
        _safe_text(row.get(key))
        for key in ("customer_summary", "why_level", "recommendation", "boundary")
    )
    mentioned_rsids = {match.lower() for match in re.findall(r"\brs\d+\b", text_fields, flags=re.IGNORECASE)}
    unexpected_rsids = sorted(mentioned_rsids - allowed_rsids)
    if unexpected_rsids:
        reasons.append("unexpected_rsids:" + ",".join(unexpected_rsids[:5]))

    if allowed_genes or allowed_rsids:
        has_grounded_marker = bool(mentioned_rsids & allowed_rsids)
        if not has_grounded_marker:
            upper_text = text_fields.upper()
            has_grounded_marker = any(gene in upper_text for gene in allowed_genes)
        if not has_grounded_marker:
            reasons.append("missing_grounded_gene_or_rsid_in_explanation")

    if any(token in text_fields for token in ("未知基因", "unknown gene", "CURRENT_USER_ID_MISSING", "<MISSING>")):
        reasons.append("placeholder_in_generated_advice")

    if _safe_text(card.get("current_label")) == "insufficient_for_high_risk_call":
        allowed_low_risk_phrases = (
            "不代表低风险",
            "不等于低风险",
            "不显示为低风险",
            "不得解释为低风险",
            "不能解释为低风险",
        )
        if "低风险" in text_fields and not any(phrase in text_fields for phrase in allowed_low_risk_phrases):
            reasons.append("insufficient_evidence_unqualified_low_risk")

    return not reasons, reasons


def build_advice_cards(
    filled: Mapping[str, Any],
    *,
    max_items: int,
) -> tuple[list[dict[str, Any]], dict[str, tuple[int, int]]]:
    cards: list[dict[str, Any]] = []
    locations: dict[str, tuple[int, int]] = {}
    templates = filled.get("templates", [])
    if not isinstance(templates, list):
        return cards, locations

    ranked: list[tuple[int, int, int, dict[str, Any]]] = []
    for template_index, template in enumerate(templates):
        if not isinstance(template, Mapping):
            continue
        items = template.get("items", [])
        if not isinstance(items, list):
            continue
        for item_index, item in enumerate(items):
            if not isinstance(item, Mapping):
                continue
            score = _safe_int(item.get("level_score"))
            detected_rows = item.get("detected_variants_for_user") or []
            variant_count = len(detected_rows) if isinstance(detected_rows, list) else 0
            ranked.append((score, variant_count, len(ranked), {"template_index": template_index, "item_index": item_index}))

    ranked.sort(key=lambda row: (row[0], row[1], -row[2]), reverse=True)
    if max_items > 0:
        ranked = ranked[:max_items]

    for _score, _variant_count, _rank, location in ranked:
        template_index = int(location["template_index"])
        item_index = int(location["item_index"])
        template = templates[template_index]
        item = template["items"][item_index]
        template_id = _safe_text(template.get("template_id")) or f"template_{template_index + 1:02d}"
        trait_id = _safe_text(item.get("trait_id")) or f"item_{item_index + 1:04d}"
        item_key = f"{template_id}:{item_index + 1:04d}:{trait_id}"
        locations[item_key] = (template_index, item_index)
        cards.append(
            {
                "item_key": item_key,
                "template_id": template_id,
                "template_name": _safe_text(template.get("template_name")),
                "trait_id": trait_id,
                "trait_name": _safe_text(item.get("display_trait_name"))
                or _safe_text(item.get("trait_name_cn"))
                or _safe_text(item.get("trait_name_en")),
                "level": _safe_text(item.get("level")),
                "level_score": _safe_int(item.get("level_score")),
                "level_scale": "0=未检出, 1=低, 2=中, 3=高",
                "why_level_from_pipeline": _shorten(item.get("why_level"), 220),
                "detected_summary": _shorten(item.get("user_interpretation", {}).get("detected_summary"), 140)
                if isinstance(item.get("user_interpretation"), Mapping)
                else "",
                "associated_condition_or_tendency": _shorten(item.get("associated_condition_or_tendency"), 140),
                "knowledge_base_validation": {
                    "verdict": _safe_text(
                        item.get("knowledge_base_validation", {}).get("verdict")
                        if isinstance(item.get("knowledge_base_validation"), Mapping)
                        else ""
                    ),
                    "reason": _shorten(
                        item.get("knowledge_base_validation", {}).get("verdict_reason")
                        if isinstance(item.get("knowledge_base_validation"), Mapping)
                        else "",
                        140,
                    ),
                },
                "variants": _variant_cards(item),
            }
        )
    return cards, locations


ADVICE_PROMPT = textwrap.dedent(
    """
    你是遗传检测报告的用户建议撰写助手。你必须严格防止幻觉。

    只允许使用输入 JSON 中每个 evidence_card 已给出的事实，不能新增疾病、基因、rsID、机制、文献、诊断或药物建议。
    你不能改变 level 和 level_score，只能把已有证据改写成客户能看懂的话。
    每条建议必须直白、克制、面向普通用户，避免吓人，必须说明“遗传提示不等于诊断”。
    如果证据只是 GWAS 或基因层面支持，要写成“倾向/相关提示”，不能写成“导致/一定会”。
    why_level 必须引用输入里真实存在的 gene 或 rsID；不能引用输入外的 gene、rsID 或疾病。
    evidence_ids_used 只能填写该条 variants 中存在的 evidence_id；如果证据有限，要写“证据有限，建议结合体检和医生意见”。

    返回严格 JSON：
    {
      "items": [
        {
          "item_key": "必须原样返回",
          "customer_summary": "一句话说明这个等级代表什么",
          "why_level": "说明为什么是这个高中低等级，必须点到检测到的基因/rsID或证据数量",
          "recommendation": "给用户的个性化建议，不能诊断，不能自行用药",
          "evidence_ids_used": ["v1"],
          "boundary": "一句边界说明"
        }
      ]
    }
    """
).strip()


ADVICE_VALIDATION_PROMPT = textwrap.dedent(
    """
    你是遗传检测报告的证据边界审查员。请检查 draft_advice 是否完全受 evidence_cards 支撑。

    判定规则：
    - pass：没有新增事实，没有改变等级，没有把相关性写成确定因果。
    - fail：出现输入外的疾病/基因/rsID/治疗建议/诊断，或夸大因果。

    返回严格 JSON：
    {
      "validated_items": [
        {
          "item_key": "必须原样返回",
          "verdict": "pass 或 fail",
          "reason": "一句话说明"
        }
      ]
    }
    """
).strip()


def apply_llm_advice(
    filled: dict[str, Any],
    *,
    api_key_env: str,
    model: str,
    provider: str,
    base_url: str | None,
    timeout_sec: int,
    thinking_enabled: bool,
    max_items: int,
    validate: bool,
    cache_dir: Path | None = None,
) -> dict[str, Any]:
    cards, locations = build_advice_cards(filled, max_items=max_items)
    card_by_key = {_safe_text(card.get("item_key")): card for card in cards}
    if not cards:
        return {
            "status": "skipped_no_items",
            "requested_items": 0,
            "applied_items": 0,
            "validated_items": 0,
            "usage": _usage_with_calls({}, 0),
        }

    request_payload = {
        "prompt_version": "advice_v2_compact_local_guard",
        "model": model,
        "provider": provider,
        "base_url": base_url,
        "validate": validate,
        "cards": cards,
    }
    cache_key = _stable_fingerprint(request_payload)
    cache_path = cache_dir / f"{cache_key}.json" if cache_dir is not None else None
    cached = _load_cache(cache_path) if cache_path is not None else None
    cache_hit = cached is not None

    api_key = resolve_controlled_llm_api_key(api_key_env)
    client = ControlledLLMClient(
        api_key=api_key,
        model=model,
        timeout_sec=timeout_sec,
        thinking_enabled=thinking_enabled,
        provider=provider,
        base_url=base_url,
        api_key_env_name=api_key_env,
    )

    usage_blocks: list[dict[str, Any]] = []
    call_count = 0
    generation_errors: list[dict[str, str]] = []
    if cached is not None:
        generation = cached.get("generation", {})
    else:
        generated_chunks: list[dict[str, Any]] = []
        generated_rows: list[Any] = []
        for card in cards:
            try:
                chunk_generation = client.chat_json_with_usage(
                    ADVICE_PROMPT,
                    {
                        "task": "generate_customer_facing_recommendations_from_bounded_evidence",
                        "evidence_cards": [card],
                    },
                    attempts=[(False, 700), (False, 450)],
                )
            except Exception as exc:
                generation_errors.append(
                    {
                        "item_key": _safe_text(card.get("item_key")),
                        "error": _shorten(exc, 500),
                    }
                )
                continue
            call_count += 1
            usage_blocks.append(chunk_generation.get("usage", {}))
            generated_chunks.append(
                {
                    "item_key": _safe_text(card.get("item_key")),
                    "parsed": chunk_generation.get("parsed", {}),
                    "usage": chunk_generation.get("usage", {}),
                }
            )
            chunk_parsed = chunk_generation.get("parsed", {})
            chunk_items = chunk_parsed.get("items", []) if isinstance(chunk_parsed, Mapping) else []
            if isinstance(chunk_items, list):
                generated_rows.extend(chunk_items)
        generation = {
            "parsed": {"items": generated_rows},
            "chunks": generated_chunks,
            "errors": generation_errors,
        }
    parsed = generation.get("parsed", {})
    generated_items = parsed.get("items", []) if isinstance(parsed, Mapping) else []
    if not isinstance(generated_items, list):
        generated_items = []
    if cached is not None:
        cached_errors = generation.get("errors", []) if isinstance(generation, Mapping) else []
        generation_errors = [dict(row) for row in cached_errors if isinstance(row, Mapping)]

    local_guard_map: dict[str, dict[str, Any]] = {}
    guarded_items: list[Mapping[str, Any]] = []
    for row in generated_items:
        if not isinstance(row, Mapping):
            continue
        item_key = _safe_text(row.get("item_key"))
        passed, reasons = _validate_generated_advice_row(row, card_by_key)
        local_guard_map[item_key] = {
            "verdict": "pass" if passed else "fail",
            "reasons": reasons,
        }
        if passed:
            guarded_items.append(row)

    validation: Mapping[str, Any] = {}
    validation_map: dict[str, dict[str, Any]] = {}
    if validate and guarded_items:
        if cached is not None:
            validation = cached.get("validation", {})
        else:
            validation = client.chat_json_with_usage(
                ADVICE_VALIDATION_PROMPT,
                {
                    "task": "validate_customer_advice_against_bounded_evidence",
                    "evidence_cards": cards,
                    "draft_advice": guarded_items,
                },
                attempts=[(False, 420), (False, 300)],
            )
            call_count += 1
            usage_blocks.append(validation.get("usage", {}))
        validated_items = validation.get("parsed", {}).get("validated_items", [])
        if isinstance(validated_items, list):
            for row in validated_items:
                if isinstance(row, Mapping):
                    validation_map[_safe_text(row.get("item_key"))] = dict(row)

    if cached is None and cache_path is not None:
        _write_cache(
            cache_path,
            {
                "cache_key": cache_key,
                "request": request_payload,
                "generation": generation,
                "validation": validation if validate and guarded_items else {},
            },
        )

    templates = filled.get("templates", [])
    applied = 0
    failed_validation = 0
    for row in guarded_items:
        if not isinstance(row, Mapping):
            continue
        item_key = _safe_text(row.get("item_key"))
        if item_key not in locations:
            continue
        verdict = validation_map.get(item_key, {}).get("verdict") if validate else "pass"
        # A missing validator row is not an implicit pass.  The deterministic
        # advice remains in place until the evidence-bounded review explicitly
        # returns pass.
        if validate and _safe_text(verdict).lower() != "pass":
            failed_validation += 1
            template_index, item_index = locations[item_key]
            item = templates[template_index]["items"][item_index]
            item["llm_suggestion_status"] = "llm_advice_validation_failed_rule_fallback"
            continue

        template_index, item_index = locations[item_key]
        item = templates[template_index]["items"][item_index]
        if not isinstance(item, dict):
            continue
        interpretation = item.get("user_interpretation")
        if not isinstance(interpretation, dict):
            interpretation = {}
            item["user_interpretation"] = interpretation

        customer_summary = _safe_text(row.get("customer_summary"))
        why_level = _safe_text(row.get("why_level"))
        recommendation = _safe_text(row.get("recommendation"))
        boundary = _safe_text(row.get("boundary"))

        if customer_summary:
            item["customer_summary"] = customer_summary
            interpretation["customer_summary"] = customer_summary
        if why_level:
            item["why_level"] = why_level
            interpretation["why_this_level"] = why_level
        if recommendation:
            item["recommendation"] = recommendation
            interpretation["recommendation"] = recommendation
        if boundary:
            item["boundary"] = boundary
            interpretation["boundary"] = boundary

        item["recommendation_source"] = (
            "llm_evidence_bounded_advice_validated" if validate else "llm_evidence_bounded_advice"
        )
        interpretation["recommendation_source"] = item["recommendation_source"]
        item["llm_suggestion_status"] = "llm_advice_generated"
        item["llm_advice_evidence_ids_used"] = row.get("evidence_ids_used", [])
        if validate:
            item["llm_advice_validation"] = validation_map.get(item_key, {})
        item["llm_advice_local_guard"] = local_guard_map.get(item_key, {})
        applied += 1

    usage = merge_usage(*usage_blocks)
    usage["llm_call_count"] = call_count
    return {
        "status": "completed",
        "requested_items": len(cards),
        "generated_items": len(generated_items),
        "applied_items": applied,
        "validated_items": len(validation_map),
        "generation_error_items": len(generation_errors),
        "generation_errors": generation_errors,
        "local_guard_rejected_items": max(0, len(generated_items) - len(guarded_items)),
        "local_guard": local_guard_map,
        "failed_validation_items": failed_validation,
        "validation_enabled": validate,
        "cache_hit": cache_hit,
        "cache_key": cache_key,
        "usage": usage,
    }
