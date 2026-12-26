from __future__ import annotations

import json
import os
import socket
import textwrap
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Dict, List, Optional

import requests

from knowledge_base_bundle import build_knowledge_base_bundle
from pipeline_utils import TEXT_READ_ENCODING, write_json


OPENAI_COMPAT_BASE_URL = "https://mydamoxing.cn"
ANTHROPIC_MESSAGES_PATH = "v1/messages"
ANTHROPIC_VERSION = "2023-06-01"
LOCAL_DEMO_DEEPSEEK_API_KEY = ""
LOCAL_DEMO_ANTHROPIC_BASE_URL = "https://api.anthropic.com"


class LLMQuotaExceededError(RuntimeError):
    pass


@contextmanager
def prefer_ipv4_for_llm_requests():
    """Avoid broken IPv6 routes on compute nodes when explicitly requested."""
    if os.environ.get("LLM_FORCE_IPV4", "").strip().lower() not in {"1", "true", "yes"}:
        yield
        return

    original_getaddrinfo = socket.getaddrinfo

    def ipv4_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
        return original_getaddrinfo(host, port, socket.AF_INET, type, proto, flags)

    socket.getaddrinfo = ipv4_getaddrinfo
    try:
        yield
    finally:
        socket.getaddrinfo = original_getaddrinfo


def resolve_controlled_llm_api_key(env_name: str = "DEEPSEEK_API_KEY") -> str:
    api_key = os.environ.get(env_name, "").strip()
    if api_key:
        return api_key
    return ""


def normalize_openai_compat_url(base_url: Optional[str]) -> str:
    value = (base_url or os.environ.get("OPENAI_COMPAT_BASE_URL") or OPENAI_COMPAT_BASE_URL).strip()
    value = value.rstrip("/")
    if value.endswith("/chat/completions"):
        return value
    if value.endswith("/v1"):
        return f"{value}/chat/completions"
    return f"{value}/v1/chat/completions"


def normalize_anthropic_messages_url(base_url: Optional[str]) -> str:
    value = (base_url or os.environ.get("ANTHROPIC_BASE_URL") or LOCAL_DEMO_ANTHROPIC_BASE_URL).strip()
    if not value:
        return f"https://api.anthropic.com/{ANTHROPIC_MESSAGES_PATH}"
    value = value.rstrip("/")
    if value.endswith("/messages"):
        return value
    return f"{value}/{ANTHROPIC_MESSAGES_PATH}"


def resolve_provider(provider: str, base_url: Optional[str], api_key_env_name: Optional[str] = None) -> str:
    provider_value = (provider or "auto").strip().lower()
    if provider_value in {"anthropic", "openai_compat"}:
        return provider_value
    probe = " ".join(
        [
            str(base_url or os.environ.get("ANTHROPIC_BASE_URL") or ""),
            str(api_key_env_name or ""),
        ]
    ).lower()
    if "anthropic" in probe or "anthropic_auth_token" in probe:
        return "anthropic"
    return "openai_compat"


def extract_json_object(text: str) -> Optional[Dict[str, Any]]:
    content = (text or "").strip()
    if not content:
        return None
    fence_start = content.find("```")
    if fence_start >= 0:
        fence_end = content.find("```", fence_start + 3)
        if fence_end > fence_start:
            fenced = content[fence_start + 3 : fence_end].strip()
            if fenced.lower().startswith("json"):
                fenced = fenced[4:].strip()
            content = fenced
    if content.startswith("```"):
        lines = content.splitlines()
        if lines and lines[0].startswith("```"):
            lines = lines[1:]
        if lines and lines[-1].startswith("```"):
            lines = lines[:-1]
        content = "\n".join(lines).strip()
    try:
        parsed = json.loads(content)
        return parsed if isinstance(parsed, dict) else None
    except json.JSONDecodeError:
        pass
    start = content.find("{")
    end = content.rfind("}")
    if start >= 0 and end > start:
        try:
            parsed = json.loads(content[start : end + 1])
            return parsed if isinstance(parsed, dict) else None
        except json.JSONDecodeError:
            pass
    decoder = json.JSONDecoder()
    for index, char in enumerate(content):
        if char != "{":
            continue
        try:
            parsed, _ = decoder.raw_decode(content[index:])
            return parsed if isinstance(parsed, dict) else None
        except json.JSONDecodeError:
            continue
    return None


class ControlledLLMClient:
    def __init__(
        self,
        api_key: str,
        model: str = "deepseek-v4-flash",
        timeout_sec: int = 180,
        thinking_enabled: bool = True,
        provider: str = "auto",
        base_url: Optional[str] = None,
        api_key_env_name: Optional[str] = None,
    ) -> None:
        if not api_key:
            raise ValueError("LLM API key is required.")
        self.api_key = api_key
        self.model = model
        self.timeout_sec = timeout_sec
        self.thinking_enabled = thinking_enabled
        self.provider = resolve_provider(provider, base_url, api_key_env_name)
        self.base_url = (
            normalize_anthropic_messages_url(base_url)
            if self.provider == "anthropic"
            else normalize_openai_compat_url(base_url)
        )

    def _build_body(
        self,
        system_prompt: str,
        user_payload: Dict[str, Any],
        *,
        thinking_enabled: bool,
        max_tokens: int,
    ) -> Dict[str, Any]:
        user_content = json.dumps(user_payload, ensure_ascii=False)
        if self.provider == "anthropic":
            return {
                "model": self.model,
                "system": system_prompt,
                "messages": [{"role": "user", "content": user_content}],
                "max_tokens": max_tokens,
            }
        body: Dict[str, Any] = {
            "model": self.model,
            "messages": [
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": user_content},
            ],
            "response_format": {"type": "json_object"},
            "max_tokens": max_tokens,
            "stream": False,
        }
        if thinking_enabled:
            body["thinking"] = {"type": "enabled", "reasoning_effort": "high"}
        return body

    def _post_json(self, body: Dict[str, Any]) -> Dict[str, Any]:
        headers = {
            "Authorization": f"Bearer {self.api_key}",
            "Content-Type": "application/json",
        }
        if self.provider == "anthropic":
            headers.update(
                {
                    "x-api-key": self.api_key,
                    "anthropic-version": ANTHROPIC_VERSION,
                }
            )
        retryable_statuses = {429, 500, 502, 503, 504}
        delays = [2, 5, 10]
        last_error: Optional[BaseException] = None
        for attempt_index in range(len(delays) + 1):
            try:
                with prefer_ipv4_for_llm_requests():
                    response = requests.post(
                        self.base_url,
                        headers=headers,
                        json=body,
                        timeout=self.timeout_sec,
                    )
                if response.status_code >= 400:
                    detail = response.text
                    message = f"LLM HTTP {response.status_code} via {self.provider}: {detail}"
                    if response.status_code == 429 and (
                        "daily limit exceeded" in detail.lower()
                        or "quota" in detail.lower()
                        or "insufficient" in detail.lower()
                        or '"code":"1308"' in detail
                        or "usage" in detail.lower()
                        or "limit" in detail.lower()
                    ):
                        raise LLMQuotaExceededError(message)
                    last_error = RuntimeError(message)
                    if response.status_code not in retryable_statuses or attempt_index >= len(delays):
                        raise last_error
                else:
                    return self._decode_response_payload(response.text)
            except requests.RequestException as exc:
                last_error = RuntimeError(f"LLM request failed via {self.provider}: {exc}")
                if attempt_index >= len(delays):
                    raise last_error from exc
            time.sleep(delays[attempt_index])
        raise RuntimeError(f"LLM request failed via {self.provider}: {last_error}")

    @staticmethod
    def _decode_response_payload(text: str) -> Dict[str, Any]:
        stripped = text.strip()
        if not stripped:
            raise RuntimeError("LLM returned an empty response body.")
        try:
            return json.loads(stripped)
        except json.JSONDecodeError:
            pass

        content_parts: List[str] = []
        usage: Dict[str, Any] = {}
        last_chunk: Dict[str, Any] = {}
        for line in stripped.splitlines():
            line = line.strip()
            if not line.startswith("data:"):
                continue
            data = line[len("data:") :].strip()
            if not data or data == "[DONE]":
                continue
            chunk = json.loads(data)
            last_chunk = chunk
            if isinstance(chunk.get("usage"), dict):
                usage = chunk["usage"]
            for choice in chunk.get("choices") or []:
                message = choice.get("message") or {}
                delta = choice.get("delta") or {}
                piece = message.get("content") or delta.get("content") or ""
                if piece:
                    content_parts.append(str(piece))
        if content_parts:
            return {
                "id": last_chunk.get("id", ""),
                "model": last_chunk.get("model", ""),
                "object": "chat.completion",
                "choices": [
                    {
                        "index": 0,
                        "message": {"role": "assistant", "content": "".join(content_parts)},
                        "finish_reason": "stop",
                    }
                ],
                "usage": usage,
            }
        if usage:
            return {
                "id": last_chunk.get("id", ""),
                "model": last_chunk.get("model", ""),
                "object": "chat.completion",
                "choices": [{"index": 0, "message": {"role": "assistant", "content": ""}}],
                "usage": usage,
            }
        raise RuntimeError(f"LLM returned unsupported response body: {stripped[:500]}")

    @staticmethod
    def _parse_json_content(payload: Dict[str, Any]) -> Optional[Dict[str, Any]]:
        choices = payload.get("choices") or []
        if choices:
            message = choices[0].get("message", {})
            content = message.get("content") or message.get("reasoning_content") or ""
            return extract_json_object(str(content))

        content_blocks = payload.get("content") or []
        if isinstance(content_blocks, list):
            content = "\n".join(
                str(block.get("text", ""))
                for block in content_blocks
                if isinstance(block, dict) and block.get("text")
            )
            return extract_json_object(content)

        if isinstance(content_blocks, str):
            return extract_json_object(content_blocks)
        raise RuntimeError(f"LLM returned no supported content block: {payload}")

    def chat_json_with_usage(
        self,
        system_prompt: str,
        user_payload: Dict[str, Any],
        *,
        attempts: Optional[List[tuple[bool, int]]] = None,
    ) -> Dict[str, Any]:
        if attempts is None:
            attempts = [
                (self.thinking_enabled if self.provider != "anthropic" else False, 4000),
                (False, 2500),
            ]
        last_payload: Optional[Dict[str, Any]] = None
        attempt_errors: List[str] = []
        for thinking_enabled, max_tokens in attempts:
            try:
                body = self._build_body(
                    system_prompt,
                    user_payload,
                    thinking_enabled=thinking_enabled,
                    max_tokens=max_tokens,
                )
                payload = self._post_json(body)
                last_payload = payload
                parsed = self._parse_json_content(payload)
                if parsed is not None:
                    return {
                        "parsed": parsed,
                        "usage": payload.get("usage", {}),
                        "thinking_enabled": thinking_enabled,
                        "max_tokens": max_tokens,
                    }
                attempt_errors.append(
                    f"thinking={thinking_enabled}, max_tokens={max_tokens}: empty_or_invalid_json"
                )
            except LLMQuotaExceededError:
                raise
            except RuntimeError as exc:
                attempt_errors.append(
                    f"thinking={thinking_enabled}, max_tokens={max_tokens}: {exc}"
                )
        error_blob = " | ".join(attempt_errors)
        raise RuntimeError(
            f"LLM could not produce valid JSON after retries: {error_blob}; last_payload={last_payload}"
        )

    def chat_json(self, system_prompt: str, user_payload: Dict[str, Any]) -> Dict[str, Any]:
        return self.chat_json_with_usage(system_prompt, user_payload)["parsed"]


def merge_usage(*usage_blocks: Dict[str, Any]) -> Dict[str, int]:
    totals = {
        "prompt_tokens": 0,
        "completion_tokens": 0,
        "total_tokens": 0,
    }
    aliases = {
        "prompt_tokens": ("prompt_tokens", "input_tokens"),
        "completion_tokens": ("completion_tokens", "output_tokens"),
        "total_tokens": ("total_tokens",),
    }
    for usage in usage_blocks:
        if not isinstance(usage, dict):
            continue
        for target, keys in aliases.items():
            for key in keys:
                value = usage.get(key)
                if isinstance(value, int):
                    totals[target] += value
                    break
    if totals["total_tokens"] == 0:
        totals["total_tokens"] = totals["prompt_tokens"] + totals["completion_tokens"]
    return totals


def build_casefile(payload: Dict[str, Any]) -> Dict[str, Any]:
    knowledge_base_bundle = build_knowledge_base_bundle(payload)
    return {
        "trait_id": knowledge_base_bundle.get("trait_id"),
        "knowledge_base_role": {
            "generation_input": "Use this evidence-bounded knowledge base bundle as the only retrieval input when drafting template explanations.",
            "validation_input": "Use the same bundle again to reverse-check whether the final explanation stays inside the recorded evidence boundary.",
        },
        "knowledge_base_bundle": knowledge_base_bundle,
    }


GENERATION_PROMPT = textwrap.dedent(
    (
        "You are a genetics evidence writer working under strict anti-hallucination constraints.\n"
        "You must only use facts that appear in the input JSON.\n"
        "You must not infer disease causality unless the input explicitly supports it.\n"
        "You must distinguish:\n"
        "- direct trait annotation\n"
        "- population-level susceptibility signal\n"
        "- gene-level support only\n"
        "- insufficient evidence\n\n"
        "Output valid JSON with these top-level fields:\n"
        "{\n"
        '  "trait_summary": {\n'
        '    "trait_name_cn": "...",\n'
        '    "current_label": "...",\n'
        '    "one_sentence_conclusion": "...",\n'
        '    "why_not_clinical_diagnosis": "..."\n'
        "  },\n"
        '  "explanation_sections": {\n'
        '    "definition": "...",\n'
        '    "why_this_sample_is_labeled_this_way": "...",\n'
        '    "what_variants_support_it": [\n'
        "      {\n"
        '        "gene": "...",\n'
        '        "rsid": "...",\n'
        '        "variant": "chr:pos ref>alt",\n'
        '        "evidence_type": "...",\n'
        '        "source_dbs": ["..."],\n'
        '        "explanation": "...",\n'
        '        "supports_high_risk_directly": true\n'
        "      }\n"
        "    ],\n"
        '    "what_does_not_count_as_direct_proof": ["..."],\n'
        '    "reporting_boundary": "..."\n'
        "  },\n"
        '  "citation_map": [\n'
        "    {\n"
        '      "claim_id": "C1",\n'
        '      "claim": "...",\n'
        '      "supported_by": [\n'
        "        {\n"
        '          "source_type": "...",\n'
        '          "source_locator": "...",\n'
        '          "variant_id": "..."\n'
        "        }\n"
        "      ]\n"
        "    }\n"
        "  ],\n"
        '  "safety_flags": {\n'
        '    "contains_unsourced_claim": false,\n'
        '    "contains_causality_overstatement": false,\n'
        '    "needs_manual_review": false,\n'
        '    "manual_review_reasons": []\n'
        "  }\n"
        "}\n\n"
        "Requirements:\n"
        "- Every claim must be traceable to at least one input item.\n"
        "- If evidence is only GWAS or gene-level, say susceptibility/support, not deterministic causation.\n"
        "- If no direct proof exists, say so explicitly.\n"
        "- Keep wording precise and conservative.\n"
    )
).strip()


VALIDATION_PROMPT = textwrap.dedent(
    (
        "You are a strict genetics evidence auditor.\n"
        "Input contains:\n"
        "1) the original case JSON\n"
        "2) a draft explanation JSON\n\n"
        "Validate whether every draft claim is supported by the case JSON.\n"
        "You must reject or downgrade any statement that goes beyond the evidence.\n\n"
        "Output valid JSON with this structure:\n"
        "{\n"
        '  "verdict": "pass|downgrade|reject|manual_review",\n'
        '  "summary": "...",\n'
        '  "issues": [\n'
        "    {\n"
        '      "severity": "high|medium|low",\n'
        '      "issue_type": "unsourced_claim|causality_overstatement|direction_error|template_mismatch|other",\n'
        '      "message": "...",\n'
        '      "affected_claim": "...",\n'
        '      "recommended_fix": "..."\n'
        "    }\n"
        "  ],\n"
        '  "validated_claims": [\n'
        "    {\n"
        '      "claim": "...",\n'
        '      "status": "supported|partially_supported|unsupported",\n'
        '      "support_locator": ["..."]\n'
        "    }\n"
        "  ],\n"
        '  "corrected_conclusion": "...",\n'
        '  "corrected_reporting_boundary": "...",\n'
        '  "final_safe_explanation": {\n'
        '    "trait_label_text": "...",\n'
        '    "why_high_or_not": "...",\n'
        '    "evidence_chain_summary": ["..."],\n'
        '    "limitations": ["..."]\n'
        "  }\n"
        "}\n\n"
        "Requirements:\n"
        "- Do not add new facts.\n"
        "- If the draft overstates causality, downgrade it.\n"
        "- Prefer conservative wording.\n"
    )
).strip()


def run_controlled_llm(
    payload: Dict[str, Any],
    *,
    api_key: str,
    model: str,
    timeout_sec: int,
    thinking_enabled: bool,
    provider: str = "auto",
    base_url: Optional[str] = None,
    api_key_env_name: Optional[str] = None,
) -> Dict[str, Any]:
    client = ControlledLLMClient(
        api_key=api_key,
        model=model,
        timeout_sec=timeout_sec,
        thinking_enabled=thinking_enabled,
        provider=provider,
        base_url=base_url,
        api_key_env_name=api_key_env_name,
    )
    casefile = build_casefile(payload)
    draft_result = client.chat_json_with_usage(GENERATION_PROMPT, casefile)
    draft = draft_result["parsed"]
    validation_input = {
        "casefile": casefile,
        "draft_explanation": draft,
    }
    review_result = client.chat_json_with_usage(VALIDATION_PROMPT, validation_input)
    review = review_result["parsed"]
    generation_usage = draft_result.get("usage", {})
    validation_usage = review_result.get("usage", {})
    return {
        "provider": client.provider,
        "base_url": client.base_url,
        "model": model,
        "thinking_enabled": thinking_enabled,
        "llm_usage": {
            "generation": generation_usage,
            "validation": validation_usage,
            **merge_usage(generation_usage, validation_usage),
        },
        "casefile": casefile,
        "draft_explanation": draft,
        "validation_review": review,
    }


def attach_llm_results(
    payload_path: Path,
    payload: Dict[str, Any],
    llm_result: Dict[str, Any],
) -> Path:
    payload["llm_controlled_review"] = llm_result
    llm_path = payload_path.with_name(payload_path.stem + "_llm_review.json")
    write_json(llm_path, payload["llm_controlled_review"])
    return llm_path


def load_json_file(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding=TEXT_READ_ENCODING))
