"""Generate runnable research plugins from registry metadata and reviewed bindings."""

from __future__ import annotations

import copy
import re
from collections.abc import Mapping
from typing import Any

from disease_algorithm_kernel_v1 import ModelSpecError, build_catalog_from_registry


def build_research_catalog_from_registry(registry: Mapping[str, Any], policy: Mapping[str, Any]) -> dict[str, Any]:
    readiness = build_catalog_from_registry(registry, policy)
    for condition, entry in registry["inventory"].items():
        if not isinstance(condition, str) or not condition.strip() or not isinstance(entry, Mapping):
            raise ModelSpecError("invalid_registry_condition")
    overrides = policy.get("plugins", [])
    if not isinstance(overrides, list):
        raise ModelSpecError("plugins_not_list")
    bindings: dict[str, list[dict[str, Any]]] = {}
    seen: set[str] = set()
    for source in overrides:
        if not isinstance(source, Mapping):
            raise ModelSpecError("invalid_plugin")
        plugin = copy.deepcopy(dict(source))
        plugin_id = plugin.get("condition_id")
        if not isinstance(plugin_id, str) or not plugin_id or plugin_id in seen:
            raise ModelSpecError("missing_or_duplicate_plugin_id")
        seen.add(plugin_id)
        condition = plugin.get("registry_condition_id", plugin_id)
        if condition not in registry["inventory"]:
            raise ModelSpecError("plugin_condition_missing_from_registry")
        plugin["registry_condition_id"] = condition
        if plugin.get("plugin_state") == "research_only":
            relative = registry["inventory"][condition].get("relative_genetic_risk", {})
            if not isinstance(relative, Mapping) or relative.get("status") != "research_candidate_only":
                raise ModelSpecError("metadata_cannot_authorize_research_plugin")
            comparators = relative.get("research_comparators", [])
            if not isinstance(comparators, list):
                raise ModelSpecError("registry_comparators_not_list")
            candidates = [relative.get("candidate", {}), *comparators]
            match = next((c for c in candidates if isinstance(c, Mapping) and
                          plugin.get("model_id") in {c.get("pgs_id"), c.get("candidate_id"), c.get("model_id")}
                          and plugin.get("model_id")), None)
            if match is None:
                raise ModelSpecError("plugin_model_not_registered_candidate")
            digest = plugin.get("score_asset_sha256")
            registered_digest = match.get("scoring_file_sha256", match.get("score_file_sha256"))
            if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest) or digest != registered_digest:
                raise ModelSpecError("plugin_asset_not_pinned_to_registry")
        elif plugin.get("plugin_state") != "not_rated":
            raise ModelSpecError("unsupported_research_plugin_state")
        bindings.setdefault(condition, []).append(plugin)
    plugins = []
    for row in readiness["conditions"]:
        condition = row["condition_id"]
        if condition in bindings:
            plugins.extend(bindings[condition])
        else:
            reason = {
                "research_only": "not_rated_research_adapter_unavailable",
                "not_rated_model_unreviewed": "not_rated_model_unreviewed",
                "not_rated_no_model": "not_rated_no_model",
            }.get(row["plugin_state"], "not_rated_model_evidence_incomplete")
            plugins.append({"condition_id": condition, "registry_condition_id": condition,
                            "plugin_state": "not_rated", "adapter_id": "none", "not_rated_reason": reason})
    return {
        "schema_version": readiness["schema_version"],
        "source_registry_schema": readiness["source_registry_schema"],
        "source_registry_audit_date": registry.get("audit_date"),
        "registry_passthrough": False,
        "catalog_generated_from_registry": True,
        "condition_count": len(readiness["conditions"]),
        "approved_model_count": 0,
        "policy": copy.deepcopy(policy.get("policy", {})),
        "plugins": plugins,
    }
