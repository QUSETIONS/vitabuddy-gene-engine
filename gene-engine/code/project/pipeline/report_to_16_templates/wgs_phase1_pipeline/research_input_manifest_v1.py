"""Load a de-identified research call JSON and pinned assets in its owning environment."""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Mapping
from pathlib import Path
from typing import Any


class ResearchManifestError(ValueError):
    """The manifest does not bind complete, unchanged research inputs."""


def load_research_input_manifest(path: Path) -> tuple[dict[str, Any], dict[str, bytes], list[Path]]:
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(manifest, Mapping) or manifest.get("schema_version") != "research-input-manifest-v1":
        raise ResearchManifestError("manifest_schema_version_mismatch")
    kind = manifest.get("data_kind")
    if kind not in {"synthetic", "deidentified_research"} or manifest.get("deidentified") is not True:
        raise ResearchManifestError("manifest_requires_deidentified_research_or_synthetic_input")
    paths = [path]

    def read_bound_file(binding: Any) -> bytes:
        if not isinstance(binding, Mapping) or not isinstance(binding.get("path"), str) or not binding["path"].strip():
            raise ResearchManifestError("invalid_manifest_file_binding")
        digest = binding.get("sha256")
        if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise ResearchManifestError("missing_manifest_file_digest")
        file_path = Path(binding["path"])
        if not file_path.is_absolute():
            file_path = path.parent / file_path
        raw = file_path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ResearchManifestError("manifest_file_hash_mismatch")
        paths.append(file_path)
        return raw

    sample = json.loads(read_bound_file(manifest.get("sample")))
    if not isinstance(sample, dict) or sample.get("input_kind") != kind:
        raise ResearchManifestError("sample_input_kind_mismatch")
    bindings = manifest.get("assets", [])
    if not isinstance(bindings, list):
        raise ResearchManifestError("manifest_assets_not_list")
    assets = {}
    for binding in bindings:
        asset_id = binding.get("asset_id") if isinstance(binding, Mapping) else None
        if not isinstance(asset_id, str) or not asset_id.strip() or asset_id in assets:
            raise ResearchManifestError("missing_or_duplicate_manifest_asset_id")
        assets[asset_id] = read_bound_file(binding)
    sources = manifest.get("sources", [])
    if not isinstance(sources, list):
        raise ResearchManifestError("manifest_sources_not_list")
    seen = set()
    verified = set()
    for source in sources:
        key = source.get("input_key") if isinstance(source, Mapping) else None
        if not isinstance(key, str) or key in seen or not isinstance(sample.get(key), Mapping):
            raise ResearchManifestError("invalid_or_duplicate_source_input_key")
        seen.add(key)
        for role in ("callset", "reference"):
            binding = source.get(role)
            if not isinstance(binding, Mapping) or not isinstance(binding.get("path"), str) or not binding["path"].strip():
                raise ResearchManifestError("missing_source_file_binding")
            digest = binding.get("sha256")
            if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest) or digest != sample[key].get(role + "_sha256"):
                raise ResearchManifestError("source_provenance_digest_mismatch")
            source_path = Path(binding["path"])
            if not source_path.is_absolute():
                source_path = path.parent / source_path
            token = (source_path.resolve(), digest)
            if token not in verified:
                hasher = hashlib.sha256()
                with source_path.open("rb") as stream:
                    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                        hasher.update(chunk)
                if hasher.hexdigest() != digest:
                    raise ResearchManifestError("source_file_hash_mismatch")
                verified.add(token)
            paths.append(source_path)
    if kind == "deidentified_research":
        sections = {key for key, value in sample.items() if isinstance(value, Mapping) and "calls" in value}
        if not sections or seen != sections:
            raise ResearchManifestError("research_sections_require_source_file_bindings")
    return sample, assets, paths
