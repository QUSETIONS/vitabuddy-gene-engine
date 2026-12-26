from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Optional

TEXT_READ_ENCODING = "utf-8-sig"

FIELD_ALIASES = {
    "gene": ["GeneSymbol", "gene", "gene_symbol", "symbol"],
    "rsid": ["ID", "rsid", "dbsnp", "snp_id"],
    "clinvar_significance": ["ClinVar_Significance", "clinvar_significance"],
    "clinvar_review_status": ["ClinVar_ReviewStatus", "clinvar_review_status"],
    "clinvar_disease": ["ClinVar_Disease", "clinvar_disease"],
    "clinvar_disease_ids": ["ClinVar_DiseaseIDs", "ClinVar_Disease_IDs", "CLNDISDB", "clinvar_disease_ids"],
    "gwas_traits": ["GWAS_Traits", "gwas_traits"],
    "ctd_disease_names": ["CTD_DiseaseNames", "ctd_disease_names"],
    "omim_phenotypes": ["OMIM_Phenotypes", "omim_phenotypes"],
    "pharmgkb": ["PharmGKB", "pharmgkb", "PharmGKB_Drugs", "PharmGKB_Phenotypes"],
    "pharmgkb_drugs": ["PharmGKB_Drugs", "pharmgkb_drugs"],
    "pharmgkb_phenotypes": ["PharmGKB_Phenotypes", "pharmgkb_phenotypes"],
    "chrom": ["Chr", "CHROM", "chrom", "chr"],
    "pos": ["Start", "POS", "pos", "position"],
    "ref": ["Ref", "REF", "ref"],
    "alt": ["Alt", "ALT", "alt"],
    "genotype": ["Genotype", "genotype", "GT"],
    "zygosity": ["Zygosity", "zygosity"],
    "alt_dosage": ["AltDosage", "alt_dosage"],
    "filter": ["Filter", "FILTER", "filter"],
    "allele_frequency": ["AF", "allele_frequency"],
    "east_asian_allele_frequency": ["AF_eas", "AF_EAS", "east_asian_allele_frequency"],
    "vep_consequence": ["VEP_Consequence", "Consequence", "vep_consequence"],
    "vep_impact": ["VEP_Impact", "IMPACT", "vep_impact"],
}


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding=TEXT_READ_ENCODING))


def write_json(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def write_jsonl(path: Path, records: Iterable[Dict[str, Any]]) -> int:
    count = 0
    with path.open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")
            count += 1
    return count


def read_jsonl(path: Path) -> Iterator[Dict[str, Any]]:
    with path.open("r", encoding=TEXT_READ_ENCODING) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            yield json.loads(line)


def first_present(mapping: Dict[str, Any], aliases: List[str]) -> Any:
    for alias in aliases:
        if alias in mapping and mapping[alias] not in (None, "", [], {}):
            return mapping[alias]
    return None


def flatten_to_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, str):
        return value
    if isinstance(value, list):
        return " | ".join(flatten_to_text(item) for item in value if item not in (None, ""))
    if isinstance(value, dict):
        return " | ".join(f"{key}:{flatten_to_text(val)}" for key, val in value.items() if val not in (None, "", [], {}))
    return str(value)


def detect_variants_container(payload: Any) -> List[Dict[str, Any]]:
    candidates: List[List[Dict[str, Any]]] = []

    def walk(node: Any) -> None:
        if isinstance(node, list) and node and all(isinstance(item, dict) for item in node):
            sample_keys = set().union(*(item.keys() for item in node[:5]))
            if sample_keys & {"GeneSymbol", "ID", "ClinVar_Significance", "GWAS_Traits", "CTD_DiseaseNames"}:
                candidates.append(node)
        elif isinstance(node, dict):
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(payload)
    if not candidates:
        raise ValueError("Could not detect a variant list in the input JSON.")
    return max(candidates, key=len)


def iter_top_level_array_items(path: Path) -> Iterator[Dict[str, Any]]:
    decoder = json.JSONDecoder()
    with path.open("r", encoding=TEXT_READ_ENCODING) as handle:
        buffer = ""
        in_array = False
        reached_end = False
        while not reached_end:
            chunk = handle.read(1024 * 1024)
            if chunk:
                buffer += chunk
            elif not buffer:
                break

            while True:
                stripped = buffer.lstrip()
                consumed = len(buffer) - len(stripped)
                if consumed:
                    buffer = stripped
                if not buffer:
                    break

                if not in_array:
                    if buffer[0] != "[":
                        raise ValueError("Expected a top-level JSON array.")
                    in_array = True
                    buffer = buffer[1:]
                    continue

                stripped = buffer.lstrip()
                consumed = len(buffer) - len(stripped)
                if consumed:
                    buffer = stripped
                if not buffer:
                    break

                if buffer[0] == "]":
                    reached_end = True
                    buffer = buffer[1:]
                    break
                if buffer[0] == ",":
                    buffer = buffer[1:]
                    continue

                try:
                    item, offset = decoder.raw_decode(buffer)
                except json.JSONDecodeError:
                    if chunk:
                        break
                    raise

                if not isinstance(item, dict):
                    raise ValueError("Expected each top-level array item to be a JSON object.")
                yield item
                buffer = buffer[offset:]


def iter_variants_from_object_array_key(path: Path, array_key: str = "variants") -> Iterator[Dict[str, Any]]:
    decoder = json.JSONDecoder()
    key_marker = f'"{array_key}"'
    with path.open("r", encoding=TEXT_READ_ENCODING) as handle:
        buffer = ""
        found_key = False
        in_array = False
        reached_end = False

        while not reached_end:
            chunk = handle.read(1024 * 1024)
            if chunk:
                buffer += chunk
            elif not buffer:
                break

            if not found_key:
                marker_index = buffer.find(key_marker)
                if marker_index == -1:
                    if chunk:
                        buffer = buffer[-(len(key_marker) + 32) :]
                        continue
                    raise ValueError(f'Could not find "{array_key}" in the JSON object.')
                buffer = buffer[marker_index + len(key_marker) :]
                found_key = True

            while True:
                stripped = buffer.lstrip()
                consumed = len(buffer) - len(stripped)
                if consumed:
                    buffer = stripped
                if not buffer:
                    break

                if not in_array:
                    if buffer[0] == ":":
                        buffer = buffer[1:]
                        continue
                    if buffer[0] != "[":
                        if chunk:
                            break
                        raise ValueError(f'Expected an array after "{array_key}".')
                    in_array = True
                    buffer = buffer[1:]
                    continue

                stripped = buffer.lstrip()
                consumed = len(buffer) - len(stripped)
                if consumed:
                    buffer = stripped
                if not buffer:
                    break

                if buffer[0] == "]":
                    reached_end = True
                    buffer = buffer[1:]
                    break
                if buffer[0] == ",":
                    buffer = buffer[1:]
                    continue

                try:
                    item, offset = decoder.raw_decode(buffer)
                except json.JSONDecodeError:
                    if chunk:
                        break
                    raise

                if not isinstance(item, dict):
                    raise ValueError(f'Expected each "{array_key}" item to be a JSON object.')
                yield item
                buffer = buffer[offset:]


def stream_variants(path: Path) -> Iterator[Dict[str, Any]]:
    with path.open("r", encoding=TEXT_READ_ENCODING) as handle:
        prefix = handle.read(8192)
    stripped = prefix.lstrip()
    if not stripped:
        return iter(())
    if stripped[0] == "[":
        return iter_top_level_array_items(path)
    if stripped[0] == "{":
        if '"variants"' in stripped or '"metadata"' in stripped:
            return iter_variants_from_object_array_key(path, "variants")
        payload = load_json(path)
        return iter(detect_variants_container(payload))
    return read_jsonl(path)


def normalize_variant(raw_variant: Dict[str, Any], raw_index: int) -> Dict[str, Any]:
    normalized: Dict[str, Any] = {"raw_source_index": raw_index}
    for target_field, aliases in FIELD_ALIASES.items():
        normalized[target_field] = first_present(raw_variant, aliases)

    pharmgkb_parts = [
        flatten_to_text(normalized.get("pharmgkb")),
        flatten_to_text(normalized.get("pharmgkb_drugs")),
        flatten_to_text(normalized.get("pharmgkb_phenotypes")),
    ]
    normalized["pharmgkb"] = " | ".join(part for part in pharmgkb_parts if part)

    chrom = normalized.get("chrom") or "unknown_chr"
    pos = normalized.get("pos") or "unknown_pos"
    ref = normalized.get("ref") or "N"
    alt = normalized.get("alt") or "N"
    normalized["variant_id"] = f"{chrom}_{pos}_{ref}_{alt}"
    dosage = normalized.get("alt_dosage")
    try:
        dosage = int(dosage) if dosage not in (None, "") else None
    except (TypeError, ValueError):
        dosage = None
    if dosage is None:
        dosage = parse_alt_dosage(normalized.get("genotype"))
    normalized["alt_dosage"] = dosage
    normalized["sample_alt_called"] = dosage is not None and dosage > 0
    normalized["raw_variant"] = raw_variant
    return normalized


def parse_alt_dosage(genotype: Any) -> Optional[int]:
    text = flatten_to_text(genotype).split(":", 1)[0].strip()
    if not text or text in {".", "./.", ".|."}:
        return None
    alleles = text.replace("|", "/").split("/")
    if not alleles or any(not allele.isdigit() for allele in alleles):
        return None
    return sum(int(allele) > 0 for allele in alleles)


def is_called_alt_variant(variant: Dict[str, Any]) -> bool:
    """True only when the sample genotype explicitly carries an ALT allele."""
    if "sample_alt_called" in variant:
        return bool(variant.get("sample_alt_called"))
    dosage = variant.get("alt_dosage")
    try:
        if dosage not in (None, ""):
            return int(dosage) > 0
    except (TypeError, ValueError):
        pass
    parsed = parse_alt_dosage(variant.get("genotype"))
    return parsed is not None and parsed > 0


def has_interpretation_signal(variant: Dict[str, Any]) -> bool:
    evidence_fields = (
        "gene",
        "rsid",
        "clinvar_significance",
        "clinvar_disease",
        "clinvar_disease_ids",
        "gwas_traits",
        "ctd_disease_names",
        "omim_phenotypes",
        "pharmgkb",
    )
    return any(variant.get(field_name) not in (None, "", [], {}) for field_name in evidence_fields)


def collect_nonempty_evidence_sources(variant: Dict[str, Any]) -> List[str]:
    sources = []
    for field_name, source_name in [
        ("clinvar_significance", "clinvar"),
        ("gwas_traits", "gwas"),
        ("ctd_disease_names", "ctd"),
        ("omim_phenotypes", "omim"),
        ("pharmgkb", "pharmgkb"),
    ]:
        if variant.get(field_name) not in (None, "", [], {}):
            sources.append(source_name)
    return sources


def variant_search_text(variant: Dict[str, Any]) -> str:
    parts = [
        flatten_to_text(variant.get("gene")),
        flatten_to_text(variant.get("rsid")),
        flatten_to_text(variant.get("clinvar_significance")),
        flatten_to_text(variant.get("clinvar_disease")),
        flatten_to_text(variant.get("clinvar_disease_ids")),
        flatten_to_text(variant.get("gwas_traits")),
        flatten_to_text(variant.get("ctd_disease_names")),
        flatten_to_text(variant.get("omim_phenotypes")),
        flatten_to_text(variant.get("pharmgkb")),
    ]
    return " ".join(part for part in parts if part).lower()


def safe_json_name(name: str) -> str:
    banned = '<>:"/\\|?*'
    sanitized = "".join("_" if ch in banned else ch for ch in name).strip()
    return sanitized or "unnamed_template"
