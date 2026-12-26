#!/usr/bin/env python3
"""Versioned family-history/genetic-evidence index, without inferred diagnoses."""
from __future__ import annotations

import argparse
from datetime import date
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
KINDS = {"hereditary_disease", "inherited_trait"}
INHERITANCE = {"autosomal_dominant", "autosomal_recessive", "autosomal_codominant", "genotype_association"}
PATHOGENIC = {"pathogenic", "likely_pathogenic", "pathogenic_or_likely_pathogenic", "pathogenic_low_penetrance"}


def read_jsonl(path: Path) -> list[dict]:
    if not path.is_file():
        raise ValueError(f"missing knowledge file: {path.name}")
    rows = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if line.strip():
            try:
                value = json.loads(line)
            except json.JSONDecodeError as error:
                raise ValueError(f"{path.name}:{number}: invalid JSON") from error
            if not isinstance(value, dict):
                raise ValueError(f"{path.name}:{number}: object expected")
            rows.append(value)
    return rows


def _source(row: dict, label: str) -> None:
    if not str(row.get("source_url", "")).startswith("https://"):
        raise ValueError(f"{label}: HTTPS source is required")
    try:
        date.fromisoformat(str(row["reviewed_on"]))
    except (KeyError, ValueError) as error:
        raise ValueError(f"{label}: reviewed_on must be ISO date") from error


def load(root: Path = ROOT) -> dict:
    manifest_path = root / "manifest.json"
    if not manifest_path.is_file():
        raise ValueError("missing manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema_version") != "1.2":
        raise ValueError("unsupported schema_version")
    conditions = read_jsonl(root / manifest["condition_file"])
    links = read_jsonl(root / manifest["gene_link_file"])
    assertions = read_jsonl(root / manifest["variant_assertion_file"])
    genotype_rules = read_jsonl(root / manifest["genotype_rule_file"])
    pending_evidence = read_jsonl(root / manifest["pending_evidence_file"])
    condition_ids: set[str] = set()
    condition_by_id: dict[str, dict] = {}
    for row in conditions:
        identifier = row.get("id")
        if not isinstance(identifier, str) or not re.fullmatch(r"[A-Z][A-Z0-9_]*", identifier):
            raise ValueError("condition id must be stable uppercase identifier")
        if identifier in condition_ids or row.get("kind") not in KINDS or not row.get("name_cn"):
            raise ValueError(f"invalid or duplicate condition: {identifier}")
        _source(row, identifier)
        condition_ids.add(identifier)
        condition_by_id[identifier] = row
    pairs: set[tuple[str, str]] = set()
    link_by_pair: dict[tuple[str, str], dict] = {}
    for row in links:
        pair = (row.get("condition_id"), row.get("gene"))
        if pair[0] not in condition_ids or not isinstance(pair[1], str) or not re.fullmatch(r"[A-Z0-9]+", pair[1]):
            raise ValueError(f"unknown condition or invalid gene: {pair}")
        if pair in pairs or row.get("inheritance") not in INHERITANCE or not row.get("mechanism"):
            raise ValueError(f"invalid or duplicate gene link: {pair}")
        if condition_by_id[pair[0]]["kind"] == "inherited_trait" and row["inheritance"] != "genotype_association":
            raise ValueError(f"trait must use genotype_association: {pair}")
        _source(row, f"{pair[0]}/{pair[1]}")
        pairs.add(pair)
        link_by_pair[pair] = row
    assertion_keys: set[tuple[str, str, str, str]] = set()
    for row in assertions:
        pair = (row.get("condition_id"), row.get("gene"))
        key = (*pair, row.get("genome_build"), row.get("normalized_variant_id"))
        if pair not in pairs or key in assertion_keys:
            raise ValueError(f"unknown gene link or duplicate assertion: {key}")
        variant_id = row.get("normalized_variant_id", "")
        if row.get("genome_build") not in {"GRCh37", "GRCh38"} or not isinstance(variant_id, str) or not re.fullmatch(
            r"NC_\d{6}\.\d+:g\.\d+[ACGT]>[ACGT]", variant_id
        ):
            raise ValueError(f"exact genomic SNV coordinate and build required: {key}")
        if row.get("mechanism") != link_by_pair[pair]["mechanism"]:
            raise ValueError(f"mechanism mismatch: {key}")
        if condition_by_id[pair[0]]["kind"] == "hereditary_disease":
            stars = row.get("review_status_stars")
            if row.get("classification") not in PATHOGENIC or type(stars) is not int or not 2 <= stars <= 4:
                raise ValueError(f"disease assertion needs reviewed P/LP classification: {key}")
            if row["classification"] == "pathogenic_low_penetrance" and not row.get("effect"):
                raise ValueError(f"low-penetrance assertion needs effect: {key}")
            if not re.fullmatch(r"https://www\.ncbi\.nlm\.nih\.gov/clinvar/RCV\d+(?:\.\d+)?/", row["source_url"]):
                raise ValueError(f"disease assertion needs condition-specific ClinVar RCV: {key}")
        elif row.get("classification") != "trait_association" or not row.get("effect") or not row.get("allele_orientation") or row.get("required_allele_count") not in (1, 2):
            raise ValueError(f"trait assertion needs effect and strand: {key}")
        _source(row, f"assertion {key}")
        assertion_keys.add(key)
    genotype_ids: set[str] = set()
    for row in genotype_rules:
        identifier = row.get("id")
        pair = (row.get("condition_id"), row.get("gene"))
        build = row.get("genome_build")
        requirements = row.get("requirements")
        phase = row.get("phase")
        if not isinstance(identifier, str) or not re.fullmatch(r"[A-Z][A-Z0-9_]*", identifier) or identifier in genotype_ids:
            raise ValueError(f"invalid or duplicate genotype rule: {identifier}")
        if pair not in pairs or link_by_pair[pair]["inheritance"] != "autosomal_codominant" or build not in {"GRCh37", "GRCh38"}:
            raise ValueError(f"genotype rule needs codominant gene and build: {identifier}")
        if not row.get("genotype") or not row.get("effect") or not isinstance(requirements, list):
            raise ValueError(f"genotype rule needs label, effect and requirements: {identifier}")
        if phase == "not_required":
            valid_shape = len(requirements) == 1 and requirements[0].get("allele_count") == 2
        elif phase == "trans_verified":
            valid_shape = (len(requirements) == 2 and all(item.get("allele_count") == 1 for item in requirements)
                           and requirements[0].get("normalized_variant_id") != requirements[1].get("normalized_variant_id"))
        else:
            valid_shape = False
        if not valid_shape or any((pair[0], pair[1], build, item.get("normalized_variant_id")) not in assertion_keys for item in requirements):
            raise ValueError(f"genotype rule has invalid allele requirements: {identifier}")
        _source(row, f"genotype rule {identifier}")
        genotype_ids.add(identifier)
    pending_pairs: set[tuple[str, str]] = set()
    asserted_pairs = {(row["condition_id"], row["gene"]) for row in assertions}
    for row in pending_evidence:
        pair = (row.get("condition_id"), row.get("gene"))
        status = row.get("status")
        if pair not in pairs or pair in pending_pairs or pair in asserted_pairs:
            raise ValueError(f"pending evidence has invalid or already-callable gene link: {pair}")
        if row.get("auto_match") is not False or status not in {"structural_variant_input_required", "below_review_threshold"}:
            raise ValueError(f"pending evidence must remain non-callable: {pair}")
        if not row.get("reason_cn") or not row.get("required_input_cn"):
            raise ValueError(f"pending evidence needs reason and required input: {pair}")
        candidate = row.get("candidate")
        if status == "below_review_threshold":
            if (not isinstance(candidate, dict) or
                    candidate.get("classification") not in PATHOGENIC or
                    type(candidate.get("review_status_stars")) is not int or
                    candidate["review_status_stars"] not in (0, 1) or
                    not isinstance(candidate.get("variant_id"), str) or
                    not re.fullmatch(r"NC_\d{6}\.\d+:g\.\d+[ACGT]>[ACGT]", candidate["variant_id"]) or
                    not re.fullmatch(r"https://www\.ncbi\.nlm\.nih\.gov/clinvar/RCV\d+(?:\.\d+)?/", row.get("source_url", ""))):
                raise ValueError(f"pending candidate needs condition-specific subthreshold RCV: {pair}")
        elif candidate is not None:
            raise ValueError(f"structural gap must not imply a callable SNV: {pair}")
        _source(row, f"pending evidence {pair}")
        pending_pairs.add(pair)
    if pending_pairs != pairs - asserted_pairs:
        raise ValueError(f"untriaged gene links: {sorted((pairs - asserted_pairs) - pending_pairs)}")
    return {"manifest": manifest, "conditions": conditions, "links": links,
            "assertions": assertions, "genotype_rules": genotype_rules,
            "pending_evidence": pending_evidence}


def _eligible_sample(sample: dict) -> bool:
    return (isinstance(sample, dict) and sample.get("quality_pass") is True
            and sample.get("germline") is True and type(sample.get("allele_count")) is int)


def _distinct_eligible_calls(variants: list[dict]) -> list[dict]:
    calls: dict[tuple, tuple] = {}
    selected = []
    for sample in variants:
        if not _eligible_sample(sample):
            continue
        key = (sample.get("gene"), sample.get("genome_build"), sample.get("normalized_variant_id"))
        state = (sample["allele_count"], sample.get("phase_set"), sample.get("alt_haplotype"))
        if key in calls:
            if calls[key] != state:
                raise ValueError(f"conflicting variant calls: {key}")
            continue
        calls[key] = state
        selected.append(sample)
    return selected


def _genotype_match(rule: dict, variants: list[dict]) -> bool:
    selected = []
    for requirement in rule["requirements"]:
        candidates = [sample for sample in variants if _eligible_sample(sample)
                      and sample.get("gene") == rule["gene"]
                      and sample.get("genome_build") == rule["genome_build"]
                      and sample.get("normalized_variant_id") == requirement["normalized_variant_id"]
                      and sample["allele_count"] == requirement["allele_count"]]
        if not candidates:
            return False
        selected.append(candidates)
    if rule["phase"] == "not_required":
        return True
    return any(left.get("phase_set") is not None and left.get("phase_set") != ""
               and left.get("phase_set") == right.get("phase_set")
               and type(left.get("alt_haplotype")) is int and left["alt_haplotype"] in (1, 2)
               and type(right.get("alt_haplotype")) is int and right["alt_haplotype"] in (1, 2)
               and left["alt_haplotype"] != right["alt_haplotype"]
               for left in selected[0] for right in selected[1])


def evaluate(kb: dict, *, relatives: list[dict], variants: list[dict]) -> list[dict]:
    """Keep reported relatives and curated personal genomic signals separate."""
    if not isinstance(relatives, list) or not isinstance(variants, list):
        raise ValueError("relatives and variants must be arrays")
    eligible_variants = _distinct_eligible_calls(variants)
    outputs = []
    for condition in kb["conditions"]:
        identifier = condition["id"]
        reported = [row for row in relatives if row.get("condition_id") == identifier and row.get("relationship")]
        rules = [row for row in kb["assertions"] if row["condition_id"] == identifier]
        genotype_rules = [row for row in kb.get("genotype_rules", []) if row["condition_id"] == identifier]
        matched = []
        for sample in eligible_variants:
            for rule in rules:
                if (sample.get("gene"), sample.get("genome_build"), sample.get("normalized_variant_id")) != (
                    rule["gene"], rule["genome_build"], rule["normalized_variant_id"]
                ):
                    continue
                link = next(row for row in kb["links"] if row["condition_id"] == identifier and row["gene"] == rule["gene"])
                copies = sample.get("allele_count")
                if link["inheritance"] == "autosomal_codominant":
                    continue  # Only an explicit genotype rule can trigger this condition.
                if link["inheritance"] == "autosomal_recessive" and copies != 2:
                    continue
                if link["inheritance"] == "genotype_association" and copies != rule["required_allele_count"]:
                    continue
                if copies not in (1, 2):
                    continue
                matched.append({
                    "gene": rule["gene"], "variant_id": rule["normalized_variant_id"],
                    "source_url": rule["source_url"], "effect": rule.get("effect"),
                })
        genotype_matches = [{"id": rule["id"], "gene": rule["gene"], "genotype": rule["genotype"],
                             "variant_ids": [item["normalized_variant_id"] for item in rule["requirements"]],
                             "source_url": rule["source_url"], "effect": rule["effect"]}
                            for rule in genotype_rules if _genotype_match(rule, eligible_variants)]
        if not variants:
            genetic_status = "genomic_data_not_provided"
        elif not rules and not genotype_rules:
            genetic_status = "curated_variant_rules_not_available"
        elif genotype_matches:
            genetic_status = "curated_genotype_signal"
        elif matched:
            genetic_status = "curated_variant_signal"
        else:
            genetic_status = "no_curated_match_not_a_negative_test"
        outputs.append({
            "condition_id": identifier,
            "name_cn": condition["name_cn"],
            "kind": condition["kind"],
            "family_history": {
                "status": "reported" if reported else "not_provided",
                "reported_relatives": [row["relationship"] for row in reported],
            },
            "genetic_signal": {"status": genetic_status, "matched_variants": matched,
                               "matched_genotypes": genotype_matches},
            "claim_of_relative_disease_from_personal_genome": False,
        })
    return outputs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["validate", "evaluate"])
    parser.add_argument("--input", type=Path)
    args = parser.parse_args()
    kb = load()
    if args.action == "validate":
        print(f"VALIDATE=PASS conditions={len(kb['conditions'])} gene_links={len(kb['links'])} variant_assertions={len(kb['assertions'])} genotype_rules={len(kb['genotype_rules'])}")
        return
    if not args.input:
        parser.error("evaluate requires --input")
    payload = json.loads(args.input.read_text(encoding="utf-8"))
    result = evaluate(kb, relatives=payload.get("relatives", []), variants=payload.get("variants", []))
    print(json.dumps({"release": kb["manifest"]["release"], "results": result}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
