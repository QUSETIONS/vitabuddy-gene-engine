from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Set

from pipeline_utils import (
    collect_nonempty_evidence_sources,
    ensure_dir,
    is_called_alt_variant,
    load_json,
    read_jsonl,
    safe_json_name,
    variant_search_text,
    write_json,
    write_jsonl,
)

ALIAS_ENABLED_TEMPLATES = {
    "遗传特征",
    "饮食偏好",
    "运动基因",
    "皮肤特性",
    "感染抗性",
    "心理特质",
}

EXPOSURE_KEYWORDS = (
    "alcohol",
    "cocaine",
    "heroin",
    "smoking",
    "tobacco",
    "nicotine",
    "arsenic",
    "asbestos",
    "cadmium",
    "lead poisoning",
    "pollution",
    "occupational",
    "radiation",
    "burn",
    "injuries",
    "traumatic",
)

GENERIC_CTD_TERMS = (
    "neoplasm",
    "neoplasms",
    "carcinoma",
    "tumor",
    "tumour",
    "adenocarcinoma",
    "malignant",
    "cancer",
)

CTD_THEME_KEYWORDS = {
    "ctd_oncology_only": (
        "neoplasm",
        "neoplasms",
        "carcinoma",
        "tumor",
        "tumour",
        "adenocarcinoma",
        "malignant",
        "cancer",
        "melanoma",
        "leukemia",
        "glioblastoma",
        "metastasis",
        "myeloproliferative",
    ),
    "ctd_hepatic_only": (
        "liver",
        "hepato",
        "cholestasis",
        "cirrhosis",
    ),
    "ctd_neuropsychiatric_only": (
        "autism",
        "autistic",
        "narcolepsy",
        "parkinson",
        "schizophrenia",
        "bipolar",
        "neurodegenerative",
        "gliosis",
        "nerve degeneration",
        "developmental disabilities",
        "craniofacial abnormalities",
    ),
    "ctd_immune_inflammatory_only": (
        "arthritis",
        "colitis",
        "inflammatory bowel",
        "asthma",
        "enterocolitis",
        "calcinosis",
        "rheumatoid",
    ),
    "ctd_cardiovascular_renal_only": (
        "atrial fibrillation",
        "aortic",
        "marfan",
        "myocardial",
        "coronary",
        "heart valve",
        "proteinuria",
    ),
    "ctd_reproductive_endocrine_only": (
        "ovarian",
        "endometriosis",
        "hypogonadotropic hypogonadism",
        "mammary",
        "breast neoplasms, male",
    ),
    "ctd_substance_exposure_only": (
        "substance-related",
        "amphetamine-related",
        "chemical and drug induced",
        "drug induced",
        "weight gain",
    ),
}

LOW_EVIDENCE_CLINVAR = {
    "",
    "unknown",
    "benign",
    "likely_benign",
    "benign/likely_benign",
    "uncertain_significance",
    "not_provided",
    "no_classification_for_the_single_variant",
    "association_not_found",
    "association",
    "uncertain_risk_allele",
    "other",
}

LOW_EVIDENCE_CLINVAR_BUCKETS = {
    "benign": "clinvar_benign_only",
    "likely_benign": "clinvar_likely_benign_only",
    "benign/likely_benign": "clinvar_benign_likely_benign_only",
    "unknown": "clinvar_unknown_only",
    "uncertain_significance": "clinvar_uncertain_significance_only",
    "association": "clinvar_association_only",
    "association_not_found": "clinvar_association_not_found_only",
    "uncertain_risk_allele": "clinvar_uncertain_risk_allele_only",
    "not_provided": "clinvar_not_provided_only",
    "no_classification_for_the_single_variant": "clinvar_no_classification_only",
    "other": "clinvar_other_only",
}

LOW_EVIDENCE_FALLBACK_TEMPLATE = {
    "drug_response_without_pharmgkb_payload": "药物指南",
    "ctd_substance_exposure_only": "暴露风险",
    "ctd_cardiovascular_renal_only": "健康风险",
    "ctd_hepatic_only": "健康风险",
    "ctd_immune_inflammatory_only": "健康风险",
    "ctd_neuropsychiatric_only": "健康风险",
    "ctd_oncology_only": "健康风险",
    "ctd_other_specific_only": "健康风险",
    "ctd_reproductive_endocrine_only": "健康风险",
    "ctd_generic_oncology_only": "健康风险",
    "clinvar_association_only": "研究项目",
    "clinvar_association_not_found_only": "研究项目",
    "protective_signal_without_template_rule": "研究项目",
}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Route normalized variants into template evidence buckets.")
    parser.add_argument("--input", required=True, help="Path to normalized variants.jsonl")
    parser.add_argument("--template-catalog", required=True, help="Path to template_catalog.json")
    parser.add_argument("--keyword-map", required=True, help="Path to keyword mapping JSON")
    parser.add_argument("--output-dir", required=True, help="Directory for routed outputs")
    return parser


def direct_rule_matches(variant: Dict[str, Any], search_text: str) -> Set[str]:
    matched: Set[str] = set()

    if variant.get("pharmgkb") not in (None, "", [], {}):
        matched.add("药物指南")
    clinvar_text = str(variant.get("clinvar_significance") or "").lower()
    if clinvar_text == "drug_response":
        matched.add("药物指南")
    if variant.get("omim_phenotypes") not in (None, "", [], {}):
        matched.add("遗传性疾病")
    if variant.get("gwas_traits") not in (None, "", [], {}):
        matched.add("全基因组WGS")

    if any(flag in clinvar_text for flag in ("pathogenic", "likely_pathogenic", "risk_factor")):
        matched.add("健康风险")
    if any(flag in clinvar_text for flag in ("pathogenic", "likely_pathogenic")):
        matched.add("遗传倾向")
    if any(keyword in search_text for keyword in EXPOSURE_KEYWORDS):
        matched.add("暴露风险")

    exploratory_flags = {"", "unknown", "other", "benign", "likely_benign", "uncertain_significance"}
    has_gwas = variant.get("gwas_traits") not in (None, "", [], {})
    has_omim = variant.get("omim_phenotypes") not in (None, "", [], {})
    has_pharmgkb = variant.get("pharmgkb") not in (None, "", [], {})
    if has_gwas and clinvar_text in exploratory_flags and not has_omim and not has_pharmgkb:
        matched.add("研究项目")

    return matched


def classify_ctd_theme(search_text: str) -> str:
    for theme_name, keywords in CTD_THEME_KEYWORDS.items():
        if any(keyword in search_text for keyword in keywords):
            return theme_name
    return "ctd_other_specific_only"


def classify_low_evidence_clinvar(clinvar_text: str) -> str:
    tokens = [token.strip() for token in clinvar_text.split("|") if token.strip()]
    if len(tokens) > 1:
        normalized = "_".join(sorted(token.replace("/", "_") for token in tokens))
        return f"clinvar_mixed_{normalized}_only"
    return LOW_EVIDENCE_CLINVAR_BUCKETS.get(clinvar_text, "clinvar_misc_low_evidence_only")


def clinvar_tokens(clinvar_text: str) -> Set[str]:
    return {token.strip() for token in clinvar_text.split("|") if token.strip()}


def is_low_evidence_clinvar(clinvar_text: str) -> bool:
    if not clinvar_text:
        return True
    tokens = clinvar_tokens(clinvar_text)
    if not tokens:
        return True
    return all(token in LOW_EVIDENCE_CLINVAR for token in tokens)


def classify_unmatched_reason(variant: Dict[str, Any]) -> Dict[str, str]:
    clinvar_text = str(variant.get("clinvar_significance") or "").lower()
    clinvar_parts = clinvar_tokens(clinvar_text)
    has_gwas = variant.get("gwas_traits") not in (None, "", [], {})
    has_ctd = variant.get("ctd_disease_names") not in (None, "", [], {})
    has_omim = variant.get("omim_phenotypes") not in (None, "", [], {})
    has_pharmgkb = variant.get("pharmgkb") not in (None, "", [], {})
    search_text = str(variant.get("search_text") or "").lower()

    if clinvar_text == "protective":
        return {
            "unmatched_group": "protective_signal",
            "unmatched_reason": "protective_signal_without_template_rule",
            "recommended_action": "hold_for_phase2_protective_review",
        }
    if clinvar_text == "drug_response" or "drug_response" in clinvar_parts:
        return {
            "unmatched_group": "drug_response_signal",
            "unmatched_reason": "drug_response_without_pharmgkb_payload",
            "recommended_action": "hold_for_phase2_drug_review",
        }
    if is_low_evidence_clinvar(clinvar_text) and not has_gwas and not has_ctd and not has_omim and not has_pharmgkb:
        return {
            "unmatched_group": "clinvar_only_low_evidence",
            "unmatched_reason": classify_low_evidence_clinvar(clinvar_text),
            "recommended_action": "keep_unmatched_do_not_force_template",
        }
    if is_low_evidence_clinvar(clinvar_text) and has_ctd and not has_gwas and not has_omim and not has_pharmgkb:
        if any(term in search_text for term in GENERIC_CTD_TERMS):
            return {
                "unmatched_group": "clinvar_ctd_low_evidence",
                "unmatched_reason": "ctd_generic_oncology_only",
                "recommended_action": "keep_unmatched_generic_ctd_signal",
            }
        return {
            "unmatched_group": "clinvar_ctd_low_evidence",
            "unmatched_reason": classify_ctd_theme(search_text),
            "recommended_action": "keep_unmatched_specific_ctd_signal",
        }
    return {
        "unmatched_group": "needs_manual_review",
        "unmatched_reason": "needs_manual_review",
        "recommended_action": "manual_review_required",
    }


def keyword_rule_matches(search_text: str, keyword_map: Dict[str, List[str]]) -> Set[str]:
    matched: Set[str] = set()
    for keyword, template_names in keyword_map.items():
        if keyword.lower() in search_text:
            matched.update(template_names)
    return matched


def is_specific_alias(alias_text: str) -> bool:
    if not alias_text:
        return False
    return len(alias_text) >= 4


def alias_rule_matches(search_text: str, catalog_templates: List[Dict[str, Any]]) -> Set[str]:
    matched: Set[str] = set()
    for template in catalog_templates:
        template_name = str(template["template_name"])
        if template_name not in ALIAS_ENABLED_TEMPLATES:
            continue
        for item in template.get("items", []):
            for alias in item.get("item_aliases", []):
                alias_text = str(alias).strip().lower()
                if not is_specific_alias(alias_text):
                    continue
                if alias_text in search_text:
                    matched.add(template_name)
                    break
            if template_name in matched:
                break
    return matched


def low_evidence_fallback_matches(variant: Dict[str, Any], template_names: Set[str]) -> Dict[str, Any]:
    unmatched_meta = classify_unmatched_reason(variant)
    fallback_template = LOW_EVIDENCE_FALLBACK_TEMPLATE.get(str(unmatched_meta["unmatched_reason"]))
    matched_templates: Set[str] = set()
    if fallback_template and fallback_template in template_names:
        matched_templates.add(fallback_template)
    return {
        "matched_templates": matched_templates,
        "unmatched_meta": unmatched_meta,
    }


def main() -> None:
    args = build_parser().parse_args()
    input_path = Path(args.input)
    output_dir = Path(args.output_dir)
    template_evidence_dir = output_dir / "template_evidence"
    ensure_dir(template_evidence_dir)

    catalog = load_json(Path(args.template_catalog))
    catalog_templates = catalog["templates"]
    template_names = {template["template_name"] for template in catalog_templates}

    keyword_map_path = Path(args.keyword_map)
    keyword_map = load_json(keyword_map_path) if keyword_map_path.exists() else {}

    routed: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    unmatched: List[Dict[str, Any]] = []
    unmatched_by_reason: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    template_counts = {name: 0 for name in template_names}
    unmatched_reason_counts: Dict[str, int] = defaultdict(int)
    unmatched_group_counts: Dict[str, int] = defaultdict(int)

    for variant in read_jsonl(input_path):
        if not is_called_alt_variant(variant):
            continue
        search_text = variant_search_text(variant)
        matched_templates = set()
        matched_templates.update(name for name in direct_rule_matches(variant, search_text) if name in template_names)
        matched_templates.update(name for name in keyword_rule_matches(search_text, keyword_map) if name in template_names)
        matched_templates.update(name for name in alias_rule_matches(search_text, catalog_templates) if name in template_names)

        record = {
            "variant_id": variant.get("variant_id"),
            "gene": variant.get("gene"),
            "rsid": variant.get("rsid"),
            "matched_templates": sorted(matched_templates),
            "evidence_sources": collect_nonempty_evidence_sources(variant),
            "raw_source_index": variant.get("raw_source_index"),
            "gwas_traits": variant.get("gwas_traits"),
            "ctd_disease_names": variant.get("ctd_disease_names"),
            "omim_phenotypes": variant.get("omim_phenotypes"),
            "clinvar_significance": variant.get("clinvar_significance"),
            "clinvar_disease": variant.get("clinvar_disease"),
            "clinvar_disease_ids": variant.get("clinvar_disease_ids"),
            "genotype": variant.get("genotype"),
            "alt_dosage": variant.get("alt_dosage"),
            "pharmgkb": variant.get("pharmgkb"),
            "search_text": search_text,
        }

        fallback_info = None
        if not matched_templates:
            fallback_info = low_evidence_fallback_matches(record, template_names)
            matched_templates.update(fallback_info["matched_templates"])

        if matched_templates:
            if fallback_info and fallback_info["matched_templates"]:
                record.update(
                    {
                        "route_basis": "low_evidence_fallback",
                        "route_confidence": "low",
                        "fallback_from_unmatched_group": fallback_info["unmatched_meta"]["unmatched_group"],
                        "fallback_from_unmatched_reason": fallback_info["unmatched_meta"]["unmatched_reason"],
                        "recommended_action": fallback_info["unmatched_meta"]["recommended_action"],
                    }
                )
            for template_name in matched_templates:
                routed[template_name].append(record)
                template_counts[template_name] += 1
        else:
            unmatched_meta = (
                fallback_info["unmatched_meta"] if fallback_info is not None else classify_unmatched_reason(record)
            )
            record.update(unmatched_meta)
            unmatched_reason_counts[str(record["unmatched_reason"])] += 1
            unmatched_group_counts[str(record["unmatched_group"])] += 1
            unmatched_by_reason[str(record["unmatched_reason"])].append(record)
            unmatched.append(record)

    for template_name in sorted(template_names):
        records = routed.get(template_name, [])
        output_path = template_evidence_dir / f"{safe_json_name(template_name)}.json"
        write_json(
            output_path,
            {
                "template_name": template_name,
                "variant_count": len(records),
                "variants": records,
            },
        )

    write_jsonl(output_dir / "unmatched_variants.jsonl", unmatched)
    write_json(
        output_dir / "routing_summary.json",
        {
            "template_count_with_matches": len(routed),
            "unmatched_variant_count": len(unmatched),
            "matched_template_names": sorted(routed.keys()),
            "template_variant_counts": template_counts,
            "unmatched_group_counts": dict(sorted(unmatched_group_counts.items())),
            "unmatched_reason_counts": dict(sorted(unmatched_reason_counts.items())),
        },
    )
    write_json(
        output_dir / "unmatched_audit.json",
        {
            "unmatched_variant_count": len(unmatched),
            "group_counts": dict(sorted(unmatched_group_counts.items())),
            "reason_counts": dict(sorted(unmatched_reason_counts.items())),
            "sample_variants": unmatched[:100],
        },
    )
    unmatched_reason_dir = output_dir / "unmatched_by_reason"
    ensure_dir(unmatched_reason_dir)
    for reason_name, records in sorted(unmatched_by_reason.items()):
        _ = write_jsonl(unmatched_reason_dir / f"{safe_json_name(reason_name)}.jsonl", records)
    print(f"Routed variants into {len(template_names)} template evidence files")


if __name__ == "__main__":
    main()
