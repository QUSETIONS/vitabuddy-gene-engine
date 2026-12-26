"""Verify public disease assets and bind them into the existing shared adapters."""
import argparse
import copy
from collections import Counter
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
from disease_algorithm_kernel_v1 import admit_result
from import_reviewed_pgs_asset_v1 import parse_reviewed_asset
from non_pgs_rule_engine_v1 import interpret_monogenic_rule
from single_sample_all_templates_v1 import build_item_registry


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, data):
    if path.exists():
        raise ValueError("refuse_overwrite_final_artifact:" + str(path))
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2)+"\n")


def verify_pgs(spec, source_rows):
    checks = 0
    if len(spec["loci"]) != len(source_rows):
        raise ValueError("source_full_count_mismatch")
    for locus, source in zip(spec["loci"], source_rows):
        if locus["weight"] != float(source["effect_weight"]) or locus["effect_allele"] != source["effect_allele"]:
            raise ValueError("source_weight_or_direction_changed")
    for offset in range(3):
        calls, expected = [], Decimal(0)
        for i, (locus, source) in enumerate(zip(spec["loci"], source_rows)):
            dosage = (i+offset) % 3
            effect = locus["effect_allele"]
            other = locus["alternate_allele"] if effect == locus["reference_allele"] else locus["reference_allele"]
            calls.append({"variant_id": locus["variant_id"], "reference_allele": locus["reference_allele"],
                          "alternate_allele": locus["alternate_allele"], "genotype_alleles": [effect]*dosage+[other]*(2-dosage),
                          "gq": 99, "depth": 30, "filter": "PASS", "qc_pass": True})
            expected += Decimal(source["effect_weight"]) * dosage
        sample = {"sample_id": "PUBLIC_SYNTHETIC_FIXTURE", "callset_sha256": "f"*64,
                  "genome_build": "GRCh38", "calls": calls}
        result = admit_result(spec, sample, include_exact_decimal=True)
        if result["status"] != "scored_research_only" or not math.isclose(result["raw_score"], float(expected), rel_tol=1e-12, abs_tol=1e-12):
            raise ValueError("independent_source_arithmetic_mismatch")
        if any(result[k] is not None for k in ("tier", "percentile", "absolute_risk")):
            raise ValueError("research_boundary_crossed")
        checks += 1
        for failed_calls in (calls[:-1], [{**calls[0], "gq": 0}, *calls[1:]]):
            failed = admit_result(spec, {**sample, "calls": failed_calls})
            if failed["raw_score"] is not None or failed["status"] != "not_rated":
                raise ValueError("incomplete_or_failed_QC_not_blocked")
            checks += 1
    return checks


def verify_panel(rule):
    calls = [{"variant_id": v["variant_id"], "genome_build": "GRCh38", "alleles": [v["alleles"][0]]*2,
              "depth": 30, "gq": 99, "qc_pass": True, "filter": "PASS"} for v in rule["variants"]]
    first = rule["variants"][0]
    reference = interpret_monogenic_rule(rule, calls)
    if reference["reason"] != "no_panel_allele_detected_not_disease_exclusion":
        raise ValueError("absence_must_not_exclude_disease")
    unavailable = interpret_monogenic_rule(rule, calls[:-1])
    if unavailable["status"] != "input_unavailable":
        raise ValueError("missing_panel_call_not_blocked")
    hetero = copy.deepcopy(calls); hetero[0]["alleles"] = first["alleles"]
    expected = "single_recessive_allele_detected" if first["inheritance"] == "AR" else "inheritance_compatible_genotype_detected"
    if interpret_monogenic_rule(rule, hetero)["reason"] != expected:
        raise ValueError("inheritance_direction_mismatch")
    homo = copy.deepcopy(calls); homo[0]["alleles"] = [first["pathogenic_allele"]]*2
    result = interpret_monogenic_rule(rule, homo)
    if result["reason"] != "inheritance_compatible_genotype_detected" or result["risk"] is not None:
        raise ValueError("monogenic_finding_mismatch_or_clinical_grade")
    return 4


def finalize(root, workspace):
    base = read(root/"base_item_registry.public.json")
    model_bindings = {i["trait_id"]: i["binding"] for i in base["items"] if i["template_name"] == "健康风险" and "binding" in i}
    previous_count = len(model_bindings)
    rows, checks = [], 0
    reviews = read(root/"admission/admitted.reviews.json")["models"]
    for review in reviews:
        pgs = review["pgs_id"]; directory = root/"admission"/pgs
        spec = read(directory/"model.json")
        summary = read(directory/"asset.summary.json")
        if summary["model_sha256"] != sha(directory/"model.json"):
            raise ValueError("model_hash_mismatch")
        _, source_rows = parse_reviewed_asset((root/"scoring_files"/(pgs+"_hmPOS_GRCh38.txt.gz")).read_bytes(), review)
        checks += verify_pgs(spec, source_rows)
        condition = review["condition_id"]
        if condition in model_bindings:
            raise ValueError("explicit_one_model_per_condition_required")
        model_bindings[condition] = {"condition_id": condition, "input_key": pgs.lower(), "model_file_sha256": summary["model_sha256"]}
        rows.append({**summary, "source_endpoint": review["trait_reported"], "source_weight_type": review["weight_type"], "synthetic_checks": 9})
    library = read(workspace/"deliverables/全模板规则补齐_20261005/药物规则/rules.json")
    earwax = read(workspace/"project/pipeline/report_to_16_templates/wgs_phase1_pipeline/config/earwax_genotype_rules_20261005.json")
    library["rules"].extend(earwax["rules"]); library["item_bindings"].update(earwax["item_bindings"])
    panels = read(root/"monogenic_panels/panels.public.summary.json")
    for receipt in panels["receipts"]:
        if not receipt["rule_registered"]:
            continue
        path = root/"monogenic_panels"/(receipt["condition_id"]+".rule.json")
        if sha(path) != receipt["rule_file_sha256"]:
            raise ValueError("monogenic_panel_hash_mismatch")
        rule = read(path); checks += verify_panel(rule)
        rule.update(semantic="monogenic_risk", standalone_rule_sha256=receipt["rule_file_sha256"])
        library["rules"].append(rule)
        library["item_bindings"][receipt["item_id"]] = {"rule_ids": [rule["rule_id"]]}
    write(root/"non_pgs_rules.public.json", library)
    library_hash = sha(root/"non_pgs_rules.public.json")
    rule_index = {r["rule_id"]: r for r in library["rules"]}
    rule_bindings = {}
    for item_id, binding in library["item_bindings"].items():
        if not binding["rule_ids"]:
            continue
        if len(binding["rule_ids"]) != 1:
            raise ValueError("one_rule_per_item_required")
        rule_id = binding["rule_ids"][0]
        rule_bindings[item_id] = {"rule_id": rule_id, "input_key": rule_id, "rule_kind": rule_index[rule_id]["kind"],
                                  "rule_file_sha256": library_hash}
    registry = build_item_registry(base, model_bindings, rule_bindings)
    ledger = read(workspace/"deliverables/全模板规则补齐_20261005/分阶段覆盖状态.json")
    for item in ledger["items"]:
        bound = next(i for i in registry["items"] if i["item_id"] == item["item_id"])
        if item["template_name"] == "健康风险" and bound["adapter_id"] != "not_registered":
            item.update(asset_ready=True, stage="registered_full_health_model",
                        stage_explanation_cn="已绑定全位点核查通过的研究型模型；未代表本轮已读取个人输入或产生风险等级。")
            selected = next((r for r in reviews if r["condition_id"] == item.get("trait_id")), None)
            if selected:
                item["source_ids"] = [selected["pgs_id"]]
        if item["item_id"] in rule_bindings and item["template_name"] == "遗传性疾病":
            item.update(asset_ready=True, stage="registered_bounded_monogenic_SNV_finding_rule",
                        stage_explanation_cn="已接入准确病种的致病SNV检出与遗传方式规则；不是全病种筛查，未检出不能判低风险。")
    ready = sum(i["adapter_id"] != "not_registered" for i in registry["items"])
    ledger["summary"].update(items_with_registered_executable_asset_or_rule=ready,
                             stage_counts=dict(Counter(i["stage"] for i in ledger["items"])))
    summary = {"new_full_models": rows, "health_models_before": previous_count, "health_models_after": len(model_bindings),
               "health_models_remaining": 35-len(model_bindings), "new_monogenic_bounded_panels": panels["bounded_panels_registered"],
               "monogenic_items_without_bounded_rule": 31-panels["bounded_panels_registered"],
               "new_monogenic_SNVs": sum(r.get("SNV_count", 0) for r in panels["receipts"]),
               "all_template_registered_items": ready, "synthetic_verification_checks": checks,
               "patient_data_read": False, "personal_risk_levels_generated": False,
               "allow_user_delivery": False, "non_pgs_library_sha256": library_hash}
    for filename, data in (("model_bindings.public.json", model_bindings), ("item_rule_bindings.public.json", rule_bindings),
                           ("item_registry.public.json", registry), ("分阶段覆盖状态.json", ledger), ("本轮接入与验证.json", summary)):
        write(root/filename, data)
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--workspace", type=Path, required=True)
    args = parser.parse_args()
    finalize(args.root, args.workspace)
