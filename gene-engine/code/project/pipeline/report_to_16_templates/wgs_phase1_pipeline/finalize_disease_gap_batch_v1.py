"""Verify private sources on-server and export full inventory, not patient GT."""
import argparse
from collections import Counter
import copy
import hashlib
import json
import os
from pathlib import Path

from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write
try:
    from effect_allele_only_research_v7 import evaluate_callset, parse_source, score_complete
except ModuleNotFoundError:
    from effect_allele_only_research_v1 import evaluate_callset, parse_source, score_complete
from research_input_manifest_v1 import load_research_input_manifest
from experimental_weight_grade_v1 import grade_weights_only

BASE = Path("/nfsdata_a40/.vitabuddy_wgs_sync/research_validation/all_disease_real_20261005.dKLMIQ")


def display_state(row):
    if row.get("experimental_weight_grade"):
        return {"low": "低档", "medium": "中档", "high": "高档"}[row["experimental_weight_grade"]]
    if any(a.get("experimental_weight_grade") for a in row.get("alternative_model_results", [])):
        return "部分亚型已有结果，见后表；无整个病种档位"
    if row.get("real_calling_attempted"):
        return "已运行，未取得完整合格输入"
    if row.get("alternative_model_results"):
        return "候选模型准入未通过，未计算"
    return "完整模型尚未接通"


def integrate(base, alternatives, native, reruns):
    result = copy.deepcopy(base)
    by_id = {r["trait_id"]: r for r in result["results"]}
    if len(by_id) != 66: raise ValueError("all_66_rows_required")
    if len({r["pgs_id"] for r in alternatives}) != len(alternatives) or len({r["condition_id"] for r in native}) != len(native):
        raise ValueError("duplicate_model_or_direct_condition")
    for row in alternatives + native + reruns:
        if by_id[row["condition_id"]]["template"] != "健康风险": raise ValueError("wrong_template_for_PGS")
        if any(k in row for k in ("sample_id", "calls", "genotype_alleles", "raw_score", "raw_score_exact_decimal")):
            raise ValueError("private_patient_fields_in_export")
    for row in alternatives:
        parent = by_id[row["condition_id"]]
        parent.setdefault("alternative_model_results", []).append(row)
        if row.get("real_calling_attempted") and not parent.get("real_calling_attempted"):
            parent["previous_reason"] = parent.get("reason")
            parent.update(real_calling_attempted=True, status="subtype_models_run_no_parent_grade")
            parent["reason"] = "subtype_models_run_parent_whole_disease_grade_not_defined"
    for row in native:
        parent = by_id[row["condition_id"]]
        parent["previous_reason"] = parent.get("reason")
        parent.update(row, real_calling_attempted=True, model_id=row["pgs_id"] + "-literal-EA-count-GRCh38-v1",
                      qualified_calls=row["qc_pass_call_count"], fixed_model_bound_before_run=True,
                      reason="engineering_convention_not_validated_risk" if row.get("experimental_weight_grade") else "native_input_not_complete")
    for row in reruns:
        parent = by_id[row["condition_id"]]
        if parent["model_id"] != row["model_id"] or parent["model_locus_count"] != row["model_locus_count"]:
            raise ValueError("rerun_model_identity_changed")
        parent["previous_qualified_calls"] = parent["qualified_calls"]
        parent.update(row, qualified_calls=row["qc_pass_call_count"], merged_windows_rerun_completed=True)
    complete = [r for r in result["results"] if r.get("experimental_weight_grade")]
    sub_scores = [r for r in alternatives if r.get("experimental_weight_grade")]
    if any(r["independent_exact_sum_checked"] is not True or r["clinical_risk_fields_null"] is not True
           or r["qc_pass_call_count"] != r["model_locus_count"] for r in complete + sub_scores):
        raise ValueError("full_verified_scores_only")
    result.update(schema_version="full-disease-gap-resolution-v1", computed_score_band_count=len(complete),
                  complete_model_scores_count=len(complete)+len(sub_scores),
                  health_entries_with_any_score_count=sum(bool(r.get("experimental_weight_grade")) or any(a.get("experimental_weight_grade") for a in r.get("alternative_model_results", [])) for r in result["results"]),
                  subtype_only_health_entry_count=sum(not r.get("experimental_weight_grade") and any(a.get("experimental_weight_grade") for a in r.get("alternative_model_results", [])) for r in result["results"]),
                  real_calling_attempted_count=sum(bool(r.get("real_calling_attempted")) for r in result["results"]),
                  resolved_models=base["resolved_models"]+sum(r.get("admitted", False) for r in alternatives)+len(native),
                  experimental_grade_counts=dict(Counter(r["experimental_weight_grade"] for r in complete+sub_scores)),
                  source_previous_results_preserved=True)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True); p.add_argument("--output", type=Path, required=True)
    p.add_argument("--effect-dir", type=Path, required=True)
    a = p.parse_args(); os.umask(0o077)
    base_path = BASE / "finalized_v3/full_disease_results.deidentified.json"
    if file_sha256(base_path) != "461f0a77a9fec88f4f10fdfde4070b95e6371d0cd3c9400144900922c1f62333":
        raise ValueError("prior_results_changed")
    base = json.loads(base_path.read_text()); root = a.root.resolve()
    alternatives = json.loads((root / "executed_v1/results.deidentified.json").read_text())["results"]
    for row in alternatives:
        if not row.get("admitted"): continue
        path = root / "executed_v1/admission" / row["pgs_id"] / "model.json"
        if file_sha256(path) != row["model_file_sha256"]: raise ValueError("alternative_model_hash_changed")
        directory = root / "executed_v1/inputs" / row["pgs_id"]
        sample, assets, verified = load_research_input_manifest(directory / "input-manifest.json")
        key = row["pgs_id"].lower()
        if hashlib.sha256(assets[key]).hexdigest() != row["model_file_sha256"]:
            raise ValueError("alternative_manifest_model_hash_changed")
        recomputed = grade_weights_only(json.loads(assets[key]), {**sample[key], "input_kind": sample["input_kind"]})
        if any(recomputed[k] != row.get(k) for k in ("status", "experimental_weight_grade", "algebraic_interval_index")):
            raise ValueError("alternative_score_not_reproduced")
    reruns = []
    for condition in ("bladder_cancer", "lung_cancer", "colorectal_cancer"):
        directory = root / "merged_windows" / condition
        summary = json.loads((directory / "rescue.summary.deidentified.json").read_text())
        sample, assets, _ = load_research_input_manifest(directory / "input-manifest.json")
        model = json.loads(assets["full_model"])
        recomputed = grade_weights_only(model, {**sample["full_model"], "input_kind": sample["input_kind"]})
        recomputed.update(model_locus_count=len(model["loci"]),
                          input_call_count=len(sample["full_model"]["calls"]),
                          qc_pass_call_count=sum(c.get("qc_pass") is True for c in sample["full_model"]["calls"]))
        if any(recomputed.get(k) != summary["result"].get(k) for k in
               ("status", "experimental_weight_grade", "algebraic_interval_index", "model_locus_count", "input_call_count", "qc_pass_call_count")):
            raise ValueError("merged_window_full_model_result_not_reproduced")
        failures = Counter()
        for path in directory.glob("chr*/preparation.summary.json"):
            failures.update(json.loads(path.read_text())["call_failure_reason_counts"])
        reruns.append({**summary["result"], "call_failure_reason_counts": dict(failures)})
    effect = a.effect_dir.resolve()
    native = json.loads((effect / "results.deidentified.json").read_text())["results"]
    for row in native:
        pgs = row["pgs_id"]; directory = effect / "inputs" / pgs
        path = effect / (pgs + ".model.public.json"); model = json.loads(path.read_text())
        provenance = json.loads((directory / "provenance.private.json").read_text())
        for source, key in ((path, "model_sha256"), (directory / "calls.private.vcf", "callset_sha256"), (directory / "calls.private.json", "calls_file_sha256")):
            if file_sha256(source) != provenance[key]: raise ValueError("native_source_hash_changed")
        if row["model_file_sha256"] != provenance["model_sha256"]: raise ValueError("native_model_binding_changed")
        review = next(r for r in json.loads((root / "效应等位基因资产/reviews.json").read_text())["models"] if r["pgs_id"] == pgs)
        _, original_rows = parse_source((root / "效应等位基因资产" / (pgs + ".txt.gz")).read_bytes(), review)
        if len(model["loci"]) != len(original_rows) or any((l["chromosome"], l["position"], l["effect_allele"], l["weight_text"]) != (r["hm_chr"], int(r["hm_pos"]), r["effect_allele"], r["effect_weight"]) for l, r in zip(model["loci"], original_rows)):
            raise ValueError("native_full_weights_or_EA_changed")
        records = []
        for line in (directory / "calls.private.vcf").read_text().splitlines():
            if line.startswith("#"): continue
            records.append(line.split("\t"))
        fresh, failures = evaluate_callset(records, model["loci"], Path("/nfsdata_a40/.vitabuddy_wgs_sync/organized_databases/v1/reference/GRCh38.fa"))
        stored = json.loads((directory / "calls.private.json").read_text())
        result = score_complete(model["loci"], fresh)
        if fresh != stored["calls"] or result != stored["raw_result"]:
            raise ValueError("native_calls_or_independent_score_not_reproduced")
        if (row["input_call_count"] != len(fresh) or row["qc_pass_call_count"] != sum(c["qc_pass"] for c in fresh)
                or row["model_locus_count"] != len(model["loci"]) or row["call_failure_reason_counts"] != dict(failures)
                or row["caller"] != provenance["caller"] or row["clinical_risk_fields_null"] is not True):
            raise ValueError("native_public_counts_or_caller_not_reproduced")
        if row["experimental_weight_grade"] != (result["experimental_weight_grade"] if result else None):
            raise ValueError("native_public_grade_not_reproduced")
        if result and any(row.get(k) != result[k] for k in ("algebraic_interval_index", "independent_exact_sum_checked")):
            raise ValueError("native_public_index_not_reproduced")
        row["native_source_VCF_reparsed_and_score_reproduced"] = True
    original = json.loads((BASE / "executed_v2/alignment/alignment.provenance.private.json").read_text())
    for directory in (root / "executed_v1/alignment", effect / "alignment"):
        current = json.loads((directory / "alignment.provenance.private.json").read_text())
        if any(current[k] != original[k] for k in ("source_bam", "source_bam_size", "source_bam_mtime_ns", "reference_sha256")):
            raise ValueError("different_original_person_or_reference")
        if file_sha256(directory / "targeted.altaware.bam") != current["output_BAM_sha256"]:
            raise ValueError("derived_alignment_hash_changed")
    reference_path = Path("/nfsdata_a40/.vitabuddy_wgs_sync/organized_databases/v1/reference/GRCh38.fa")
    if file_sha256(reference_path) != original["reference_sha256"]: raise ValueError("reference_hash_changed")
    original_bam = Path(original["source_bam"])
    if original_bam.stat().st_size != original["source_bam_size"] or original_bam.stat().st_mtime_ns != original["source_bam_mtime_ns"]:
        raise ValueError("original_BAM_stat_changed")
    final = integrate(base, alternatives, native, reruns)
    a.output.mkdir(mode=0o700, parents=True, exist_ok=False)
    _atomic_write(a.output / "全疾病更新结果_去标识.json", final)
    _atomic_write(a.output / "新增模型结果_去标识.json", {"alternatives": alternatives, "effect_only": native})
    _atomic_write(a.output / "窗口修复复跑结果_去标识.json", {"results": reruns})
    def clean(s): return str(s).replace("|", "／").replace("\n", " ")
    lines = ["# 全疾病更新结果", "", f"完整得分的模型共{final['complete_model_scores_count']}套；健康模板中{final['computed_score_band_count']}项有直接得分，另有{final['subtype_only_health_entry_count']}项只完成部分亚型，不能合并成整个病种的风险等级。", "",
             "所有档位仍是权重代数区间三等分的工程约定，不是患病概率、人群百分位或已验证风险。个人背景未参与，原始加权总分及基因型留在服务器。", "",
             "| 疾病 | 完整模型合格位点 | 指数 | 试验档位／状态 |", "| --- | --- | --- | --- |"]
    for r in final["results"]:
        if r["template"] != "健康风险": continue
        state = display_state(r)
        lines.append("| " + " | ".join(clean(v) for v in (r["name_cn"], f"{r.get('qc_pass_call_count','—')}/{r.get('model_locus_count','—')}", f"{r['algebraic_interval_index']:.2f}" if r.get("algebraic_interval_index") is not None else "—", state)) + " |")
    lines += ["", "## 血液肿瘤：逐模型结果，不合并风险", "", "| 原发表范围 | PGS | 合格位点 | 指数 | 试验档位／状态 |", "| --- | --- | --- | --- | --- |"]
    for row in alternatives:
        if row["condition_id"] not in {"lymphoma", "leukemia"}: continue
        lines.append("| " + " | ".join(clean(v) for v in (row["published_endpoint"], row["pgs_id"], f"{row.get('qc_pass_call_count','—')}/{row.get('model_locus_count','—')}", f"{row['algebraic_interval_index']:.2f}" if row.get("algebraic_interval_index") is not None else "—", {"low":"低档","medium":"中档","high":"高档"}.get(row.get("experimental_weight_grade"), "未计算"))) + " |")
    (a.output / "全疾病更新结果.md").write_text("\n".join(lines)+"\n")
    audit = {k: final[k] for k in ("computed_score_band_count", "complete_model_scores_count", "health_entries_with_any_score_count", "real_calling_attempted_count", "resolved_models", "experimental_grade_counts")}
    audit.update(prior_result_hash_verified=True, same_original_person_and_reference_verified=True,
                 native_source_VCF_and_exact_score_reproduced=True, model_count_is_not_parent_disease_count=True,
                 merged_window_full_model_results_reproduced=True,
                 original_BAM_full_file_hash_not_recomputed=True, source_genotypes_exported=False,
                 final_result_sha256=file_sha256(a.output / "全疾病更新结果_去标识.json"))
    _atomic_write(a.output / "最终核查.json", audit); print(json.dumps(audit))


if __name__ == "__main__": main()
