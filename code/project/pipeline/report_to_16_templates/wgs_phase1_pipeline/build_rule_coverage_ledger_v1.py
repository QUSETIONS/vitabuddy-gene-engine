"""Combine asset readiness across all items; never equate readiness with scoring."""
from __future__ import annotations
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
from run_research_scores_v1 import _atomic_write


STAGE_LABELS = {
    "registered_full_health_model": "完整健康遗传模型已注册；不代表个人已算出或已分级",
    "executable_CPIC_rule_requires_validated_gene_input": "药物规则可执行；缺独立验证的个人基因结果",
    "executable_marker_trait_rule_requires_validated_call": "指定位点特征规则可执行；尚未接入个人调用",
    "gene_disease_candidates_require_exact_variant_panel": "关键词命中基因疾病资料；未核准具体病种和变异范围",
    "fixed_ClinGen_snapshot_no_discovery_match": "固定ClinGen快照检索未命中；不代表不存在致病基因",
    "candidate_found": "已有候选健康模型；尚未完成准入",
    "local_candidate_missing": "本地固定索引未找到对应健康模型",
    "requires_exact_trait_rule": "需要对应项目的具体规则；尚未接入",
    "no_exact_active_CPIC_rule_found": "未绑定本轮CPIC精确查表规则；不代表没有药物指南",
}


def validate_rule_bindings(library, items, allowed_kind):
    rules = {rule["rule_id"]: rule for rule in library["rules"]}
    if len(rules) != len(library["rules"]):
        raise ValueError("duplicate_rule_identity")
    if set(library["item_bindings"]) - set(items):
        raise ValueError("unknown_item_rule_binding")
    for identity, binding in library["item_bindings"].items():
        for rule_id in binding["rule_ids"]:
            rule = rules.get(rule_id)
            if not rule or rule["kind"] != allowed_kind or rule["semantic"] != items[identity]["semantic"]:
                raise ValueError("unresolved_or_semantically_invalid_rule_binding")
    return library["item_bindings"]


def build(root,trait_library):
    inventory=json.loads((root/"all_item_expansion.json").read_text())
    health=json.loads((root/"健康风险模型注册表.json").read_text())
    if inventory["template_hashes"]!=health["template_hashes"]:raise ValueError("template_snapshot_mismatch")
    items = {item["item_id"]: item for item in inventory["items"]}
    if len(items) != len(inventory["items"]) or len(items) != inventory["item_count"]:
        raise ValueError("duplicate_item_or_incorrect_item_count")
    health_bindings={i["item_id"]:i["binding"] for i in health["items"] if "binding" in i}
    if set(health_bindings) - set(items):raise ValueError("unknown_health_item_binding")
    drugs=validate_rule_bindings(json.loads((root/"药物规则/rules.json").read_text()), items, "cpic_gene_result")
    traits=validate_rule_bindings(json.loads(trait_library.read_text()), items, "genotype_table")
    mono={i["item_id"]:i for i in json.loads((root/"遗传病来源清单.json").read_text())["items"]}
    counts=Counter();rows=[]
    for item in inventory["items"]:
        key=item["item_id"];row={k:item[k] for k in ("item_id","template_name","name_cn","semantic")}
        row.update(asset_ready=False,personal_result_status="not_included_in_public_ledger")
        if key in health_bindings:
            row.update(asset_ready=True,stage="registered_full_health_model",source_ids=[health_bindings[key]["input_key"]])
        elif drugs.get(key,{}).get("rule_ids"):
            row.update(asset_ready=True,stage="executable_CPIC_rule_requires_validated_gene_input",source_ids=drugs[key]["rule_ids"])
        elif key in traits:
            row.update(asset_ready=True,stage="executable_marker_trait_rule_requires_validated_call",source_ids=traits[key]["rule_ids"])
        elif key in mono:
            row.update(stage="gene_disease_candidates_require_exact_variant_panel" if mono[key]["candidate_gene_disease_rows"] else "fixed_ClinGen_snapshot_no_discovery_match",
                source_ids=sorted({r["GENE SYMBOL"] for r in mono[key]["candidate_gene_disease_rows"]}))
        else:
            row.update(stage=item["source_status"],source_ids=item.get("candidate_ids",item.get("required_genes",[])))
        row["stage_explanation_cn"] = STAGE_LABELS.get(row["stage"], row["stage"])
        counts[row["stage"]]+=1;rows.append(row)
    summary={"template_count":len(inventory["template_hashes"]),"item_count":len(rows),"items_with_registered_executable_asset_or_rule":sum(r["asset_ready"] for r in rows),
        "stage_counts":dict(counts),"patient_values_included":False,"all_items_computed":False,"allow_user_delivery":False}
    _atomic_write(root/"分阶段覆盖状态.json",{"summary":summary,"items":rows})
    with (root/"全部项目分阶段覆盖.csv").open("w",encoding="utf-8-sig",newline="") as stream:
        writer=csv.writer(stream);writer.writerow(["模板","项目","项目身份","含义","接入阶段","模型或规则已就绪","来源模型规则或候选基因","个人结果"])
        for row in rows:writer.writerow([row["template_name"],row["name_cn"],row["item_id"],row["semantic"],row["stage_explanation_cn"],row["asset_ready"],";".join(row["source_ids"]),"不在公开清单展示"])
    print(json.dumps(summary,ensure_ascii=False))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,required=True);parser.add_argument("--trait-library",type=Path,required=True)
    args=parser.parse_args();build(args.root,args.trait_library)


if __name__=="__main__":main()
