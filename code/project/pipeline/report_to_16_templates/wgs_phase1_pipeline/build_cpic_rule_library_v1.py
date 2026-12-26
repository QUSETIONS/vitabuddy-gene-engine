"""Build executable, exact gene-result lookups for current drug-template items.

Inputs must be supplied by a validated pharmacogene caller. No *1 defaults,
clinical doses, or general disease risk levels are created here.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
from non_pgs_rule_engine_v1 import interpret_cpic_gene_results
from run_research_scores_v1 import _atomic_write


def build(source_directory, output_directory):
    inventory=json.loads((source_directory/"all_item_expansion.json").read_text())
    receipt=json.loads((source_directory/"collection_receipt.json").read_text())
    # Every upstream table consumed by this stage is pinned to the receipt.
    for source in receipt["cpic_source_tables"]:
        path=source_directory/source["file"]
        if hashlib.sha256(path.read_bytes()).hexdigest()!=source["sha256"]:
            raise ValueError("public_source_hash_changed")
    recommendations=json.loads((source_directory/"cpic/recommendation.json").read_text())
    drug_items=[i for i in inventory["items"] if i["template_name"]=="药物指南"]
    rules=[]; item_bindings={}; smoke_count=0
    for item in drug_items:
        groups=defaultdict(list)
        for pair in item["gene_drug_pairs"]:
            for rec in recommendations:
                key=rec.get("lookupkey")
                if rec["drugid"]==pair["drugid"] and rec["guidelineid"]==pair["guidelineid"] and isinstance(key,dict) and key:
                    groups[(pair["drugid"],pair["guidelineid"],tuple(sorted(key)))].append(rec)
        item_ids=[]
        for (drug,guideline,genes), rows in sorted(groups.items()):
            # A recommendation may be reached through several gene-drug pairs.
            rows={r["id"]:r for r in rows}
            rule_id=f"CPIC:{drug}:{guideline}:"+"+".join(genes)
            rule={"rule_id":rule_id,"kind":"cpic_gene_result","semantic":"drug_response",
                "drug_id":drug,"guideline_id":guideline,"required_genes":list(genes),
                "recommendation_ids":sorted(rows),"source_recommendation_sha256":hashlib.sha256(
                    (source_directory/"cpic/recommendation.json").read_bytes()).hexdigest(),
                "input_kind":"validated_gene_result_not_raw_VCF","allow_user_delivery":False}
            rules.append(rule);item_ids.append(rule_id)
            # All published lookup combinations exercise executable matching;
            # supplied lookup values are explicitly synthetic, not patient data.
            for row in rows.values():
                inputs=[{"gene":g,"lookup_value":v,"validated":True,"qc_pass":True,"source_sha256":"0"*64}
                        for g,v in row["lookupkey"].items()]
                interpreted=interpret_cpic_gene_results(rule,inputs,list(rows.values()))
                if row["id"] not in interpreted.get("source_recommendation_ids",[]):
                    raise ValueError("official_lookup_smoke_test_failed")
                smoke_count+=1
        item_bindings[item["item_id"]]={"rule_ids":item_ids,"input_binding_status":"not_bound_to_person",
            "status":"executable_gene_result_rule" if item_ids else "no_exact_active_CPIC_rule_found"}
    output_directory.mkdir(parents=True,exist_ok=False)
    _atomic_write(output_directory/"rules.json",{"schema_version":"cpic-gene-result-rules-v1","rules":rules,
        "item_bindings":item_bindings,"recommendations":recommendations,"allow_user_delivery":False})
    summary={"drug_template_items":len(drug_items),"items_with_executable_gene_result_rules":sum(bool(v["rule_ids"]) for v in item_bindings.values()),
        "items_without_exact_active_CPIC_rules":sum(not v["rule_ids"] for v in item_bindings.values()),
        "rule_count":len(rules),"official_lookup_synthetic_checks":smoke_count,
        "patient_genotypes_processed":0,"star_allele_caller_implemented":False,"clinical_doses_generated":False,
        "personal_drug_results_generated":0,"allow_user_delivery":False}
    _atomic_write(output_directory/"verification.public.json",summary)
    print(json.dumps(summary,ensure_ascii=False))
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-directory",type=Path,required=True)
    parser.add_argument("--output-directory",type=Path,required=True)
    args=parser.parse_args(); build(args.source_directory,args.output_directory)


if __name__=="__main__":main()
