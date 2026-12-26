"""Evaluate exact item-bound rules from hash-pinned controlled research input.

Outputs can be merged as item_results into the 16-template research renderer.
No DNA inference from absent calls, disease probabilities or clinical doses.
"""
from __future__ import annotations
import argparse
from collections import Counter
import copy
import json
import os
from pathlib import Path
import re
from non_pgs_rule_engine_v1 import (interpret_cpic_gene_results,interpret_genotype_rule,
    interpret_monogenic_rule,result)
from single_sample_all_templates_v1 import build_item_catalog,sha
from run_research_scores_v1 import _atomic_write


def evaluate_library(library, library_sha256, payload, input_sha256, catalog):
    if payload.get("schema_version")!="controlled-non-pgs-input-v1" or not re.fullmatch(r"[A-Za-z0-9_-]+",payload.get("private_sample_alias","")):
        raise ValueError("controlled_non_pgs_input_and_alias_required")
    if library.get("allow_user_delivery") is not False:
        raise ValueError("research_only_rule_library_required")
    rules={r["rule_id"]:r for r in library["rules"]}
    if len(rules)!=len(library["rules"]):raise ValueError("duplicate_rule_identity")
    if set(payload.get("inputs",{}))-set(rules):raise ValueError("unregistered_rule_input")
    items={i["item_id"]:i for i in catalog["items"]};results=[];bindings={}
    for key,binding in library["item_bindings"].items():
        if key not in items:raise ValueError("exact_single_item_rule_binding_required")
        if not binding["rule_ids"]:continue
        if len(binding["rule_ids"])!=1:raise ValueError("exact_single_item_rule_binding_required")
        identity=binding["rule_ids"][0];rule=rules[identity];semantic=items[key]["semantic"]
        if rule["semantic"]!=semantic:raise ValueError("rule_item_semantic_mismatch")
        data=payload.get("inputs",{}).get(identity)
        if data is None:
            interpreted=result("input_unavailable","暂未计算","registered_rule_has_no_controlled_input")
        elif rule["kind"]=="genotype_table":
            interpreted=interpret_genotype_rule(rule,data.get("calls",[]))
        elif rule["kind"]=="monogenic_variant_panel":
            interpreted=interpret_monogenic_rule(rule,data.get("calls",[]))
        elif rule["kind"]=="cpic_gene_result":
            interpreted=interpret_cpic_gene_results(rule,data.get("gene_results",[]),library["recommendations"])
        else:raise ValueError("unsupported_non_pgs_rule_kind")
        provenance={"rule_id":identity,"rule_kind":rule["kind"],"input_key":identity,
            "rule_file_sha256":library_sha256,"controlled_input_sha256":input_sha256}
        bindings[key]={k:provenance[k] for k in ("rule_id","rule_kind","input_key","rule_file_sha256")}
        results.append({"item_id":key,"semantic":semantic,"private_sample_alias":payload["private_sample_alias"],
                        "provenance":provenance,"result":interpreted})
    return results,bindings


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("library","controlled-input","templates-directory","output-directory"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--library-sha256",required=True);parser.add_argument("--controlled-input-sha256",required=True)
    args=parser.parse_args();os.umask(0o077)
    source=args.library.read_bytes();inputs=args.controlled_input.read_bytes()
    if sha(source)!=args.library_sha256 or sha(inputs)!=args.controlled_input_sha256:
        raise ValueError("rule_or_controlled_input_hash_mismatch")
    catalog=build_item_catalog({p.name:p.read_bytes() for p in args.templates_directory.glob("*.json")})
    rows,bindings=evaluate_library(json.loads(source),sha(source),json.loads(inputs),sha(inputs),catalog)
    args.output_directory.mkdir(mode=0o700,parents=True,exist_ok=False)
    _atomic_write(args.output_directory/"item_results.private.json",rows)
    _atomic_write(args.output_directory/"item_rule_bindings.public.json",bindings)
    summary={"registered_items":len(rows),"interpreted_items":sum(r["result"]["status"]=="interpreted_research_only" for r in rows),
        "patient_values_included":False,"clinical_doses_generated":False,"disease_risk_levels_generated":False,
        "allow_user_delivery":False}
    _atomic_write(args.output_directory/"technical.summary.json",summary);print(json.dumps(summary))


if __name__=="__main__":main()
