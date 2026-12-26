"""Extend a pinned one-person 16-template research run with full fixed models.

Reuses the importer, ALT-aware preparation and genetic-only runner. No training,
manual weights, locus deletion, guessed background, clinical tiers or publishing.
Private caller outputs stay at the supplied controlled server directory.
"""
from __future__ import annotations

import argparse
import copy
import csv
from decimal import Decimal
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

from import_reviewed_pgs_asset_v1 import build as import_asset, parse_reviewed_asset
from prepare_generic_research_bam_v2 import prepare
from repair_pgs_alt_alignment_v1 import run as realign
from run_genetic_only_round_v1 import run_round, SCHEMA
from run_research_scores_v1 import _atomic_write
from single_sample_all_templates_v1 import (build_item_catalog, build_item_registry,
    main as render, resolve, sha)


def extension_plan(base_registry, reviews, assets, alias, base_bundle):
    if not re.fullmatch(r"[A-Za-z0-9_-]+", alias):
        raise ValueError("invalid_sample_alias")
    if reviews.get("schema_version") != "reviewed-pgs-research-assets-v1" or not reviews.get("models"):
        raise ValueError("reviewed_extension_models_required")
    if base_bundle.get("schema_version") != SCHEMA or not base_bundle.get("jobs"):
        raise ValueError("base_round_jobs_required")
    targets = {i["trait_id"] for i in base_registry["items"] if i["template_name"] == "健康风险"}
    existing = {i["binding"]["condition_id"] for i in base_registry["items"] if "binding" in i}
    seen_conditions, seen_models, plan = set(), set(), []
    for review in reviews["models"]:
        condition, pgs = review.get("condition_id"), review.get("pgs_id")
        if condition not in targets or condition in existing:
            raise ValueError("new_exact_health_target_required")
        if condition in seen_conditions or pgs in seen_models:
            raise ValueError("duplicate_extension_model_or_condition")
        if not isinstance(pgs, str) or not re.fullmatch(r"PGS[0-9]{6}", pgs):
            raise ValueError("invalid_public_model_id")
        if review.get("research_use_authorized") is not True or review.get("commercial_license_cleared") is not False:
            raise ValueError("research_only_extension_required")
        _, rows = parse_reviewed_asset(assets[pgs], review)
        # This first generic extension is complete autosomal SNVs only.
        # Indels use the existing separate source-haplotype review workflow.
        if any(len(r["effect_allele"]) != 1 or len(r["other_allele"]) != 1 for r in rows):
            raise ValueError("extension_requires_reviewed_autosomal_SNV_model")
        seen_conditions.add(condition); seen_models.add(pgs)
        plan.append(copy.deepcopy(review))
    return plan


def verify_preserved_results(previous, fresh, alias):
    def selected(data):
        result = {}
        for row in data["results"]:
            if row["private_sample_alias"] != alias:
                raise ValueError("extension_requires_exactly_one_selected_sample")
            condition = row["result"]["condition_id"]
            if condition in result:
                raise ValueError("duplicate_sample_condition")
            result[condition] = row
        return result
    old, new = selected(previous), selected(fresh)
    if not old or not set(old) < set(new):
        raise ValueError("extension_must_preserve_and_add_conditions")
    for condition, row in old.items():
        current = new[condition]
        if row["provenance"] != current["provenance"]:
            raise ValueError("existing_input_or_model_changed")
        before, after = row["result"], current["result"]
        if before["score"]["status"] != after["score"]["status"]:
            raise ValueError("existing_score_status_changed")
        if before["score"]["status"] == "scored_research_only":
            if Decimal(before["score"]["raw_score_exact_decimal"]) != Decimal(after["score"]["raw_score_exact_decimal"]):
                raise ValueError("existing_exact_score_changed")
        if before.get("comparison") != after.get("comparison") or before["exploratory_reference_band"] != after["exploratory_reference_band"]:
            raise ValueError("existing_reference_result_changed")
    return len(old)


def execute(args):
    os.umask(0o077)
    base = args.base_run.resolve()
    selection = json.loads((base/"selection.private.json").read_text())
    trace_raw = args.source_provenance.read_bytes()
    trace = json.loads(trace_raw)
    if selection["source_alignment_provenance_sha256"] != sha(trace_raw) or selection["private_sample_alias"] != args.sample_alias:
        raise ValueError("source_selection_provenance_or_alias_mismatch")
    bam = Path(trace["source_bam"])
    def unchanged():
        stat = bam.stat()
        if str(bam) != selection["source_bam"] or stat.st_size != trace["source_bam_size"] or stat.st_mtime_ns != trace["source_bam_mtime_ns"]:
            raise ValueError("original_BAM_changed")
    unchanged()
    base_registry = json.loads((base/"item_registry.public.json").read_text())
    templates = {p.name:p.read_bytes() for p in (base/"current_templates").glob("*.json")}
    catalog = build_item_catalog(templates)
    if catalog["template_hashes"] != base_registry["template_hashes"]:
        raise ValueError("base_template_hash_mismatch")
    bundle = json.loads((base/"jobs.private.json").read_text())
    reviews = json.loads(args.reviews.read_text())
    assets = {r["pgs_id"]:(args.assets_directory/(r["pgs_id"]+"_hmPOS_GRCh38.txt.gz")).read_bytes() for r in reviews["models"]}
    plan = extension_plan(base_registry,reviews,assets,args.sample_alias,bundle)
    root = args.output_directory.resolve()
    root.mkdir(mode=0o700,parents=True,exist_ok=False)
    current_templates = root/"current_templates"
    current_templates.mkdir(mode=0o700)
    for name in templates:
        shutil.copyfile(base/"current_templates"/name,current_templates/name)
    model_paths = []
    for review in plan:
        pgs = review["pgs_id"]
        destination = root/"models"/pgs
        import_asset(argparse.Namespace(reviews=args.reviews,pgs_id=pgs,
            asset=args.assets_directory/(pgs+"_hmPOS_GRCh38.txt.gz"), reference=args.reference,
            dbsnp=args.dbsnp,registry=args.registry,policy=args.policy,
            output_dir=destination,indel_reviews=None))
        model_paths.append(destination/"model.json")
    print(json.dumps({"stage":"new_models_coordinate_verified","model_count":len(plan)}),flush=True)
    realign(argparse.Namespace(reference=args.reference,bam=bam,model=model_paths,
        output_dir=root/"alignment",threads=args.threads))
    bindings = {i["binding"]["condition_id"]:{k:i["binding"][k] for k in ("model_file_sha256","input_key")}
        for i in base_registry["items"] if "binding" in i}
    for review,model in zip(plan,model_paths):
        key = review["pgs_id"].lower()
        prepared = root/"inputs"/review["pgs_id"]
        prepare(argparse.Namespace(model=model,bam=root/"alignment/targeted.altaware.bam",
            reference=args.reference,freebayes=args.freebayes,output_dir=prepared,
            sample_id=args.sample_alias,input_key=key,asset_id=key,require_alt_aware=True))
        digest = sha(model.read_bytes())
        bindings[review["condition_id"]] = {"model_file_sha256":digest,"input_key":key}
        bundle["jobs"].append({"manifest":str(prepared/"input-manifest.json"),"input_key":key,
            "model":str(model),"model_file_sha256":digest})
    unchanged()
    _atomic_write(root/"jobs.private.json",bundle)
    private, technical = run_round(bundle)
    preserved = verify_preserved_results(json.loads((base/"genetic_round/round.private.json").read_text()),private,args.sample_alias)
    if len(private["results"]) != preserved+len(plan):
        raise ValueError("unexpected_extension_result_count")
    private_path = root/"genetic_round/round.private.json"
    private_path.parent.mkdir(mode=0o700)
    _atomic_write(private_path,private)
    # n=1: no per-condition QC, individual scores, percentiles or labels exported.
    counts = {k:technical[k] for k in ("sample_count","job_count","full_genetic_scores",
        "exploratory_reference_bands","background_status","background_used_in_score",
        "comprehensive_or_clinical_tiers_generated","personal_probability_generated")}
    _atomic_write(root/"genetic_round/technical.summary.json",counts)
    registry = build_item_registry(catalog,bindings)
    _atomic_write(root/"item_registry.public.json",registry)
    _atomic_write(root/"model_bindings.public.json",bindings)
    target = root/"all_16_reports"
    render(["--templates-directory",str(current_templates),"--registry",str(root/"item_registry.public.json"),
        "--round-private",str(private_path),"--round-private-sha256",sha(private_path.read_bytes()),
        "--sample-alias",args.sample_alias,"--output-directory",str(target)])
    # Reconstruct each leaf from rendered files, independent of renderer counts.
    documents = {name:json.loads((target/name).read_text()) for name in templates}
    scored = graded = checked = 0
    results = {r["result"]["condition_id"]:r for r in private["results"]}
    for item in registry["items"]:
        node = resolve(documents[item["template_name"]+".json"],item["path"])
        assessment = node["assessment"]
        assert node["level"] is None and node["analysis"] == assessment["explanation"]
        assert assessment["item_id"] == item["item_id"] and assessment["semantic"] == item["semantic"]
        assert assessment["risk"] is None and assessment["absolute_risk"] is None and not assessment["allow_user_delivery"]
        assert assessment["background_status"] == "deferred_by_request" and not assessment["background_used_in_score"]
        if "binding" in item:
            row = results[item["binding"]["condition_id"]]
            assert row["provenance"]["model_file_sha256"] == item["binding"]["model_file_sha256"]
            assert row["provenance"]["input_key"] == item["binding"]["input_key"]
            assert assessment["level"] == row["result"]["exploratory_reference_band"]
            score = row["result"]["score"]
            if score["status"] == "scored_research_only":
                assert Decimal(assessment["raw_genetic_score_exact"]) == Decimal(score["raw_score_exact_decimal"])
            else:
                assert assessment["score"] is None and assessment["level"] is None
        else:
            assert assessment["score"] is None and assessment["level"] is None
        scored += assessment["score"] is not None; graded += assessment["level"] is not None; checked += 1
    manifest = json.loads((target/"manifest.private.json").read_text())
    for name, raw in templates.items():
        assert sha(raw) == manifest["source_template_hashes"][name]
        assert sha((target/name).read_bytes()) == manifest["output_files"][name]
        assert (target/name).stat().st_mode & 0o777 == 0o600
        assert all(documents[name]["report_summary"][k] is None for k in ("score","level","risk"))
    summary = json.loads((target/"technical.summary.json").read_text())
    assert checked == summary["item_count"] and scored == summary["scored_item_count"] and graded == summary["graded_item_count"]
    with (root/"项目算法接入清单.csv").open("w",encoding="utf-8-sig",newline="") as stream:
        writer = csv.writer(stream); writer.writerow(["模板","项目名称","项目含义","算法接入状态","模型条件"])
        for item in registry["items"]:
            writer.writerow([item["template_name"],item["name_cn"],item["semantic"],item["readiness"],item.get("binding",{}).get("condition_id","")])
    verification = {"passed":True,"sample_count":1,"models_executed":len(results),
        "existing_models_preserved":preserved,"new_models_registered":len(plan),"registered_item_models":len(bindings),
        "items_without_registered_models":checked-len(bindings),"item_contracts_verified":checked,
        "source_and_output_templates_verified":len(templates),"full_genetic_scores":counts["full_genetic_scores"],
        "scored_item_count":scored,"graded_item_count":graded,"legacy_item_levels_remaining":0,
        "background_status":"deferred_by_request","allow_user_delivery":False,
        "patient_values_included":False,"template_aggregate_scores_generated":0}
    _atomic_write(root/"independent.verification.json",verification)
    _atomic_write(root/"selection.private.json",selection)
    print(json.dumps({"stage":"extension_and_report_verified",**verification}),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("base-run","source-provenance","reviews","assets-directory","registry","policy",
                 "reference","dbsnp","freebayes","output-directory"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--sample-alias",required=True)
    parser.add_argument("--threads",type=int,default=8)
    args = parser.parse_args()
    if not 1 <= args.threads <= 16:
        parser.error("threads must be between 1 and 16")
    execute(args)


if __name__ == "__main__":
    main()
