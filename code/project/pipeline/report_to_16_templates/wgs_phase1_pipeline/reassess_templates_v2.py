"""One sample, current 16 templates, explicit assessment on every leaf item.

No legacy labels, evidence counts, unregistered weights, or population genotype
frequencies become personal scores. Item identity is a template-qualified JSON
pointer, so repeated names/index IDs cannot borrow another item's model. Raw
PGS and reference percentiles have different units. Missing numeric scores and
grades remain null. No cross-disease composite risk is invented.
"""
from __future__ import annotations

import argparse
from collections import Counter
import copy
import hashlib
import json
import os
from pathlib import Path

from build_genetic_template_preview_v1 import make_assessment
from pgs_reference_distribution_v1 import SCOPE
from run_genetic_only_round_v1 import SCHEMA as ROUND_SCHEMA
from run_research_scores_v1 import _atomic_write

SCHEMA = "single-sample-all-templates-v1"
REGISTRY_SCHEMA = "all-template-item-registry-v1"
DOMAINS = {
    "遗传性疾病": ("genetic_disorder", "monogenic_risk"),
    "健康风险": ("health_risk", "disease_risk"),
    "遗传倾向": ("genetic_profile", "tendency"),
    "皮肤特性": ("skin_health_profile", "tendency"),
    "营养代谢": ("nutritional_metabolism", "metabolism"),
    "体检分析助手": ("lab_categories", "lab_indicator"),
    "感染抗性": ("infection_immunity_profile", "susceptibility"),
    "运动基因": ("sports_nutrition_profile", "tendency"),
    "药物指南": ("medication_categories", "drug_response"),
    "祖源分析": ("ancestry_analysis", "ancestry"),
    "暴露风险": ("exposure_risk_assessment", "exposure_susceptibility"),
    "饮食偏好": ("food_preferences", "preference"),
    "研究项目": ("genetic_traits_categories", "exploratory_trait"),
    "心理特质": ("psychological_profile", "tendency"),
    "遗传特征": ("genetic_profile", "trait"),
    "生活指导": ("lifestyle_gene_interaction", "gene_environment_interaction"),
}


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def pointer(parts):
    return "/" + "/".join(str(p).replace("~", "~0").replace("/", "~1") for p in parts)


def leaf_items(node, path=(), ancestors=()):
    if isinstance(node, dict):
        own = node.get("trait_id")
        context = ancestors + ((own,) if isinstance(own, str) else ())
        if "level" in node or "analysis" in node:
            # A group with scored children must not masquerade as a leaf score.
            if any(any(True for _ in leaf_items(v)) for v in node.values() if isinstance(v, (dict, list))):
                raise ValueError("assessment_node_has_nested_assessment_children")
            yield path, node, ancestors
        else:
            for key, value in node.items():
                yield from leaf_items(value, path+(key,), context)
    elif isinstance(node, list):
        for index, value in enumerate(node):
            yield from leaf_items(value, path+(index,), ancestors)


def build_item_catalog(templates):
    if set(templates) != {name+".json" for name in DOMAINS}:
        raise ValueError("current_16_template_names_required")
    rows, hashes, counts = [], {}, {}
    for name, (root, semantic) in DOMAINS.items():
        raw = templates[name+".json"]
        document = json.loads(raw)
        if set(document) != {root}:
            raise ValueError("template_root_mismatch")
        hashes[name+".json"] = sha(raw)
        found = list(leaf_items(document))
        if not found:
            raise ValueError("template_has_no_assessable_items")
        counts[name] = len(found)
        for path, item, ancestors in found:
            item_id = name+"#"+pointer(path)
            rows.append({"item_id": item_id, "template_name": name, "path": list(path),
                         "trait_id": item.get("trait_id"), "index_id": item.get("index_id", item.get("id")),
                         "ancestor_trait_ids": list(ancestors), "name_cn": item.get("name_cn", ""),
                         "semantic": semantic})
    if len({r["item_id"] for r in rows}) != len(rows):
        raise ValueError("duplicate_catalog_item_identity")
    return {"schema_version": REGISTRY_SCHEMA, "scope": SCOPE, "template_hashes": hashes,
            "template_count": 16, "item_count": len(rows), "template_item_counts": counts, "items": rows}


def build_item_registry(catalog, model_bindings, item_rule_bindings=None):
    """Bind only reviewed, explicit health condition outputs; no fuzzy routing."""
    registry = copy.deepcopy(catalog)
    selected = set()
    rule_bindings = item_rule_bindings or {}
    consumed_rules = set()
    for item in registry["items"]:
        condition = item["trait_id"] if item["template_name"] == "健康风险" else None
        item["adapter_id"] = "not_registered"
        item["readiness"] = "no_reviewed_item_model"
        if item["item_id"] in rule_bindings:
            binding = rule_bindings[item["item_id"]]
            kinds = {"cpic_gene_result":{"drug_response"}, "monogenic_variant_panel":{"monogenic_risk"},
                     "genotype_table":{"trait","tendency","metabolism","preference"}}
            if item["semantic"] not in kinds.get(binding.get("rule_kind"),set()):
                raise ValueError("item_rule_kind_semantic_mismatch")
            digest=binding.get("rule_file_sha256")
            if not isinstance(digest,str) or len(digest)!=64 or any(c not in "0123456789abcdef" for c in digest):
                raise ValueError("invalid_bound_rule_hash")
            if not binding.get("rule_id") or not binding.get("input_key"):
                raise ValueError("explicit_rule_and_input_binding_required")
            item.update(adapter_id="prepared_non_pgs_result",readiness="registered_research_rule",binding=copy.deepcopy(binding))
            consumed_rules.add(item["item_id"])
        if condition in model_bindings:
            if condition in selected:
                raise ValueError("duplicate_condition_target")
            selected.add(condition)
            binding = model_bindings[condition]
            digest = binding.get("model_file_sha256")
            if not isinstance(digest, str) or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
                raise ValueError("invalid_registered_model_hash")
            if not isinstance(binding.get("input_key"), str) or not binding["input_key"].strip():
                raise ValueError("invalid_registered_input_key")
            item.update(adapter_id="prepared_genetic_only_result", readiness="registered_research_model",
                        binding={"condition_id": condition, "model_file_sha256": binding["model_file_sha256"],
                                 "input_key": binding["input_key"]})
    if selected != set(model_bindings):
        raise ValueError("model_condition_not_in_current_health_template")
    if consumed_rules != set(rule_bindings):
        raise ValueError("rule_item_not_in_current_template_catalog")
    registry["template_aggregation"] = {name: {"method": "not_admitted",
        "reason": "no_validated_same_endpoint_aggregation_policy"} for name in DOMAINS}
    registry["allow_user_delivery"] = False
    return registry


def unavailable_item(item):
    semantic = item["semantic"]
    reason, explanation = "no_reviewed_item_model", "尚未接入该项目的位点、权重或判定规则，不能沿用旧分数和等级。"
    if semantic == "lab_indicator":
        reason = "no_genetic_indicator_model_not_a_lab_measurement"
        explanation = "尚未接入该指标的遗传预测模型，不从 DNA 推断本人的实际化验值。"
    elif semantic == "ancestry":
        reason = "no_bound_ancestry_or_haplogroup_model"
        explanation = "尚未接入该祖源或单倍群的专用模型；该项不是疾病风险。"
    elif semantic == "drug_response":
        reason = "no_bound_pharmacogenetic_interpretation_rule"
        explanation = "尚未接入该药物的基因型或单倍型解释规则，不生成药物风险或用药建议。"
    elif semantic == "gene_environment_interaction":
        reason = "no_bound_interaction_model_and_background_deferred"
        explanation = "个人生活背景本轮留空，该交互项目也尚未接入专用模型，不默认没有相关暴露。"
    elif semantic == "preference":
        explanation = "尚未接入该偏好的遗传预测模型；食物偏好不是食物安全性或疾病风险。"
    return {"schema_version": SCHEMA, "semantic": semantic, "status": "not_computed",
            "score": None, "score_measure": None, "score_unit": None, "level": None,
            "level_semantic": None, "risk": None, "absolute_risk": None,
            "raw_genetic_score_exact": None, "display_label": "暂未计算",
            "reason": reason, "explanation": explanation,
            "background_status": "deferred_by_request", "background_used_in_score": False,
            "allow_user_delivery": False}


def assess_item(item, row=None):
    result = unavailable_item(item)
    adapter = item["adapter_id"]
    if adapter == "not_registered":
        if row is not None:
            raise ValueError("unregistered_item_cannot_borrow_a_score")
        return result
    if adapter == "prepared_non_pgs_result":
        if row is None:
            result.update(status="input_unavailable",reason="registered_rule_has_no_bound_input",
                explanation="已接入该项目的专用规则，但本轮还没有经过核实的对应输入。")
            return result
        if row.get("item_id")!=item["item_id"] or row.get("semantic")!=item["semantic"] or any(
            row.get("provenance",{}).get(k)!=item["binding"][k] for k in ("rule_file_sha256","rule_id","input_key","rule_kind")):
            raise ValueError("item_rule_result_binding_mismatch")
        interpreted=row["result"]
        if any(interpreted.get(k) is not None for k in ("score","level","risk","absolute_risk")) or interpreted.get("allow_user_delivery") is not False:
            raise ValueError("non_pgs_category_must_not_masquerade_as_numeric_disease_risk")
        result.update(status=interpreted["status"],reason=interpreted["reason"],display_label=interpreted["display_label"],
            explanation=interpreted.get("explanation",interpreted["display_label"]),
            rule_interpretation=copy.deepcopy(interpreted),provenance=copy.deepcopy(row["provenance"]))
        return result
    if adapter != "prepared_genetic_only_result" or item["template_name"] != "健康风险" or item["semantic"] != "disease_risk":
        raise ValueError("unsupported_item_adapter_or_semantic")
    if row is None:
        result.update(status="input_unavailable", reason="registered_model_has_no_bound_input",
                      explanation="已登记模型，但本轮没有与此样本绑定的完整输入。")
        return result
    binding, provenance = item["binding"], row["provenance"]
    if binding["condition_id"] != item["trait_id"] or binding["condition_id"] != row["result"]["condition_id"] or any(
        provenance.get(k) != binding[k] for k in ("model_file_sha256", "input_key")):
        raise ValueError("item_result_model_binding_mismatch")
    assessment = make_assessment(row)
    result.update(status=assessment["status"], reason=assessment["reason"],
                  explanation=assessment["explanation"], display_label=assessment["display_label"],
                  model_id=assessment.get("model_id"), provenance=assessment["provenance"])
    exact = assessment["genetic_score"]
    if exact is not None:
        result.update(score=exact, score_measure="raw_weighted_genetic_sum", score_unit="model_specific",
                      raw_genetic_score_exact=exact)
    if assessment["reference_band"] is not None:
        percentile = row["result"]["comparison"]["percentile"]
        if isinstance(percentile, bool) or not isinstance(percentile, (int, float)) or not 0 <= percentile <= 100:
            raise ValueError("invalid_reference_percentile")
        result.update(score=percentile, score_measure="exploratory_reference_percentile", score_unit="percentile_0_100",
                      level=assessment["reference_band"], level_semantic="exploratory_genetic_reference_band",
                      reference_sha256=assessment["reference_sha256"])
    # Neither the reference band nor the raw sum is a current clinical risk.
    return result


def resolve(document, path):
    node = document
    for part in path:
        node = node[part]
    return node


def build_single_sample_report(templates, registry, private_round, sample_alias):
    catalog = build_item_catalog(templates)
    if registry.get("schema_version") != REGISTRY_SCHEMA or registry.get("scope") != SCOPE or registry.get("allow_user_delivery") is not False:
        raise ValueError("invalid_all_item_registry")
    if registry["template_hashes"] != catalog["template_hashes"]:
        raise ValueError("template_source_hash_mismatch")
    if any(registry.get(k) != catalog[k] for k in ("template_count", "item_count", "template_item_counts")):
        raise ValueError("registry_catalog_counts_mismatch")
    expected = {r["item_id"]: r for r in catalog["items"]}
    registered = {}
    for item in registry["items"]:
        key = item["item_id"]
        if key in registered or key not in expected:
            raise ValueError("extra_or_duplicate_registry_item")
        if any(item.get(k) != expected[key][k] for k in expected[key]):
            raise ValueError("item_identity_or_semantic_mismatch")
        registered[key] = item
    if set(registered) != set(expected):
        raise ValueError("registry_does_not_cover_every_leaf_item")
    if private_round.get("schema_version") != ROUND_SCHEMA or private_round.get("scope") != SCOPE:
        raise ValueError("invalid_genetic_round")
    selected = [row for row in private_round["results"] if row["private_sample_alias"] == sample_alias]
    rule_results = {}
    rule_targets = {i["item_id"] for i in registry["items"] if i["adapter_id"] == "prepared_non_pgs_result"}
    for row in private_round.get("item_results",[]):
        if row.get("private_sample_alias") != sample_alias: continue
        key=row.get("item_id")
        if key in rule_results or key not in rule_targets:
            raise ValueError("duplicate_or_unregistered_non_pgs_item_result")
        rule_results[key]=row
    if not selected and not rule_results:
        raise ValueError("selected_sample_not_in_bound_round")
    results = {}
    for row in selected:
        condition = row["result"]["condition_id"]
        if condition in results:
            raise ValueError("duplicate_sample_condition")
        results[condition] = row
    targets = {i["binding"]["condition_id"] for i in registry["items"] if i["adapter_id"] == "prepared_genetic_only_result"}
    if set(results) - targets:
        raise ValueError("sample_result_has_no_explicit_item_target")
    documents = {name: json.loads(raw) for name, raw in templates.items()}
    summaries = {}
    for name in DOMAINS:
        statuses, reasons = Counter(), Counter()
        scored = graded = total = 0
        for item in registry["items"]:
            if item["template_name"] != name:
                continue
            condition = item.get("binding", {}).get("condition_id")
            selected_row = rule_results.get(item["item_id"]) if item["adapter_id"]=="prepared_non_pgs_result" else (results.get(condition) if condition else None)
            assessment = assess_item(item, selected_row)
            node = resolve(documents[name+".json"], item["path"])
            node["level"] = None
            node["analysis"] = assessment["explanation"]
            node["assessment"] = {"item_id": item["item_id"], **assessment}
            statuses[assessment["status"]] += 1
            reasons[assessment["reason"]] += 1
            scored += assessment["score"] is not None
            graded += assessment["level"] is not None
            total += 1
        policy = registry["template_aggregation"].get(name)
        if not isinstance(policy, dict) or policy.get("method") != "not_admitted":
            raise ValueError("unvalidated_template_aggregation_policy")
        summaries[name] = {"item_count": total, "scored_item_count": scored, "graded_item_count": graded,
                           "status_counts": dict(statuses), "reason_counts": dict(reasons),
                           "score": None, "score_measure": None, "level": None, "risk": None,
                           "summary_reason": policy["reason"],
                           "summary_explanation": "缺少可验证的同尺度汇总依据，不把不同项目分数相加或取最高风险作为模板等级。"}
        documents[name+".json"]["report_summary"] = {**summaries[name], "schema_version": SCHEMA,
            "scope": SCOPE, "background_status": "deferred_by_request", "allow_user_delivery": False}
    technical = {"schema_version": SCHEMA, "scope": SCOPE, "sample_count": 1, "template_count": 16,
                 "item_count": catalog["item_count"], "items_with_assessment_contract": catalog["item_count"],
                 "scored_item_count": sum(s["scored_item_count"] for s in summaries.values()),
                 "graded_item_count": sum(s["graded_item_count"] for s in summaries.values()),
                 "template_item_counts": catalog["template_item_counts"],
                 "templates_with_admitted_aggregate_score": 0, "legacy_item_levels_remaining": 0,
                 "background_status": "deferred_by_request", "background_used_in_score": False,
                 "all_items_really_scored": all(s["scored_item_count"] == s["item_count"] for s in summaries.values()),
                 "all_items_really_graded": all(s["graded_item_count"] == s["item_count"] for s in summaries.values()),
                 "sample_identifiers_included": False, "individual_scores_or_percentiles_included": False,
                 "individual_band_labels_included": False, "genotypes_included": False,
                 "current_clinical_risk_generated": False, "allow_user_delivery": False}
    return documents, summaries, technical


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--templates-directory", required=True, type=Path)
    parser.add_argument("--registry", required=True, type=Path)
    parser.add_argument("--round-private", required=True, type=Path)
    parser.add_argument("--round-private-sha256", required=True)
    parser.add_argument("--sample-alias", required=True)
    parser.add_argument("--output-directory", required=True, type=Path)
    args = parser.parse_args(argv)
    raw = args.round_private.read_bytes()
    if sha(raw) != args.round_private_sha256:
        raise ValueError("private_round_hash_mismatch")
    templates = {p.name: p.read_bytes() for p in args.templates_directory.glob("*.json")}
    documents, summaries, technical = build_single_sample_report(templates, json.loads(args.registry.read_text()),
                                                               json.loads(raw), args.sample_alias)
    os.umask(0o077)
    args.output_directory.mkdir(mode=0o700, parents=True, exist_ok=False)
    manifest = {"schema_version": SCHEMA, "scope": SCOPE, "private_sample_alias": args.sample_alias,
                "round_private_sha256": sha(raw), "registry_sha256": sha(args.registry.read_bytes()),
                "source_template_hashes": {name: sha(data) for name, data in templates.items()},
                "output_files": {}, "allow_user_delivery": False}
    for name, data in documents.items():
        path = args.output_directory/name
        _atomic_write(path, data)
        manifest["output_files"][name] = sha(path.read_bytes())
    _atomic_write(args.output_directory/"report.private.json", {"private_sample_alias": args.sample_alias,
        "schema_version": SCHEMA, "scope": SCOPE, "templates": documents, "template_summaries": summaries,
        "background_status": "deferred_by_request", "allow_user_delivery": False})
    _atomic_write(args.output_directory/"manifest.private.json", manifest)
    _atomic_write(args.output_directory/"technical.summary.json", technical)
    print(json.dumps(technical, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()

# New independent reassessment route. The original strict adapter above is unchanged.
def build_reassessment(templates, evidence, marker_results=None, company_references=None):
    """Keep observed indices, detection counts and source-only references separate.

    This route does not manufacture clinical risk or a cross-endpoint template score.
    Caller pins the evidence hash and selected sample before invoking this function.
    """
    import math
    from decimal import Decimal
    from score_band_policy_v2 import band_index
    catalog = build_item_catalog(templates)
    alias = evidence.get('sample_alias')
    digest = evidence.get('source_sha256')
    if not alias or not isinstance(digest, str) or len(digest) != 64:
        raise ValueError('sample_bound_evidence_and_hash_required')
    rows = evidence.get('results', [])
    by_condition = {}
    for row in rows:
        cid = row['condition_id']
        if cid in by_condition:
            raise ValueError('duplicate_condition_evidence')
        by_condition[cid] = row
    markers = marker_results or {}
    references = company_references or {}
    ids = {i['item_id'] for i in catalog['items']}
    if set(markers) - ids or set(references) - ids:
        raise ValueError('unbound_marker_or_reference_item')
    documents = {name: json.loads(raw) for name, raw in templates.items()}
    flat = []
    for item in catalog['items']:
        a = unavailable_item(item)
        a.update(item_id=item['item_id'], sample_alias=alias, source_evidence_sha256=digest,
                 clinical_risk_score=None, clinical_risk_grade=None,
                 company_report_reference=None, component_scores=[])
        row = by_condition.get(item['trait_id']) if item['template_name'] in ('健康风险','遗传性疾病') else None
        if row:
            kind = row['score_kind']
            value = row.get('score')
            a.update(source_model=row.get('score_source'), measured_loci=row.get('qualified_calls'),
                     model_loci=row.get('panel_variants'), explanation=' '.join(row.get('explanations', [])),
                     score_kind=kind, evidence_provenance=copy.deepcopy(row.get('calculation', {})),
                     this_round_recomputed=row.get('this_round_recomputed',False))
            if kind in ('observed_full_model_index', 'observed_subset_index'):
                if item['template_name'] != '健康风险':
                    raise ValueError('PGS_index_requires_exact_health_endpoint')
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not 0 <= value <= 100:
                    raise ValueError('finite_0_100_observed_index_required')
                calc = row.get('calculation', {})
                if any(calc.get(k) != 0 for k in ('missing_loci_used','posterior_dosages_used','frequency_dosages_used')):
                    raise ValueError('filled_dosage_not_admitted')
                used, total = a['measured_loci'], a['model_loci']
                if not isinstance(used,int) or not isinstance(total,int) or not 0 < used <= total:
                    raise ValueError('observed_locus_counts_required')
                if kind == 'observed_full_model_index' and used != total:
                    raise ValueError('full_model_cannot_use_subset')
                exact = calc.get('index_exact_decimal', str(value))
                if abs(Decimal(exact) - Decimal(str(value))) > Decimal('0.00000001'):
                    raise ValueError('saved_index_precision_mismatch')
                band = band_index(exact)
                label = {'low':'低档','medium':'中档','high':'高档'}[band]
                a.update(status='scored_observed_genetic_index', score=value,
                         score_measure=kind, score_unit='observed_genetic_index_0_100',
                         level=band, level_semantic='configured_genetic_index_band_not_clinical_risk',
                         display_label=label, reason='sample_bound_observed_index',
                         raw_genetic_score_exact=calc.get('raw_score_exact_decimal'),
                         full_model_complete=(used==total), clinical_thresholds_validated=False)
            elif kind in ('pathogenic_allele_dosage','candidate_allele_dosage'):
                if item['template_name'] != '遗传性疾病' or isinstance(value,bool) or not isinstance(value,int) or value < 0:
                    raise ValueError('nonnegative_detection_count_required')
                a.update(status='observed_variant_count', score=value, score_measure=kind,
                         score_unit='detected_allele_copies', display_label=row['grade'],
                         reason='variant_count_not_current_disease_risk')
            elif kind == 'HTT_repeat_count':
                if item['trait_id'] != 'huntingtons_disease' or isinstance(value,bool) or not isinstance(value,int) or value < 0:
                    raise ValueError('condition_bound_repeat_count_required')
                a.update(status='observed_repeat_count', score=value, score_measure=kind,
                         score_unit='repeat_count', display_label=row['grade'], reason='special_assay_repeat_result')
            elif kind == 'subtype_score_count':
                components = copy.deepcopy(row['subtype_scores'])
                for component in components:
                    if component['score_kind'] not in ('observed_full_model_index','observed_subset_index'):
                        raise ValueError('observed_subtype_index_required')
                    if not isinstance(component['score'],(int,float)) or not math.isfinite(component['score']) or not 0<=component['score']<=100:
                        raise ValueError('invalid_subtype_score')
                    calc=component.get('calculation',{})
                    if any(calc.get(k)!=0 for k in ('missing_loci_used','posterior_dosages_used','frequency_dosages_used')):
                        raise ValueError('filled_subtype_dosage_not_admitted')
                a.update(status='component_scores_available', component_scores=components,
                         display_label='各亚型分别评分', reason='no_admitted_cross_subtype_aggregate')
            elif kind == 'assay_completion_percent':
                a.update(status='input_unavailable', assay_completion_percent=value,
                         display_label='专项检测缺测', reason='assay_completion_is_not_disease_score')
            else:
                raise ValueError('unsupported_numeric_evidence_kind')
        if item['item_id'] in markers:
            if row is not None:
                raise ValueError('marker_cannot_override_disease_evidence')
            m = markers[item['item_id']]
            if m.get('sample_alias') != alias:
                raise ValueError('marker_sample_mismatch')
            if m.get('semantic') != item['semantic'] or item['template_name'] in ('健康风险','遗传性疾病','药物指南'):
                raise ValueError('marker_semantic_mismatch')
            if m.get('status') == 'interpreted_research_only' and m.get('qc_pass') is True:
                dose = m['allele_dosage']
                if isinstance(dose,bool) or dose not in (0,1,2):
                    raise ValueError('diploid_marker_dosage_required')
                a.update(status='interpreted_observed_marker', score=dose, score_measure='marker_allele_dosage',
                         score_unit='specified_marker_allele_copies_0_2', display_label=m['display_label'],
                         explanation=m['display_label']+'。'+m['limitations'], reason='reviewed_marker_component',
                         marker=copy.deepcopy(m), full_model_complete=False)
            else:
                a.update(status='input_unavailable', display_label='位点输入未通过核验',
                         reason=m.get('reason','marker_QC_failed'))
        if item['item_id'] in references:
            ref = references[item['item_id']]
            if ref.get('sample_alias') != alias:
                raise ValueError('reference_cannot_cross_sample')
            a['company_report_reference'] = copy.deepcopy(ref)
            if a['status'] == 'not_computed':
                a.update(status='company_report_reference_only', display_label='原报告结果，仅供对照',
                         reason='company_result_not_recomputed_score',
                         explanation='原报告：'+ref['reported_result']+'；未据此反推分数或等级。')
        if a.get('risk') is not None or a.get('absolute_risk') is not None:
            raise ValueError('clinical_risk_not_admitted')
        node = resolve(documents[item['template_name']+'.json'], item['path'])
        # Remove synthetic legacy levels and use the new assessment contract only.
        node['level'] = None
        node['analysis'] = a['explanation']
        node['assessment'] = a
        flat.append({**item, **a})
    summaries = {}
    for name in DOMAINS:
        group = [r for r in flat if r['template_name']==name]
        summaries[name] = {'item_count':len(group), 'numeric_item_count':sum(r['score'] is not None for r in group),
            'genetic_index_count':sum(r['status']=='scored_observed_genetic_index' for r in group),
            'genetic_index_band_counts':dict(Counter(r['level'] for r in group if r['level'] is not None)),
            'marker_component_count':sum(r['status']=='interpreted_observed_marker' for r in group),
            'company_reference_count':sum(r['company_report_reference'] is not None for r in group),
            'status_counts':dict(Counter(r['status'] for r in group)),
            'score':None, 'risk':None, 'level':None,
            'summary_reason':'different_endpoints_no_cross_item_risk_average'}
        documents[name+'.json']['report_summary'] = summaries[name]
    technical = {'schema_version':'new-evidence-reassessment-v2', 'sample_alias':alias,
        'template_count':16, 'item_count':len(flat), 'source_template_hashes':catalog['template_hashes'],
        'numeric_item_count':sum(r['score'] is not None for r in flat),
        'genetic_index_count':sum(r['status']=='scored_observed_genetic_index' for r in flat),
        'marker_component_count':sum(r['status']=='interpreted_observed_marker' for r in flat),
        'detection_count_items':sum(r['status']=='observed_variant_count' for r in flat),
        'repeat_count_items':sum(r['status']=='observed_repeat_count' for r in flat),
        'subtype_parent_items':sum(r['status']=='component_scores_available' for r in flat),
        'subtype_indices':sum(len(r['component_scores']) for r in flat),
        'company_reference_count':sum(r['company_report_reference'] is not None for r in flat),
        'clinical_risk_generated':False, 'background_used':False,
        'template_aggregate_scores_generated':False, 'all_items_numerically_scored':all(r['score'] is not None for r in flat)}
    return documents, summaries, technical, flat
