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


def apply_genetic_component_batch(documents, catalog, plan, batch, reviewed_bindings, plan_sha256):
    """Add exact quantitative-trait components, never present them as lab tests.

    Only pre-reviewed item identities are admitted. Blood measurements stay null;
    index bands are positions in the observed-weight theoretical interval only.
    """
    import math
    from decimal import Decimal, localcontext
    from score_band_policy_v2 import band_index
    if batch.get('sample_alias') != 'RESEARCH_01' or batch.get('binding_manifest_sha256') != plan_sha256:
        raise ValueError('controlled_sample_and_frozen_plan_hash_required')
    if not batch.get('source_manifest_matches_prior') or batch.get('source_BAM_stat_unchanged') is not True:
        raise ValueError('sample_continuity_and_unmodified_source_required')
    if batch.get('reference_stat_unchanged') is not True:
        raise ValueError('reference_continuity_required')
    if batch.get('missing_loci_used') != 0 or batch.get('actual_lab_values_generated') is not False:
        raise ValueError('measured_only_no_actual_lab_inference_required')
    if plan['template_hashes'] != catalog['template_hashes']:
        raise ValueError('template_hash_mismatch')
    allowed = {i['item_id']:i for i in catalog['items']}
    models = {m['pgs_id']:m for m in plan['models']}
    observed = {}
    for r in batch['results']:
        if r['pgs_id'] in observed or r['pgs_id'] not in models:
            raise ValueError('unexpected_or_duplicate_model_output')
        observed[r['pgs_id']] = r
    if set(observed) != set(models):
        raise ValueError('complete_fixed_model_batch_required')
    out = copy.deepcopy(documents)
    additions = []
    for item_id,b in reviewed_bindings.items():
        if item_id not in allowed:
            raise ValueError('unknown_component_item_identity')
        item = allowed[item_id]
        if item['template_name'] not in ('体检分析助手','遗传倾向','遗传特征','皮肤特性','运动基因','营养代谢','感染抗性','研究项目'):
            raise ValueError('component_cannot_become_drug_ancestry_or_interaction')
        model = models[b['pgs_id']]
        r = observed[b['pgs_id']]
        if r.get('sample_alias') != batch['sample_alias']:
            raise ValueError('model_output_sample_mismatch')
        if b['source_sha256'] != model['source_sha256'] or r['source_sha256'] != model['source_sha256']:
            raise ValueError('component_source_weight_hash_mismatch')
        if b['source_endpoint'] != model['source_endpoint']:
            raise ValueError('component_endpoint_mismatch')
        node = resolve(out[item['template_name']+'.json'], item['path'])
        previous = node['assessment']
        if previous['item_id'] != item_id or previous.get('sample_alias') != batch['sample_alias']:
            raise ValueError('target_item_or_sample_mismatch')
        if previous.get('score') is not None:
            raise ValueError('existing_numeric_result_not_overwritten')
        if r.get('score') is None:
            continue
        if r['score_kind'] not in ('observed_full_model_index','observed_subset_index'):
            raise ValueError('weighted_index_required_not_raw_or_detection_count')
        if not isinstance(r['score'],(int,float)) or isinstance(r['score'],bool) or not math.isfinite(r['score']) or not 0<=r['score']<=100:
            raise ValueError('finite_component_index_required')
        if any(r.get(k)!=0 for k in ('missing_loci_used','posterior_dosages_used','frequency_dosages_used')):
            raise ValueError('no_frequency_or_posterior_fill')
        used,total=r['observed_loci'],r['source_loci']
        if type(used) is not int or type(total) is not int or not 0<used<=total or total!=model['source_row_count']:
            raise ValueError('source_row_count_mismatch')
        if (r['score_kind']=='observed_full_model_index') != (used==total):
            raise ValueError('complete_model_kind_must_match_coverage')
        if r.get('independent_reverse_sum_passed') is not True:
            raise ValueError('independent_exact_sum_required')
        original = Decimal(r['index_exact_decimal'])
        if not original.is_finite() or not 0<=original<=100:
            raise ValueError('exact_decimal_index_out_of_range')
        if abs(original-Decimal(str(r['score'])))>Decimal('0.00000001'):
            raise ValueError('component_index_precision_mismatch')
        direction=b['axis_direction']
        if direction not in ('forward','reverse'):
            raise ValueError('reviewed_axis_direction_required')
        if direction=='reverse' and (b['pgs_id']!='PGS000336' or item['trait_id']!='morning_person'):
            raise ValueError('unreviewed_reverse_axis')
        with localcontext() as ctx:
            ctx.prec=500;value=100-original if direction=='reverse' else original
        band=band_index(value);label={'low':'低档','medium':'中档','high':'高档'}[band]
        text=f"使用{b['pgs_id']}的原始权重，合格实测{used}/{total}个位点；遗传组成指数为{float(value):.6f}，按50／70界限为{label}。"
        if used<total:text+='这是已测位点子集指数，不是完整模型分数；缺失位点和未核实链方向的位点未填入剂量。'
        if direction=='reverse':text+='该项目是已核实的晨型方向，使用100减去源模型的晚型指数；位点权重未改。'
        if item['template_name']=='体检分析助手':text+='该数值只表示对应指标的遗传组成，不是本人当前化验值，也不使用化验参考区间判断正常或异常。'
        else:text+='该数值只表示对应性状的遗传组成，不等于本人实际表现或疾病概率。'
        a=copy.deepcopy(previous)
        a.update(status='scored_observed_genetic_component',score=float(value),score_measure=r['score_kind']+'_genetic_component',
                 score_unit='genetic_component_index_0_100',score_kind='weighted_genetic_component_index',
                 level=band,level_semantic='genetic_component_index_band_not_disease_risk',display_label=label+'遗传组成指数',
                 reason='exact_quantitative_endpoint_observed_weights',explanation=text,
                 source_model=b['pgs_id'],source_endpoint=b['source_endpoint'],source_file_sha256=b['source_sha256'],
                 measured_loci=used,model_loci=total,full_model_complete=(used==total),this_round_recomputed=True,
                 raw_genetic_score_exact=r['raw_score_exact_decimal'],index_exact_decimal=str(value),source_index_exact_decimal=r['index_exact_decimal'],
                 axis_direction=direction,actual_lab_value=None,clinical_risk_score=None,clinical_risk_grade=None,
                 risk=None,absolute_risk=None,clinical_thresholds_validated=False,background_used_in_score=False,
                 missing_loci_used=0,posterior_dosages_used=0,frequency_dosages_used=0,
                 calculation=copy.deepcopy(r),binding_review=copy.deepcopy(b))
        node.update(level=None,analysis=text,assessment=a)
        if item['template_name']=='体检分析助手':
            node['actual_measurement_unit']=node.get('unit');node['unit']='遗传组成指数（0–100）'
        additions.append({'item_id':item_id,'template_name':item['template_name'],'name_cn':item['name_cn'],**a})
    return out,additions


def apply_same_endpoint_aliases(documents,catalog,alias_pairs):
    """Explicitly reuse the same endpoint on another display; never fuzzy match."""
    approved={('健康风险','melanoma','皮肤特性','melanoma_risk'),
              ('健康风险','dyslexia','研究项目','research_dyslexia_genetic_risk')}
    out=copy.deepcopy(documents);added=[]
    for source_id,target_id in alias_pairs:
        source=next(i for i in catalog['items'] if i['item_id']==source_id)
        target=next(i for i in catalog['items'] if i['item_id']==target_id)
        if (source['template_name'],source['trait_id'],target['template_name'],target['trait_id']) not in approved:
            raise ValueError('unreviewed_endpoint_alias')
        a=copy.deepcopy(resolve(out[source['template_name']+'.json'],source['path'])['assessment'])
        n=resolve(out[target['template_name']+'.json'],target['path'])
        if a['status']!='scored_observed_genetic_index' or n['assessment']['score'] is not None:
            raise ValueError('computed_source_and_empty_exact_alias_required')
        if a['sample_alias']!=n['assessment']['sample_alias']:
            raise ValueError('alias_sample_mismatch')
        a.update(item_id=target_id,semantic=target['semantic'],status='scored_same_endpoint_component',
                 level_semantic='genetic_component_index_band_not_disease_risk',
                 reason='same_endpoint_explicit_source_reuse',score_unit='genetic_component_index_0_100',
                 source_item_id=source_id,display_label=a['display_label']+'遗传组成指数',
                 explanation=a['explanation']+' 本条与健康风险中的同一遗传端点共用计算结果，不是另一个独立模型或新的临床判断。')
        n.update(level=None,analysis=a['explanation'],assessment=a)
        added.append({'item_id':target_id,'template_name':target['template_name'],'name_cn':target['name_cn'],**a})
    return out,added


def apply_pdf_marker_components(documents, catalog, plan, batch, plan_sha256):
    """Recompute explicit allele counts or a published numeric component.

    Allele counts never reconstruct undisclosed commercial weights/percentiles.
    Missing markers are omitted, not assigned zero; completeness is explicit.
    """
    import math
    from decimal import Decimal
    if batch.get('sample_alias')!='RESEARCH_01' or batch.get('plan_sha256')!=plan_sha256:
        raise ValueError('PDF_sample_or_plan_mismatch')
    if batch.get('source_BAM_stat_unchanged') is not True or batch.get('reference_stat_unchanged') is not True:
        raise ValueError('PDF_source_changed')
    if batch.get('missing_fill_used') is not False or batch.get('clinical_risk_generated') is not False or batch.get('actual_measurements_generated') is not False:
        raise ValueError('PDF_count_cannot_be_filled_or_clinical')
    if plan.get('template_hashes')!=catalog['template_hashes']:
        raise ValueError('PDF_template_hash_mismatch')
    if len({r['rule_id'] for r in plan['rules']})!=len(plan['rules']):
        raise ValueError('duplicate_PDF_rule')
    calls={}
    for m in batch['calls']:
        if m['rsid'] in calls:raise ValueError('duplicate_PDF_marker_call')
        if m.get('sample_alias')!=batch['sample_alias']:raise ValueError('PDF_marker_sample_mismatch')
        calls[m['rsid']]=m
    allowed={i['item_id']:i for i in catalog['items']};out=copy.deepcopy(documents);added=[];components=[];bound=set()
    for rule in plan['rules']:
        if rule['method'] not in ('specified_report_allele_count','published_additive_trait_component'):
            raise ValueError('unsupported_PDF_numeric_method')
        if len({m['rsid'] for m in rule['markers']})!=len(rule['markers']) or not rule['markers']:
            raise ValueError('PDF_unique_markers_required')
        if rule['original_commercial_weights_recovered'] or rule['original_commercial_percentiles_recovered']:
            raise ValueError('undisclosed_commercial_algorithm_not_recovered')
        terms=[];missing=[]
        for marker in rule['markers']:
            if marker.get('genome_build')!='GRCh38' or marker['counted_allele'] not in marker['alleles']:
                raise ValueError('PDF_placement_or_count_allele_invalid')
            m=calls.get(marker['rsid'])
            if marker['strand_ambiguous']:missing.append({'rsid':marker['rsid'],'reason':'unconfirmed_palindromic_strand'});continue
            if m is None:missing.append({'rsid':marker['rsid'],'reason':'not_called'});continue
            if (m.get('genome_build'),m.get('chromosome'),m.get('position'),m.get('reference'))!=('GRCh38',marker['chromosome'],marker['position'],marker['reference']):
                raise ValueError('PDF_call_placement_mismatch')
            if m.get('qc_pass') is not True or m.get('filter')!='PASS' or type(m.get('depth')) is not int or m['depth']<10 or not isinstance(m.get('gq'),(int,float)) or isinstance(m['gq'],bool) or not math.isfinite(m['gq']) or m['gq']<20:
                missing.append({'rsid':marker['rsid'],'reason':'QC_failed'});continue
            if not isinstance(m.get('alleles'),list) or len(m['alleles'])!=2 or any(a not in marker['alleles'] for a in m['alleles']):
                raise ValueError('PDF_diploid_alleles_invalid')
            terms.append({'rsid':marker['rsid'],'counted_allele':marker['counted_allele'],'dosage':m['alleles'].count(marker['counted_allele']),'depth':m['depth'],'gq':m['gq']})
        used,total=len(terms),len(rule['markers']);count=sum(t['dosage'] for t in terms) if terms else None
        score=count;unit='specified_report_allele_copies';method='complete_specified_allele_count' if used==total else 'partial_specified_allele_count'
        if rule['method']=='published_additive_trait_component':
            if rule['rule_id']!='CASR_CALCIUM' or total!=1 or rule['markers'][0]['rsid']!='rs17251221' or rule['markers'][0]['counted_allele']!='G' or rule['numeric_coefficient']!={'rs17251221':'0.015'}:
                raise ValueError('unreviewed_PDF_numeric_coefficient')
            score=float(Decimal('0.015')*Decimal(count)) if count is not None else None;unit='mmol_per_L_genetic_association_delta';method='published_additive_trait_component'
        component={'rule_id':rule['rule_id'],'report_project':rule['report_project'],'sample_alias':batch['sample_alias'],'score':score,'score_unit':unit,'score_measure':method,'measured_loci':used,'model_loci':total,'full_marker_set_complete':used==total,'terms':terms,'missing_markers':missing,'formula':rule['formula'],'source_report_sha256':rule['source_report_sha256'],'source_pages':rule['source_pages'],'primary_source_url':rule.get('primary_source_url'),'full_trait_score':None,'commercial_percentile':None,'clinical_risk':None,'actual_lab_value':None,'genetic_association_delta_exact':str(Decimal('0.015')*Decimal(count)) if rule['rule_id']=='CASR_CALCIUM' and count is not None else None}
        components.append(component)
        for item_id in rule['item_bindings']:
            if item_id in bound or item_id not in allowed:raise ValueError('duplicate_or_unknown_PDF_binding')
            bound.add(item_id);item=allowed[item_id]
            if item['template_name'] not in ('营养代谢','运动基因','遗传特征','皮肤特性'):
                raise ValueError('PDF_component_endpoint_not_admitted')
            node=resolve(out[item['template_name']+'.json'],item['path']);a=copy.deepcopy(node['assessment'])
            if a['sample_alias']!=batch['sample_alias'] or a['item_id']!=item_id or a['score'] is not None:
                raise ValueError('PDF_target_existing_result_or_sample_mismatch')
            if score is None:continue
            text=f"PDF的‘{rule['report_project']}’提供相关位点线索。本次重新检测同一研究样本，{used}/{total}个报告位点通过核对；指定等位基因份数合计为{count}，公式为各位点指定等位基因份数相加。"
            if used<total:text+='这是合格已测位点的部分计数，未测或链方向未核实的位点没有按0填入。'
            text+='该数值是位点计数，不是商业报告原始加权分、百分位、完整性状分或疾病风险；不同项目的份数不可比较高低。'
            if item['template_name']=='营养代谢':text+='不据此判定营养缺乏或补充剂需求量。'
            if rule['rule_id']=='CYP1A2':text+='该位点涉及酶诱导性，吸烟和药物等会改变代谢表现；背景留空，不直接给本人快慢代谢结论。'
            if rule['rule_id']=='HIF1A':text+='来源研究存在年龄与基因型交互，不能据此推定所有年龄人群的训练效果。'
            if rule['rule_id']=='ABCC11_BODY_ODOR':text+='计数对象是基因组正链C等位基因；这一位点涉及腋下气味前体分泌，但不等于实际气味强弱或疾病诊断。'
            a.update(status='observed_PDF_marker_component',score=score,score_measure=method,score_unit=unit,level=None,level_semantic='allele_count_not_trait_or_disease_grade',display_label=f'{count}份指定等位基因（{used}/{total}位点）',reason='PDF_marker_components_recomputed_not_company_score',explanation=text,source_model=rule['rule_id'],source_file_sha256=rule['source_report_sha256'],measured_loci=used,model_loci=total,full_marker_set_complete=used==total,full_model_complete=False,full_trait_score=None,commercial_percentile=None,original_commercial_weights_recovered=False,this_round_recomputed=True,clinical_thresholds_validated=False,background_used_in_score=False,risk=None,absolute_risk=None,clinical_risk_score=None,clinical_risk_grade=None,actual_lab_value=None,calculation=copy.deepcopy(component),binding_review=copy.deepcopy(rule))
            node.update(level=None,analysis=text,assessment=a);added.append({**item,**a})
    return out,added,components


def apply_remaining_weighted_batch(documents, catalog, plan, batch, plan_sha256):
    """Add only explicitly reviewed remaining quantitative genetic endpoints.

    Shared models may populate several exact display aliases, but no average
    across analytes or conditions is a person's overall disease risk.
    """
    if plan.get('schema_version')!='remaining-weighted-component-plan-v5' or plan.get('model_selection_before_patient_scoring') is not True or plan.get('endpoint_reviewed') is not True:
        raise ValueError('frozen_endpoint_review_required')
    lab={22:'PGS000188',24:'PGS000183',25:'PGS000173',26:'PGS000178',27:'PGS000166',28:'PGS000164',38:'PGS000185',48:'PGS000697',49:'PGS004209',56:'PGS000701',57:'PGS000303'}
    traits={('遗传倾向','gfr_baseline'):'PGS000303',('遗传倾向','bone_density_baseline'):'PGS005206',('遗传特征','bone_density'):'PGS005206',('运动基因','bone_density_genetics'):'PGS005206',('遗传倾向','resting_heart_rate'):'PGS000300',('遗传特征','resting_heart_rate'):'PGS000300',('遗传倾向','whr_tendency'):'PGS002624',('遗传特征','whr_tendency'):'PGS002624',('遗传倾向','vital_capacity'):'PGS002595',('遗传特征','vital_capacity'):'PGS002595',('运动基因','vital_capacity_potential'):'PGS002595',('遗传倾向','skin_color_depth'):'PGS001897',('遗传特征','skin_color'):'PGS001897',('皮肤特性','skin_tone_genetic'):'PGS001897',('皮肤特性','psoriasis_risk'):'PGS002293',('皮肤特性','atopic_dermatitis'):'PGS004587',('皮肤特性','vitiligo_predisposition'):'PGS001536',('遗传特征','myopia_tendency'):'PGS019957'}
    items={i['item_id']:i for i in catalog['items']};models={m['pgs_id']:m for m in plan['models']}
    bindings=plan['item_bindings']
    for item_id,binding in bindings.items():
        if item_id not in items:raise ValueError('unknown_remaining_endpoint')
        item=items[item_id];expected=lab.get(item['index_id']) if item['template_name']=='体检分析助手' else traits.get((item['template_name'],item['trait_id']))
        if expected is None or binding['pgs_id']!=expected or binding.get('endpoint_reviewed') is not True or not binding.get('endpoint_review_note'):
            raise ValueError('unreviewed_or_wrong_remaining_endpoint')
        if binding.get('axis_direction')!='forward' or binding.get('source_validation_is_project_validation') is not False:
            raise ValueError('no_axis_guess_or_validation_transfer')
    out,added=apply_genetic_component_batch(documents,catalog,plan,batch,bindings,plan_sha256)
    for r in added:
        item=items[r['item_id']];node=resolve(out[item['template_name']+'.json'],item['path']);a=node['assessment'];model=models[a['source_model']]
        a['source_ancestry_evaluation']=model.get('evaluation_ancestries','not reported')
        a['source_publication_doi']=model.get('publication_doi')
        a['endpoint_review_note']=bindings[r['item_id']]['endpoint_review_note']
        a['current_trait_measurement']=None;a['population_percentile']=None;a['source_validation_is_project_validation']=False
        a['this_round']='remaining_weighted_components_v5';a['explanation']+=' 原始权重及效应等位基因未改；该分档只是实测权重区间内的工程分档，未按参考人群校准为个人风险。'
        if a['source_model']=='PGS000701':a['explanation']+='源模型是血清尿素；尿素与尿素氮采用正比例单位关系，因此标准化遗传指数保持不变。本轮不生成尿素氮化验浓度，也不声称源模型直接训练于尿素氮端点。'
        if a['source_model']=='PGS001536':a['explanation']+='源模型含随访时间端点，本轮不推断是否已患病、发病时间或年龄。'
        if a['source_model']=='PGS005206':a['explanation']+='不推算实际骨密度，也不把这一指数直接解释为骨折或骨质疏松等级。'
        if a['source_model']=='PGS001897':a['explanation']+='不推定本人肤色类别，也不据此推断种族、祖源或族群。'
        if a['source_model']=='PGS002595':a['explanation']+='模型端点为用力肺活量FVC，不等于FEV1/FVC或最大摄氧量。'
        node['analysis']=a['explanation'];r.update(a)
    return out,added
