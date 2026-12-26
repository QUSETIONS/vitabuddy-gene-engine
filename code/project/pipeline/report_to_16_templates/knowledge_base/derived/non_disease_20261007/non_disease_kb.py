"""Read-only non-disease evidence lookup and existing non-PGS adapter access."""
from pathlib import Path
import json,hashlib,sys,argparse
HERE=Path(__file__).resolve().parent
RUNTIME=HERE.parents[2]/'wgs_phase1_pipeline'
# HERE parents[2] is report_to_16_templates.
sys.path.insert(0,str(RUNTIME))
from non_pgs_rule_engine_v1 import interpret_genotype_rule,interpret_cpic_gene_results,result
from single_sample_all_templates_v1 import build_item_catalog,build_item_registry


def load():
    return json.loads((HERE/'knowledge_base.json').read_text())


def lookup(item_id):
    kb=load();found=[r for r in kb['item_crosswalk'] if r['item_id']==item_id]
    if len(found)!=1:raise ValueError('exact_template_item_id_required')
    item=found[0];ids=set(item['knowledge_entry_ids'])
    return {'item':item,'evidence_entries':[e for e in kb['entries'] if e['entry_id'] in ids],'patient_values_included':False}


def interpret(item_id, *, calls=None, gene_results=None):
    item=lookup(item_id)['item']
    if item['genotype_rule_ids']:
        lib=json.loads((HERE/'marker_rules.json').read_text());rid=item['genotype_rule_ids'][0]
        rule=next(r for r in lib['rules'] if r['rule_id']==rid)
        out=interpret_genotype_rule(rule,calls or [])
        out.update(endpoint_scope='marker_component_not_complete_phenotype',limitations=rule['limitations'])
    elif item.get('cpic_link') and item['cpic_link']['rule_ids']:
        lib=json.loads((HERE/'cpic_rules.json').read_text());ids=item['cpic_link']['rule_ids']
        if len(ids)!=1:raise ValueError('explicit_CPiC_rule_selection_required')
        rule=next(r for r in lib['rules'] if r['rule_id']==ids[0])
        out=interpret_cpic_gene_results(rule,gene_results or [],lib['recommendations'])
    else:
        out=result('not_computed','本轮仅有资料或尚缺对应规则','no_reviewed_executable_non_disease_rule')
    out.update(semantic=item['semantic'],item_id=item_id)
    return out


def adapter_bindings():
    bindings={}
    for filename in ('marker_rules.json','cpic_rules.json'):
        raw=(HERE/filename).read_bytes();lib=json.loads(raw);h=hashlib.sha256(raw).hexdigest();rules={r['rule_id']:r for r in lib['rules']}
        for item_id,binding in lib['item_bindings'].items():
            if not binding['rule_ids']:continue
            if len(binding['rule_ids'])!=1:raise ValueError('exact_single_rule_binding_required')
            rid=binding['rule_ids'][0]
            bindings[item_id]={'rule_id':rid,'rule_kind':rules[rid]['kind'],'input_key':rid,'rule_file_sha256':h}
    return bindings


def register_for_current_templates(directory, model_bindings=None, existing_item_rule_bindings=None):
    catalog=build_item_catalog({p.name:p.read_bytes() for p in Path(directory).glob('*.json')})
    if catalog['template_hashes']!=load()['template_hashes']:raise ValueError('template_identity_changed_rebuild_required')
    bindings=dict(existing_item_rule_bindings or {})
    for item_id,binding in adapter_bindings().items():
        if item_id in bindings and bindings[item_id]!=binding:
            raise ValueError('existing_item_rule_conflict_requires_explicit_review')
        bindings[item_id]=binding
    return build_item_registry(catalog,model_bindings or {},bindings)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--item-id',required=True);p.add_argument('--calls-json',type=Path);p.add_argument('--gene-results-json',type=Path);a=p.parse_args()
    out=lookup(a.item_id)
    if a.calls_json or a.gene_results_json:
        out['assessment']=interpret(a.item_id,calls=json.loads(a.calls_json.read_text()) if a.calls_json else None,gene_results=json.loads(a.gene_results_json.read_text()) if a.gene_results_json else None)
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
