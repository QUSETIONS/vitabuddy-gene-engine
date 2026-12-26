"""Build a public, genotype-free local-review registry from the audited sources."""
from pathlib import Path
import argparse, hashlib, json

def build(audit, app):
    source=audit/'MODIFIED_FILE.json';draft=json.loads(source.read_text())
    repo=app.parent
    reports=json.loads((repo/'pipelines/genomics/backend-ingest/report-bundles/research-01-20261012/report.json').read_text())
    conditions={r['id']:r['name_cn'] for r in map(json.loads,(repo/'pipelines/genomics/family_history_kb/conditions.jsonl').read_text().splitlines())}
    bindings={'HBOC':['乳腺癌'],'LYNCH':['结直肠癌'],'FAP':['结直肠癌'],'MARFAN':['马凡综合征'],'ADPKD':['多囊肾'],
      'CF':['囊性纤维化'],'SCD':['镰状细胞贫血'],'FH':['家族性高胆固醇血症'],'HCM':['肥厚型心肌病'],
      'wilson_disease':['Wilson 病'],'pku':['苯丙酮尿症'],'mcc2d':['3-甲基巴豆酰基辅酶A羧化酶缺乏症'],
      '17_alpha_hydroxylase_deficiency':['17-α-羟化酶缺乏症'],'tufting_enteropathy':['先天性簇状肠病','簇绒肠病']}
    projects={k:[r['canonical_item_id'] for r in reports if r['name_cn'] in names and r['template_name'] in ['健康风险','遗传性疾病']] for k,names in bindings.items()}
    variants=[]
    for r in draft['variant_assertions']:
        if r['classification_normalized']=='trait_association':continue
        cid=r['canonical_condition_id']
        variants.append({'id':r['rule_id'],'conditionId':cid,'conditionName':conditions.get(cid,bindings.get(cid,[cid])[0]),'gene':r['gene'],
         'coordinate':r['coordinate'],'ref':r['ref'],'alt':r['alt'],'classification':r['classification_normalized'],
         'inheritance':r['inheritance'],'sourceUrl':r['source_url'],'targetIds':projects.get(cid,[]),
         'origin':r['origin'],'deliveryEnabled':False,'reviewOnly':True})
    markers=[]
    for rule in draft['marker_rules']:
        pointers={p for p,b in draft['marker_bindings'].items() if rule['rule_id'] in b['rule_ids']}
        ids=[r['canonical_item_id'] for r in reports if pointers.intersection(r.get('source_item_ids',[]))]
        chrom,pos,ref,alt=rule['variant_id'].split(':')
        markers.append({'id':rule['rule_id'],'concept':rule['canonical_concept'],'gene':rule['rule_id'].split(':')[0],
         'coordinate':'chr'+chrom+':'+pos,'ref':ref,'alt':alt,'labels':rule['genotype_labels'],
         'sourceUrl':rule['source']['publication_url'],'targetIds':ids,'sourceModel':'','deliveryEnabled':False})
    result={'schema':'VB_V4_LOCAL_REVIEW_REGISTRY_V1','sourceSha256':hashlib.sha256(source.read_bytes()).hexdigest(),
      'productionEnabled':False,'variants':variants,'combinations':draft['combination_genotype_rules'],'markers':markers,
      'conditionProjects':projects,'conditionNames':conditions,'sourceAssertionRecords':len(draft['variant_assertions']),
      'pharmacogeneticRuleCount':len(draft['pharmacogenetic_rules']),'drugInputPolicy':'verified_diplotype_required'}
    reviewed=app/'src/features/gene/model/geneV4ReviewedVariants.json'
    result['reviewedVariantExtensions']=json.loads(reviewed.read_text()) if reviewed.exists() else []
    out=app/'src/features/gene/model/geneV4Registry.json';out.write_text(json.dumps(result,ensure_ascii=False,separators=(',',':'))+'\n')
    print(f'V4_REGISTRY variants={len(variants)} combinations={len(result["combinations"])} marker_rules={len(markers)} production_enabled=0')
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--audit',required=True,type=Path);p.add_argument('--app',type=Path,default=Path(__file__).resolve().parents[1]);a=p.parse_args();build(a.audit,a.app)
