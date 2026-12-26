"""Verify public-source bytes and build a discovery ledger, never a readiness ledger."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
from collect_public_rule_assets_v1 import inspect_score
from run_research_scores_v1 import _atomic_write


def read(path):
    return json.loads(path.read_text())


def verify(root):
    receipts=list(root.rglob('*.receipt.json'))
    for sidecar in receipts:
        receipt=read(sidecar)
        asset=sidecar.with_name(sidecar.name.removesuffix('.receipt.json'))
        content=asset.read_bytes()
        if len(content)!=receipt['bytes'] or hashlib.sha256(content).hexdigest()!=receipt['sha256']:
            raise ValueError('source_receipt_mismatch:'+str(asset))
    manifest=read(root/'pharmcat/asset_manifest.json')
    tree=read(root/'pharmcat/release_tree.json')
    if tree['truncated'] or tree['sha']!=manifest['commit']:
        raise ValueError('fixed_PharmCAT_tree_identity_required')
    upstream={v['path']:v for v in tree['tree'] if v['type']=='blob'}
    for asset in manifest['assets']:
        if asset['status']!='downloaded':raise ValueError('PharmCAT_download_not_complete')
        content=(root/asset['path']).read_bytes()
        key=asset['path'].removeprefix('pharmcat/assets/')
        blob=hashlib.sha1(b'blob '+str(len(content)).encode()+b'\0'+content).hexdigest()
        if blob!=upstream[key]['sha']:raise ValueError('PharmCAT_upstream_blob_mismatch:'+key)
    health=read(root/'健康病种批量候选.json')
    new={c['pgs_id']:c for i in health['items'] for c in i['candidates']
         if c['file_status']=='new_source_downloaded_and_structurally_audited'}
    for c in new.values():
        audit=inspect_score(root/c['file'])
        if audit!=c['structural_audit'] or not audit['row_count_matches']:
            raise ValueError('PGS_full_file_audit_mismatch:'+c['pgs_id'])
    with (root/'pgs/pgs_all_metadata_scores.csv').open(encoding='utf-8-sig') as handle:
        metadata=list(csv.DictReader(handle))
    ids=[r['Polygenic Score (PGS) ID'] for r in metadata]
    if len(set(ids))!=len(ids) or len(ids)!=health['catalog_score_count']:
        raise ValueError('PGS_catalog_identity_mismatch')
    panels=read(root/'遗传病PanelApp批量检索.json')
    versions={}
    for item in panels['items']:
        for c in item['candidate_panels']:
            versions[c['id']]=c['version']
    for identity,version in versions.items():
        panel=read(root/'panelapp/panels'/f'{identity}.json')
        if str(panel['id'])!=str(identity) or panel['version']!=version:
            raise ValueError('PanelApp_version_mismatch')
    rls=read(root/'gap_repositories/rls/extracted_weights/RLS_216_来源与核查.json')
    rls_csv=root/'gap_repositories/rls/extracted_weights/RLS_216_原始位点权重_hg19.csv'
    with rls_csv.open(encoding='utf-8-sig') as handle: rows=list(csv.DictReader(handle))
    if len(rows)!=216 or hashlib.sha256(rls_csv.read_bytes()).hexdigest()!=rls['receipt']['CSV_sha256']:
        raise ValueError('RLS_extracted_CSV_mismatch')
    for row,variant in zip(rows,rls['variants']):
        if (row['uid']!=variant['source_uid'] or row['EA']!=variant['effect_allele']
            or row['OA']!=variant['other_allele'] or float(row['BETA']).hex()!=variant['source_beta_float64_hex']):
            raise ValueError('RLS_native_direction_or_double_precision_mismatch')
    dyslexia=list((root/'gap_repositories/dyslexia').glob('top_10K*'))
    dyslexia=[p for p in dyslexia if not p.name.endswith('.receipt.json')]
    if len(dyslexia)!=1:raise ValueError('one_public_dyslexia_table_required')
    lines=dyslexia[0].read_text().splitlines()
    if len(lines)!=10001:raise ValueError('dyslexia_public_10000_rows_required')
    gwas=read(root/'五个缺口病种GWAS来源.json')
    return {'public_asset_hash_receipts_verified':len(receipts),'PharmCAT_upstream_git_blobs_verified':len(manifest['assets']),
        'PGS_metadata_unique_scores':len(ids),'new_PGS_full_files_reaudited':len(new),
        'PanelApp_fixed_panel_versions_verified':len(versions),'RLS_original_weights_verified':len(rows),
        'dyslexia_public_top_variant_rows_verified':len(lines)-1,
        'curated_GWAS_association_rows_saved':sum(a.get('rows_saved',0) for i in gwas['items'] for a in i.get('association_assets',[])),
        'patient_data_read':False,'new_models_registered':0,'personal_scores_generated':0}


def finalize(root,inventory_path):
    verification=verify(root)
    inventory=read(inventory_path)
    findings={}
    for filename in ('健康病种批量候选.json','药物多来源批量检索.json','遗传病PanelApp批量检索.json','其他特征PGS批量检索.json'):
        for item in read(root/filename)['items']:
            if item['item_id'] in findings:raise ValueError('duplicate_discovery_item_identity')
            findings[item['item_id']]=item
    expected={i['item_id'] for i in inventory['items']}
    if set(findings)!=expected or len(expected)!=1177:raise ValueError('complete_unique_1177_discovery_scope_required')
    gwas={i['item_id']:i for i in read(root/'五个缺口病种GWAS来源.json')['items']}
    repos={i['condition']:i for i in read(root/'缺口病种公开仓库文件.json')['items']}
    rows=[]
    for item in inventory['items']:
        found=findings[item['item_id']];template=item['template_name']
        row={'项目身份':item['item_id'],'模板':template,'项目':item['name_cn'],'本轮来源':'','候选数量':0,
             '已下载或核对源文件':0,'匹配范围':'','下一步':''}
        if template=='健康风险' or template not in ('药物指南','遗传性疾病'):
            candidates=found['candidates'];row['本轮来源']='PGS Catalog';row['候选数量']=len(candidates)
            row['已下载或核对源文件']=sum(c.get('file_status') in ('reused_verified_existing_source','new_source_downloaded_and_structurally_audited') for c in candidates)
            row['匹配范围']='名称或映射标签匹配，结局仍需核对' if candidates else '本轮PGS标签检索未命中，不代表不存在资料'
            row['下一步']='核对原研究结局、人群、全位点方向和调用方法；非疾病不得转为疾病风险'
            if item['item_id'] in gwas:
                source=gwas[item['item_id']];row['本轮来源']+='；GWAS Catalog'
                row['匹配范围']+='；'+('研究元数据已保存' if source['status']=='GWAS_source_metadata_saved' else 'GWAS查询失败，未作不存在判断')
            if item.get('trait_id') in repos:
                repository=repos[item['trait_id']];row['本轮来源']+='；作者公开仓库'
                row['匹配范围']+='；'+repository['status']
                if item['trait_id']=='restless_legs_syndrome':
                    row['匹配范围']+='；完整216原始权重已提取，hg19，13复杂等位基因'
                    row['下一步']='完成216位点GRCh38坐标与EA/OA方向核对，再接入固定研究模型；不执行作者预测函数'
                elif item['trait_id']=='dyslexia':row['下一步']='公开1万条仅为GWAS子集，不能直接称完整PGS；选择原论文评分位点与切点须另核对'
        elif template=='药物指南':
            sources=found['sources'];row['本轮来源']='PharmCAT v3.4.0：CPIC/DPWG/FDA'
            row['候选数量']=len(sources);row['已下载或核对源文件']=int(bool(sources))
            row['匹配范围']='通用药名精确匹配的指南/标签候选' if sources else '本轮包内未匹配，不覆盖或否定既有CPIC规则'
            row['下一步']='核对推荐是否有临床行动、来源差异和星号/双倍型调用范围；不能输出疾病高中低'
        else:
            panels=found['candidate_panels'];direct=any(p['match_kind']=='panel_title_term_candidate' for p in panels)
            row['本轮来源']='PanelApp版本固定原始面板';row['候选数量']=len(panels)
            row['已下载或核对源文件']=sum(p['retrieval']['status']=='downloaded_version_pinned_panel' for p in panels)
            row['匹配范围']='有疾病名称直接候选，仍含亚型核对' if direct else '仅有明确记录的较宽面板，不等于该疾病全部基因'
            row['下一步']='按具体疾病/亚型筛选基因、遗传方式和检测范围，补变异证据；不能把green基因直接判致病'
        row['本轮新增可执行规则']=0
        rows.append(row)
    path=root/'全部1177项_本轮来源检索清单.csv'
    with path.open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    panelitems=read(root/'遗传病PanelApp批量检索.json')['items']
    drugitems=read(root/'药物多来源批量检索.json')['items']
    healthitems=read(root/'健康病种批量候选.json')['items']
    traititems=read(root/'其他特征PGS批量检索.json')['items']
    summary={'scope_items':1177,'health_items_with_PGS_candidates':sum(bool(i['candidates']) for i in healthitems),
        'health_items_with_new_PGS_files':sum(any(c.get('file_status')=='new_source_downloaded_and_structurally_audited' for c in i['candidates']) for i in healthitems),
        'drug_items_with_guidance_candidates':sum(bool(i['sources']) for i in drugitems),
        'monogenic_items_with_candidate_panels':sum(bool(i['candidate_panels']) for i in panelitems),
        'monogenic_items_with_direct_panel_title_candidates':sum(any(c['match_kind']=='panel_title_term_candidate' for c in i['candidate_panels']) for i in panelitems),
        'other_trait_items_with_PGS_candidates':sum(bool(i['candidates']) for i in traititems),
        'verification':verification,'ledger_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'source_inventory_sha256':hashlib.sha256(inventory_path.read_bytes()).hexdigest(),
        'discovery_only_not_algorithm_readiness':True,'model_registry_changed':False,'production_changed':False}
    _atomic_write(root/'批量来源与完整性核查.json',summary)
    print(json.dumps(summary,ensure_ascii=False,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-directory',type=Path,required=True)
    parser.add_argument('--inventory',type=Path,required=True)
    args=parser.parse_args();finalize(args.output_directory,args.inventory)
