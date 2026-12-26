"""Second public-source round: explicit trait aliases, GenCC assertions and FDA tables.

These are source candidates, not registered models or individual assessments.
Do not turn laboratory predispositions into measured values or drug labels into
germline recommendations. No patient inputs and no author prediction execution.
"""
from __future__ import annotations
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
import gzip
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
import urllib.request
from collect_gap_sources_batch_v1 import snapshot,score_candidate,normalize
from collect_public_rule_assets_v1 import inspect_score
from run_research_scores_v1 import _atomic_write

# Human-reviewable mapping, not automatic stripping of words such as risk or
# resistance. Opposite/proxy/ambiguous endpoints remain explicitly separated.
TRAIT_ALIASES={
 'adult_height_potential':['Height','Adult standing height','body height'],
 'whr_tendency':['Waist-hip ratio','waist-hip ratio'],
 'male_pattern_baldness':['Hair/balding pattern','Balding Type 1'],
 'skin_color_depth':['Skin colour','skin pigmentation'],
 'skin_tone_genetic':['Skin colour','skin pigmentation'],
 'morning_person':['Chronotype (morning person)','Chronotype','chronotype measurement'],
 'night_person':['Chronotype (morning/evening person)','Chronotype','chronotype measurement'],
 'sleep_need':['Sleep duration','sleep duration trait'],
 'bmr':['Basal metabolic rate','base metabolic rate measurement'],
 'bmr_level':['Basal metabolic rate','base metabolic rate measurement'],
 'grip_strength':['Hand grip strength (mean of both)','grip strength measurement'],
 'grip_strength_potential':['Hand grip strength (mean of both)','grip strength measurement'],
 'bone_density':['Bone mineral density (BMD)','bone tissue density'],
 'bone_density_genetics':['Bone mineral density (BMD)','bone tissue density'],
 'menopause_age':['Age at menopause'],
 'testosterone_level':['Serum testosterone levels','testosterone measurement'],
 'resting_heart_rate':['Resting heart rate','Heart rate','heart rate measurement'],
 'hemoglobin_level':['Hemoglobin concentration','hemoglobin measurement'],
 'cholesterol_level':['Total cholesterol','total cholesterol measurement'],
 'triglycerides_level':['Triglycerides','triglyceride measurement'],
 'uric_acid_level':['Serum urate','urate measurement'],
 'blood_pressure':['Systolic blood pressure','Diastolic blood pressure'],
 'fasting_glucose':['Fasting glucose','fasting blood glucose measurement'],
 'risk_taking':['Risk taking behaviour','risk-taking behaviour'],
 'loneliness_tendency':['Loneliness','loneliness measurement'],
 'loneliness_resistance':['Loneliness','loneliness measurement'],
 'smoking_addiction_risk':['Tobacco use disorder','nicotine dependence'],
 'nicotine_metabolism':['Nicotine metabolite ratio'],
 'tanning_reaction_resistance':['Ease of skin tanning','suntan'],
}
LAB_ALIASES={
 '血清甘油三酯':['Triglycerides','triglyceride measurement'],
 '血清总胆固醇':['Total cholesterol','total cholesterol measurement'],
 '高密度脂蛋白胆固醇':['HDL cholesterol','high density lipoprotein cholesterol measurement'],
 '低密度脂蛋白胆固醇':['LDL cholesterol','low density lipoprotein cholesterol measurement'],
 '载脂蛋白 A1':['Apolipoprotein A','apolipoprotein A 1 measurement'],
 '载脂蛋白 B':['Apolipoprotein B','apolipoprotein B measurement'],
 '脂蛋白(a)':['Lipoprotein (a)','lipoprotein A measurement'],
 '非高密度脂蛋白胆固醇':['nonHDL Cholesterol','non-high density lipoprotein cholesterol measurement'],
 '红细胞计数':['Red blood cell count','erythrocyte count'],
 '血红蛋白浓度':['Hemoglobin concentration','hemoglobin measurement'],
 '红细胞压积':['Hematocrit','Haematocrit percentage'],
 '平均红细胞体积':['Mean corpuscular volume','erythrocyte volume'],
 '平均红细胞血红蛋白量':['Mean corpuscular hemoglobin','mean corpuscular hemoglobin'],
 '平均红细胞血红蛋白浓度':['Mean corpuscular hemoglobin concentration'],
 '红细胞体积分布宽度':['Red cell distribution width'],
 '白细胞计数':['White blood cell count','leukocyte count','leukocyte quantity'],
 '中性粒细胞百分比':['Neutrophil percentage of white cells','neutrophil percentage of leukocytes'],
 '淋巴细胞百分比':['Lymphocyte percentage of white cells','lymphocyte percentage of leukocytes'],
 '单核细胞百分比':['Monocyte percentage of white cells','monocyte percentage of leukocytes'],
 '嗜酸性粒细胞百分比':['Eosinophil percentage of white cells','eosinophil percentage of leukocytes'],
 '嗜碱性粒细胞百分比':['Basophil percentage of white cells','basophil percentage of leukocytes'],
 '中性粒细胞绝对值':['Neutrophil count'],
 '淋巴细胞绝对值':['Lymphocyte count'],
 '单核细胞绝对值':['Monocyte count'],
 '嗜酸性粒细胞绝对值':['Eosinophil count'],
 '嗜碱性粒细胞绝对值':['Basophil count'],
 '血小板计数':['Platelet count'],
 '平均血小板体积':['Mean platelet volume','platelet volume'],
 '血小板压积':['Platelet crit'],
 '血小板分布宽度':['Platelet distribution width','platelet component distribution width'],
 '空腹血糖':['Fasting glucose','fasting blood glucose measurement'],
 '糖化血红蛋白':['Glycated hemoglobin','HbA1c measurement'],
 '胰岛素':['Fasting insulin'],
 'C-反应蛋白':['C-reactive protein'],
 '尿酸':['Serum urate','urate measurement'],
 '谷丙转氨酶':['Alanine aminotransferase','serum alanine aminotransferase amount'],
 '谷草转氨酶':['Aspartate aminotransferase level','aspartate aminotransferase measurement'],
 '碱性磷酸酶':['Alkaline phosphatase'],
 'γ-谷氨酰转移酶':['Gamma-glutamyl transferase','serum gamma-glutamyl transferase measurement'],
 '总胆红素':['Total bilirubin'],
 '直接胆红素':['Direct bilirubin'],
 '总蛋白':['Total protein','total blood protein measurement'],
 '白蛋白':['Albumin','serum albumin amount'],
 '肌酐':['Serum creatinine','serum creatinine amount'],
 '尿素氮':['Blood urea nitrogen'],
 '估算肾小球滤过率':['Estimated glomerular filtration rate','glomerular filtration rate'],
 '铁蛋白':['Ferritin','ferritin measurement'],
}
PROXY_OR_DIRECTION={
 'neuroticism':'template Chinese label is emotional stability; source neuroticism direction cannot be reused as-is',
 'night_person':'same chronotype axis; opposite direction to morningness requires source coding',
 'loneliness_resistance':'inverse framing; do not invert weights without endpoint review',
 'tanning_reaction_resistance':'tanning is not sunburn protection; proxy only, no automatic binding',
 '血压基础水平':'two separate systolic/diastolic endpoints; no aggregate rule',
 '尼古丁代谢':'metabolite ratio is a proxy, not a direct clearance-rate model',
 '胰岛素':'fasting-specific endpoint, not unrestricted insulin concentration',
}
FDA_LABEL='https://www.fda.gov/drugs/science-and-research-drugs/table-pharmacogenomic-biomarkers-drug-labeling'
FDA_ASSOC='https://www.fda.gov/medical-devices/precision-medicine/table-pharmacogenetic-associations'
GENCC='https://thegencc.org/download/action/submissions-export-csv?format=new'


class TableParser(HTMLParser):
    """Retain source cells and rowspan; do not join a gene to the wrong drug."""
    def __init__(self):
        super().__init__();self.tables=[];self.table=None;self.row=None;self.cell=None;self.heading=None;self.htext=[];self.section=''
    def handle_starttag(self,tag,attrs):
        attrs=dict(attrs)
        if tag in ('h2','h3') and self.table is None:self.heading=tag;self.htext=[]
        if tag=='table':self.table={'section':self.section,'rows':[]}
        elif tag=='tr' and self.table is not None:self.row=[]
        elif tag in ('td','th') and self.row is not None:self.cell={'text':[],'links':[],'rowspan':int(attrs.get('rowspan','1')),'colspan':int(attrs.get('colspan','1'))}
        elif tag=='a' and self.cell is not None:self.cell['links'].append(attrs.get('href',''))
    def handle_data(self,text):
        if self.heading is not None:self.htext.append(text)
        if self.cell is not None:self.cell['text'].append(text)
    def handle_endtag(self,tag):
        if tag==self.heading:self.section=' '.join(''.join(self.htext).split());self.heading=None
        if tag in ('td','th') and self.cell is not None:
            self.cell['text']=' '.join(' '.join(self.cell['text']).split());self.row.append(self.cell);self.cell=None
        elif tag=='tr' and self.row is not None:self.table['rows'].append(self.row);self.row=None
        elif tag=='table' and self.table is not None:self.tables.append(self.table);self.table=None


def expand_rows(rows):
    pending={};output=[]
    for source in rows:
        expanded=[];column=0
        for cell in source:
            while column in pending:
                inherited,remaining=pending[column];expanded.append(inherited)
                if remaining==1:del pending[column]
                else:pending[column]=(inherited,remaining-1)
                column+=1
            for _ in range(cell['colspan']):
                expanded.append(cell)
                if cell['rowspan']>1:pending[column]=(cell,cell['rowspan']-1)
                column+=1
        while column in pending:
            inherited,remaining=pending[column];expanded.append(inherited)
            if remaining==1:del pending[column]
            else:pending[column]=(inherited,remaining-1)
            column+=1
        output.append(expanded)
    if pending:raise ValueError('incomplete_source_rowspan')
    return output


def aliases_for(item):
    identifier=str(item.get('trait_id') or item.get('index_id') or '')
    additions=LAB_ALIASES.get(item['name_cn'],[]) if item['template_name']=='体检分析助手' else TRAIT_ALIASES.get(identifier,[])
    base=[] if identifier.isdecimal() else [identifier.replace('_',' ')]
    return list(dict.fromkeys(base+additions))


def verify_cached(path,expected):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:raise ValueError('old_asset_changed:'+str(path))


def score_index(metadata):
    index={}
    for row in metadata:
        for key in {normalize(row['Reported Trait']),*(normalize(t) for t in row['Mapped Trait(s) (EFO label)'].split('|'))}:
            index.setdefault(key,{})[row['Polygenic Score (PGS) ID']]=row
    return index


def indexed_matches(aliases,index):
    names={normalize(a) for a in aliases if a and len(normalize(a))>=4}
    found={}
    for key in names:found.update(index.get(key,{}))
    matches=[]
    for identity,row in sorted(found.items()):
        record=score_candidate(row)
        record['reported_label_exact_match']=normalize(row['Reported Trait']) in names
        record['match_kind']='explicit_alias_reported_label' if record['reported_label_exact_match'] else 'mapped_label_candidate_reported_endpoint_requires_review'
        matches.append(record)
    return matches


def traits(args,inventory):
    source=args.previous/'pgs/pgs_all_metadata_scores.csv'
    source_receipt=json.loads(source.with_name(source.name+'.receipt.json').read_text());verify_cached(source,source_receipt['sha256'])
    with source.open(encoding='utf-8-sig') as handle:metadata=list(csv.DictReader(handle))
    index=score_index(metadata)
    previous=json.loads((args.previous/'其他特征PGS批量检索.json').read_text())
    before={i['item_id']:bool(i['candidates']) for i in previous['items']}
    health=json.loads((args.previous/'健康病种批量候选.json').read_text())
    existing={}
    for i in health['items']:
        for c in i['candidates']:
            if c.get('file_status')=='new_source_downloaded_and_structurally_audited':
                existing[c['pgs_id']]=(args.previous/c['file'],c['source_receipt']['sha256'])
            elif c.get('file_status')=='reused_verified_existing_source':
                existing[c['pgs_id']]=(Path(c['existing_path']),c['source_sha256'])
    # Resolve relative historical paths against the original collector's project cwd.
    original_cwd=Path(__file__).resolve().parents[3]
    for identity,(path,sha) in list(existing.items()):
        if not path.is_absolute():path=original_cwd/path
        verify_cached(path,sha);existing[identity]=(path,sha)
    findings=[];selected={};all_model_status={}
    for item in inventory['items']:
        if item['template_name'] in ('健康风险','遗传性疾病','药物指南'):continue
        aliases=aliases_for(item);candidates=indexed_matches(aliases,index)
        # Prefer uncomplicated source descriptions for bounded collection. This
        # ordering is not clinical admission or scientific model superiority.
        candidates.sort(key=lambda c:('variance' in c['reported_trait'].lower(),
            'East Asian' not in c['evaluation_ancestry'],c['variant_count'],c['pgs_id']))
        usable=[c for c in candidates if c['reported_label_exact_match'] and c['variant_count']<=args.max_variant_rows and 'variance' not in c['reported_trait'].lower()]
        if usable:
            choice=usable[0];identity=choice['pgs_id']
            if identity in existing:
                path,sha=existing[identity];all_model_status[identity]={'status':'existing_public_file_hash_verified','file':str(path),'sha256':sha}
            elif len(selected)<args.max_new_files or identity in selected:selected[identity]=choice
        findings.append({'item_id':item['item_id'],'template_name':item['template_name'],'name_cn':item['name_cn'],
            'semantic':item['semantic'],'aliases':aliases,'candidates':candidates,'previous_round_candidate_found':before[item['item_id']],
            'direction_or_proxy_review':PROXY_OR_DIRECTION.get(str(item.get('trait_id') or item.get('index_id') or ''),PROXY_OR_DIRECTION.get(item['name_cn'],'')),
            'lab_value_measured':False,'rule_registered':False,'personal_score_computed':False})
    def download(c):
        identity=c['pgs_id'];url=f'https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/{identity}/ScoringFiles/Harmonized/{identity}_hmPOS_GRCh38.txt.gz'
        try:
            path,receipt=snapshot(args.output_directory,f'pgs/scoring_files/{identity}_hmPOS_GRCh38.txt.gz',url,8_000_000)
            audit=inspect_score(path)
            if not audit['row_count_matches']:raise ValueError('full_model_row_count_required')
            with gzip.open(path,'rt') as handle:
                data=csv.DictReader((line for line in handle if not line.startswith('#')),delimiter='\t')
                for row in data:
                    if not Decimal(row['effect_weight']).is_finite():raise ValueError('nonfinite_source_weight')
            return identity,{'status':'new_complete_source_file_downloaded','file':str(path.relative_to(args.output_directory)),
                'receipt':receipt,'structural_audit':audit,'all_source_weights_finite':True,'model_registered':False}
        except Exception as e:return identity,{'status':'source_download_or_audit_failed','error':type(e).__name__+':'+str(e)}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for identity,status in pool.map(download,selected.values()):
            all_model_status[identity]=status;print(json.dumps({'phase':'traits','pgs_id':identity,'status':status['status']}),flush=True)
    for item in findings:
        for c in item['candidates']:
            if c['pgs_id'] in all_model_status:c['asset']=all_model_status[c['pgs_id']]
    # A prior first-pass download may become ineligible after endpoint-specific
    # selection. Keep it for traceability, but do not count it as a selected asset.
    selected_paths={r.get('file') for r in all_model_status.values() if r['status']=='new_complete_source_file_downloaded'}
    retained=[str(p.relative_to(args.output_directory)) for p in (args.output_directory/'pgs/scoring_files').glob('*.gz')
              if str(p.relative_to(args.output_directory)) not in selected_paths]
    doc={'metadata_receipt':source_receipt,'metadata_reused_without_copy':True,'items':findings,
         'new_files':all_model_status,'all_aliases':{'trait_ids':TRAIT_ALIASES,'lab_names':LAB_ALIASES},'patient_data_read':False}
    doc['retained_unselected_source_files']=retained
    _atomic_write(args.output_directory/'其他特征_正式名称扩展检索.json',doc)
    return {'items_queried':len(findings),'previous_candidate_items':sum(before.values()),'candidate_items_now':sum(bool(i['candidates']) for i in findings),
        'new_candidate_items':sum(bool(i['candidates']) and not i['previous_round_candidate_found'] for i in findings),
        'new_PGS_full_files':sum(r['status']=='new_complete_source_file_downloaded' for r in all_model_status.values()),
        'retained_unselected_source_files':len(retained),
        'download_failures':sum(r['status']=='source_download_or_audit_failed' for r in all_model_status.values())}


def fda_snapshot(root,relative,url):
    """Plain public urllib request; no browser impersonation or auth fallback."""
    path=root/relative;sidecar=path.with_name(path.name+'.receipt.json')
    if path.exists() and sidecar.exists():
        rec=json.loads(sidecar.read_text())
        if rec['source_url']!=url:raise ValueError('FDA_cached_source_URL_mismatch')
        verify_cached(path,rec['sha256']);return path,rec
    with urllib.request.urlopen(url,timeout=40) as response:
        content=response.read(5_000_001)
        if len(content)>5_000_000:raise ValueError('FDA_download_budget_exceeded')
        declared=response.headers.get('Content-Length','')
        if declared.isdecimal() and int(declared)!=len(content):raise ValueError('FDA_incomplete_response')
        rec={'source_url':url,'resolved_url':response.geturl(),'bytes':len(content),
             'sha256':hashlib.sha256(content).hexdigest(),'last_modified':response.headers.get('Last-Modified')}
    path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(content);_atomic_write(sidecar,rec)
    return path,rec


def fda(args,inventory):
    extracted=[]
    for kind,url in [('label_biomarker',FDA_LABEL),('association',FDA_ASSOC)]:
        path,receipt=fda_snapshot(args.output_directory,'fda/'+kind+'.html',url)
        parser=TableParser();parser.feed(path.read_text())
        found=0
        for table in parser.tables:
            rows=expand_rows(table['rows'])
            if not rows or not rows[0] or rows[0][0]['text']!='Drug':continue
            headers=[c['text'] for c in rows[0]]
            if len(headers)!=4:raise ValueError('FDA_source_header_changed')
            for row in rows[1:]:
                if not row:continue
                if len(row)!=4:raise ValueError('FDA_source_row_width_changed')
                fields=dict(zip(headers,[c['text'] for c in row]))
                record={'source_kind':kind,'source_section':table['section'],'original_fields':fields,
                    'drug':re.sub(r'\s*\(\d+\)\s*$','',row[0]['text']).strip(),'drug_links':row[0]['links'],'source_url':url,
                    'source_sha256':receipt['sha256'],'germline_applicability_reviewed':False,'action_rule_registered':False}
                if kind=='association':
                    m=re.search(r'Section ([123])',table['section'])
                    if not m:raise ValueError('FDA_three_section_identity_required')
                    record['association_section']=int(m.group(1))
                else:record['biomarker_scope']='may_include_somatic_expression_or_protein_not_germline_only'
                extracted.append(record);found+=1
        if not found:raise ValueError('FDA_no_data_table_parsed')
    previous=json.loads((args.previous/'药物多来源批量检索.json').read_text());old={i['item_id']:bool(i['sources']) for i in previous['items']}
    items=[]
    for item in inventory['items']:
        if item['template_name']!='药物指南':continue
        name=str(item.get('index_id') or '').replace('_',' ')
        matches=[r for r in extracted if normalize(r['drug'])==normalize(name)]
        items.append({'item_id':item['item_id'],'name_cn':item['name_cn'],'drug_name':name,'FDA_rows':matches,
            'previous_round_source_found':old[item['item_id']],'somatic_or_expression_labels_not_personal_germline_rules':True,
            'source_status':'exact_drug_source_found_needs_scope_review' if matches else 'no_exact_FDA_row_in_these_tables',
            'rule_registered':False,'personal_result_generated':False})
    _atomic_write(args.output_directory/'药物_FDA原始表与逐项检索.json',{'raw_rows':extracted,'items':items,'patient_data_read':False})
    return {'drug_items_queried':len(items),'FDA_source_rows_saved':len(extracted),'drug_items_with_FDA_sources':sum(bool(i['FDA_rows']) for i in items),
        'new_source_items_vs_previous_PharmCAT':sum(bool(i['FDA_rows']) and not i['previous_round_source_found'] for i in items),
        'items_with_section1_management_source':sum(any(r.get('association_section')==1 for r in i['FDA_rows']) for i in items),
        'items_with_only_label_or_sections2_3':sum(bool(i['FDA_rows']) and not any(r.get('association_section')==1 for r in i['FDA_rows']) for i in items),
        'germline_actionable_items_approved':0}


def gencc(args,inventory):
    # The recommended versioned export replaced the deprecated UUID-only format.
    head=urllib.request.urlopen(urllib.request.Request(GENCC,method='HEAD'),timeout=40)
    with head:headers=dict(head.headers);etag=head.headers.get('ETag','').strip('"')
    path,receipt=snapshot(args.output_directory,'gencc/submissions_new.csv',GENCC,40_000_000)
    if re.fullmatch(r'[a-f0-9]{32}',etag) and hashlib.md5(path.read_bytes()).hexdigest()!=etag:
        raise ValueError('GenCC_upstream_ETag_MD5_mismatch_or_updated_during_download')
    _atomic_write(args.output_directory/'gencc/upstream_headers.json',headers)
    with path.open(encoding='utf-8-sig') as handle:rows=list(csv.DictReader(handle))
    if not rows or 'sgc_id' not in rows[0] or 'version_number' not in rows[0]:raise ValueError('GenCC_versioned_format_required')
    identities=[(r['sgc_id'],r['version_number']) for r in rows]
    if len(set(identities))!=len(identities):raise ValueError('duplicate_GenCC_versioned_identity')
    panel_doc=json.loads((args.previous/'遗传病PanelApp批量检索.json').read_text())
    terms={i['item_id']:i['discovery_terms'] for i in panel_doc['items']}
    normalized_titles=[normalize(r.get('disease_title','')) for r in rows]
    matches=[]
    for item in inventory['items']:
        if item['template_name']!='遗传性疾病':continue
        names=terms[item['item_id']]
        pattern=re.compile(r'\b(?:'+'|'.join(re.escape(normalize(t)) for t in names)+r')\b')
        candidates=[r for r,title in zip(rows,normalized_titles) if pattern.search(title)]
        matches.append({'item_id':item['item_id'],'name_cn':item['name_cn'],'trait_id':item['trait_id'],
            'title_terms':names,'assertions':candidates,'match_kind':'word_bounded_disease_title_term_candidates_not_approved_gene_panel',
            'distinct_gene_symbols':sorted({r['gene_symbol'] for r in candidates}),
            'classification_counts':dict(Counter(r['classification_title'] for r in candidates)),
            'inheritance_modes':sorted({r['moi_title'] for r in candidates}),
            'exact_disease_curie_reviewed':False,'patient_variants_classified':False,'panel_approved':False})
    _atomic_write(args.output_directory/'遗传病_GenCC逐项关系证据.json',{'source_receipt':receipt,'upstream_ETag_MD5':etag,'source_rows':len(rows),
        'source_format':'versioned_sgc_id_and_version_number','items':matches,'OMIM_rows_included':False,'commercial_license_cleared':False,'patient_data_read':False})
    return {'GenCC_assertion_rows':len(rows),'gene_disease_records_version_identity_verified':True,
        'monogenic_items_queried':len(matches),'monogenic_items_with_title_candidates':sum(bool(i['assertions']) for i in matches),
        'approved_exact_gene_panels':0}


def finalize(args,inventory):
    root=args.output_directory;receipts=list(root.rglob('*.receipt.json'))
    for sidecar in receipts:
        doc=json.loads(sidecar.read_text());path=sidecar.with_name(sidecar.name.removesuffix('.receipt.json'))
        verify_cached(path,doc['sha256'])
        if path.stat().st_size!=doc['bytes']:raise ValueError('public_asset_size_changed')
    traits_doc=json.loads((root/'其他特征_正式名称扩展检索.json').read_text())
    gene_doc=json.loads((root/'遗传病_GenCC逐项关系证据.json').read_text())
    drug_doc=json.loads((root/'药物_FDA原始表与逐项检索.json').read_text())
    traits_by_id={i['item_id']:i for i in traits_doc['items']};genes_by_id={i['item_id']:i for i in gene_doc['items']};drugs_by_id={i['item_id']:i for i in drug_doc['items']}
    if len(traits_by_id)!=1008 or len(genes_by_id)!=31 or len(drugs_by_id)!=103:raise ValueError('round2_unique_scope_mismatch')
    with (args.previous/'全部1177项_本轮来源检索清单.csv').open(encoding='utf-8-sig') as handle:
        previous={r['项目身份']:r for r in csv.DictReader(handle)}
    if set(previous)!={i['item_id'] for i in inventory['items']}:raise ValueError('previous_source_ledger_identity_mismatch')
    audits={}
    for path in (root/'pgs/scoring_files').glob('*.gz'):
        audit=inspect_score(path)
        if not audit['row_count_matches']:raise ValueError('incomplete_downloaded_PGS')
        with gzip.open(path,'rt') as handle:
            for row in csv.DictReader((line for line in handle if not line.startswith('#')),delimiter='\t'):
                if not Decimal(row['effect_weight']).is_finite():raise ValueError('nonfinite_weight_in_public_file')
        audits[path.name]={'full_rows':audit['actual_variant_rows'],'sha256':audit['source_sha256'],'finite_weights':True}
    ledger=[]
    for item in inventory['items']:
        identity=item['item_id'];old=previous[identity]
        row={'项目身份':identity,'模板':item['template_name'],'项目':item['name_cn'],'上一批来源':old['本轮来源'],
             '第二批来源':'','第二批候选数':0,'本轮完整评分文件编号':'','匹配与限制':'','新增可执行规则':0}
        if identity in traits_by_id:
            found=traits_by_id[identity];row['第二批来源']='PGS正式名称与标识检索';row['第二批候选数']=len(found['candidates'])
            row['本轮完整评分文件编号']=';'.join(c['pgs_id'] for c in found['candidates'] if c.get('asset',{}).get('status')=='new_complete_source_file_downloaded')
            row['匹配与限制']=('正式报告名称有直接匹配' if any(c['reported_label_exact_match'] for c in found['candidates']) else '仅映射标签候选' if found['candidates'] else '本轮标签查询未命中')
            if found['direction_or_proxy_review']:row['匹配与限制']+='；'+found['direction_or_proxy_review']
            if found['template_name']=='体检分析助手':row['匹配与限制']+='；不是本人真实检验值，也不是异常风险等级'
        elif identity in genes_by_id:
            found=genes_by_id[identity];row['第二批来源']='GenCC新版关系证据';row['第二批候选数']=len(found['assertions'])
            row['匹配与限制']='疾病标题词候选，含亚型/修饰性表型；尚未核准准确疾病ID和完整检测范围'
        elif identity in drugs_by_id:
            found=drugs_by_id[identity];row['第二批来源']='FDA当前原始关联表与标签表';row['第二批候选数']=len(found['FDA_rows'])
            sections=sorted({r['association_section'] for r in found['FDA_rows'] if 'association_section' in r})
            row['匹配与限制']='关联表章节'+str(sections)+'；标签不等于可行动规则；适用的具体基因/亚组仍须核对' if found['FDA_rows'] else '当前两张FDA表没有通用药名精确匹配，不否定其他来源'
        else:
            row['第二批来源']='复用上一批健康风险来源，本轮未重复取数';row['匹配与限制']=old['匹配范围']
        ledger.append(row)
    ledger_path=root/'全部1177项_第二批来源进展.csv'
    with ledger_path.open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(ledger[0]));writer.writeheader();writer.writerows(ledger)
    # Preserve classification disagreement per gene, exact disease and exact MOI;
    # do not pick the strongest submission or pool different inheritance models.
    grouped=[]
    for item in gene_doc['items']:
        groups={}
        for record in item['assertions']:
            key=(record['gene_curie'],record['disease_curie'],record['moi_curie'])
            groups.setdefault(key,[]).append(record)
        for records in groups.values():
            first=records[0];classes=sorted({r['classification_title'] for r in records})
            grouped.append({'项目身份':item['item_id'],'项目':item['name_cn'],'基因':first['gene_symbol'],
                '疾病ID':first['disease_curie'],'原始疾病名':first['disease_title'],'遗传方式ID':first['moi_curie'],'遗传方式':first['moi_title'],
                '机构证据分类':';'.join(classes),'存在争议驳回或无已知关系':any(c in ('Disputed Evidence','Refuted Evidence','No Known Disease Relationship') for c in classes),
                '提交版本':';'.join(r['sgc_id']+':'+r['version_number'] for r in records),'准确病种已核准':False})
    group_path=root/'遗传病_GenCC按疾病与遗传方式分组.csv'
    with group_path.open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(grouped[0]));writer.writeheader();writer.writerows(grouped)
    current_drug_ids={i['item_id'] for i in drug_doc['items'] if i['FDA_rows']}
    old_drugs=json.loads((args.previous/'药物多来源批量检索.json').read_text())
    old_drug_ids={i['item_id'] for i in old_drugs['items'] if i['sources']}
    summary={'template_items_in_ledger':len(ledger),'public_download_receipts_verified':len(receipts),
        'actual_downloaded_PGS_full_files_verified':len(audits),
        'selected_PGS_full_files':sum(v['status']=='new_complete_source_file_downloaded' for v in traits_doc['new_files'].values()),
        'retained_unselected_PGS_files':len(traits_doc['retained_unselected_source_files']),
        'trait_items_with_candidates':sum(bool(i['candidates']) for i in traits_doc['items']),
        'trait_items_with_direct_reported_label_candidate':sum(any(c['reported_label_exact_match'] for c in i['candidates']) for i in traits_doc['items']),
        'trait_items_with_a_selected_new_source_file':sum(any(c.get('asset',{}).get('status')=='new_complete_source_file_downloaded' for c in i['candidates']) for i in traits_doc['items']),
        'GenCC_raw_assertion_rows':gene_doc['source_rows'],'GenCC_grouped_candidates':len(grouped),
        'GenCC_groups_with_disputed_refuted_or_no_relationship':sum(g['存在争议驳回或无已知关系'] for g in grouped),
        'FDA_exact_drug_candidate_items':len(current_drug_ids),'new_FDA_drug_source_items':len(current_drug_ids-old_drug_ids),
        'PharmCAT_and_current_FDA_union_drug_source_items':len(old_drug_ids|current_drug_ids),
        'source_inventory_sha256':hashlib.sha256(args.inventory.read_bytes()).hexdigest(),
        'ledger_sha256':hashlib.sha256(ledger_path.read_bytes()).hexdigest(),
        'patient_data_read':False,'models_registered':0,'personal_scores_generated':0,'production_changed':False,
        'PGS_file_audits':audits}
    _atomic_write(root/'第二批来源与完整性核查.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k!='PGS_file_audits'},ensure_ascii=False),flush=True)
    return {k:v for k,v in summary.items() if k!='PGS_file_audits'}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inventory',type=Path,required=True);p.add_argument('--previous',type=Path,required=True)
    p.add_argument('--output-directory',type=Path,required=True);p.add_argument('--max-new-files',type=int,default=64)
    p.add_argument('--max-variant-rows',type=int,default=50000);p.add_argument('--phase',choices=['traits','fda','gencc','finalize','all'],default='all')
    args=p.parse_args()
    if shutil.disk_usage(args.output_directory.parent).free<500_000_000:raise ValueError('insufficient_disk_headroom')
    args.output_directory.mkdir(parents=True,exist_ok=True);inventory=json.loads(args.inventory.read_text());results={}
    for phase,handler in [('traits',traits),('fda',fda),('gencc',gencc),('finalize',finalize)]:
        if args.phase not in ('all',phase):continue
        try:results[phase]={'status':'completed',**handler(args,inventory)}
        except Exception as e:results[phase]={'status':'failed','error':type(e).__name__+':'+str(e)}
        _atomic_write(args.output_directory/(phase+'.collection_receipt.json'),results[phase]);print(json.dumps(results[phase],ensure_ascii=False),flush=True)
    _atomic_write(args.output_directory/(args.phase+'.batch_receipt.json'),{'phases':results,'patient_data_read':False,'models_registered':0,'personal_scores_generated':0})


if __name__=='__main__':main()
