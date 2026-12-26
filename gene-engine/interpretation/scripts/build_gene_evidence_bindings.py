"""Bind the fixed local project list to EXISTING sources and executable adapters.

No network, scoring, genotype import, evidence upgrade or new disease inference.
"""
from pathlib import Path
import argparse
import ast
import csv
import hashlib
import io
import json
import re
import zipfile
from urllib.parse import urlsplit
from gene_evidence_rule_catalog import attach_execution_catalog, attach_coverage_audit, attach_research_candidates


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def adapter_table(text, name):
    body = text.split(f'const {name}:', 1)[1].split('\n}', 1)[0]
    out = {}
    for line in body.splitlines():
        m = re.match(r"\s*['\"]?([a-f0-9]{20})['\"]?:\s*(\[.*\]),?\s*$", line)
        if m:
            out[m[1]] = ast.literal_eval(m[2])
    return out


def specific_url(url):
    p = urlsplit(url)
    path = p.path.rstrip('/')
    if '/docs' in path or path in ('', '/clinvar'):
        return False
    if '/variation/v0/refsnp/' in path or '/snp/' in path:
        return False  # An rsID lookup is not a phenotype/effect rule.
    return bool(re.search(r'/score/PGS\d+|/studies/GCST\d+|/variation/\d+|/RCV\d+|/VCV\d+|/books/NBK\d+|/articles/|/\d{6,}/?$|alleles/.*\.json|/guideline/|/pharmacogene/', url)
                or p.netloc in ('doi.org', 'dx.doi.org', 'osf.io')
                or (p.netloc == 'journals.plos.org' and 'id=10.' in p.query))


def urls_in(value):
    return re.findall(r'https://[^\s<>\"\';]+', value)


def adapter_references(source, adapters):
    """Read URLs from each already implemented top-level adapter branch."""
    body = source.split('export const getGeneV4SpecificResult', 1)[1].split('const modelBindings:', 1)[0]
    starts = list(re.finditer(r'^  if \((.*?)\) \{', body, re.M))
    blocks = [(m[1], body[m.start():starts[i+1].start() if i+1 < len(starts) else len(body)]) for i, m in enumerate(starts)]
    result = {}
    for id, (_, _, model) in adapters.items():
        selected = next((b for condition, b in blocks if id in condition or f"binding[2] === '{model}'" in condition), '')
        if not selected and model.startswith('DRUG_COUNT_'):
            selected = next((b for condition, b in blocks if "binding[2].startsWith('DRUG_COUNT_')" in condition), '')
        result[id] = sorted(set(urls_in(selected)))
    return result


def build(app, output, appendix_zip=None, current_reports=None, review_ledger=None):
    repo, workspace = app.parent, app.parents[1]
    model = app / 'src/features/gene/model'
    master_path = model / 'geneConsolidatedCopy.json'
    report_path = repo / 'pipelines/genomics/backend-ingest/report-bundles/research-01-20261012/report.json'
    registry_path = model / 'geneV4Registry.json'
    csv_path = workspace / 'gene-report-copy-consolidated-20261029/基因报告项目介绍与结果文案汇总.csv'
    apoe_path = workspace / 'project/pipeline/report_to_16_templates/AD_GENETIC_WEIGHT_DESIGN_V1.md'
    master = json.loads(master_path.read_text())['items']
    reports = json.loads(report_path.read_text())
    registry = json.loads(registry_path.read_text())
    supplement_path = model / 'geneEvidenceSourceSupplements.json'
    supplements = {}
    if supplement_path.exists():
        recovered = json.loads(supplement_path.read_text())
        assert recovered['schema'] == 'VB_EXISTING_SOURCE_SUPPLEMENTS_V1'
        for record in recovered['records']:
            assert record['id'] not in supplements
            assert record['personalRuleActivated'] is False and record['calculationReady'] is False
            assert record['evidenceRole'] in ('model-origin', 'phenotype-reference')
            for witness in record['witnesses']:
                assert digest(workspace / witness['path']) == witness['sha256']
            for url in record['sourceUrls']:
                parsed = urlsplit(url)
                assert parsed.scheme == 'https' and parsed.netloc and not parsed.username and not parsed.password
                assert any(url in (workspace / witness['path']).read_text() for witness in record['witnesses'])
            supplements[record['id']] = record
    source = (model / 'geneV4Specific.ts').read_text()
    adapters, reviews = adapter_table(source, 'bindings'), adapter_table(source, 'modelBindings')
    adapter_urls = adapter_references(source, adapters)
    review_body = source.split('export const getGeneV4ModelReview', 1)[1]
    review_urls = dict(re.findall(r"if \(binding\[2\] === '([^']+)'\)[\s\S]*?sourceUrl:\s*'([^']+)'", review_body))
    by_id = {r['canonical_item_id']: r for r in reports}
    assert len(by_id) == len(reports) == len(master)
    assert {m['id'] for m in master} == set(by_id)
    with csv_path.open(encoding='utf-8-sig') as f:
        csv_rows = list(csv.DictReader(f))
    assert {r['项目ID'] for r in csv_rows} == set(by_id)
    # Reuse the already archived citation; do not import its experimental points or ORs.
    apoe_doc = apoe_path.read_text()
    apoe_publication = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10481952/'
    assert apoe_publication in apoe_doc
    components = [
        {'id': 'APOE_E4_RISK_COMPONENT', 'evidenceClass': 'risk-allele',
         'projectIds': ['bbf35fed5f3342661662'], 'relatedProjectIds': ['2be8bab1102b08a5f2cf'],
         'adapterRuleId': 'APOE_COMMON_TYPE', 'acceptedLabels': ['ε3/ε4', 'ε4/ε4'],
         'requiresMatchedFinding': False,
         'label': 'APOE ε4风险等位基因证据',
         'scope': '只登记已判读的ε4携带分型；不改APOE分型、不参与AD原PGS加权、不生成个人患病概率或新档位。',
         'sourceUrls': [apoe_publication, 'https://www.ncbi.nlm.nih.gov/books/NBK605938/table/lecanemab.T.common_apoe_allele_minimum_v/'],
         'sourceArtifact': 'project/pipeline/report_to_16_templates/AD_GENETIC_WEIGHT_DESIGN_V1.md'},
        {'id': 'HTT_REDUCED_PENETRANCE_COMPONENT', 'evidenceClass': 'pathogenic-reduced-penetrance',
         'projectIds': ['b1587ccb28ff9cfb0d9e'], 'relatedProjectIds': [],
         'adapterRuleId': 'HTT_CAG_EXPANSION', 'acceptedLabels': [], 'requiresMatchedFinding': True,
         'label': 'HTT外显率降低相关扩增证据',
         'scope': '复用已匹配的HTT专项重复发现及其原始外显率分类；不把中间重复或正常重复升级。',
         'sourceUrls': ['https://www.ncbi.nlm.nih.gov/books/NBK1305/'],
         'sourceArtifact': 'src/features/gene/model/geneV4Review.ts'},
        {'id': 'HTT_HIGH_PENETRANCE_COMPONENT', 'evidenceClass': 'pathogenic-high-penetrance',
         'projectIds': ['b1587ccb28ff9cfb0d9e'], 'relatedProjectIds': [],
         'adapterRuleId': 'HTT_CAG_EXPANSION', 'acceptedLabels': [], 'requiresMatchedFinding': True,
         'label': 'HTT高外显率相关扩增证据',
         'scope': '复用已匹配的HTT专项重复发现，不改变原重复区间或结论。',
         'sourceUrls': ['https://www.ncbi.nlm.nih.gov/books/NBK1305/'],
         'sourceArtifact': 'src/features/gene/model/geneV4Review.ts'},
    ]
    appendix_sources = {}
    if appendix_zip:
        with zipfile.ZipFile(appendix_zip) as z:
            for name in z.namelist():
                if not name.endswith('.csv'):
                    continue
                links = set()
                with z.open(name) as f:
                    for row in csv.DictReader(io.TextIOWrapper(f, encoding='utf-8-sig')):
                        links.update(urls_in(row.get('位点证据链接', '')))
                appendix_sources[Path(name).name] = links
    description_sources = {}
    if current_reports:
        for row in json.loads(current_reports.read_text()):
            raw = json.loads(row['rawDataJson'])
            id = raw.get('canonical_item_id')
            if id not in by_id or (raw.get('name_cn'), raw.get('template_name'), raw.get('source_model')) != (by_id[id]['name_cn'], by_id[id]['template_name'], by_id[id]['source_model']):
                continue
            description_sources[id] = {u for ref in raw.get('visual_references', []) if ref.get('kind') != '公开健康教育资料'
                                       for u in urls_in(ref.get('url', '')) if specific_url(u)}
    limitation_sources = {}
    if review_ledger:
        def references(value):
            found = set()
            if isinstance(value, str):
                found.update(u for u in urls_in(value) if specific_url(u))
            elif isinstance(value, list):
                for v in value:
                    found.update(references(v))
            elif isinstance(value, dict):
                for k, v in value.items():
                    if k == 'sourcePMIDs':
                        found.update(f'https://pubmed.ncbi.nlm.nih.gov/{p}/' for p in v if str(p).isdigit())
                    else:
                        found.update(references(v))
            return found
        for reviewed in json.loads(review_ledger.read_text()):
            key = (reviewed.get('name'), reviewed.get('sourceModel'))
            limitation_sources[key] = references(reviewed)
    clinical = []
    for rule in registry['variants'] + registry['reviewedVariantExtensions']:
        entry = {k: rule[k] for k in ['id', 'conditionId', 'conditionName', 'gene', 'coordinate', 'ref', 'alt', 'classification', 'inheritance', 'sourceUrl', 'targetIds']}
        entry['evidenceClass'] = 'pathogenic-low-penetrance' if rule['classification'] == 'pathogenic_low_penetrance' else 'pathogenic-penetrance-unspecified'
        clinical.append(entry)
    items = []
    for m in master:
        r = by_id[m['id']]
        assert (m['sourceName'], m['template']) == (r['name_cn'], r['template_name'])
        supplement = supplements.get(m['id'])
        if supplement:
            assert (supplement['name'], supplement['template'], supplement['sourceModel']) == (m['sourceName'], m['template'], r['source_model'])
        urls = sorted({u for ref in r['report'].get('references', []) if isinstance(ref, str) for u in urls_in(ref)}
                      | appendix_sources.get(r['report_v2'].get('appendix_csv', ''), set()))
        direct = [u for u in urls if specific_url(u)]
        rules = [v for v in clinical if m['id'] in v['targetIds']]
        markers = [v for v in registry['markers'] if m['id'] in v['targetIds']]
        comps = [c for c in components if m['id'] in c['projectIds']]
        context_comps = [c['id'] for c in components if m['id'] in c['relatedProjectIds']]
        for a in (adapters, reviews):
            if m['id'] in a:
                assert a[m['id']][:2] == [m['sourceName'], m['template']]
                assert a[m['id']][2] == r['source_model']
        class_names = {'pathogenic-low-penetrance' if v['classification'] == 'pathogenic_low_penetrance' else 'pathogenic-penetrance-unspecified' for v in rules}
        class_names.update(c['evidenceClass'] for c in comps)
        if markers:
            class_names.add('trait-association')
        source_model = r['source_model']
        class_names.add('polygenic-model' if re.search(r'PGS\d+', source_model) else 'association-model' if 'GWAS' in source_model else 'recorded-source-model')
        if m['id'] in adapters:
            class_names.add('specific-genotype-adapter')
        recovered_model = supplement['sourceUrls'] if supplement and supplement['evidenceRole'] == 'model-origin' else []
        calculation_sources = sorted(set(direct + recovered_model + adapter_urls.get(m['id'], []) + [v['sourceUrl'] for v in rules] + [v['sourceUrl'] for v in markers] + [u for c in comps for u in c['sourceUrls']]))
        reviewed_sources = limitation_sources.get((m['sourceName'], source_model), set())
        review_source = {review_urls[source_model]} if m['id'] in reviews and source_model in review_urls else set()
        recovered_description = set(supplement['sourceUrls']) if supplement and supplement['evidenceRole'] == 'phenotype-reference' else set()
        description = sorted((description_sources.get(m['id'], set()) | reviewed_sources | review_source | recovered_description) - set(calculation_sources))
        sources = sorted(set(calculation_sources + description))
        status = 'rule-bound' if rules or markers or m['id'] in adapters else 'evidence-only' if supplement or m['id'] in reviews or reviewed_sources else 'model-bound' if source_model and calculation_sources else 'evidence-only' if sources else 'source-missing'
        items.append({'id': m['id'], 'name': m['sourceName'], 'template': m['template'],
                      'sourceModel': source_model, 'modelKind': r['report']['model_detail'].get('kind'),
                      'sourceItemIds': r.get('source_item_ids', []), 'bindingStatus': status,
                      'evidenceClasses': sorted(class_names), 'sourceUrls': sources,
                      'calculationSourceUrls': calculation_sources, 'descriptionSourceUrls': description,
                      'priorScopeReviewAvailable': bool(reviewed_sources),
                      'sourceSupplement': supplement,
                      'backgroundUrls': [u for u in urls if u not in direct],
                      'appendixSource': r['report_v2'].get('appendix_csv'),
                      'clinicalRuleIds': [v['id'] for v in rules], 'markerRuleIds': [v['id'] for v in markers],
                      'componentIds': [c['id'] for c in comps], 'contextComponentIds': context_comps,
                      'adapterId': 'getGeneV4SpecificResult' if m['id'] in adapters else None,
                      'modelReviewId': 'getGeneV4ModelReview' if m['id'] in reviews else None,
                      'personalDecision': 'evaluate_existing_calls_separately', 'changesScore': False})
    result = {'schema': 'VB_PROJECT_EVIDENCE_BINDINGS_V1',
              'reconciliation': {'expectedProjects': 768, 'identifiedProjects': len(master),
                                 'unidentifiedCount': 768 - len(master), 'unidentifiedIds': [],
                                 'csvProjects': len(csv_rows), 'reportProjects': len(reports),
                                 'status': 'master_count_unresolved' if len(master) != 768 else 'matched',
                                 'note': '三处已有主清单均为738项；没有虚构剩余30项的ID或项目。'},
              'sources': [{'path': str(p.relative_to(workspace)), 'sha256': digest(p)} for p in [master_path, report_path, registry_path, csv_path, apoe_path, model / 'geneV4Specific.ts']],
              'components': components, 'clinicalRules': clinical,
              'unboundClinicalRuleIds': [v['id'] for v in clinical if not v['targetIds']],
              'items': items, 'productionScoringChanged': False}
    if appendix_zip:
        result['sources'].append({'path': '<private appendix input; source URLs only>', 'sha256': digest(appendix_zip)})
    if current_reports:
        result['sources'].append({'path': '<private current report input; reference URLs only>', 'sha256': digest(current_reports)})
    if review_ledger:
        result['sources'].append({'path': '<previous scope-review ledger; reference URLs only>', 'sha256': digest(review_ledger)})
    if supplement_path.exists():
        result['sources'].append({'path': str(supplement_path.relative_to(workspace)), 'sha256': digest(supplement_path)})
    c19_path = model / 'geneV4Cyp2c19Definition.json'
    attach_execution_catalog(result, registry, adapters, source, adapter_urls, json.loads(c19_path.read_text())['sourceUrl'])
    attach_coverage_audit(result, json.loads(review_ledger.read_text()) if review_ledger else [])
    attach_research_candidates(result, workspace)
    helper_path = app / 'scripts/gene_evidence_rule_catalog.py'
    result['sources'].append({'path': str(helper_path.relative_to(workspace)), 'sha256': digest(helper_path)})
    result['sources'].append({'path': str(c19_path.relative_to(workspace)), 'sha256': digest(c19_path)})
    assert set(supplements).issubset(set(by_id))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, ensure_ascii=False, separators=(',', ':')) + '\n')
    print(f'CATALOG projects={len(items)} execution_rules={len(result["executionRules"])} reviewed_projects={len(result["coverageAudit"]["projectReviews"])} unbound_clinical_rules={len(result["unboundClinicalRuleIds"])}')
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--app', type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument('--output', type=Path)
    p.add_argument('--appendix-zip', type=Path)
    p.add_argument('--current-reports', type=Path)
    p.add_argument('--review-ledger', type=Path)
    args = p.parse_args()
    build(args.app, args.output or args.app / 'src/features/gene/model/geneEvidenceBindings.json', args.appendix_zip, args.current_reports, args.review_ledger)
