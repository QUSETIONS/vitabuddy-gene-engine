"""Register existing execution routes; this module never evaluates genotypes or scores."""
import re
import unicodedata
import hashlib
import json


def attach_research_candidates(result, workspace):
    """Link archived phenotype-specific candidates as context, never as active rules."""
    review = workspace / 'gene-pending-source-check-20261030/本轮核查结论.md'
    metadata = workspace / 'gene-pending-source-check-20261030/source-metadata.json'
    implementation = workspace / 'gene-pending-source-check-20261030/candidate_rule.py'
    text = review.read_text()
    sources = ['https://www.ebi.ac.uk/gwas/rest/api/v2/associations/30525722',
               'https://pubmed.ncbi.nlm.nih.gov/29551627/',
               'https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/591118']
    assert all(u in text for u in sources)
    archived = next(x for x in json.loads(metadata.read_text()) if x.get('accession') == 'GCST005927')
    expected = {'a920f90912ebf1e29ea7': '泼尼松', '90775f9374a8eda2719d': '地塞米松',
                '1b27b8cf49b97e76535d': '皮质激素 (皮肤变薄/骨质疏松风险)'}
    for id, name in expected.items():
        item = next(i for i in result['items'] if i['id'] == id)
        assert item['name'] == name and item['sourceModel'] == 'GWAS_NONREF_COUNT_GCST005927_04fd2a33'
        assert any(p.get('name') == name and p.get('model') == item['sourceModel'] for p in archived['projects'])
    candidate = {'id': 'PDGFD_RS591118_ADRENAL_RESEARCH_CANDIDATE_V1', 'evidenceClass': 'risk-allele',
                 'associationType': 'ordinary-gwas-research-candidate', 'genomeBuild': 'GRCh38',
                 'gene': 'PDGFD', 'coordinate': 'chr11:104095993', 'rsid': 'rs591118',
                 'referenceAllele': 'A', 'effectAllele': 'A', 'otherAllele': 'G',
                 'endpoint': 'corticosteroid_induced_adrenal_suppression',
                 'sourceContext': '儿科队列关联；药物暴露及人群适用条件需单独核对',
                 'sourceOR': 5.89, 'sourceUrls': sources, 'relatedProjectIds': list(expected),
                 'relationship': 'source-model-context-only', 'executionEnabled': False,
                 'mandatoryReport': False, 'changesScore': False, 'personalTier': None,
                 'note': '来源终点为肾上腺抑制，不是皮肤变薄或骨质疏松；参考等位基因A仍可能是效应等位基因。'}
    result['researchCandidates'] = [candidate]
    for item in result['items']:
        item['contextCandidateIds'] = [candidate['id']] if item['id'] in expected else []
    for path in (review, metadata, implementation):
        result['sources'].append({'path': str(path.relative_to(workspace)),
                                  'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})


def attach_execution_catalog(result, registry, adapters, source, adapter_urls, c19_source_url):
    items = result['items']
    by_id = {r['id']: r for r in items}
    rules = []

    def add(id, route, evidence_class, targets, matches, urls, label, accepted=(), scope=''):
        assert id not in {r['id'] for r in rules}
        assert set(targets).issubset(by_id)
        assert matches and urls
        rules.append({'id': id, 'route': route, 'evidenceClass': evidence_class,
                      'targetIds': sorted(set(targets)), 'matchRuleIds': list(matches),
                      'acceptedLabels': list(accepted), 'sourceUrls': sorted(set(urls)),
                      'label': label, 'scope': scope,
                      'activation': 'existing-matched-result-only', 'changesScore': False})

    for r in result['clinicalRules']:
        add(r['id'], 'finding', r['evidenceClass'], r['targetIds'], [r['id']],
            [r['sourceUrl']], r['conditionName'], scope='复用既有变异、基因型和遗传方式判定；疾病线索与携带状态沿用实际发现。')
    for r in registry['combinations']:
        targets = registry['conditionProjects'].get(r['condition_id'], [])
        add('combination:' + r['id'], 'finding', 'pathogenic-penetrance-unspecified',
            targets, [r['id']], [r['source_url']], r['genotype'],
            scope='复用既有组合规则及相位要求；单个位点的分类不替代组合条件。')
    for r in registry['markers']:
        add('marker:' + r['id'], 'finding', 'trait-association', r['targetIds'],
            ['MARKER:' + r['id'], r['id']], [r['sourceUrl']], r['concept'], scope='复用已收录的精确基因型性状表。')

    # Each group points to an existing return ruleId, not a second algorithm.
    definitions = [
        ('HTT_REPEAT_CLASS', ['b1587ccb28ff9cfb0d9e'], 'repeat-classification', 'HTT正常/中间重复分类'),
        ('APOE_COMMON_TYPE', ['bbf35fed5f3342661662'], 'genotype-classification', 'APOE常见分型'),
        ('FUT2_RS1047781_COMPONENT', ['fa7c05d86a22eff726e2'], 'functional-genotype', 'FUT2位点功能相关分型'),
        ('ALDH2_RS671_COMPONENT', ['67d8dd722281e6731c9f'], 'functional-genotype', 'ALDH2乙醛代谢相关分型'),
        ('ACTN3_R577X_COMPONENT', ['d7578ed65540002f6d1d'], 'functional-genotype', 'ACTN3蛋白相关分型'),
        ('VKORC1_CYP4F2_COMMON_GENOTYPES', ['7139a30666fec0dfe26d'], 'pharmacogenetic-response', '维K相关双位点分型'),
        ('MTHFR_MTRR_COMMON_GENOTYPES', ['75c7523ecf72f38f1ad6'], 'functional-genotype', '叶酸相关常见分型'),
        ('BCO1_TWO_LOCUS_GENOTYPES', ['4e48ed52336b44457bb3'], 'functional-genotype', 'BCO1双位点分型'),
        ('EDAR_HAIR_COMPONENT', ['f4fa9829b41ed47b587b', '29ac26b898e615a6a961'], 'trait-association', 'EDAR发丝粗细性状'),
        ('ABCC11_EARWAX_COMPONENT', ['e046ca658a3abad29be3'], 'trait-association', 'ABCC11耳垢类型性状'),
        ('ABCC11_ODOR_COMPONENT', ['726361243fd431381da1'], 'trait-association', 'ABCC11腋下气味性状'),
        ('ABCG2_ROSUVASTATIN_COMPONENT', ['cd20e529ff5b31d012dd'], 'pharmacogenetic-response', 'ABCG2瑞舒伐他汀药代提示'),
        ('ITPA_TWO_LOCUS_COMPONENT', ['019bea82e0363858aac8'], 'pharmacogenetic-response', 'ITPA双位点功能组合'),
        ('CYP2C19_CLOPIDOGREL_COMPONENT', ['2cd0da81dde9ba88614e'], 'pharmacogenetic-response', 'CYP2C19氯吡格雷活化提示'),
        ('CYP2C19_SERTRALINE_COMPONENT', ['055e951034b701316d4a'], 'pharmacogenetic-response', 'CYP2C19舍曲林药代提示'),
        ('CYP2C19_STAR2_COMPONENT', ['77070cb3a251252bdaed', '08112ad64433e7aeecaa', 'c0bebeaff78c03b8b494',
                                  'e358008ed41a053f8b84', 'e519f8591104abb1f00d'], 'pharmacogenetic-response', 'CYP2C19既有药物特异提示'),
    ]
    assert {id for _, ids, _, _ in definitions for id in ids} == set(adapters)
    for id, targets, evidence_class, label in definitions:
        assert "'" + id + "'" in source
        urls = [u for target in targets for u in adapter_urls.get(target, [])]
        if id.startswith('CYP2C19_'):
            urls.append(c19_source_url)
        add('adapter:' + id, 'specific-result', evidence_class, targets, [id], urls, label,
            scope='复用getGeneV4SpecificResult的实际返回；缺位点、低质量、身份或模型不匹配时不激活。')
    for c in result['components']:
        add('component:' + c['id'], 'finding' if c['requiresMatchedFinding'] else 'specific-result',
            c['evidenceClass'], c['projectIds'], [c['adapterRuleId']], c['sourceUrls'],
            c['label'], accepted=c['acceptedLabels'], scope=c['scope'])
    for item in items:
        linked = [r for r in rules if item['id'] in r['targetIds']]
        item['executionRuleIds'] = [r['id'] for r in linked]
        item['registeredRuleClasses'] = sorted({r['evidenceClass'] for r in linked})
    result['executionRules'] = rules


def attach_coverage_audit(result, previous_review=None):
    """Resolve the known review queue, without treating generic gene overlap as identity."""
    def normalized(value):
        return re.sub(r'[\s\W_]+', '', unicodedata.normalize('NFKC', value)).lower()

    previous = {(r.get('name'), r.get('sourceModel')): r for r in previous_review or []}
    reviewed = []
    for item in result['items']:
        if item['bindingStatus'] != 'evidence-only':
            continue
        supplement = item.get('sourceSupplement')
        old = previous.get((item['name'], item['sourceModel']), {})
        if item['modelReviewId']:
            status = 'existing-model-review'
            if item['sourceModel'] == 'PGS004909':
                need = 'CYP2A6星号分型、缺失/杂交等结构输入及完整模型对应。'
            elif item['sourceModel'] == 'PGS001045':
                need = '序列变异与HLA输入，以及B9补充剂使用行为对应的完整模型。'
            elif item['sourceModel'] == 'PGS002880':
                need = '两个模型位点的合格输入、原模型系数和分档对应。'
            elif item['name'] in ['辛伐他汀', '普伐他汀']:
                need = 'SLCO1B1完整等位基因组合、转运功能与药物特异规则。'
            elif item['name'] == '氟西汀':
                need = '氟西汀及活性代谢物的药物特异证据；现有CPIC来源未给出基因指导剂量建议。'
            elif item['name'] == '焦虑感应':
                need = '与焦虑表型匹配的来源模型；当前材料实际测量咖啡因相关睡眠干扰。'
            elif item['sourceModel'] == 'SLC23':
                need = '血浆维生素C浓度的效应方向与分档规则；原等权计数不替代该模型。'
            else:
                need = '来源表型、效应方向及适用分档；已有模型复核分支继续执行。'
        elif supplement:
            status = 'model-origin-recovered' if supplement['evidenceRole'] == 'model-origin' else 'source-scope-reviewed'
            need = ('原模型位点、效应等位基因、系数、坐标版和分档的对应验收。'
                    if status == 'model-origin-recovered' else '与来源实际表型匹配的个人解释规则；' + supplement['endpoint'] + '与当前项目范围分别对应。')
        elif item['modelKind'] == 'clinical_count':
            status = 'clinical-rule-review'
            need = ('保留单提交者候选状态，按条件特异分类及遗传方式核对。'
                    if item['sourceModel'] == 'single_submitter_candidate_not_admitted'
                    else '对应疾病的条件特异变异及遗传方式；共享基因不替代疾病身份。')
        elif old:
            status = 'prior-source-review'
            need = '来源表型、等位基因方向、适用人群和个人分档规则逐项对应。'
        else:
            status = 'model-rule-link-pending'
            need = '已有来源模型与可复用执行规则的对应；普通关联继续按现有清单位点门槛处理。'
        reviewed.append({'projectId': item['id'], 'name': item['name'], 'template': item['template'],
                         'sourceModel': item['sourceModel'], 'status': status,
                         'executionRuleIds': item['executionRuleIds'], 'nextInputs': need,
                         'previousReview': old.get('review') or '',
                         'reasonCodes': old.get('evidenceAudit', {}).get('blockReasons', []),
                         'sourceUrls': item['sourceUrls'], 'changesScore': False})
    unbound = []
    for r in result['clinicalRules']:
        if r['targetIds']:
            continue
        # Narrow identity check only. Shared genes, lipid measurements and broad cancer
        # projects are deliberately not inferred to be this Mendelian condition.
        exact = [i['id'] for i in result['items'] if normalized(i['name']) == normalized(r['conditionName'])]
        unbound.append({'ruleId': r['id'], 'conditionId': r['conditionId'], 'conditionName': r['conditionName'],
                        'gene': r['gene'], 'evidenceClass': r['evidenceClass'], 'sourceUrl': r['sourceUrl'],
                        'exactProjectIds': exact,
                        'status': 'identity-review-required' if exact else 'outside-current-project-set',
                        'reason': '固定清单未找到对应疾病项目，保留原规则；共享基因或相关指标不作为自动绑定依据。'
                                  if not exact else '存在同名候选，仍需核对项目定义和来源模型。'})
    result['coverageAudit'] = {
        'schema': 'VB_EXISTING_RULE_COVERAGE_V1', 'projectReviews': reviewed, 'unboundRules': unbound,
        'unboundCombinations': [{'ruleId': r['id'], 'targetIds': r['targetIds'],
                                  'status': 'outside-current-project-set'}
                                 for r in result['executionRules']
                                 if r['id'].startswith('combination:') and not r['targetIds']],
        'masterScope': {'canonicalProjects': len(result['items']),
                        'sourceItemReferences': sum(len(r['sourceItemIds']) for r in result['items']),
                        'mergedSourceReferences': sum(max(0, len(r['sourceItemIds']) - 1) for r in result['items']),
                        'expectedProjects': result['reconciliation']['expectedProjects'],
                        'unidentifiedCount': result['reconciliation']['unidentifiedCount']},
        'ruleActivation': 'existing-matched-result-only', 'networkRetrievals': 0,
    }
