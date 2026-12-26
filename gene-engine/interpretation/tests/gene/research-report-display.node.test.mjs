// A synthetic single-row fixture; no issued report or account is required.
import test, { before, after } from 'node:test'
import assert from 'node:assert/strict'
import { createServer } from 'vite'
import { fileURLToPath } from 'node:url'

const root = fileURLToPath(new URL('../../', import.meta.url))
let server, template, display, bio, search
const originalWindow = globalThis.window
before(async () => {
  globalThis.window = { location: { hostname: '127.0.0.1' }, sessionStorage: { getItem: () => '0' } }
  server = await createServer({ root, configFile: false, appType: 'custom', logLevel: 'silent',
    resolve: { alias: { '@': root + 'src' } }, server: { middlewareMode: true, watch: null } })
  const load = name => server.ssrLoadModule('/src/features/gene/model/' + name + '.ts')
  ;[template, display, bio, search] = await Promise.all([
    load('researchReportTemplate'), load('finalReportDisplay'), load('bioReportPage'), load('reportSearchEntry'),
  ])
})
after(async () => {
  await server?.close()
  if (originalWindow === undefined) delete globalThis.window
  else globalThis.window = originalWindow
})


function sample() {
  const row = { userId: 17, relationId: 29, sampleId: 'synthetic', id: 37,
    indexId: '皮肤特性#/skin_health_profile/categories/0/traits/4', reportType: '皮肤特性',
    indexName: '皮肤抗光老化能力', level: 'VB_RESEARCH_HIGH' }
  const binding = { project: row.indexId, sample: row.sampleId }
  const raw = {
    research_preview: true,
    research_band_v1: { band: '高档', used: 1, listed: 1 },
    research_loci_v1: { ...binding, schema: 'VB_RESEARCH_LOCI_V1', template: row.reportType, listed: 1,
      rows: [{ coordinate: 'chr1:1', id: 'dummy', qualified: true, genotype: 'A/A' }] },
    research_formal_text_v1: { ...binding, schema: 'VB_RESEARCH_FORMAL_TEXT_V1', category: row.reportType,
      formalId: '0eb2d2a432e563fdaa76', sourceBand: '高档', copyBand: '低档' },
  }
  return { row: { ...row, rawDataJson: JSON.stringify(raw) }, raw }
}

test('reverse axis aligns displayed band and color with title while keeping source traceability', () => {
  const { row, raw } = sample()
  const snapshot = structuredClone({ row, raw })
  const detail = template.buildResearchTemplateDetail(row, raw)
  assert.equal(detail.band, '低档')
  assert.equal(detail.bandTone, 'low')
  assert.doesNotMatch(detail.riskMeaning, /原报告分档为/)
  assert.equal(detail.bandLabel, '报告档位')
  assert.equal(detail.title, '日晒后晒伤倾向')
  assert.match(detail.riskMeaning, /不太容易晒伤/)
  const list = display.asFinalReportRow(row)
  assert.equal(list.level, detail.band)
  assert.equal(list.sourceLevel, 'VB_RESEARCH_HIGH')
  assert.equal(list.finalDisplay.label, '低档')
  assert.equal(list.finalDisplay.color, '#20815f')
  assert.equal(list.rawDataJson, undefined)
  const entry = search.buildSearchEntry(list)
  assert.ok(entry.fields.some(field => field.text.includes(detail.riskMeaning)))
  assert.deepEqual({ row, raw }, snapshot)
})

test('inverse single-locus project aligns displayed band with title and body wording', () => {
  const row = {
    userId: 17, relationId: 29, sampleId: 'synthetic', id: 38,
    indexId: '心理特质#/psychological_profile/categories/1/traits/2', reportType: '心理特质',
    indexName: '抗情绪化暴食能力', level: 'VB_RESEARCH_HIGH',
  }
  const raw = {
    research_preview: true,
    research_band_v1: { band: '高档', used: 1, listed: 1 },
    research_loci_v1: {
      project: row.indexId, sample: row.sampleId, schema: 'VB_RESEARCH_LOCI_V1', template: row.reportType, listed: 1,
      rows: [{ coordinate: 'chr5:2265817', id: 'rs6897090', qualified: true, genotype: 'T/T' }],
    },
  }
  const full = { ...row, rawDataJson: JSON.stringify(raw) }
  const detail = template.buildResearchTemplateDetail(full, raw)
  assert.equal(detail.title, '情绪性进食倾向')
  assert.equal(detail.band, '低档')
  assert.equal(detail.bandTone, 'low')
  assert.doesNotMatch(detail.riskMeaning, /原报告分档为/)
  assert.equal(detail.bandLabel, '报告档位')
  assert.match(detail.riskMeaning, /倾向较低/)
  const list = display.asFinalReportRow(full)
  assert.equal(list.level, '低档')
  assert.equal(list.finalDisplay.color, '#20815f')
})

test('the lazy footer fills in references and notes without changing the reported band', async () => {
  const { readFileSync } = await import('node:fs')
  const footer = JSON.parse(readFileSync(root + 'src/features/gene/model/researchTemplateFooter.json', 'utf8'))
  const { row, raw } = sample()
  const first = template.buildResearchTemplateDetail(row, raw)
  const complete = template.buildResearchTemplateDetail(row, raw, footer)
  assert.equal(complete.band, first.band)
  assert.equal(complete.riskMeaning, first.riskMeaning)
  assert.deepEqual(complete.variants, first.variants)
  assert.ok(complete.references.length)
  assert.ok(complete.glossary.length)
  assert.ok(complete.actions.length)
})

test('do not use another member, project or category to choose interpretation text or flip band', () => {
  const { row, raw } = sample()
  for (const bad of [{ sample: 'another' }, { project: 'wrong-project' }, { category: '其他' },
    { sourceBand: '低档' }, { formalId: 'wrong' }]) {
    const data = { ...raw, research_formal_text_v1: { ...raw.research_formal_text_v1, ...bad } }
    const result = template.buildResearchTemplateDetail({ ...row, rawDataJson: JSON.stringify(data) }, data)
    assert.equal(result.band, '高档')
    assert.equal(result.bandLabel, '原报告分档')
    assert.doesNotMatch(result.riskMeaning, /不太容易晒伤/)
  }
  assert.equal(template.getResearchTemplateCopy({ ...row, indexId: 'wrong' }), undefined)
  assert.equal(template.getResearchTemplateCopy({ ...row, indexName: '另一项目' }), undefined)
  assert.equal(template.getResearchTemplateCopy({ ...row, reportType: '其他' }), undefined)
})

test('运动能力分类按数据库别名运动基因读取并校验通过，仍拒绝串类记录', async () => {
  const queries = []
  const page = bio.useBioReportPageData('运动能力', {
    userStore: { token: 'sport-ok', userInfo: { userId: 17 } },
    memberStore: { selectedRelationId: 29 },
    resolveContext: async () => ({ userId: 17, relationId: 29 }),
    readReportList: async query => {
      queries.push(query)
      return {
        code: 200,
        data: [{
          id: 101, userId: 17, relationId: 29, sampleId: 'synthetic',
          reportType: '运动基因', indexId: '运动基因#/sports/0', indexName: '耐力潜力',
          level: 'VB_RESEARCH_MID',
        }],
      }
    },
  })
  await page.loadBioReportResults()
  assert.equal(queries.length, 1)
  assert.equal(queries[0].reportType, '运动基因')
  assert.equal(page.loadFailed.value, false)
  assert.equal(page.bioReportResults.value.length, 1)
  assert.equal(page.bioReportResults.value[0].id, 101)

  const mismatchPage = bio.useBioReportPageData('运动能力', {
    userStore: { token: 'sport-mismatch', userInfo: { userId: 17 } },
    memberStore: { selectedRelationId: 29 },
    resolveContext: async () => ({ userId: 17, relationId: 29 }),
    readReportList: async () => ({
      code: 200,
      data: [{
        id: 102, userId: 17, relationId: 29, sampleId: 'synthetic',
        reportType: '饮食偏好', indexId: '饮食偏好#/diet/0', indexName: '错误分类项',
        level: 'VB_RESEARCH_MID',
      }],
    }),
  })
  await mismatchPage.loadBioReportResults()
  assert.equal(mismatchPage.loadFailed.value, true)
  assert.deepEqual(mismatchPage.bioReportResults.value, [])
})

test('a compact research list rejects rows belonging to another member', async () => {
  const { row } = sample()
  const compact = { ...row, reportType: '遗传性疾病', rawDataJson: undefined }
  const queries = []
  const page = bio.useBioReportPageData(compact.reportType, {
    userStore: { token: 'test', userInfo: { userId: row.userId } },
    memberStore: { selectedRelationId: row.relationId },
    resolveContext: async () => ({ userId: row.userId, relationId: row.relationId }),
    readReportList: async query => {
      queries.push(query)
      return { code: 200, data: [{ ...compact, relationId: 30 }] }
    },
  })
  await page.loadBioReportResults()
  assert.equal(queries.length, 1)
  assert.equal(queries[0].includeRawData, undefined)
  assert.equal(page.loadFailed.value, true)
  assert.deepEqual(page.bioReportResults.value, [])
})

test('低档映射到中档时，正文、列表和检索不残留原方向', () => {
  const { row, raw } = sample()
  row.level = 'VB_RESEARCH_LOW'
  raw.research_band_v1.band = '低档'
  Object.assign(raw.research_formal_text_v1, { sourceBand: '低档', copyBand: '中档' })
  row.rawDataJson = JSON.stringify(raw)
  const result = template.buildResearchTemplateDetail(row, raw)
  assert.equal(result.band, '中档')
  assert.equal(result.riskMeaning, template.getResearchTemplateCopy(row).bodies['中档'])
  const list = display.asFinalReportRow(row)
  assert.equal(list.finalDisplay.label, '中档')
  assert.equal(list.finalDisplay.color, '#9c6500')
  assert.equal(list.sourceLevel, 'VB_RESEARCH_LOW')
  assert.doesNotMatch(list.finalDisplay.searchFields.at(-1).text, /低档/)
})

test('仅合并研究副本中的两个香菜别名，保留饮食偏好项目', async () => {
  const { isMergedCilantro } = await server.ssrLoadModule('/src/features/gene/api/gene.ts')
  const { row } = sample()
  for (const [reportType, indexId, merged] of [
    ['遗传特征', '遗传特征#/genetic_profile/categories/1/traits/1', true],
    ['研究项目', '研究项目#/genetic_traits_categories/categories/3/traits/0/items/1', true],
    ['饮食偏好', '饮食偏好#/food_preferences/categories/3/traits/12', false],
  ]) {
    const entry = { ...row, reportType, indexId, sampleId: 'VB_RESEARCH_COPY_0123456789ABCDEF' }
    assert.equal(isMergedCilantro(entry), merged)
    assert.equal(isMergedCilantro({ ...entry, sampleId: 'another' }), false)
  }
})

test('presentation uses the catalogue identity, keeping stored bands and special states intact', async () => {
  const { presentReportResult } = await server.ssrLoadModule('/src/features/gene/model/reportPresentation.ts')
  for (const id of ['7d004ad5204c0d6e81fc','85ee521171caa391d5bd']) {
    for (const [band,expected,tone] of [['低档','高档','high'],['中档','中档','medium'],['高档','低档','low']]) {
      const source=Object.freeze({band,riskMeaning:'test'})
      const view=presentReportResult(source,id)
      assert.equal(view.band,expected)
      assert.equal(view.bandTone,tone)
      assert.equal(view.riskMeaning,source.riskMeaning)
      assert.equal(presentReportResult(source,'another'),source)
    }
  }
  for (const id of ['5bf95ee6abf28e458b0f','7ac31bb4ffa463e26b4b','502339e62311e28475bb','3b406c9ab81f89c95ffa','51b2e783dbafbb2ad5e5']) {
    assert.equal(presentReportResult({band:'中档'},id).band,'无法判断')
    assert.equal(presentReportResult({band:'待专项检测'},id).band,'待专项检测')
  }
  const view=presentReportResult({band:'中档',riskMeaning:'从这项遗传线索看，您的腋下体味较明显的遗传倾向相对较高。'},'726361243fd431381da1')
  assert.equal(view.band,'较明显')
  assert.match(view.riskMeaning,/较明显。$/)
  assert.equal(presentReportResult({title:'香菜偏好'},'d0342fcbc632cb2152a9').title,'香菜喜好')
})

test('only catalogue aliases are suppressed across regular and original research reports', async () => {
  const { isMergedCilantro } = await server.ssrLoadModule('/src/features/gene/api/gene.ts')
  for (const [reportType,indexId] of [['遗传特征','6c8b0fe28a11860372c4'],['研究项目','9d92421abd7e5f87d05b']]) {
    assert.ok(isMergedCilantro({reportType,indexId}))
    assert.equal(isMergedCilantro({reportType:'饮食偏好',indexId}),false)
  }
  const research={reportType:'遗传特征',indexId:'遗传特征#/genetic_profile/categories/1/traits/1',level:'VB_RESEARCH_LOW'}
  assert.ok(isMergedCilantro({...research,sampleId:'VB_RESEARCH_20261207_R1_A'}))
  assert.equal(isMergedCilantro({...research,sampleId:'other'}),false)
})

test('observation labels follow the bound sentence, not an unrelated grade', async () => {
  const { default: scope } = await import('../../src/features/gene/model/researchReadingScope.json', { with: { type: 'json' } })
  const { default: catalogue } = await import('../../src/features/gene/model/geneConsolidatedCopy.json', { with: { type: 'json' } })
  const { default: lineage } = await import('../../src/features/gene/model/researchTemplateLineage.json', { with: { type: 'json' } })
  const expected = {
    rs1815739: ['爆发力较好', '爆发力中等', '爆发力偏弱'],
    rs762551: ['吸烟时较慢', '吸烟时较慢', '吸烟时较快'],
    rs10166942: ['较高温度感到冷痛', '接近常见水平', '较低温度感到冷痛'],
  }
  let checked = 0
  for (const [indexId, id] of Object.entries(scope.ids)) {
    const entry = scope.observations[id]
    if (!entry || !expected[entry.rs]) continue
    const { rs, ref, alt, coordinate, gene, copy } = entry
    for (const [i, genotype] of [ref+'/'+ref, ref+'/'+alt, alt+'/'+alt].entries()) {
      const { row, raw } = sample()
      Object.assign(row, { indexId, reportType: indexId.split('#')[0], indexName: lineage[indexId]?.sourceName ?? catalogue.items.find(x => x.id === id).sourceName })
      delete raw.research_formal_text_v1
      Object.assign(raw.research_loci_v1, { project: indexId, template: row.reportType,
        rows: [{ coordinate, id: rs, qualified: true, gene, genotype }] })
      row.rawDataJson = JSON.stringify(raw)
      const detail = template.buildResearchTemplateDetail(row, raw)
      if (indexId === '运动基因#/sports_nutrition_profile/categories/1/traits/6') {
        assert.equal(rs, 'rs1815739')
        assert.equal(detail.band, '已分型')
        assert.ok(detail.riskMeaning.includes(['R/R', 'R/X', 'X/X'][i]))
        assert.doesNotMatch(detail.riskMeaning, /爆发力/)
      } else {
        assert.equal(detail.band, expected[rs][i], indexId)
        assert.equal(detail.riskMeaning, copy[i])
      }
      assert.equal(detail.bandTone, 'unrated')
      const list = display.asFinalReportRow(row)
      assert.equal(list.level, detail.band)
      assert.equal(list.sourceLevel, 'VB_RESEARCH_HIGH')
      raw.research_loci_v1.rows[0].coordinate = 'chr1:1'
      assert.notEqual(template.buildResearchTemplateDetail(row, raw).band, detail.band)
      checked++
    }
  }
  assert.equal(checked, 15)
})

test('earwax labels require unambiguous item-specific copy', async () => {
  const { presentReportResult } = await server.ssrLoadModule('/src/features/gene/model/reportPresentation.ts')
  const item = 'e046ca658a3abad29be3'
  for (const [riskMeaning, label] of [['耳垢偏干、易碎。', '偏干'], ['耳垢偏湿。', '偏湿'], ['偏干或偏湿', '中档']]) {
    const view = { riskMeaning, band: '中档' }
    assert.equal(presentReportResult(view, item).band, label)
    assert.equal(presentReportResult(view, 'other'), view)
    assert.equal(presentReportResult({ ...view, band: '无法判断' }, item).band, '无法判断')
  }
})

test('R109 separates a verified low reading from its full-panel findings, not the preview count', () => {
  const reportType = '遗传性疾病'
  const row = { id: 8, reportType, indexName: '多囊肾', level: 'VB_RESEARCH_LOW',
    indexId: '遗传性疾病#/genetic_disorder/categories/5/traits/3' }
  for (const sample of ['VB_RESEARCH_20261207_R1_A', 'VB_RESEARCH_20261207_R1_B', 'VB_RESEARCH_COPY_A0123456789ABCDE']) {
    const panel = { sample, key: row.indexId, category: reportType, item: row.id,
      listed: 10, used: 8, read: 8, total: 10, evaluated: 8, genes: 1, hits: 0, other: 0, positive: 0,
      top: Array.from({ length: 5 }, (_, i) => ['GENE', 'test' + i, 'C→G', '未命中']) }
    const project = { ...row, sampleId: sample }
    const raw = { report65: true, singleReading: true, research_preview: true, review_v1: panel,
      research_band_v1: { band: '低档', used: 8, listed: 10 },
      research_loci_v1: { schema: 'VB_RESEARCH_LOCI_V1', sample, project: row.indexId, template: reportType, listed: 10, rows: [] } }
    const detail = (change = {}) => template.buildResearchTemplateDetail(project, { ...raw, ...change })
    const result = detail()
    assert.equal(result.riskMeaning, '您的多囊肾遗传风险偏低。')
    assert.equal(result.variantSummary.at(-1).text, '本次可判读8个位点，未检出与多囊肾相关的致病或可能致病变异。')
    assert.equal(result.locusTables[0].rows.length, 5)
    assert.equal(display.asFinalReportRow({ ...project, rawDataJson: JSON.stringify(raw) }).finalDisplay.searchFields.at(-1).text, result.riskMeaning)
    for (const change of [{ hits: 1 }, { evaluated: 7 }, { other: 1 }, { item: 9 }, { sample: 'other' },
      { positive: 1 }, { key: 'other' }, { read: 0 }, { used: 0 }, { category: 'other' }]) {
      const d = detail({ review_v1: { ...panel, ...change } })
      assert.notEqual(d.riskMeaning, result.riskMeaning)
      assert.ok(!d.variantSummary.some(v => v.text.includes('未检出与')))
    }
    for (const change of [{ report65: false }, { singleReading: false }, { review_v1: undefined }])
      assert.notEqual(detail(change).riskMeaning, result.riskMeaning)
    if (sample.includes('COPY')) assert.match(detail({ singleReading: false }).riskMeaning, /^在本次可判读的/)
  }
})
