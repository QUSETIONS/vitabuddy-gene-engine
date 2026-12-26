// Synthetic example only. A special result must belong to the current sample and item.
import test from 'node:test'
import assert from 'node:assert/strict'
import { createServer } from 'vite'
import { fileURLToPath } from 'node:url'

function sample(side, count = 20) {
  const row = { id: side === 'C1' ? 7 : 8, userId: 1, relationId: side === 'C1' ? 2 : 3,
    indexId: '遗传性疾病#/genetic_disorder/categories/0/traits/4', indexName: '亨廷顿舞蹈症',
    reportType: '遗传性疾病', level: 'VB_RESEARCH_SPECIAL', sampleId: 'VB_RESEARCH_20261207_R1_' + side }
  const raw = { research_preview: true, research_band_v1: { reason: 'dedicated_repeat_call', used: 0, listed: 2, band: null },
    research_htt_v1: { schema: 'VB_RESEARCH_HTT_V1', item: row.id, project: row.indexId, sample: row.sampleId,
      status: 'computed', classification: 'normal_range', detail: {
        repeat_counts: [14,count], confidence_intervals: [[14,14],[count,count]], spanning_reads: [3,4],
        anchor_templates: [1,3], method: 'ExpansionHunter v5.0.0', coverage: 15, region: 'chr4:3074876-3074933',
        reference: 'GRCh38', repeat_unit: 'CAG',
      } } }
  return { ...row, rawDataJson: JSON.stringify(raw) }
}

test('HTT: bind calls, preserve old research rows, compare both repeat counts and keep counts out of search', async () => {
  const root = fileURLToPath(new URL('../../', import.meta.url))
  const server = await createServer({ root, configFile: false, appType: 'custom', logLevel: 'silent',
    resolve: { alias: { '@': root + 'src' } }, server: { middlewareMode: true, watch: null } })
  try {
    const load = name => server.ssrLoadModule('/src/features/gene/model/' + name + '.ts')
    const { asFinalReportRow } = await load('finalReportDisplay')
    const { buildSearchEntry } = await load('reportSearchEntry')
    const { buildResearchTemplateDetail } = await load('researchReportTemplate')
    const { indexResearchPair, buildPairDetail } = await load('researchPairCompare')
    const C1 = sample('C1'), C2 = sample('C2',21)
    const raw = JSON.parse(C1.rawDataJson)
    const detail = buildResearchTemplateDetail(C1, raw)
    assert.equal(detail.band, '正常范围（研究估计）')
    assert.equal(asFinalReportRow(C1).level, detail.band)
    assert.match(detail.variantSummary[0].text, /14 \/ 20 次/)
    assert.match(detail.variantSummary[1].text, /建议复核/)
    assert.doesNotMatch(JSON.stringify(buildSearchEntry(C1)), /14 \/ 20|research_htt_v1|VB_RESEARCH_20261207/)
    const scope = { owner: 1, members: { C1: 2, C2: 3 } }
    const [project] = indexResearchPair({ C1: [C1], C2: [C2] }, scope)
    assert.equal(project.changed, true)
    assert.equal(buildPairDetail({ C1,C2 }, scope, project).repeatSummary, 'CAG 重复次数不同')
    for (const bad of [{ ...C1, rawDataJson: undefined }, { ...C1, id: 99 }, { ...C1, sampleId: C2.sampleId },
      { ...C1, sampleId: 'VB_RESEARCH_COPY_0123456789ABCDEF' }, sample('C1',27)]) {
      assert.equal(asFinalReportRow(bad).level, '待专项检测')
    }
    raw.research_htt_v1.detail.confidence_intervals[1] = [20,27]
    assert.equal(buildResearchTemplateDetail(C1, raw).band, '待专项检测')
  } finally { await server.close() }
})
