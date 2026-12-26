import { alignedTitle } from './reportAlignment'
import { presentReportResult } from './reportPresentation'
import type { BioReportResult } from '../api/gene'
import { getBioReportDisplayColor, getBioReportDisplayTitle, parseBioReportRawData } from './bioReportDisplayFields'
import { applyGeneAssociationDecision, asAssociationReportRow, getGeneAssociationDecision } from './geneAssociationDecision'
import { applyLocalCopyReview, applyLocalCsvTemplateReview } from './geneLocalCopyReview'
import { asReaderReportRow, getReaderResult } from './geneReportReader'
import { applyGeneUserResultCopy, asGeneUserResultRow, geneUserResultText } from './geneUserResultCopy'
import { applyGeneV4Review, asGeneV4ReviewRow } from './geneV4Review'
import { buildVisualReportDetailDisplay } from './visualReportDetail'
import registry from './geneConsolidatedCopy.json'
import { getConsolidatedCopy } from './geneConsolidatedCopy'
import { readResearchResult } from './researchReportResult'
import { buildResearchTemplateDetail, getResearchTemplateCopy } from './researchReportTemplate'

type Raw = ReturnType<typeof parseBioReportRawData>
type Options = { draftPreview?: boolean; localHost?: string; localReview?: boolean }
const scoringRow = (row: BioReportResult) => ({ ...row, relationId: row.relationId ?? undefined })
const toneColor = { low: '#20815f', medium: '#9c6500', high: '#c53c3c', unrated: '#64748b' } as const
const titleGroups = new Map<string, number>()
for (const item of registry.items) {
  const key = JSON.stringify([item.template, item.title])
  titleGroups.set(key, (titleGroups.get(key) || 0) + 1)
}

/** Keep the plain title for interpretation, but distinguish catalogue records bearing that title. */
export const reportSourceQualifier = (row: BioReportResult): string => {
  const raw = parseBioReportRawData(row.rawDataJson)
  const research = readResearchResult(row, raw)
  if (research) return ''
  const entry = getConsolidatedCopy(row)
  if (!entry || (titleGroups.get(JSON.stringify([entry.template, entry.title])) || 0) < 2) return ''
  return entry.sourceName !== entry.title ? entry.sourceName : ''
}

export function buildFinalVisualReportDisplay(row: BioReportResult, raw: Raw, options: Options = {}) {
  const display = buildVisualReportDetailDisplay(row, raw)
  if (!display) return null
  const initial = options.draftPreview && row.id < 0
    ? applyLocalCopyReview(display, row, true)
    : applyLocalCsvTemplateReview(display, row, true, options.localHost ?? '')
  const evidenceRow = scoringRow(row)
  const result = applyGeneUserResultCopy(
    applyGeneV4Review(applyGeneAssociationDecision(initial, row, raw), evidenceRow, raw, options.localReview), evidenceRow,
  )
  return presentReportResult(result, getConsolidatedCopy(row)?.id)
}

export function resolveLegacyReportResult(row: BioReportResult, raw: Raw, localReview?: boolean) {
  const reader = getReaderResult(row, raw)
  const reviewed = asGeneUserResultRow(asGeneV4ReviewRow(asAssociationReportRow(asReaderReportRow(scoringRow(row))), localReview))
  const decision = getGeneAssociationDecision(row, raw)
  const override = reviewed.level !== row.level || Boolean(decision && decision.status !== 'existing-model')
  return { reader, override, level: override || !reader.showBand ? reviewed.level : reader.label }
}

/**
 * Resolve from the same authenticated, full row as the detail page. The derived presentation carries
 * no new genetic facts; drop the raw JSON from list state after extracting labels and searchable prose.
 */
export function asFinalReportRow(row: BioReportResult, options: Options = {}): BioReportResult {
  const raw = parseBioReportRawData(row.rawDataJson)
  const research = readResearchResult(row, raw)
  if (research) {
    const template = raw && buildResearchTemplateDetail(row, raw)
    const item = getResearchTemplateCopy(row)
    const title = template?.title || (item ? alignedTitle(item) : getBioReportDisplayTitle(row))
    const label = template?.band || research.label
    const color = template ? toneColor[template.bandTone] : research.color
    const description = label === research.label
      ? research.description
      : [label, research.coverage].filter(Boolean).join('；')
    return {
      ...row,
      rawDataJson: undefined,
      sourceLevel: row.sourceLevel ?? row.level,
      level: label,
      displayName: title,
      finalDisplay: { label, color, needsFullText: !raw,
        searchFields: [
          ...(template?.introduction || []).filter(block => block.refs.length || block.text !== '原项目暂未提供介绍。').map(block => ({ label: '项目介绍', text: block.text })),
          { label: '结果解读', text: (template?.reviewPanel || (raw as any)?.report65 === true) && template
            ? template.riskMeaning : raw ? [description, template?.riskMeaning].filter(Boolean).join('；') : label },
        ] },
    }
  }
  const visual = buildFinalVisualReportDisplay(row, raw, options)
  const legacy = visual ? null : resolveLegacyReportResult(row, raw, options.localReview)
  const visible = visual?.showBand === false ? '' : visual?.band ?? legacy?.level ?? ''
  const title = visual?.title ?? getBioReportDisplayTitle(row)
  const qualifier = reportSourceQualifier(row)
  const fields = visual ? [
    ...visual.introduction.map(block => ({ label: block.label || '项目介绍', text: block.text })),
    ...(visual.riskMeaning ? [{ label: '结果解读', text: visual.riskMeaning }] : []),
    ...visual.actions.map(action => ({ label: action.title || '建议', text: action.text })),
  ] : row.analysis ? [{ label: '项目描述', text: row.analysis }] : []
  return {
    ...row,
    rawDataJson: row.reportType === '全基因组WGS' ? row.rawDataJson : undefined,
    sourceLevel: row.sourceLevel ?? row.level,
    level: visible,
    displayName: qualifier ? `${title}（${qualifier}）` : title,
    finalDisplay: {
      label: visible, color: visual ? toneColor[visual.bandTone] : getBioReportDisplayColor(visible),
      searchFields: fields,
    },
  }
}

type PreviewIdentity = Pick<BioReportResult, 'id' | 'userId' | 'relationId' | 'sampleId' | 'reportType' | 'indexId' | 'indexName'>
export type SummaryPreview = { row: BioReportResult; category: string }
export const sameReportRecord = (a: PreviewIdentity, b: PreviewIdentity): boolean =>
  a.id === b.id && a.userId === b.userId && a.relationId === b.relationId
  && a.sampleId === b.sampleId && a.reportType === b.reportType
  && a.indexId === b.indexId && a.indexName === b.indexName

/** The summary already has a small shortlist; resolve only the cards it may actually render. */
export async function loadFinalSummaryPreviews(
  previews: readonly SummaryPreview[], read: (row: BioReportResult) => Promise<BioReportResult[]>,
  stillCurrent: () => boolean = () => true,
) {
  if (!stillCurrent()) return []
  const loaded = await Promise.allSettled(previews.slice(0, 3).map(async (entry) => {
    const [full, ...others] = await read(entry.row)
    if (!stillCurrent() || !full || others.length || !sameReportRecord(full, entry.row)) return null
    if (entry.row.reportType !== '全基因组WGS' && !full.rawDataJson && entry.row.readerEvidenceJson?.includes('VB_READER_EVIDENCE_V1')) return null
    const row = asFinalReportRow(full)
    return row.finalDisplay && row.finalDisplay.label ? { category: entry.category, row } : null
  }))
  if (!stillCurrent()) return []
  return loaded.flatMap(result => result.status === 'fulfilled' && result.value ? [result.value] : [])
}

export function legacyReportConclusion(row: BioReportResult, raw: Raw) {
  const final = resolveLegacyReportResult(row, raw)
  return { ...final, meaning: geneUserResultText(scoringRow(row), final.level, !final.override && final.reader.showBand ? final.reader.meaning : '') }
}
