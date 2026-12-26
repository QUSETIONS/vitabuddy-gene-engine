import type { BioReportResult, BioReportTypeSummary } from '@/api/gene'

type PreviewIndexRow = {
  number: number
  file: string
  id: string
  title: string
  displayTitle?: string
  level: string
  template: string
  analysis: string
  readerEvidenceJson?: string
}
type PreviewIndex = {
  manifest: { sample_alias: string; items: number; templates: Record<string, number> }
  items: PreviewIndexRow[]
}

let indexPromise: Promise<PreviewIndex> | null = null

export const isLocalVisualReportPreview = (value?: string): boolean =>
  value === '1' && import.meta.env.DEV && typeof window !== 'undefined'
  && (window as Window & { __VITABUDDY_LOCAL_PREVIEW__?: boolean }).__VITABUDDY_LOCAL_PREVIEW__ === true

const readIndex = (): Promise<PreviewIndex> => {
  if (!indexPromise) {
    indexPromise = fetch('/__visual_report_preview__/index').then((response) => {
      if (!response.ok) throw new Error(`本地报告索引 HTTP ${response.status}`)
      return response.json() as Promise<PreviewIndex>
    }).catch((error) => {
      indexPromise = null
      throw error
    })
  }
  return indexPromise
}

const asReportRow = (entry: PreviewIndexRow, sample: string): BioReportResult => ({
  id: -entry.number,
  userId: -1,
  relationId: -1,
  sampleId: sample,
  reportType: entry.template,
  categoryName: entry.template,
  indexId: entry.id,
  indexName: entry.title,
  displayName: entry.displayTitle || null,
  level: entry.level,
  analysis: entry.analysis,
  readerEvidenceJson: entry.readerEvidenceJson,
})

export const getLocalVisualReportSummary = async (): Promise<BioReportTypeSummary[]> => {
  const index = await readIndex()
  return Object.entries(index.manifest.templates).map(([reportType, resultCount]) => ({
    reportType,
    resultCount,
    previewRows: index.items.filter((item) => item.template === reportType).slice(0, 3)
      .map((item) => asReportRow(item, index.manifest.sample_alias)),
  }))
}

export const getLocalVisualReportRows = async (reportType: string): Promise<BioReportResult[]> => {
  const index = await readIndex()
  return index.items.filter((item) => item.template === reportType)
    .map((item) => asReportRow(item, index.manifest.sample_alias))
}

export const getLocalVisualReportItem = async (id: number): Promise<BioReportResult | null> => {
  if (!Number.isSafeInteger(id) || id >= 0) return null
  const index = await readIndex()
  const entry = index.items.find((item) => item.number === -id)
  if (!entry) return null
  const response = await fetch(`/__visual_report_preview__/item?number=${entry.number}`)
  if (!response.ok) throw new Error(`本地报告项目 HTTP ${response.status}`)
  const raw = await response.json() as Record<string, unknown>
  if (raw.trait_id !== entry.id || raw.name_cn !== entry.title || raw.template_name !== entry.template || raw.level !== entry.level) {
    throw new Error('本地报告项目与索引不一致')
  }
  return { ...asReportRow(entry, index.manifest.sample_alias), rawDataJson: JSON.stringify(raw) }
}
