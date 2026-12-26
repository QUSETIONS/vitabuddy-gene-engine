import type { VisualReportDetail } from './visualReportDetail'
import { getConsolidatedCopy } from './geneConsolidatedCopy'
import { getBioReportDisplayTitle } from './bioReportDisplayFields'

type LocalRow = { id: number; indexId?: string; indexName: string; reportType?: string; level: string; sourceLevel?: string }

/** One presentation mapper for both local sample and account-backed report routes. */
const applyCsvBandText = <T extends VisualReportDetail>(display: T, row: LocalRow): T => {
  const item = getConsolidatedCopy(row)
  if (!item) return display
  const title = getBioReportDisplayTitle(row)
  const next = { ...display, title, originalTitle: title === row.indexName ? null : row.indexName,
    assessmentTemplates: undefined, assessmentTemplatePreview: false }
  if (display.associationDecision && display.associationDecision.status !== 'existing-model') return next
  const level = row.sourceLevel ?? row.level
  if (!['低档', '中档', '高档'].includes(level) || display.band !== level) return next
  const body = (item.bodies as Record<string, string>)[level]?.trim()
  if (!body) return next
  const status = ({ approved: '已标记通过', draft: '文案草稿', 'needs-source-definition': '待核对' } as Record<string, string>)[item.status] ?? item.status
  return {
    ...next,
    showBand: true,
    headlineBeforeBand: `${title}的报告分档为`,
    headlineAfterBand: '。',
    riskMeaning: body,
    resultStatus: '',
    disclaimers: [...(display.disclaimers ?? []).filter(block => block.label !== '文案来源'), {
      label: '文案来源',
      text: `结果正文采用《基因报告项目介绍与结果文案汇总》对应档位文案；档位和检测记录沿用本次来源数据。CSV原审核字段：${status}。`,
      refs: [],
    }],
  }
}

/** Explicit local synthetic route; the original sample data is unchanged. */
export const applyLocalCopyReview = <T extends VisualReportDetail>(display: T, row: LocalRow, enabled: boolean): T => {
  if (!import.meta.env.DEV || !enabled || !Number.isSafeInteger(row.id) || row.id >= 0) return display
  return applyCsvBandText(display, row)
}

/** Local account-backed detail; production and source scoring remain unchanged. */
export const applyLocalCsvTemplateReview = <T extends VisualReportDetail>(
  display: T, row: LocalRow, enabled: boolean, host: string,
): T => {
  if (!import.meta.env.DEV || !enabled || !['localhost', '127.0.0.1', '::1', '[::1]'].includes(host)
    || !Number.isSafeInteger(row.id) || row.id <= 0) return display
  return applyCsvBandText(display, row)
}
