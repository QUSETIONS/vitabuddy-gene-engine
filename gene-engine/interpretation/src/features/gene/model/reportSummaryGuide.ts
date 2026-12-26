import type { BioReportTypeSummary } from '../api/gene'
import { readResearchResult } from './researchReportResult'

export const isResearchReportSummary = (
  categories: readonly Pick<BioReportTypeSummary, 'previewRows'>[],
): boolean => {
  // The summary DTO carries the server's result marker, not the full detail JSON.
  const levels = categories.flatMap(category => category.previewRows || [])
  return levels.length > 0 && levels.every(row => readResearchResult(row, null) !== null)
}

export const getReportSummaryGuide = (research: boolean): string => research
  ? '按分类查看项目介绍、报告结果和已提供的位点记录。'
  : '按分类浏览结果。点击具体项目，查看风险解读、位点详情和建议。'
