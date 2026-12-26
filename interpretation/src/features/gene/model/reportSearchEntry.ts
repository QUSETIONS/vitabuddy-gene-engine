import { getResearchTemplateCopy } from './researchReportTemplate'
import { asFinalReportRow } from './finalReportDisplay'
import type { BioReportResult } from '@/api/gene'
import { getBioReportDisplayTitle } from '@/pagesGene/utils/bioReportPage'

type SearchField = { label: string; text: string }
export type SearchEntry = { row: BioReportResult; title: string; fields: SearchField[] }

// Build from the same identity-checked display model used by the detail page.
export function buildSearchEntry(row: BioReportResult): SearchEntry {
  const final = row.finalDisplay ? row : asFinalReportRow(row)
  const title = final.displayName || getBioReportDisplayTitle(row.indexName)
  const fields: SearchField[] = [{ label: '项目名称', text: title }]
  if (row.indexName && row.indexName !== title && !getResearchTemplateCopy(row)) fields.push({ label: '原项目名称', text: row.indexName })
  fields.push(...(final.finalDisplay?.searchFields || []))
  // Do not retain the multi-megabyte rawDataJson, sample identifier or genotype data in the search index.
  const cleanRow = { id: row.id, userId: row.userId, relationId: row.relationId, reportType: row.reportType,
    indexName: row.indexName, indexId: row.indexId, level: final.level, categoryName: row.categoryName,
    analysis: '', sampleId: '' } as BioReportResult
  return { row: cleanRow, title, fields }
}
