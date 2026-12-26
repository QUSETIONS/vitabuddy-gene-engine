export interface BioReportResult {
  id: number
  userId: number
  relationId?: number | null
  sampleId: string
  reportType: string
  categoryName: string
  parentTraitId?: string | null
  parentTraitName?: string | null
  indexId: string
  indexName: string
  /** Optional presentation title; indexName remains the source identity. */
  displayName?: string | null
  /** Derived from the final detail resolver, not an API input or scoring override. */
  finalDisplay?: { label: string; color: string; searchFields: { label: string; text: string }[]; needsFullText?: boolean }
  level: string
  unit?: string | null
  analysis: string
  /** Original score kept when level is normalized for presentation. */
  sourceLevel?: string
  /** Account-scoped compact evidence projected from the stored report, never a global sample. */
  readerEvidenceJson?: string | null
  rawDataJson?: string | null
  createTime?: string | null
}

/** 汇总页的轻量报告数据：每类总数与最多三条预览。 */
export interface BioReportTypeSummary {
  reportType: string
  resultCount: number
  previewRows: BioReportResult[]
}

// Stable identity only: keep the food-preference project, not duplicate source rows.
const cilantroAliases = new Map([
  ['遗传特征', '遗传特征#/genetic_profile/categories/1/traits/1'],
  ['研究项目', '研究项目#/genetic_traits_categories/categories/3/traits/0/items/1'],
])
const standardAliases = new Map([
  ['遗传特征', '6c8b0fe28a11860372c4'],
  ['研究项目', '9d92421abd7e5f87d05b'],
])
const isOriginalResearch = (row: BioReportResult) =>
  /^VB_RESEARCH_20261207_R1_(A|B|C1|C2)$/.test(row.sampleId) && row.level?.startsWith('VB_RESEARCH_')
const isResearchCopy = (row: BioReportResult) =>
  /^VB_RESEARCH_COPY_[A-F0-9]{16}$/.test(row.sampleId) && row.level?.startsWith('VB_RESEARCH_')
export const isMergedCilantro = (row: BioReportResult) =>
  !!row.indexId && (standardAliases.get(row.reportType) === row.indexId ||
    ((isResearchCopy(row) || isOriginalResearch(row)) && cilantroAliases.get(row.reportType) === row.indexId))


// Use the host's authenticated request implementation via readReportList.
export async function getBioReportResultPublicListApi(
  query: { userId: number; relationId: number; reportType: string; includeRawData?: boolean; id?: number },
  sourceOnly?: boolean,
): Promise<{code: number; data: BioReportResult[]}> {
  throw new Error("Inject readReportList")
}
