import type { BioReportResult } from '../api/gene'
import { getGeneAssociationDecision } from './geneAssociationDecision'
import { hasKnownGeneConditionRule } from './geneAssociationEvidence'
import { getConsolidatedCopy } from './geneConsolidatedCopy'
import { getReaderResult } from './geneReportReader'
import { PUBLISHED_TYPING_IDS } from './geneV4Specific'
import { readResearchResult } from './researchReportResult'

export const needsHereditaryListEvidence = (row: BioReportResult): boolean => {
  if (row.reportType !== '遗传性疾病' || row.rawDataJson || !Number.isSafeInteger(row.id) || row.id <= 0) return false
  if (readResearchResult(row, null)) return false
  const project = getConsolidatedCopy(row)
  if (!project) return false
  // Published typing requires the qualified observations, not the summary text alone.
  if (PUBLISHED_TYPING_IDS.has(project.id)) return true

  const facts = getReaderResult(row)
  if (hasKnownGeneConditionRule(project.sourceName) && facts.differences !== 0) return true
  // Some old records only establish the panel size in their complete appendix.
  return facts.called != null && facts.called > 0 && getGeneAssociationDecision(row)?.listedLocusCount == null
}

export const loadHereditaryListEvidence = async (
  rows: BioReportResult[],
  fetchRawRow: (id: number) => Promise<BioReportResult | null>,
): Promise<BioReportResult[]> => Promise.all(rows.map(async row => {
  if (!needsHereditaryListEvidence(row)) return row
  const full = await fetchRawRow(row.id)
  if (!full?.rawDataJson || full.id !== row.id || full.userId !== row.userId || full.relationId !== row.relationId
    || full.sampleId !== row.sampleId || full.reportType !== row.reportType || full.indexId !== row.indexId
    || full.indexName !== row.indexName || full.level !== row.level) return row
  return { ...row, rawDataJson: full.rawDataJson }
}))
