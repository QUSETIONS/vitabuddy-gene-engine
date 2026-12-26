import { isGeneV4LocalReviewEnabled } from './geneV4LocalMode'
import { getGeneV4ContextRevision, primeGeneV4CategoryContext, type V4Row } from './geneV4Review'

type Query = { userId: number; relationId: number; reportType: string; includeRawData: true }
type FetchRows = (query: Query) => Promise<{ code?: number; data?: V4Row[] }>
const pending = new Map<string, number>()
let requestSequence = 0
export const canLoadGeneV4DetailContext = (row: V4Row, enabled = isGeneV4LocalReviewEnabled()) => enabled
  && row.reportType === '药物指南' && row.userId != null && row.relationId != null && Boolean(row.sampleId)

/** A direct drug-detail link needs the same authorized member context as its category list. */
export const loadGeneV4DetailContext = async (row: V4Row, fetchRows: FetchRows, enabled = isGeneV4LocalReviewEnabled(), isCurrent = () => true): Promise<boolean> => {
  if (!canLoadGeneV4DetailContext(row, enabled) || row.userId == null || row.relationId == null || !row.sampleId) return false
  const key = JSON.stringify([row.userId, row.relationId, row.sampleId, row.reportType])
  const sequence = ++requestSequence, revision = getGeneV4ContextRevision(row)
  pending.set(key, sequence)
  try {
    const response = await fetchRows({ userId: row.userId, relationId: row.relationId, reportType: row.reportType, includeRawData: true })
    if (pending.get(key) !== sequence || !isCurrent() || getGeneV4ContextRevision(row) !== revision) return false
    if ((response.code != null && Number(response.code) !== 200) || !Array.isArray(response.data)) return false
    const sameSample = response.data.filter(r => r.userId === row.userId && r.relationId === row.relationId
      && r.sampleId === row.sampleId && r.reportType === row.reportType)
    // Include the just-fetched detail last: it is newer than a cached category response.
    primeGeneV4CategoryContext(row, [...sameSample.filter(r => r.id !== row.id), row])
    return sameSample.length > 0
  } catch {
    // Detail remains usable with its own calls; a context failure is not a missing report.
    return false
  } finally {
    if (pending.get(key) === sequence) pending.delete(key)
  }
}
