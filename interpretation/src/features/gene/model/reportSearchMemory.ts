import type { ReportSearchIndex } from './reportKeywordSearch.mjs'

const INDEX_TTL_MS = 300_000
const indices = new Map<string, { value: ReportSearchIndex; expiresAt: number }>()
export function clearReportIndices() { indices.clear() }

/** Ephemeral, session-scoped search state; never written to browser storage. */
let sessionToken = ''
const states = new Map<string, { query: string; scrollTop: number }>()
export function setSearchSession(token: string) {
  if (token !== sessionToken) { states.clear(); indices.clear(); sessionToken = token }
}
function key(userId: number | null, relationId: number | null) { return `${userId ?? ''}:${relationId ?? ''}` }
export function rememberReportSearch(userId: number | null, relationId: number | null, query: string, scrollTop: number) {
  if (!sessionToken || userId == null || relationId == null) return
  const id = key(userId, relationId)
  if (!query.trim()) { states.delete(id); return }
  states.set(id, { query, scrollTop: Math.max(0, Number(scrollTop) || 0) })
  if (states.size > 12) states.delete(states.keys().next().value!)
}
export function recallReportSearch(userId: number | null, relationId: number | null) {
  if (!sessionToken || userId == null || relationId == null) return null
  return states.get(key(userId, relationId)) || null
}

/** Cache only the sanitized in-memory index, briefly and separately for each member. */
export function rememberReportIndex(userId: number | null, relationId: number | null, value: ReportSearchIndex, now = Date.now()) {
  if (!sessionToken || userId == null || relationId == null) return
  const id = key(userId, relationId)
  indices.delete(id)
  indices.set(id, { value, expiresAt: now + INDEX_TTL_MS })
  if (indices.size > 2) indices.delete(indices.keys().next().value!)
}
export function recallReportIndex(userId: number | null, relationId: number | null, now = Date.now()) {
  if (!sessionToken || userId == null || relationId == null) return null
  const id = key(userId, relationId)
  const found = indices.get(id)
  if (!found) return null
  if (found.expiresAt <= now) { indices.delete(id); return null }
  return found.value
}
