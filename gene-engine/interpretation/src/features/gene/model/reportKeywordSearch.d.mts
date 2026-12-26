import type MiniSearch from 'minisearch'
import type { SearchEntry } from './reportSearchEntry'

type Snippet = { label: string; before: string; match: string; after: string }
type ReportSearchMatch = Pick<SearchEntry, 'row' | 'title'> & {
  match: Snippet & { kind: 'exact' | 'alias' | 'multi' }
  score: number
  tier: number
  order: number
}
export type ReportSearchIndex = { entries: SearchEntry[]; engine: MiniSearch }
export function tokenizeReportText(value: string): string[]
export function findKeywordMatch(fields: SearchEntry['fields'], keyword: string): Snippet | null
export function createReportSearchIndex(entries: SearchEntry[]): ReportSearchIndex
export function searchReportIndex(input: ReportSearchIndex | SearchEntry[], keyword: string): ReportSearchMatch[]
