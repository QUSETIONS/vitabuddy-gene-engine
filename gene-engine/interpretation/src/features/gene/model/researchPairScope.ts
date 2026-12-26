import type { RelationShip } from '@/api/relationShip'
import type { BioReportResult } from '../api/gene'
export const RESEARCH_COMPARE_ROUTE = '/pagesGene/ResearchCompare/ResearchCompare'
export const PAIR_SIDES = ['C1','C2'] as const
export type PairSide = typeof PAIR_SIDES[number]
export type Sides<T> = Record<PairSide,T>
export type PairScope = { owner: number; members: Sides<number> }
const names: Sides<string> = { C1:'研究对照 · 较浅', C2:'研究对照 · 较深' }
export function positiveId(value: unknown) {
  const n = Number(value)
  return Number.isSafeInteger(n) && n > 0 ? n : null
}
export function resolveResearchPair(members: RelationShip[], owner: unknown): Sides<number> | null {
  const u = positiveId(owner)
  if (!u) return null
  const matches = PAIR_SIDES.map(s => members.filter(r => r.nickName?.trim() === names[s] && (r.owner == null || positiveId(r.owner) === u)))
  if (matches.some(m => m.length !== 1)) return null
  const [C1,C2] = matches.map(m => positiveId(m[0].id))
  return C1 && C2 && C1 !== C2 ? {C1,C2} : null
}
export const isResearchPairIdentity = (r: BioReportResult, scope: PairScope, side: PairSide) =>
  positiveId(r.userId) === scope.owner && positiveId(r.relationId) === scope.members[side] &&
  r.sampleId === 'VB_RESEARCH_20261207_R1_' + side && positiveId(r.id) !== null &&
  Boolean(r.indexId?.trim() && r.reportType?.trim() && r.indexName?.trim())
