import registry from './geneReviewedResultCopy.json'
import { getConsolidatedCopy } from './geneConsolidatedCopy'
import { formatAssessmentText, formatVerifiedAssessment, type AssessmentText } from './geneAssessmentText'

type Identity = { indexId?: string; indexName: string; reportType?: string }
export type ReviewedAssessmentTemplate = AssessmentText & { level: string }
type ReviewedCopy = typeof registry.items[number]
const byId = new Map(registry.items.map(item => [item.id, item]))
const byName = new Map(registry.items.map(item => [`${item.template}\0${item.sourceName}`, item]))
export const getReviewedResultCopy = (row: Identity): ReviewedCopy | undefined => {
  const item = row.indexId ? byId.get(row.indexId) : byName.get(`${row.reportType}\0${row.indexName}`)
  const csv = getConsolidatedCopy(row)
  if (!item || !csv || item.sourceName !== row.indexName || item.template !== row.reportType
    || item.status !== csv.status) return undefined
  return { ...item, assessmentTitle: csv.title, bodies: csv.bodies }
}
export const getReviewedAssessmentTemplates = (row: Identity): ReviewedAssessmentTemplate[] => {
  const item = getReviewedResultCopy(row)
  if (!item || item.status !== 'approved') return []
  return ['低档', '中档', '高档'].flatMap(level => {
    const text = formatAssessmentText(item.assessmentTitle, level, (item.bodies as Record<string, string>)[level])
    return text ? [{ level, ...text, explanation: item.template === '健康风险' ? text.explanation.replace('从基因层面而言，', '从遗传角度看，') : text.explanation }] : []
  })
}

/** Local-only sample wording: never assigns a member's grade or clinical result. */
export const getLocalDraftPreviewTemplates = (row: Identity): ReviewedAssessmentTemplate[] => {
  const item = getReviewedResultCopy(row)
  if (!item || item.status !== 'draft') return []
  const levels = ['低档', '中档', '高档']
  const bodies = item.bodies as Record<string, string>
  if (levels.some(level => !bodies[level]?.trim() || /【|】/.test(bodies[level]))) return []
  return levels.flatMap(level => {
    const text = formatAssessmentText(item.assessmentTitle, level, bodies[level])
    if (!text) return []
    return [{ level, ...text, explanation: item.template === '遗传性疾病'
      ? text.explanation.replace('从基因层面而言，', '从遗传角度看，') : text.explanation }]
  })
}

/** Copy approval and calibrated personal interpretation are different review fields. */
export const getReviewedPersonalAssessment = (row: Identity, level: string, state: string): AssessmentText | null => {
  const item = getReviewedResultCopy(row)
  if (!item || item.status !== 'approved') return null
  return formatVerifiedAssessment(item.assessmentTitle, level,
    (item.bodies as Record<string, string>)[level] ?? '', item.clinicalPhenotypeMapping, state)
}

/** Source rows that repeat another row's study in the psychology list. Rows named for the opposite pole
 * (for example 抗暴力行为能力 for childhood aggression) carry a mirrored grade under the same display title,
 * and one- or two-locus rows duplicate a larger model; the aligned row stays as the group's result. */
const PSYCHOLOGY_REDUNDANT_SOURCES = new Set([
  '情感稳定性波动',
  '抗暴力行为能力', '抗抑郁心理韧性', '抗焦虑能力', '悲观主义倾向', '心理安全感倾向', '主观幸福感 (Subjective Well-being)',
  '延迟享受能力 (棉花糖测试遗传基础)', '损失厌恶程度', '刚毅/坚韧度', '适应能力', '抗压能力 (Resilience)', '情绪调节能力', '挫折耐受度',
  '冒险精神', '寻求新颖性倾向 (Novelty Seeking)', '直觉型/逻辑型决策倾向', '逻辑推理潜力', '抽象思维能力', '模式识别能力',
  '对积极反馈的敏感度', '认知灵活性', '注意力分配能力 (多任务处理)', '社交活跃度', '谨慎度', '组织条理性', '好奇心程度',
  '特立独行性 (Non-conformity)', '消费冲动性',
])

/** Rows to present for a psychology group; falls back to all rows so no group is emptied. */
export const preferredPsychologySources = <T extends Identity>(rows: readonly T[]): T[] => {
  const kept = rows.filter(row => !PSYCHOLOGY_REDUNDANT_SOURCES.has(row.indexName))
  return kept.length ? kept : [...rows]
}

/** A display group retains all account-scoped source rows, including disagreeing models. */
export const groupPsychologyReportRows = <T extends Identity & {
  id?: number; level: string; sourceLevel?: string; userId?: number; relationId?: number | null; sampleId?: string
}>(rows: readonly T[]) => {
  const groups = new Map<string, { key: string; title: string; rows: T[]; level: string }>()
  for (const row of rows) {
    const item = getReviewedResultCopy(row)
    const groupId = item?.template === '心理特质' && item.status === 'approved' && 'displayGroupId' in item
      ? item.displayGroupId : undefined
    const key = groupId ? JSON.stringify([row.userId ?? null, row.relationId ?? null, row.sampleId ?? null, groupId])
      : JSON.stringify(['single', groups.size, row.id, row.indexId])
    let group = groups.get(key)
    if (!group) {
      group = { key, title: item?.assessmentTitle ?? row.indexName, rows: [], level: row.level }
      groups.set(key, group)
    }
    group.rows.push(row)
    const levels = new Set(group.rows.map(source => source.level))
    group.level = levels.size === 1 ? row.level : '多份来源结果'
  }
  return [...groups.values()]
}
