import { getGeneProjectEvidence } from './geneEvidenceBindings'
import type { VisualReportDetail } from './visualReportDetail'
import { getReaderResult } from './geneReportReader'
import { getConsolidatedCopy, projectSentence } from './geneConsolidatedCopy'
import { ASSOCIATION_POLICY, collectGeneStrongSignals, describeKnownStrongSignal, getGeneVariantEvidence, readGenePanelScope, geneLocusStatus, isKnownGeneStrongSignal, type StrongAssociationSignal } from './geneAssociationEvidence'
import { resolveStrongPriority } from './geneStrongPriority'

type Json = Record<string, any>
type Row = { indexId?: string; indexName: string; reportType?: string; level: string; sourceLevel?: string; rawDataJson?: string | null; readerEvidenceJson?: string | null }
export type SparseMarkerGrade = { listed: number; hits: number; band: '中档' | '低档' | '无法判断' }
export const sparseMarkerGradeText = (grade: SparseMarkerGrade, row: Row): string => {
  const copy = getConsolidatedCopy(row)
  const text = grade.hits > 0 ? projectSentence(row, grade.band) : ''
  return text || `目前还无法判断您的${copy?.title || row.indexName}结果。`
}

export type GeneAssociationDecision = {
  sparseMarkerGrade?: SparseMarkerGrade
  policy: typeof ASSOCIATION_POLICY.version; status: 'strong-evidence' | 'insufficient-loci' | 'existing-model' | 'missing-evidence'
  originalBand: string; sourceBandRestored?: boolean; listedLocusCount: number | null; calledLocusCount: number | null; variantCount: number | null; minimumLoci: number; reportingPriority: number
  strongSignals: StrongAssociationSignal[]; detailComplete: boolean; reason: string
  decisionRoute: 'priority-rule' | 'ordinary-model'; decisionWeight: number; polygenicScoreHandling: 'preserve-separately'
}
// Single-gene diseases are decided by their listed pathogenic sites, and the diet-liking and infection studies
// report few lead loci per trait, so these categories accept smaller panels than the general threshold.
const CATEGORY_MINIMUM_LOCI: Record<string, number> = { 遗传性疾病: 1, 饮食偏好: 4, 感染抗性: 4 }
// Research items whose published finding is a single marker site; one called site is the complete panel.
const SINGLE_MARKER_ITEM_IDS = new Set([
  'f4fa9829b41ed47b587b', // 头发粗细倾向
  '726361243fd431381da1', // 腋下体味倾向
  'e046ca658a3abad29be3', // 耳垢类型
  '29ac26b898e615a6a961', // 发丝粗细
  '67d8dd722281e6731c9f', // 乙醛分解相关功能
  '5c9fe21239c83c5cb2c2', // 芦笋尿味 rs4481887
  'd89be7158b29c26e8073', // 佳乐麝香嗅盲 OR4D6
  '9881a80eb0705e7aded2', // 恐音症 TENM2
  '5a958a6a93626c26f5e9', // 冷敏感 TRPM8
  '8b6be6bee6e54966a847', // 宿醉 ALDH2 rs671
  'a01519c8797d86387e81', // 脾脏大小 PDE10A
])
// The score cannot say which way these point: pain and bruxism only count non-reference alleles, fingerprint
// types have no high or low, and hair and eye colour scores read as light for East Asian samples.
const NO_DIRECTION_ITEM_IDS = new Set([
  '5bf95ee6abf28e458b0f', '7ac31bb4ffa463e26b4b', '502339e62311e28475bb', '3b406c9ab81f89c95ffa', '51b2e783dbafbb2ad5e5',
])
const minimumLociFor = (reportType?: string, indexId?: string) => SINGLE_MARKER_ITEM_IDS.has(indexId ?? '') ? 1
  : CATEGORY_MINIMUM_LOCI[reportType ?? ''] ?? ASSOCIATION_POLICY.minimumListedLoci
const NON_DISEASE_TEMPLATES = new Set(['饮食偏好','心理特质','皮肤特性','营养代谢','运动基因','遗传倾向','遗传特征','研究项目'])
// The mixed templates also contain disease and treatment endpoints; a non-disease template alone does not qualify them.
const MEDICAL_ENDPOINT = /风险|患病|致病|发病|患病率|病程|复发|病症|疾病|症候|综合征|腺癌|癌|肿瘤|白血病|淋巴瘤|脑瘫|痴呆|自闭|谱系障碍|癫痫|精神分裂|抑郁|焦虑障碍|恐惧症|偏头痛|痛风|关节炎|糖尿病|结石|感染|过敏|皮炎|湿疹|荨麻疹|斑秃|皮肤病|银屑病|哮喘|血栓|中风|心梗|动脉|房颤|贫血|凝血|卒中|药物|用药|药代|剂量|治疗|化疗|疫苗|药效|不良反应|复燃|器官衰|高血压|低血糖|肥胖|骨质疏松|疾患/u
const isOrdinaryNonDisease = (row: Row, copy: NonNullable<ReturnType<typeof getConsolidatedCopy>>) => {
  if (!NON_DISEASE_TEMPLATES.has(copy.template) || MEDICAL_ENDPOINT.test(copy.sourceName + ' ' + copy.title)) return false
  const evidence = getGeneProjectEvidence(row)
  return !!evidence && evidence.executionRuleIds.length === 0 && evidence.clinicalRuleIds.length === 0
    && evidence.markerRuleIds.length === 0 && evidence.contextComponentIds.length === 0
}
function ordinaryMarkerProject(row: Row) {
  const project = getGeneProjectEvidence({ indexId: row.indexId, indexName: row.indexName, reportType: row.reportType })
  return !!project && project.executionRuleIds.length === 0 && project.clinicalRuleIds.length === 0
    && project.markerRuleIds.length === 0 && project.contextComponentIds.length === 0
}
export const hasResultDirection = (id: string) => !NO_DIRECTION_ITEM_IDS.has(id)

const parse = (s?: string | null): Json | null => { try { const v = s ? JSON.parse(s) : null; return v && typeof v === 'object' && !Array.isArray(v) ? v : null } catch { return null } }

export const getGeneAssociationDecision = (row: Row, supplied?: Json | null): GeneAssociationDecision | null => {
  const copy = getConsolidatedCopy(row)
  if (!copy) return null
  const raw = supplied ?? parse(row.rawDataJson), evidence = parse(row.readerEvidenceJson)
  const band = row.sourceLevel ?? row.level
  const facts = getReaderResult(row, raw)
  // The public list sends rawDataJson only on request; its reader evidence carries name, template and band
  // but not the item id. Treat the stored identity fields as the match and verify the id whenever it is sent.
  const identityMatches = raw ? (raw.canonical_item_id ?? raw.trait_id) === copy.id
    && raw.name_cn === row.indexName && raw.template_name === row.reportType && (raw.report_v2?.score_band ?? raw.level) === band
    : evidence?.schema === 'VB_READER_EVIDENCE_V1'
      && (evidence.itemId == null || evidence.itemId === copy.id)
      && evidence.name === row.indexName && evidence.template === row.reportType && evidence.band === band
  const detail = getGeneVariantEvidence(raw)
  const fullCount = detail.rows.filter(v => geneLocusStatus(v) === 'difference').length
  const observedCalled = detail.rows.filter(v => ['difference', 'reference'].includes(geneLocusStatus(v))).length
  const contradiction = detail.rejectedFullEvidence || (identityMatches && raw && facts.called !== null && detail.rows.length === facts.called && observedCalled !== facts.called) || (identityMatches && facts.called !== null && observedCalled === facts.called && facts.differences !== null && fullCount !== facts.differences) || (detail.complete && facts.differences !== null && fullCount !== facts.differences)
    || (!detail.complete && facts.differences !== null && fullCount > facts.differences)
  const variantCount = identityMatches && !contradiction ? detail.complete ? fullCount : facts.differences : null
  const scope = readGenePanelScope(raw ? raw.visual_report?.variant_summary : evidence?.summary, raw ? undefined : evidence?.listedLocusCount)
  // A complete appendix can establish panel size; the truncated on-screen table cannot.
  const fullCoordinates = detail.complete ? new Set(detail.rows.map(v => String(v.coordinate ?? ''))) : null
  const appendixScope = fullCoordinates && [...fullCoordinates].every(c => /^chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT):[1-9]\d*$/.test(c)) ? fullCoordinates.size : null
  const listedLocusCount = identityMatches && !contradiction && !scope.conflict ? scope.count ?? appendixScope : null
  const compact = evidence?.associationSignals
  const repeatSummary = evidence?.kind === 'repeat' && copy.id === 'b1587ccb28ff9cfb0d9e'
    && compact?.counts === null && Array.isArray(compact.signals) && compact.signals.length > 0
    && compact.signals.every((s: unknown) => isKnownGeneStrongSignal(s, copy))
  const knownCompact = Array.isArray(compact?.signals) && compact.signals.every((s: unknown) => isKnownGeneStrongSignal(s, copy))
  const independentlyQualified = compact?.policy === ASSOCIATION_POLICY.version && knownCompact
    && compact.signals.length > 0 && compact.signals.every((s: StrongAssociationSignal) => s.qualified === true && typeof s.genotype === 'string')
  const candidates: StrongAssociationSignal[] = !identityMatches ? [] : raw ? collectGeneStrongSignals(raw)
    : [ASSOCIATION_POLICY.version, 'VB_ASSOCIATION_POLICY_V2', 'VB_ASSOCIATION_POLICY_V1'].includes(compact?.policy) && compact.itemId === copy.id && compact.sourceModel === evidence?.sourceModel
      && (independentlyQualified || (!contradiction && (repeatSummary || (facts.called !== null && facts.called > 0 && compact.counts?.called === facts.called && compact.counts?.differences === facts.differences))))
      && knownCompact ? compact.signals.map(describeKnownStrongSignal).filter(Boolean) : []
  const priority = resolveStrongPriority(candidates), signals = priority.findings
  const minimumLoci = minimumLociFor(row.reportType, row.indexId ?? copy.id)
  const sourceBandRestored = !signals.length && !NO_DIRECTION_ITEM_IDS.has(copy.id) && listedLocusCount !== null &&
    listedLocusCount > 0 && listedLocusCount < minimumLoci && facts.called !== null && facts.called > 0 &&
    facts.called <= listedLocusCount && ['低档','中档','高档'].includes(band) && isOrdinaryNonDisease(row, copy)
  const status = signals.length ? 'strong-evidence' : NO_DIRECTION_ITEM_IDS.has(row.indexId ?? copy.id) || listedLocusCount === null || facts.called === 0 ? 'missing-evidence'
    : listedLocusCount < minimumLoci && !sourceBandRestored ? 'insufficient-loci'
      : ['低档', '中档', '高档'].includes(band) ? 'existing-model' : 'missing-evidence'
  const reason = status === 'strong-evidence' ? '检出符合本项目已收录规则的强关联线索，优先报告。'
    : status === 'insufficient-loci' ? `本项目清单包含${listedLocusCount}个不同DNA位置，少于${minimumLoci}个，且未匹配到已收录的强关联规则。`
      : sourceBandRestored ? '非疾病项目沿用原报告档位，不再因项目位点数少而隐藏。'
    : status === 'existing-model' ? '项目清单DNA位置数达到门槛，沿用已有计算规则。'
        : contradiction ? '完整明细与当前项目或检测摘要未对应，检测记录保留在下方。' : '本项尚未取得可对应的清单DNA位置数、有效检测结果或有效分档。'
  // Counts come from the staged report/trace/appendix join, not from the score,
  // the non-reference count, or the truncated variant table.
  const summary = raw ? raw.visual_report?.variant_summary : evidence?.summary
  const marks = Array.isArray(summary) && !summary.slice(1).some(block => block?.sparseMarkerCounts)
    ? summary[0]?.sparseMarkerCounts : undefined
  const sourceModel: unknown = raw ? raw.source_model : marks?.sourceModel
  const eligible = ['健康风险', '感染抗性'].includes(copy.template) || (
    NON_DISEASE_TEMPLATES.has(copy.template) && !MEDICAL_ENDPOINT.test(copy.sourceName + ' ' + copy.title))
  const usable = status === 'insufficient-loci' && eligible && ordinaryMarkerProject(row)
    && marks?.schema === 'VB_SPARSE_MARKER_COUNTS_V1' && marks.itemId === copy.id && row.indexId === copy.id
    && typeof sourceModel === 'string' && sourceModel.length > 0 && marks.sourceModel === sourceModel
    && listedLocusCount !== null && listedLocusCount > 0 && listedLocusCount < 5
    && listedLocusCount === marks.listed && marks.called === marks.listed && facts.called === marks.called
    && Number.isSafeInteger(marks.hits) && marks.hits >= 0 && marks.hits <= marks.listed
  const sparseMarkerGrade: SparseMarkerGrade | undefined = usable
    ? { listed: marks.listed, hits: marks.hits,
        band: marks.hits === 0 ? '无法判断' : marks.hits * 5 >= marks.listed * 3 ? '中档' : '低档' }
    : undefined
  return { policy: ASSOCIATION_POLICY.version, status, originalBand: band, sourceBandRestored, listedLocusCount, calledLocusCount: facts.called, variantCount, sparseMarkerGrade,
    minimumLoci,
    reportingPriority: signals.length ? ASSOCIATION_POLICY.strongPriority : ASSOCIATION_POLICY.ordinaryPriority,
    strongSignals: signals, detailComplete: detail.complete, reason,
    decisionRoute: priority.route, decisionWeight: priority.decisionWeight, polygenicScoreHandling: priority.polygenicScoreHandling }
}

export const applyGeneAssociationDecision = (display: VisualReportDetail, row: Row, raw?: Json | null): VisualReportDetail => {
  const decision = getGeneAssociationDecision(row, raw)
  if (!decision) return display
  const strongCoordinates = new Set(decision.strongSignals.map(s => s.coordinate))
  const next = { ...display, associationDecision: decision, strongSignals: decision.strongSignals,
    variants: [...display.variants].sort((a, b) => Number(strongCoordinates.has(b.coordinate)) - Number(strongCoordinates.has(a.coordinate))) }
  if (decision.status === 'existing-model') return decision.sourceBandRestored
    ? { ...next, bandLabel: '原报告档位', resultStatus: decision.reason }
    : next
  if (decision.sparseMarkerGrade) {
    const grade = decision.sparseMarkerGrade
    return { ...next, band: grade.band, bandLabel: '检测结果', bandTone: grade.band === '中档' ? 'medium' : grade.band === '低档' ? 'low' : 'unrated', showBand: true,
      headlineBeforeBand: '检测结果：', headlineAfterBand: '',
      riskMeaning: sparseMarkerGradeText(grade, row), resultBasis: '', resultStatus: '',
      assessmentTemplates: undefined, assessmentTemplatePreview: false, recordBand: undefined }
  }
  const strong = decision.status === 'strong-evidence'
  const label = strong ? resolveStrongPriority(decision.strongSignals).label : '无法判断'
  return { ...next, band: label, bandLabel: '本次判定', bandTone: 'unrated', showBand: true,
    headlineBeforeBand: `${display.title}的结果为`, headlineAfterBand: '。',
    riskMeaning: strong ? '' : `${decision.reason}具体变异详情保留在下方。`,
    resultStatus: '', assessmentTemplates: undefined, assessmentTemplatePreview: false, recordBand: undefined,
    disclaimers: [...display.disclaimers.filter(d => d.label !== '判定规则'), {
      label: '判定规则', text: `本次采用${decision.policy}：普通关联按清单总量判断，至少${decision.minimumLoci}个不同DNA位置；当前清单${decision.listedLocusCount ?? "未取得"}个位置；强关联单独判定，不与普通位点平均。规则权重${decision.decisionWeight}用于判定优先级，不是患病概率。原记录分档为${decision.originalBand}，原始分数及PGS效应权重保留不变。`, refs: [],
    }] }
}

/** Lists and summaries use the same policy without overwriting the transport/source band. */
export const asAssociationReportRow = <T extends Row>(row: T): T => {
  const decision = getGeneAssociationDecision(row)
  if (!decision || decision.status === 'existing-model') return row
  if (decision.sparseMarkerGrade) return { ...row, sourceLevel: row.sourceLevel ?? row.level,
    level: decision.sparseMarkerGrade.band, sparseMarkerGrade: decision.sparseMarkerGrade }
  const label = decision.status === 'strong-evidence' ? resolveStrongPriority(decision.strongSignals).label : '无法判断'
  return { ...row, sourceLevel: row.sourceLevel ?? row.level, level: label }
}
