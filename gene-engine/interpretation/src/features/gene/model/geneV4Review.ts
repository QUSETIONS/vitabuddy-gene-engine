import source from './geneV4Registry.json'
import { getGeneV4SpecificResult, getGeneV4ModelReview, PUBLISHED_TYPING_IDS } from './geneV4Specific'
import { deduplicateGeneLoci, geneCallQualityPasses, geneLocusStatus, getGeneVariantEvidence } from './geneAssociationEvidence'
import { buildStrongPriorityFinding, resolveStrongPriority, type StrongPriorityFinding } from './geneStrongPriority'
import { getConsolidatedCopy } from './geneConsolidatedCopy'
import { isGeneV4LocalReviewEnabled } from './geneV4LocalMode'
import { resolveGeneProjectEvidence } from './geneEvidenceBindings'
import type { VisualReportDetail } from './visualReportDetail'

type Json = Record<string, any>
export type V4Row = { id?: number; userId?: number; relationId?: number; sampleId?: string; indexId?: string; indexName: string; reportType?: string; level: string; sourceLevel?: string; rawDataJson?: string | null }
type Observation = Json & { coordinate: string; reference_allele: string; genotype: string }
export type V4Finding = StrongPriorityFinding & { conditionId: string; conditionName: string; targetIds: string[]; sourceRuleIds: string[]; reviewOnly: true }
type ContextFinding = { conditionId: string; targetIds: string[]; text: string; genotype?: string }
type Context = { rows: V4Row[]; signatures: Map<string, string>; observations: Map<string, Observation>; repeats: Array<{ raw: Json; call: Json }>; conflicts: number; evaluation?: V4Evaluation }
export type V4Evaluation = { findings: V4Finding[]; contextFindings: ContextFinding[]; conflicts: number; storedObservationCount: number }
const registry = source
const contexts = new Map<string, Context>()
const contextVersions = new Map<string, number>()
let contextClock = 0
let contextEpoch = 0
const parse = (value?: string | null): Json | null => { try { const o = value ? JSON.parse(value) : null; return o && typeof o === 'object' && !Array.isArray(o) ? o : null } catch { return null } }
const scope = (r: V4Row) => r.userId != null && r.relationId != null && r.sampleId ? `${r.userId}\0${r.relationId}\0${r.sampleId}` : null
const identityMatches = (row: V4Row, raw: Json) => !!getConsolidatedCopy(row)
  && (raw.canonical_item_id ?? raw.trait_id) === row.indexId && raw.name_cn === row.indexName && raw.template_name === row.reportType
  && (raw.report_v2?.score_band ?? raw.level) === (row.sourceLevel ?? row.level) && raw.visual_report?.schema === 'VB_VISUAL_REPORT_V3'
const locusKey = (coordinate: string, ref: string) => `${coordinate}\0${ref}`
const buildContext = (inputs: Array<{ row: V4Row; raw: Json | null }>): Context => {
  const candidates: Json[] = [], phaseCandidates: Json[] = [], repeats: Context['repeats'] = [], accepted: V4Row[] = [], signatures = new Map<string, string>()
  for (const { row, raw } of inputs) {
    if (!raw || !identityMatches(row, raw)) continue
    const build = raw.full_variant_evidence?.genome_build ?? raw.genome_build ?? raw.visual_report?.genome_build
    if (build != null && build !== 'GRCh38') continue
    const evidence = getGeneVariantEvidence(raw)
    if (evidence.rejectedFullEvidence) continue
    accepted.push(row)
    signatures.set(String(row.id ?? row.indexId), JSON.stringify(raw))
    const supplied = evidence.complete ? raw.full_variant_evidence?.rows : raw.visual_report?.variant_table
    if (Array.isArray(supplied)) for (const call of supplied) {
      if (call && typeof call === 'object' && call.qualified === true && ['difference', 'reference'].includes(geneLocusStatus(call))) phaseCandidates.push(call)
    }
    for (const call of evidence.rows) {
      if (call.qualified === true && ['difference', 'reference'].includes(geneLocusStatus(call))) candidates.push(call)
      if (call.qualified === true && call.evidence_status === 'dedicated_repeat_call') repeats.push({ raw, call })
    }
  }
  const unique = deduplicateGeneLoci(candidates), observations = new Map<string, Observation>()
  const phasedByLocus = new Map<string, Json[]>()
  for (const c of phaseCandidates) if (c.genotype.includes('|') && c.phase_set != null) {
    const key = locusKey(String(c.coordinate), String(c.reference_allele))
    phasedByLocus.set(key, [...phasedByLocus.get(key) ?? [], c])
  }
  let conflicts = 0
  for (const row of unique) {
    if (row.qualified !== true) { conflicts++; continue }
    const phased = phasedByLocus.get(locusKey(String(row.coordinate), String(row.reference_allele))) ?? []
    const phaseStates = new Set(phased.map(c => `${c.phase_set}:${c.genotype.toUpperCase()}`))
    const value = phaseStates.size > 1 ? { ...row, genotype: String(row.genotype).split(/[/|]/).sort().join('/'), phase_set: undefined }
      : phased.length ? { ...row, genotype: phased[0].genotype, phase_set: phased[0].phase_set } : row
    observations.set(locusKey(String(row.coordinate), String(row.reference_allele)), value as Observation)
  }
  return { rows: accepted, signatures, observations, repeats, conflicts }
}

/** Scoped in-memory context only; no personal calls are written to storage or public assets. */
export const primeGeneV4Context = (rows: V4Row[], complete = false) => {
  const groups = new Map<string, V4Row[]>()
  for (const row of rows) { const key = scope(row); if (key) groups.set(key, [...groups.get(key) ?? [], row]) }
  for (const [key, items] of groups) {
    const merged = new Map<string, V4Row>()
    for (const row of [...complete ? [] : contexts.get(key)?.rows ?? [], ...items]) merged.set(String(row.id ?? row.indexId), row)
    contexts.set(key, buildContext([...merged.values()].map(row => ({ row, raw: parse(row.rawDataJson) }))))
    contextVersions.set(key, ++contextClock)
  }
}
export const getGeneV4ContextRevision = (row: V4Row): string => `${contextEpoch}:${contextVersions.get(scope(row) ?? '') ?? 0}`
/** Replace a fetched category snapshot, retaining other categories but not deleted rows. */
export const primeGeneV4CategoryContext = (row: V4Row, rows: V4Row[]) => {
  const key = scope(row)
  if (!key || !row.reportType) return
  const sameCategory = rows.filter(r => scope(r) === key && r.reportType === row.reportType)
  const otherCategories = contexts.get(key)?.rows.filter(r => r.reportType !== row.reportType) ?? []
  primeGeneV4Context([...otherCategories, ...sameCategory], true)
  if (!otherCategories.length && !sameCategory.length) {
    contexts.delete(key)
    contextVersions.set(key, ++contextClock)
  }
}
export const clearGeneV4Contexts = () => { contexts.clear(); contextVersions.clear(); contextEpoch++ }
const normalizedVariant = (value: string) => {
  const m = /^NC_0*(\d+)\.\d+:g\.(\d+)([ACGT]+)>([ACGT]+)$/.exec(value)
  return m ? { coordinate: `chr${Number(m[1])}:${m[2]}`, ref: m[3], alt: m[4] } : null
}
const copies = (call: Observation, alt: string) => call.genotype.toUpperCase().split(/[/|]/).filter(a => a === alt).length
const findCall = (context: Context, coordinate: string, ref: string, alt: string, expectedPloidy: 1 | 2 = 2) => {
  const call = context.observations.get(locusKey(coordinate, ref))
  if (!call) return null
  if (!geneCallQualityPasses(call)) return null
  const alleles = call.genotype.toUpperCase().split(/[/|]/)
  return alleles.length === expectedPloidy && alleles.every(a => [ref, alt].includes(a)) ? call : null
}

/** X-linked calls require verified X dosage and matching native genotype ploidy. */
const findXLinkedCall = (context: Context, coordinate: string, ref: string, alt: string) => {
  const call = context.observations.get(locusKey(coordinate, ref))
  const ploidy = call?.x_copy_number
  if (!coordinate.startsWith('chrX:') || call?.x_copy_number_verified !== true || (ploidy !== 1 && ploidy !== 2)) return null
  return findCall(context, coordinate, ref, alt, ploidy)
}

export const evaluateGeneV4Context = (context: Context): V4Evaluation => {
  if (context.evaluation) return context.evaluation
  const findings = new Map<string, V4Finding>(), contextFindings: ContextFinding[] = []
  const add = (key: string, finding: V4Finding) => {
    const previous = findings.get(key)
    if (!previous) { findings.set(key, finding); return }
    findings.set(key, { ...previous, sourceRuleIds: [...new Set([...previous.sourceRuleIds, ...finding.sourceRuleIds])],
      targetIds: [...new Set([...previous.targetIds, ...finding.targetIds])],
      evidenceCertainty: previous.evidenceCertainty === 'likely' || finding.evidenceCertainty === 'likely' ? 'likely' : 'established',
      decisionWeight: Math.min(previous.decisionWeight, finding.decisionWeight) })
  }
  for (const rule of [...registry.variants, ...registry.reviewedVariantExtensions]) {
    if (!['pathogenic', 'likely_pathogenic', 'pathogenic_or_likely_pathogenic', 'pathogenic_low_penetrance'].includes(rule.classification)) continue
    const xLinked = rule.inheritance === 'x_linked_recessive'
    const call = xLinked ? findXLinkedCall(context, rule.coordinate, rule.ref, rule.alt) : findCall(context, rule.coordinate, rule.ref, rule.alt)
    if (!call || !copies(call, rule.alt)) continue
    if (/conflict|uncertain|benign|冲突|意义未明|良性/i.test(String(call.source_classification ?? ''))) continue
    const n = copies(call, rule.alt), inheritance = rule.inheritance
    if (inheritance === 'autosomal_codominant') {
      contextFindings.push({ conditionId: rule.conditionId, targetIds: rule.targetIds, genotype: call.genotype,
        text: `${rule.gene} ${rule.coordinate} 检出${n}份指定版本，按组合基因型规则继续核对。` })
      continue
    }
    if (!['AR', 'AD', 'autosomal_recessive', 'autosomal_dominant', 'x_linked_recessive'].includes(inheritance)) continue
    const carrier = xLinked ? call.x_copy_number === 2 && n === 1 : ['AR', 'autosomal_recessive'].includes(inheritance) && n === 1
    const likely = ['likely_pathogenic', 'pathogenic_or_likely_pathogenic'].includes(rule.classification)
    const classification = likely ? '致病或可能致病' : '致病'
    const finding = buildStrongPriorityFinding({ ruleId: rule.id, type: carrier ? 'carrier' : 'disease', gene: rule.gene, coordinate: rule.coordinate,
      genotype: call.genotype, qualified: true, reportingPriority: 100, sourceUrl: rule.sourceUrl, inheritance,
      evidenceClass: rule.classification === 'pathogenic_low_penetrance' ? 'pathogenic-low-penetrance' : 'pathogenic-penetrance-unspecified',
      evidenceCertainty: likely ? 'likely' : 'established',
      effect: xLinked ? carrier
        ? `${rule.gene} 检出一份与${rule.conditionName}相关的${classification}等位基因，属于X连锁携带线索；部分携带者也可能出现心脏或轻度肌肉表现。`
        : `${rule.gene} 在已核实的${call.x_copy_number === 1 ? '一份X染色体上检出指定版本（半合子）' : '两份X染色体上均检出指定版本'}，符合${rule.conditionName}的X连锁遗传方式，单独报告疾病相关遗传线索。`
        : carrier ? `${rule.gene} 检出一份与${rule.conditionName}相关的${classification}等位基因，属于杂合携带线索。`
        : `${rule.gene} 检出符合${rule.conditionName}遗传方式的指定等位基因，单独报告疾病相关遗传线索。` })
    if (finding) add(`${rule.conditionId}|${rule.coordinate}|${rule.ref}|${rule.alt}|${call.genotype.split(/[/|]/).sort().join('/')}`,
      { ...finding, conditionId: rule.conditionId, conditionName: rule.conditionName, targetIds: rule.targetIds, sourceRuleIds: [rule.id], reviewOnly: true })
  }
  for (const rule of registry.combinations) {
    const matched = rule.requirements.map(req => {
      const v = normalizedVariant(req.normalized_variant_id), call = v && findCall(context, v.coordinate, v.ref, v.alt)
      return v && call && copies(call, v.alt) === req.allele_count ? { call, variant: v } : null
    })
    if (matched.some(x => !x)) continue
    const calls = matched.filter((x): x is NonNullable<typeof x> => x !== null)
    if (rule.phase === 'trans_verified') {
      const a = calls[0], b = calls[1]
      const phaseA = String(a.call.phase_set ?? ''), phaseB = String(b.call.phase_set ?? '')
      const trans = phaseA && phaseA === phaseB && a.call.genotype.includes('|') && b.call.genotype.includes('|')
        && a.call.genotype.toUpperCase().split('|').indexOf(a.variant.alt) !== b.call.genotype.toUpperCase().split('|').indexOf(b.variant.alt)
      if (!trans) { contextFindings.push({ conditionId: rule.condition_id, targetIds: [], text: `${rule.gene} 检出组合所需版本；PI*SZ尚待反式相位核对，具体位点保留。` }); continue }
    }
    const finding = buildStrongPriorityFinding({ ruleId: rule.id, type: 'disease', gene: rule.gene, coordinate: calls.map(x => x.variant.coordinate).join(' + '),
      genotype: rule.genotype, qualified: true, reportingPriority: 100, sourceUrl: rule.source_url, inheritance: 'autosomal_codominant',
      evidenceClass: 'pathogenic-penetrance-unspecified', evidenceCertainty: 'established', effect: rule.effect })
    if (finding) add(rule.id, { ...finding, conditionId: rule.condition_id, conditionName: registry.conditionNames.AATD, targetIds: [], sourceRuleIds: [rule.id], reviewOnly: true })
  }
  const markers = [...registry.markers].sort((a, b) => Number(b.id.endsWith(':trait:v1')) - Number(a.id.endsWith(':trait:v1')))
  for (const rule of markers) {
    if (!context.rows.some(row => rule.targetIds.includes(row.indexId ?? '') && parse(row.rawDataJson)?.source_model === rule.sourceModel)) continue
    const call = findCall(context, rule.coordinate, rule.ref, rule.alt)
    if (!call) continue
    const genotype = call.genotype.split(/[/|]/).sort().join('/'), label = (rule.labels as Record<string, string>)[genotype]
    if (!label) continue
    const finding = buildStrongPriorityFinding({ ruleId: rule.id, type: 'trait', gene: rule.gene, coordinate: rule.coordinate, genotype,
      qualified: true, reportingPriority: 100, sourceUrl: rule.sourceUrl, evidenceClass: 'trait-association', evidenceCertainty: 'established',
      inheritance: 'exact_genotype_table', effect: label })
    if (finding) add(`${rule.concept}|${rule.coordinate}|${genotype}`, { ...finding, conditionId: rule.concept,
      conditionName: rule.concept === 'actn3_component' ? 'ACTN3蛋白功能分型' : rule.concept, targetIds: rule.targetIds, sourceRuleIds: [rule.id], reviewOnly: true })
  }
  for (const { raw, call } of context.repeats) {
    if (raw.canonical_item_id !== 'b1587ccb28ff9cfb0d9e' || call.gene !== 'HTT' || call.coordinate !== 'chr4:3074876-3074933'
      || !(raw.report?.model_detail?.kind === 'repeat' || raw.source_model === 'reparsed_ExpansionHunter_JSON_and_VCF')) continue
    const match = /^(\d+)\s*[/|]\s*(\d+)\s*(?:次)?$/.exec(String(call.genotype ?? '').trim())
    const uniform = /两条序列的结果均为(\d+)次/.exec(JSON.stringify(raw.visual_report?.variant_summary))
    if (!match || (uniform && (Number(match[1]) !== Number(uniform[1]) || Number(match[2]) !== Number(uniform[1])))) continue
    const longest = Math.max(Number(match[1]), Number(match[2]))
    if (longest < 36) continue
    const finding = buildStrongPriorityFinding({ ruleId: 'HTT_CAG_EXPANSION', type: 'disease', gene: 'HTT', coordinate: call.coordinate,
      genotype: `${match[1]}/${match[2]}`, qualified: true, reportingPriority: 100, sourceUrl: 'https://www.ncbi.nlm.nih.gov/books/NBK1305/',
      inheritance: 'autosomal_dominant', evidenceClass: longest >= 40 ? 'pathogenic-high-penetrance' : 'pathogenic-reduced-penetrance',
      evidenceCertainty: 'established', effect: `HTT最长CAG重复为${longest}次，属于${longest >= 40 ? '高外显率' : '外显率降低'}相关扩增类别。` })
    if (finding) add('HTT_CAG_EXPANSION', { ...finding, conditionId: 'HTT', conditionName: '亨廷顿病', targetIds: [raw.canonical_item_id], sourceRuleIds: ['HTT_CAG_EXPANSION'], reviewOnly: true })
  }
  const combined = new Set([...findings.values()].filter(f => registry.combinations.some(r => r.id === f.ruleId)).map(f => f.conditionId))
  context.evaluation = { findings: [...findings.values()].sort((a, b) => b.decisionWeight - a.decisionWeight), contextFindings: contextFindings.filter(f => !combined.has(f.conditionId)),
    conflicts: context.conflicts, storedObservationCount: context.observations.size }
  return context.evaluation
}

export const evaluateGeneV4Rows = (rows: V4Row[]) => evaluateGeneV4Context(buildContext(rows.map(row => ({ row, raw: parse(row.rawDataJson) }))))
export const evaluateGeneV4Project = (row: V4Row, raw = parse(row.rawDataJson)) => {
  if (!raw || !identityMatches(row, raw)) return null
  const local = buildContext([{ row: { ...row, rawDataJson: JSON.stringify(raw) }, raw }])
  if (!local.rows.length) return null
  const key = scope(row), cached = key ? contexts.get(key) : undefined
  const rowKey = String(row.id ?? row.indexId)
  // The just-fetched detail is authoritative for its own row, even with a warm overview cache.
  const context = !cached ? local : cached.signatures.get(rowKey) === JSON.stringify(raw) ? cached
    : buildContext([...cached.rows.filter(r => String(r.id ?? r.indexId) !== rowKey).map(r => ({ row: r, raw: parse(r.rawDataJson) })),
      { row: { ...row, rawDataJson: JSON.stringify(raw) }, raw }])
  const evaluation = evaluateGeneV4Context(context)
  const result = { ...evaluation, findings: evaluation.findings.filter(f => f.targetIds.includes(row.indexId ?? '')),
    contextFindings: evaluation.contextFindings.filter(f => f.targetIds.includes(row.indexId ?? '')),
    specificResult: getGeneV4SpecificResult(row, raw, context.observations),
    modelReview: getGeneV4ModelReview(row, raw, context.observations) }
  return { ...result, projectEvidence: resolveGeneProjectEvidence(row, result) }
}
// Typing by a published allele definition applies outside local review whenever the row carries the defining loci.
const publishedSpecificResult = (row: V4Row, raw?: Json | null) => {
  if (!PUBLISHED_TYPING_IDS.has(row.indexId ?? '')) return null
  const result = evaluateGeneV4Project(row, raw ?? parse(row.rawDataJson))
  // A trait finding on the same locus restates the typing; disease or carrier findings keep their own priority.
  return result && result.findings.every(f => f.type === 'trait') ? result.specificResult : null
}
export const asGeneV4ReviewRow = <T extends V4Row>(row: T, enabled = isGeneV4LocalReviewEnabled()): T => {
  if (!enabled) {
    const specific = publishedSpecificResult(row)
    return specific ? { ...row, sourceLevel: row.sourceLevel ?? row.level, level: specific.label } : row
  }
  const result = evaluateGeneV4Project(row)
  // Without the stored raw record there is nothing to evaluate; that is missing input, not a verdict.
  if (!result) return row
  const level = result.findings.length ? resolveStrongPriority(result.findings).label : result.specificResult?.label ?? (result.modelReview ? '无法判断' : undefined)
  return level ? { ...row, sourceLevel: row.sourceLevel ?? row.level, level } : row
}
export const geneV4ClinicalPriority = (row: V4Row, enabled = isGeneV4LocalReviewEnabled()) => {
  if (!enabled) return 0
  const findings = evaluateGeneV4Project(row)?.findings.filter(f => f.type === 'disease' || f.type === 'carrier') ?? []
  return findings.length ? 1000 + Math.max(...findings.map(f => f.decisionWeight)) : 0
}
type SpecificResult = NonNullable<ReturnType<typeof getGeneV4SpecificResult>>
const withSpecificResult = (display: VisualReportDetail, next: VisualReportDetail, specific: SpecificResult): VisualReportDetail => {
  const refs = specific.sourceUrls.map((url, i) => ({ id: `V4_SPECIFIC_${i}`, title: '具体分型依据', url }))
  return { ...next, band: specific.label, bandLabel: specific.kind, bandTone: 'unrated', showBand: true,
    headlineBeforeBand: `${display.title}的结果为`, headlineAfterBand: '。', riskMeaning: specific.meaning,
    resultBasis: specific.basis, strongSignals: undefined, assessmentTemplates: undefined,
    assessmentTemplatePreview: false, recordBand: undefined, riskRefs: refs,
    references: [...display.references, ...refs.filter(r => !display.references.some(p => p.url === r.url))] }
}
export const applyGeneV4Review = (display: VisualReportDetail, row: V4Row, raw?: Json | null, enabled = isGeneV4LocalReviewEnabled()): VisualReportDetail => {
  if (!enabled) {
    const specific = publishedSpecificResult(row, raw)
    return specific ? withSpecificResult(display, display, specific) : display
  }
  const result = evaluateGeneV4Project(row, raw ?? parse(row.rawDataJson))
  const next = { ...display, resultStatus: '本地V4算法测试' }
  // Missing input keeps the detail's own band and explanation instead of replacing it with an input-state label.
  if (!result) return display
  if (!result.findings.length && result.specificResult) return withSpecificResult(display, next, result.specificResult)
  if (!result.findings.length && result.modelReview) {
    const review = result.modelReview, title = review.title ?? display.title
    const ref = { id: 'V4_MODEL_REVIEW', title: '来源模型与表型', url: review.sourceUrl }
    return { ...next, title, band: '无法判断', bandLabel: '模型判定', bandTone: 'unrated', showBand: true,
      introduction: review.preserveIntroduction ? display.introduction : [{ label: '项目是什么', text: review.introduction, refs: [ref] }],
      headlineBeforeBand: `${title}的当前判定为`, headlineAfterBand: '。', riskMeaning: review.meaning,
      resultBasis: '实测位点与原始评分记录保留；当前展示来源模型核对后的解释。',
      strongSignals: undefined, assessmentTemplates: undefined, assessmentTemplatePreview: false, recordBand: undefined,
      riskRefs: [ref], references: [...display.references.filter(r => r.url !== ref.url), ref] }
  }
  if (!result.findings.length) return next
  const ordered = new Set(result.findings.map(f => f.coordinate))
  const priority = resolveStrongPriority(result.findings)
  return { ...next, band: resolveStrongPriority(result.findings).label, bandLabel: '遗传线索', bandTone: 'unrated', showBand: true,
    strongSignals: result.findings, variants: [...display.variants].sort((a, b) => Number(ordered.has(b.coordinate)) - Number(ordered.has(a.coordinate))),
    associationDecision: display.associationDecision ? { ...display.associationDecision, status: 'strong-evidence', strongSignals: result.findings,
      reportingPriority: Math.max(...result.findings.map(f => f.reportingPriority)), reason: '检出符合本项目已收录规则的强关联线索，优先报告。',
      decisionRoute: priority.route, decisionWeight: priority.decisionWeight } : display.associationDecision,
    headlineBeforeBand: `${display.title}的结果为`, headlineAfterBand: '。', riskMeaning: '', assessmentTemplates: undefined,
    assessmentTemplatePreview: false, recordBand: undefined,
    disclaimers: [...display.disclaimers.filter(d => d.label !== '判定规则'), { label: '判定规则',
      text: `V4本地测试按条件特异变异、基因型与遗传方式独立解释。原记录档位为${row.sourceLevel ?? row.level}，原分数及PGS系数保持不变；归档规则的发布状态仍保留。`, refs: [] }] }
}
export const summarizeGeneV4Rows = <T extends V4Row>(rows: T[]) => {
  primeGeneV4Context(rows, true)
  const groups = new Map<string, T[]>()
  for (const row of rows) { const type = row.reportType ?? ''; groups.set(type, [...groups.get(type) ?? [], asGeneV4ReviewRow(row, true)]) }
  return [...groups].map(([reportType, items]) => ({ reportType, resultCount: items.length,
    previewRows: [...items].sort((a, b) => Number(evaluateGeneV4Project(b)?.findings.length ?? 0) - Number(evaluateGeneV4Project(a)?.findings.length ?? 0)).slice(0, 3) }))
}
