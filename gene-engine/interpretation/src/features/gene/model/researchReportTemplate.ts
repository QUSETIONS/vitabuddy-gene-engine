import { alignedTitle, alignResearchDetail, fastFiber } from './reportAlignment'
import { presentReportResult } from './reportPresentation'
import reviewIntroductions from './reviewIntroductions.json'
import { norovirusMeaning } from './geneV4Specific'
import { reviewPanel, reviewSections, type ReviewPanel } from './reviewLoci'
import { geneUserResultText, undeterminedResultText } from './geneUserResultCopy'
import { hasResultDirection } from './geneAssociationDecision'
import type { BioReportResult } from '../api/gene'
import reading from './researchReadingScope.json'
import registry from './geneConsolidatedCopy.json'
import { readResearchLoci } from './researchLoci'
import { readResearchResult } from './researchReportResult'
import { buildTemplateActionCards, type VisualReportDetail } from './visualReportDetail'
import templateLineage from './researchTemplateLineage.json'
import rawResultCopyBindings from './researchResultCopyBindings.json'
import explanationSources from './researchExplanationSources.json'
import rawFormalAxes from './researchFormalTextAxes.json'
const resultCopyBindings = rawResultCopyBindings as Record<string, string>

type FooterBlock = { label: string; text: string }
export type ResearchFooterCatalog = Record<string, {
  glossary: FooterBlock[]; notes: FooterBlock[]; actions: unknown[]; disease: boolean
  refs: VisualReportDetail['references']
}>

type Entry = typeof registry.items[number]
type Scope = { kind:string; subject:string; note:string }
type Observation = { rs:string; coordinate:string; gene:string; ref:string; alt:string; copy:string[] }
const observations = reading.observations as Record<string,Observation>
const scopes = reading.rules as Record<string,Scope>
const sourceIds = reading.ids as Record<string,string>

const canonical = new Map(registry.items.map(item => [item.id, item]))
const lineage = templateLineage as Record<string, { id: string; category: string; sourceName: string }>

/** Use the formal bundle's explicit source IDs, never fuzzy names, for the merged entries. */
export const getResearchTemplateCopy = (row: Pick<BioReportResult, 'indexId' | 'indexName' | 'reportType'>) => {
  const key = row.indexId
  if (!key || !Object.prototype.hasOwnProperty.call(sourceIds,key)) return undefined
  const item = canonical.get(sourceIds[key])
  if (!item) return undefined
  const link = Object.prototype.hasOwnProperty.call(lineage,key) ? lineage[key] : undefined
  if (link) return link.id===item.id && link.category===row.reportType && link.sourceName===row.indexName ? item : undefined
  return item.template===row.reportType && item.sourceName===row.indexName ? item : undefined
}

const processWords = /计算|计分|评分|分数|研究指数|模型得分/
const personalClinicalClaim = /您.{0,20}(检出|未检出|阳性|阴性|纯合|杂合|携带致病|建议停用|建议加量|建议减量)|调整剂量|调整用药|突变携带者|已确诊/
const toBlocks = (s: string) => s.replace('DNA 甲基化等表观遗传标记', 'DNA 甲基化等信息').replace(/表观遗传标记/g, '表观遗传特征').split('\n').map(line => {
  // Keep the catalogue sentences verbatim. Omit only internal method sentences.
  const parts = line.match(/[^。！？]+[。！？]?/g) ?? []
  return parts.filter(part => !processWords.test(part)).join('').trim()
}).filter(Boolean).map(text => ({ label: '', text, refs: [] }))

const icons: Record<string, string> = {
  '遗传性疾病': 'inherited', '感染抗性': 'infection', '健康风险': 'health', '药物指南': 'medicine',
  '遗传特征': 'traits', '生活指导': 'lifestyle', '营养代谢': 'metabolism', '暴露风险': 'exposure',
  '体检分析助手': 'laboratory', '饮食偏好': 'food', '研究项目': 'research', '遗传倾向': 'tendency',
  '心理特质': 'mind', '皮肤特性': 'skin', '运动基因': 'sport', '祖源分析': 'ancestry',
}

// Formal reports separate an observation from the scope of that observation.
type EvidenceSources = {
  disease: Record<string, { name: string; ref: Record<string,string> }>
  marker: Record<string, { name: string; category: string; type: 'odor' | 'earwax' }>
  endpoint: Record<string, { name: string; category: string; definition: string }>
}
const source = explanationSources as EvidenceSources
const getOwn = <T,>(values: Record<string,T>, key: string) =>
  Object.prototype.hasOwnProperty.call(values,key) ? values[key] : undefined
const qualifiedAlleles = (v: VisualReportDetail['variants'][number]) =>
  /^[ACGT](?:[/|][ACGT])?$/.test(v.genotype) ? v.genotype.split(/[/|]/) : []

function readObservedExplanation(row: BioReportResult, variants: VisualReportDetail['variants']) {
  const disease = getOwn(source.disease,row.indexId)
  if (row.reportType === '遗传性疾病' && disease?.name === row.indexName) {
    const known = variants.flatMap(v => {
      const ref = getOwn(disease.ref,v.coordinate || ''), alleles = qualifiedAlleles(v)
      return ref && alleles.length ? [{ ref, alleles }] : []
    })
    const different = known.filter(v => v.alleles.some(a => a !== v.ref)).length
    return known.length
      ? (different
        ? `下方可核对的${known.length}处位点中，有${different}处与参考序列不同。单凭这一记录还不能判断变异是否致病。`
        : `下方可核对的${known.length}处位点，基因型均与参考序列一致。这只说明这些位点的结果，不等于排除该病。`)
      : '本项保留原档位。当前报告没有给出可与参考序列核对的位点明细，不能从档位判断是否携带致病变异。'
  }
  const marker = getOwn(source.marker,row.indexId)
  if (marker?.name === row.indexName && marker.category === row.reportType) {
    const locus = variants.length === 1 && variants[0].coordinate === 'chr16:48224287' && variants[0].locus === 'rs17822931' ? variants[0] : null
    const alleles = locus ? qualifiedAlleles(locus) : []
    if (alleles.length !== 2 || alleles.some(a => a !== 'C' && a !== 'T')) {
      return '当前报告未展示可核对的 ABCC11 位点结果，原档位不直接说明实际表现。'
    }
    if (marker.type === 'odor') {
      return `从这项遗传线索看，您的腋下体味较明显的遗传倾向相对较${alleles.includes('C') ? '高' : '低'}。`
    }
    return `从这项遗传线索看，您的耳垢倾向于${alleles.every(a => a === 'T') ? '偏干、较易碎' : '偏湿、较黏'}。`
  }
  const endpoint = getOwn(source.endpoint,row.indexId)
  if (endpoint?.name === row.indexName && endpoint.category === row.reportType) {
    return endpoint.definition + ' 本报告的档位描述相关遗传线索，不代表运动测试测得的最大摄氧量。'
  }
  return ''
}

// Store the approved copy selector separately from the original displayed grade and locus records.
const formalAxes = rawFormalAxes as Record<string,{id:string; name:string; category:string; axis:string}>
const obj = (x: unknown): Record<string,unknown> | null =>
  x && typeof x==='object' && !Array.isArray(x) ? x as Record<string,unknown> : null
/** Same wording and source identity for the detail, search index and pair view. */
function sourceAxis(row: BioReportResult, item: Entry | undefined) {
  const axis = getOwn(formalAxes,row.indexId)
  return axis && axis.id===item?.id && axis.category===row.reportType && axis.name===row.indexName &&
    axis.axis===item?.title ? axis : undefined
}
export function researchReadingLabel(row: BioReportResult, field: string, raw?: unknown) {
  if (field!=='报告档位') return field
  const item = getResearchTemplateCopy(row)
  if (!item) return field
  const scope = getOwn(scopes,row.indexId)
  if (scope?.kind==='marker') return '关联记录分档'
  if (scope?.kind==='dose') return '药物关联分档'
  if (raw !== undefined) {
    const result = readResearchResult(row, raw)
    if (result && readFormalTemplateResult(row, raw, item, result.label).alignedBand) return field
  }
  return sourceAxis(row,item) || (scope && scope.kind!=='edar') ? '原报告分档' : field
}

type FormalTemplateResult = { fiberType?: string; meaning: string; alignedBand?: string; observation?: { label: string; field: string; text: string } }

// The index is the position in the existing validated observation copy, not the source grade.
function observationDisplay(rs: string, position: number, text: string) {
  if (rs === 'rs1815739') return { label: ['爆发力较好', '爆发力中等', '爆发力偏弱'][position], field: '爆发力潜力', text }
  if (rs === 'rs762551') return { label: ['吸烟时较慢', '吸烟时较慢', '吸烟时较快'][position], field: '咖啡因分解速度', text }
  if (rs === 'rs10166942') return { label: ['较高温度感到冷痛', '接近常见水平', '较低温度感到冷痛'][position], field: '冷痛反应', text }
}

function readFormalTemplateResult(row: BioReportResult, raw: unknown, original: Entry | undefined, band: string): FormalTemplateResult {
  if (!original) return { meaning: '' }
  // Fingerprint shapes are categories; the formal source explicitly rules out interpreting the number as a shape.
  if (row.reportType==='遗传特征' && row.indexName==='指纹模式' && row.indexId==='遗传特征#/genetic_profile/categories/0/traits/18'
      && original.id==='502339e62311e28475bb') {
    return { meaning: '研究使用弓形、箕形、斗形编码，当前分档不能直接判定个人指纹类型。' }
  }
  const axis = sourceAxis(row,original)
  const scope = getOwn(scopes,row.indexId)
  if (!axis && !scope) return { meaning: '' }
  const source = obj(raw), payload = obj(source?.research_band_v1)
  const loci = readResearchLoci(row,raw)
  const used = payload?.used, listed = payload?.listed
  // A stale selector must not fall through to a personal claim from the opposite axis.
  const unbound = { meaning: '本项保留原档位。现有报告没有提供适用于此项目的进一步解读。' }
  if (!loci || payload?.band!==band || typeof used!=='number' || typeof listed!=='number' ||
      !Number.isSafeInteger(used) || !Number.isSafeInteger(listed) || used<=0 || used>listed) return unbound
  if (axis) {
    const text = obj(source?.research_formal_text_v1)
    // R46 omits the selector when both axes have the same middle tier.
    const equalMiddle = !Object.prototype.hasOwnProperty.call(source,'research_formal_text_v1') && band==='中档'
    if (!equalMiddle && (!text || text.schema!=='VB_RESEARCH_FORMAL_TEXT_V1' || text.project!==row.indexId ||
        text.category!==row.reportType || text.sample!==row.sampleId || text.formalId!==original.id ||
        text.sourceBand!==band || (band==='低档' ? text.copyBand!=='中档' && text.copyBand!=='高档' : text.copyBand!=='低档'))) return unbound
    const alignedBand = equalMiddle ? band : String(text?.copyBand)
    const selected = (original.bodies as Record<string,string>)[alignedBand]
    if (!selected || processWords.test(selected) || personalClinicalClaim.test(selected)) return unbound
    return { meaning: selected, alignedBand }
  }
  if (!scope) return { meaning: '' }
  if (scope.kind==='inverse') {
    const v = loci.variants[0]
    if (used!==1 || listed!==1 || loci.variants.length!==1 || v?.locus!=='rs6897090' ||
        v.coordinate!=='chr5:2265817' || !/^[CT][/|][CT]$/.test(v.genotype)) return unbound
    // This specific source has only three possible positions. Do not apply this to a continuous index.
    const copies = qualifiedAlleles(v).filter(a => a==='C').length
    if (['高档','中档','低档'][copies]!==band) return unbound
    const alignedBand = ['低档','中档','高档'][copies]
    const text = (original.bodies as Record<string,string>)[alignedBand]
    if (!text || processWords.test(text) || personalClinicalClaim.test(text)) return unbound
    return { meaning: text, alignedBand }
  }
  if (scope.kind==='observation') {
    const v = loci.variants[0], binding = getOwn(observations,original.id)
    if (!binding || used!==1 || listed!==1 || loci.variants.length!==1 || v?.locus!==binding.rs ||
        v.coordinate!==binding.coordinate || v.gene!==binding.gene) return unbound
    const alleles = qualifiedAlleles(v)
    if (alleles.length!==2 || alleles.some(a=>a!==binding.ref && a!==binding.alt)) return unbound
    const position = alleles.filter(a=>a===binding.alt).length
    if (original.id === fastFiber && binding.rs === 'rs1815739') {
      return { fiberType: ['R/R', 'R/X', 'X/X'][position], meaning: '' }
    }
    const copy = binding.copy[position]
    return copy ? { meaning: `${row.indexName}的原报告分档为${band}。${copy}`,
      observation: observationDisplay(binding.rs, position, copy) } : unbound
  }
  if (scope.kind==='edar') {
    // Keep the formal EDAR wording only when this member's own qualified observation agrees.
    const v = loci.variants[0]
    if (used===1 && listed===1 && loci.variants.length===1 && v?.coordinate==='chr2:108897145' &&
        v.locus==='rs3827760' && /^[AG][/|][AG]$/.test(v.genotype)) {
      const body = (original.bodies as Record<string,string>)[band]
      if (body && (v.genotype.includes('G') ? /偏粗。$/ : /偏细。$/).test(body)) return { meaning: body }
    }
  }
  const target = { indexId: original.id, indexName: original.sourceName, reportType: original.template, level: band }
  return { meaning: scope.kind === 'edar' || !hasResultDirection(original.id)
    ? undeterminedResultText(target) : geneUserResultText(target, band) }
}

function reviewResultCopy(row: BioReportResult, copy: Entry, band: string, panel: ReviewPanel | undefined,
                          formal: FormalTemplateResult, observed: string, raw: unknown) {
  const target = { indexId: copy.id, indexName: copy.sourceName, reportType: copy.template, level: band }
  const body = (sentence: string) => {
    const riskMeaning = sentence
      .replace(/^研究中，与您基因相似的人在(.+?)(处于中等水平|偏[高低短长强弱])。$/, '从基因看，您在$1可能$2。')
      .replace(/^如果(.+?)，从基因看，[^，]+?对您/, '从基因看，$1对您')
      .replace(/^如果(.+?)，从基因看，您/, '从基因看，如果$1，您')
      .replace('从基因看，您在奖赏任务中，尾状核的活动', '从基因看，您在奖赏任务中的尾状核活动')
    return { riskMeaning }
  }
  const unknown = () => body(undeterminedResultText(target))
  if (band === '待专项检测') return body(`本次未包含${copy.title}的专项检测结果。`)
  if (!panel || !panel.read || !panel.used || !hasResultDirection(copy.id) ||
      !['低档','中档','高档'].includes(band)) return unknown()
  if (copy.template === '遗传性疾病') {
    // A low grade alone is not a negative test. Require the sample-bound, full panel adjudication.
    if (panel.positive) return body(`您检出${copy.title}相关的致病或可能致病变异，建议到医院遗传科就诊确认。`)
    if (panel.category !== copy.template || band !== '低档' || panel.evaluated !== panel.read ||
        panel.other !== 0 || panel.hits !== 0 || panel.positive !== 0) return unknown()
    if (obj(raw)?.singleReading === true && obj(raw)?.report65 === true) {
      if (row.level !== 'VB_RESEARCH_LOW' || obj(obj(raw)?.research_band_v1)?.band !== band ||
          !Number.isSafeInteger(panel.used) || panel.used < 1 || panel.top.some(r => r[3] === '命中')) return unknown()
      return {
        ...body(`您的${copy.title}遗传风险偏低。`),
        locusNote: `本次可判读${panel.read}个位点，未检出与${copy.title}相关的致病或可能致病变异。`,
      }
    }
    return body(`在本次可判读的${panel.read}个位点中，未检出${copy.title}相关的致病或可能致病变异。`)
  }
  const scope = getOwn(scopes,row.indexId)
  if ((sourceAxis(row,copy) || scope?.kind === 'inverse') && !formal.alignedBand) return unknown()
  if (scope?.kind === 'observation' && !formal.meaning.includes('的原报告分档为')) return unknown()
  if (scope?.kind === 'observation' && ['rs1815739','rs762551','rs10166942'].includes(observations[copy.id]?.rs)) {
    const detail = formal.meaning.replace(/^.+?的原报告分档为[高中低]档。/,'')
    if (detail.includes('ACTN3')) return body(detail.split('：ACTN3')[0].replace(/。?$/, '。'))
    return body(detail.replace(/^这意味着：/, '')
      .replace('在一项受控冷刺激研究中，这类遗传结果对应的人群冷痛反应更接近研究中的常见类型。','从基因看，您对冷刺激的疼痛反应可能接近研究人群的常见水平。')
      .replace('在吸烟人群的研究中，您的这项遗传结果与咖啡因分解较快有关。','从基因看，如果您吸烟，您分解咖啡因的速度可能较快。'))
  }
  if (observed.startsWith('从这项遗传线索看，')) {
    const expected = /偏干|相对较低/.test(observed) ? /偏干|较轻/ : /偏湿|较重/
    const text = geneUserResultText(target, band)
    return body(expected.test(text) ? text : observed.replace('从这项遗传线索看，','从基因看，'))
  }
  if (scope?.kind === 'edar' && formal.meaning !== geneUserResultText(target, band)) return unknown()
  // Single-marker exceptions precede the ordinary small-panel rule, as on the formal page.
  if (['17f27b1ff544553c7d80','1caef37040601ddb72e2','fa7c05d86a22eff726e2'].includes(copy.id)) {
    const locus = readResearchLoci(row, raw)?.variants[0]
    if (panel.total !== 1 || panel.used !== 1 || !locus) return unknown()
    if (copy.id === 'fa7c05d86a22eff726e2') {
      if (locus.locus !== 'rs1047781' || locus.coordinate !== 'chr19:48703374' || !/^[AT][/|][AT]$/.test(locus.genotype)) return unknown()
      return body(norovirusMeaning(qualifiedAlleles(locus).includes('T')))
    }
    if (locus.locus !== 'rs671' || locus.coordinate !== 'chr12:111803962' || !/^[AG][/|][AG]$/.test(locus.genotype)) return unknown()
    return body(geneUserResultText(target, band))
  }
  // Keep the grade and evidence untouched. Section 02 contains only the project sentence.
  const text = geneUserResultText(target, band)
  return text && !processWords.test(text) ? body(text) : unknown()
}

/** View model for the original detail component; never read another member's report payload. */
export function buildResearchTemplateDetail(
  row: BioReportResult, raw: unknown, footerCatalog?: ResearchFooterCatalog,
): VisualReportDetail | null {
  const result = readResearchResult(row, raw)
  if (!result) return null
  const original = getResearchTemplateCopy(row)
  const panel = reviewPanel(row,raw)
  const title = original ? alignedTitle(original) : row.indexName
  const sections = panel && reviewSections(panel,title)
  const sourceBand = result.label
  const sourceTone = sourceBand === '高档' ? 'high' : sourceBand === '中档' ? 'medium' : sourceBand === '低档' ? 'low' : 'unrated'
  const direct = original?.template === row.reportType && original?.sourceName === row.indexName
  // A cross-template result may reuse wording only after matching the original model and its direction.
  const linked = Boolean(!direct && original && row.indexId &&
    Object.prototype.hasOwnProperty.call(resultCopyBindings, row.indexId) && resultCopyBindings[row.indexId] === original.id)
  const body = sourceTone !== 'unrated' && (direct || linked) ? (original?.bodies as Record<string, string | undefined> | undefined)?.[sourceBand] || '' : ''
  // The per-band sentence is catalogue wording, not independent clinical or medication evidence.
  // The formal rheumatoid factor result describes inherited tendency, not a blood-test result.
  const isRheumatoidFactorTendency = direct && row.reportType === '体检分析助手' &&
    original?.title === '类风湿因子阳性倾向' &&
    /^从基因看，您类风湿因子呈阳性的倾向(?:偏低|处于中等水平|偏高)。$/.test(body)
  const templateMeaning = body && !processWords.test(body) &&
    (!personalClinicalClaim.test(body) || isRheumatoidFactorTendency) ? body : ''
  // Bind the introduction to the resolved project, not the display title or list position.
  const introductions: Record<string, {template: string; paragraphs: string[]}> = reviewIntroductions
  const entry = original && getOwn(introductions, original.id)
  const intro = entry && entry.template === original?.template
    ? entry.paragraphs.map(text => ({ label: '', text, refs: [] }))
    : toBlocks(original?.introduction ?? '')
  const icon = icons[row.reportType]
  const loci = readResearchLoci(row, raw)
  const variants = loci?.variants || []
  const observed = sourceTone === 'unrated' ? '' : readObservedExplanation(row, variants)
  const formal = sourceTone === 'unrated' ? { meaning: '' } : readFormalTemplateResult(row, raw, original, sourceBand)
  const band = (!observed && formal.alignedBand) ? formal.alignedBand : sourceBand
  const tone = band === '高档' ? 'high' : band === '中档' ? 'medium' : band === '低档' ? 'low' : 'unrated'
  const bandLabel = panel && row.reportType==='遗传性疾病' ? '原报告分档' : (!observed && formal.alignedBand) ? result.field : researchReadingLabel(row, result.field)
  const review = (panel || (sourceTone==='unrated' && (raw as any)?.report65 === true)) && original
    ? reviewResultCopy(row, original, band, panel, formal, observed, raw) : undefined
  const meaning = sourceTone === 'unrated' ? '' : observed || formal.meaning || templateMeaning ||
    '本项保留原档位。现有报告没有提供适用于此项目的进一步解读。'

  const footer = original && (footerCatalog?.[row.indexId] ?? footerCatalog?.[original.id])
  const references = footer?.refs ?? []
  const blockRefs = (value: unknown) => Array.isArray(value)
    ? references.filter(ref => value.includes(ref.id)) : []
  const toNotes = (values: FooterBlock[] | undefined) =>
    (values ?? []).map(block => ({ ...block, refs: [] }))

  const reading = formal.observation
  const showReading = reading && (!review || (panel?.read && panel.used && hasResultDirection(original?.id ?? '')))
  if (sections && review && 'locusNote' in review && typeof review.locusNote === 'string') {
    sections.summary.push({ label: '', text: review.locusNote, refs: [] })
  }
  const resultText = review?.riskMeaning ?? (showReading ? reading.text : meaning)
  const view = presentReportResult({
    title, originalTitle: title !== row.indexName ? row.indexName : null, reportType: row.reportType,
    sampleAlias: '研究报告', band: showReading ? reading.label : band, bandTone: showReading ? 'unrated' : tone,
    bandLabel: showReading ? reading.field : review ? (tone === 'unrated' ? '报告结果' : '报告档位') : bandLabel,
    showBand: true,
    introHeading: row.reportType === '遗传性疾病' ? '疾病介绍' : '项目介绍',
    actionsHeading: panel || footerCatalog?.[row.indexId] ? '健康建议' : footer?.disease ? '预防措施' : '使用建议', illustration: icon ? `/pagesGene/static/visual-report/template-${icon}.webp` : '',
    illustrationAlt: `${row.reportType}主题插图`,
    introduction: intro.length ? intro : [{ label: '', text: '原项目暂未提供介绍。', refs: [] }],
    reviewPanel: panel,
    locusTables: sections?.tables,
    variantSummary: sections?.summary ?? (result.coverage ? [{ label: '', text: result.coverage, refs: [] }] : []),
    variants, tableNote: variants.length && loci?.listed != null && loci.listed > variants.length
      ? `原记录列出${loci.listed}个位点，本次提供${variants.length}条逐位点明细。` : '',
    variantEmptyText: '本报告未提供可展示的逐位点记录。', unknownResultCount: 0, glossary: toNotes(footer?.glossary),
    headlineBeforeBand: '', headlineAfterBand: '', riskMeaning: resultText,
    resultBasis: '',
    resultStatus: !review && tone === 'unrated' ? result.conclusion : '',
    riskRefs: [], actions: buildTemplateActionCards(footerCatalog?.[row.indexId] ? '' : original?.sourceName || row.indexName, footer?.actions, blockRefs),
    disclaimers: [
      ...(panel && formal.alignedBand ? [{label:'原项目',text:row.indexName+'：'+sourceBand+'。本页按「'+title+'」的方向展示。',refs:[]}] : []),
      ...toNotes(footer?.notes),
      { label: '结果补充说明', text: '研究档位仅供研究参考，不作为临床诊断或用药依据。', refs: [] },
    ], references,
  }, original?.id)
  if (result.htt) {
    const summary = [
      '本次分析了 HTT 基因的 CAG 重复区，两条等位基因的重复次数估计为 ' + result.htt.counts + '。',
      result.htt.note,
      '本结果来自已有短读长全基因组测序数据的专项分析，不替代临床确证检测。',
    ]
    return { ...view, band: result.label, bandLabel: result.field, riskMeaning: result.conclusion,
      resultStatus: '', variantSummary: summary.filter(Boolean).map(text => ({ label: '', text, refs: [] })),
      variants: [], reviewPanel: undefined, locusTables: undefined, variantEmptyText: '', tableNote: '' }
  }
  const validFiber = !panel || (panel.read && panel.used && panel.total === 1)
  return original ? alignResearchDetail(original.id, view, validFiber ? formal.fiberType : undefined) : view
}
