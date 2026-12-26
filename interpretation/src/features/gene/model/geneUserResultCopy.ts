import { getGeneDisplayLoci, getGeneVariantEvidence } from './geneAssociationEvidence'
import { getGeneAssociationDecision, sparseMarkerGradeText } from './geneAssociationDecision'
import { hereditaryDetectedResult } from './geneTemplateLocusText'
import { getConsolidatedCopy, projectSentence } from './geneConsolidatedCopy'
import { alignedBand } from './geneBandPolarity'
import drugReadings from './geneDrugReadingCopy.json'
import { evaluateGeneV4Project, type V4Row } from './geneV4Review'
import { resolveStrongPriority } from './geneStrongPriority'
import { geneProjectEvidenceNote } from './geneEvidenceBindings'
import type { VisualReportDetail } from './visualReportDetail'

type Row = V4Row & { readerEvidenceJson?: string | null }
const markerGradeFor = (row: Row, band: string) => {
  if (!(row.rawDataJson?.includes('"sparseMarkerCounts"') || row.readerEvidenceJson?.includes('"sparseMarkerCounts"'))) return undefined
  const grade = getGeneAssociationDecision(row)?.sparseMarkerGrade
  return grade?.band === band ? grade : undefined
}
const tiers = new Set(['低档', '中档', '高档'])
const drugReadingById = new Map(drugReadings.items.map(item => [item.id, item]))
/** The explanation stays in the body; model mechanics and research scope stay folded. */
const drugReadingBasis = (row: Row) => {
  const item = getConsolidatedCopy(row)
  if (row.reportType !== '药物指南' || !item || ['0aeda239a3b02db79de8', '38a5370187c8f55f35ca'].includes(item.id)) return null
  const reading = drugReadingById.get(item.id)
  if (!reading || reading.template !== row.reportType || reading.sourceName !== row.indexName) return null
  if (row.rawDataJson) {
    try { if (JSON.parse(row.rawDataJson).source_model !== reading.sourceModel) return null } catch { return null }
  }
  const method = reading.mechanism === 'count'
    ? '本项目沿用相关位点的基因版本计数，低中高档对应本项计数归一化后的较低、中间、较高区间。'
    : reading.mechanism === 'direction-comparison'
      ? '本项目沿用来源研究中的基因型对比方向计分，低中高档表示这一遗传指标的分档。'
      : '本项目沿用来源位点的权重汇总计分，低中高档表示这一遗传指标的分档。'
  return { label: '药物分档依据', text: `${method}研究范围：${reading.context}模型：${reading.sourceModel}。`,
    refs: [{ id: 'DRUG_READING_SOURCE', title: '药物项目研究来源', url: reading.sourceUrl }] }
}

/** Keep calculation details beside the source, not inside the plain-language result. */
const plainResultBasis = (row: Row) => {
  const basis = getConsolidatedCopy(row)?.plainResultBasis
  if (!basis?.text || row.reportType === '药物指南') return null
  if (row.rawDataJson) {
    try {
      if ((JSON.parse(row.rawDataJson).source_model ?? '') !== basis.sourceModel) return null
    } catch { return null }
  }
  return { label: '计分说明', text: basis.text, refs: [] }
}

const specificLabels = new Set(['易感性偏低', '易感性一般', 'ε2/ε2', 'ε2/ε3', 'ε3/ε3', 'ε3/ε4', 'ε4/ε4', '慢代谢型', '单基因药代提示', '双位点功能提示',
  'ALDH2 rs671 G/G型', 'ALDH2 rs671 A/G型', 'ALDH2 rs671 A/A型', 'ACTN3 R/R型', 'ACTN3 R/X型', 'ACTN3 X/X型',
  '叶酸相关常见分型', 'BCO1双位点分型', '维K相关双位点分型', 'FUT2 rs1047781 A/A型', 'FUT2 rs1047781 A/T型', 'FUT2 rs1047781 T/T型', 'CYP2C19慢代谢型'])
const specificRules = new Set(['APOE_COMMON_TYPE', 'CYP2C19_STAR2_COMPONENT', 'ABCG2_ROSUVASTATIN_COMPONENT', 'ITPA_TWO_LOCUS_COMPONENT',
  'ALDH2_RS671_COMPONENT', 'ACTN3_R577X_COMPONENT', 'MTHFR_MTRR_COMMON_GENOTYPES', 'BCO1_TWO_LOCUS_GENOTYPES', 'VKORC1_CYP4F2_COMMON_GENOTYPES', 'FUT2_RS1047781_COMPONENT', 'CYP2C19_CLOPIDOGREL_COMPONENT', 'CYP2C19_SERTRALINE_COMPONENT'])
const nutritionLabels: Record<string, string> = {
  '叶酸相关常见分型': '叶酸相关基因结果',
  'BCO1双位点分型': '维A转化基因结果',
  '维K相关双位点分型': '维K相关基因结果',
}
const priorityLabels = new Set(['携带线索', '强关联线索', '多类遗传线索', '风险等位基因'])
const confirmedPriorityResult = (row: Row, level = row.level) => {
  if (!priorityLabels.has(level)) return null
  const result = evaluateGeneV4Project(row)
  if (!result?.findings.some(f => f.type === 'carrier' || f.type === 'disease' || f.type === 'risk-allele')) return null
  const priority = resolveStrongPriority(result.findings)
  return priority.label === level ? priority : null
}
const confirmedSpecificResult = (row: Row, level = row.level) => {
  const internalLevel = row.reportType === '营养代谢'
    ? Object.keys(nutritionLabels).find(key => nutritionLabels[key] === level) ?? level : level
  if (!specificLabels.has(internalLevel)) return null
  const result = evaluateGeneV4Project(row)
  const specific = result?.specificResult
  return result && result.findings.every(f => f.type === 'trait') && specific && specific.label === internalLevel && specificRules.has(specific.ruleId) ? specific : null
}
export const HTT_NORMAL_RESULT_TEXT = '您的 HTT 重复次数在正常范围内。'
export const UNDETERMINED_RESULT_TEXT = '当前位点不足以帮助您判断您的倾向'
const FEW_LOCI = 5
// What each lifestyle project actually asks, so the sentence names the habit and its effect.
const LIFESTYLE_UNDETERMINED: Record<string, string> = {
  吸烟相关食管腺癌遗传倾向: '吸烟对您食管腺癌风险的影响', 吸烟条件下收缩压反应: '吸烟对您收缩压的影响', 吸烟相关肺癌遗传倾向: '吸烟对您肺癌风险的影响',
  吸烟相关克罗恩病遗传倾向: '吸烟对您克罗恩病风险的影响', 二手烟条件下的肺功能反应: '二手烟对您肺功能的影响', 饮酒相关结直肠癌遗传倾向: '饮酒对您结直肠癌风险的影响',
  饮酒条件下舒张压反应: '饮酒对您舒张压的影响', 运动后的葡萄糖耐量改善: '运动对您葡萄糖耐量的改善效果', 运动后的胰岛素敏感性反应: '运动对您胰岛素敏感性的改善效果',
  高钠条件下的血压水平: '高盐饮食对您血压的影响', 饮食条件下结直肠癌遗传倾向: '红肉对您结直肠癌风险的影响', 'Omega-3补充后的甘油三酯变化': '补充Omega-3对您甘油三酯的影响',
  儿童哮喘研究中的二氧化氮与肺功能: '二氧化氮对您肺功能的影响', 噪声接触相关听力损失倾向: '噪声对您听力的影响',
}
const UNDETERMINED_SUBJECT: Record<string, string> = {
  红发倾向: '您的红发倾向', 发色深浅: '您的发色', 眼睛颜色深浅: '您的眼睛颜色', 夜间睡眠特征: '您的夜间睡眠特征', 血压水平: '您的血压水平', 肌酸激酶水平: '您的肌酸激酶水平',
  查加斯病患者的慢性心肌病: '您患查加斯病后发生慢性心肌病的遗传倾向', 艾滋病毒感染者发生隐球菌病: '您感染艾滋病毒后发生隐球菌病的遗传倾向', 冷热与气压相关身体反应: '您对冷热和气压变化的身体反应',
  '面部形态特征': '您的面部形态',
  '鼻部形态特征': '您的鼻部形态',
  '额头形态特征': '您的额头形态',
  '铁水平相关指标': '您的铁水平',
  '对轻微疼痛的害怕倾向': '您对轻微疼痛的害怕倾向',
  '对被拒绝的敏感感受': '您对被拒绝的敏感感受',
  '给食物加盐的倾向': '您给食物加盐的倾向',
  '容易出汗的倾向': '您容易出汗的倾向',
  '痣的数量倾向': '您痣的数量',
  '咖啡因诱发失眠': '咖啡因让您失眠的倾向',
  '咀嚼声引起烦躁的倾向': '咀嚼声让您烦躁的倾向',
  '闻不到芦笋后尿液气味的倾向': '您闻不到芦笋后尿液气味的倾向',
  '佳乐麝香气味感知减弱的倾向': '您对佳乐麝香气味感知减弱的倾向',
  '不易招蚊虫倾向': '您自觉不易吸引蚊虫的倾向',
  '开始吸烟倾向': '您开始吸烟的倾向',
  '二手烟接触后的肺功能降低倾向': '您接触二手烟后肺功能降低的倾向',
  '潜水人群的脾脏大小': '您的脾脏大小',
  '尿液中不同形式的砷': '您尿液中不同形式砷的比例',
  '尿液砷代谢物构成': '您尿液中不同形式砷的比例',
  '乙肝疫苗接种后的抗体反应': '您接种乙肝疫苗后的抗体反应',
  'C群脑膜炎球菌接种后抗体水平': '您接种C群脑膜炎球菌疫苗后的抗体水平',
  '休闲身体活动与BMI的交互变化': '休闲身体活动对您BMI的影响',
  '肉类饮食与BMI的交互变化': '肉类饮食对您BMI的影响',
  '儿童动作协调表现': '您儿童期的动作协调表现',
  '奖赏任务中的尾状核活动强度': '您在奖赏任务中的尾状核活动强度',
  '耐力训练后葡萄糖耐量改善幅度': '您耐力训练后葡萄糖耐量的改善幅度',
  '耐力训练后胰岛素敏感性改善幅度': '您耐力训练后胰岛素敏感性的改善幅度',
  '有氧训练后最大摄氧量改善幅度': '您有氧训练后最大摄氧量的改善幅度',
  '有氧运动中体温变化幅度': '您有氧运动中的体温变化幅度',
  '运动后心率回落幅度': '您运动后的心率回落幅度',
  '高盐摄入后的血压指标': '您高盐摄入后的血压指标',
  '无偿帮助他人的投入时间': '您无偿帮助他人的投入时间',
  '读眼神识别他人感受的表现': '您读眼神识别他人感受的表现',
  '儿童哮喘的PM2.5相关急性加重': '孩子患哮喘时遇到PM2.5后急性加重的遗传倾向',
  '吸入皮质激素相关肾上腺抑制': '您使用吸入皮质激素后发生肾上腺抑制的倾向',
  '阿司匹林诱发消化性溃疡': '您服用阿司匹林后发生消化性溃疡的倾向',
  '硅尘暴露相关尘肺': '您接触硅尘后发生尘肺的倾向',
  '草类花粉致敏': '您对草类花粉过敏的遗传倾向',
  '金黄色葡萄球菌鼻腔间歇定植': '您鼻腔携带金黄色葡萄球菌的遗传倾向',
  '败血症相关急性肾损伤': '您发生败血症后出现急性肾损伤的遗传倾向',
  '新冠重症': '您感染新冠后发展为重症的遗传倾向',
  '甲型H1N1流感重症': '您感染甲型H1N1流感后发展为重症的遗传倾向',
  '大学教育经历': '您接受大学教育的遗传倾向',
  '血沉': '您的血沉',
}
const MEASURE_NAME = /水平|比值?$|比例$|百分比$|绝对值$|计数$|压积$|体积$|宽度$|浓度$|分布宽度$|血红蛋白量$|结合力$|滤过率$/
const EVENT_TITLES = /(?:感染|重症|疱疹|肝炎|结核病|麻风病|伤寒|牙周炎|腹泻|莱姆病|败血症|念珠菌血症|急性肾损伤|足癣|甲真菌病|疟疾|利什曼病|布鲁氏菌病|肺孢子菌肺炎|真菌性角膜炎|休克综合征|定植|断裂|损伤|骨折|退变|撕裂|听力损失|尘肺|致敏|雷诺现象|急性加重|溃疡|肾上腺抑制|皮炎)$/
/** Names the project in the undetermined sentence, and only blames too few loci when that is the actual reason. */
export const undeterminedResultText = (row: Row, reviewTotal?: number): string => {
  const copy = getConsolidatedCopy(row)
  if (!copy) return UNDETERMINED_RESULT_TEXT
  let loci: number | null = null
  try {
    const raw = JSON.parse(row.rawDataJson ?? '')
    const rows = raw?.full_variant_evidence?.rows
    if (Array.isArray(rows)) loci = rows.length
    else if (Number.isSafeInteger(raw?.display_loci?.total_loci)) loci = raw.display_loci.total_loci
  } catch { loci = null }
  if (reviewTotal !== undefined && Number.isSafeInteger(reviewTotal) && reviewTotal > 0) loci = reviewTotal
  const lead = loci !== null && loci < FEW_LOCI ? '本次相关位点太少，无法判断' : '目前还无法判断'
  const title = copy.title
  const named = LIFESTYLE_UNDETERMINED[title] ?? UNDETERMINED_SUBJECT[title]
  if (named) return `${lead}${named}。`
  if (row.reportType === '遗传性疾病') return `${lead}您的${title}结果。`
  if (row.reportType === '健康风险') return `${lead}您发生${title}的遗传倾向。`
  if (row.reportType === '药物指南') return `${lead}您对${row.indexName}的反应倾向。`
  if (row.reportType === '饮食偏好') return `${lead}您对${title.replace(/(?:偏好|喜好)$/, '')}的喜好倾向。`
  if (/抗体阳性$/.test(title)) return `${lead}您出现${title}的倾向。`
  if (EVENT_TITLES.test(title)) return `${lead}您发生${title}的遗传倾向。`
  if (row.reportType === '体检分析助手' && !MEASURE_NAME.test(title) && !title.endsWith('倾向')) return `${lead}您的${title}水平。`
  return `${lead}您的${title}。`
}

/** Preserve verified specific outcomes without converting them into risk tiers. */
export const geneUserResultLevel = (row: Row): string => {
  if (markerGradeFor(row, row.level)) return row.level
  if (row.level === '正常' || row.level === '正常重复类别') return '正常'
  if (tiers.has(row.level)) return alignedBand(getConsolidatedCopy(row)?.id, tiers.has(row.sourceLevel ?? '') ? row.sourceLevel! : row.level, row.rawDataJson)
  if (confirmedPriorityResult(row)) return row.level
  const specific = confirmedSpecificResult(row)
  if (specific) return row.reportType === '营养代谢' ? nutritionLabels[specific.label] ?? specific.label : row.level
  // Existing trait grades retain their original source tier; no new high/medium/low calculation.
  if (row.level === '明确性状线索' && getConsolidatedCopy(row) && tiers.has(row.sourceLevel ?? '')) return row.sourceLevel!
  return '无法判断'
}
/** Exact trait rules supply their meaning while retaining the stored source tier. */
const confirmedTraitMeaning = (row: Row) => {
  const result = evaluateGeneV4Project(row)
  const specific = result?.specificResult
  return result && result.findings.every(f => f.type === 'trait') && specific
    && ((specific.label === '明确性状线索' && ['EDAR_HAIR_COMPONENT', 'ABCC11_ODOR_COMPONENT', 'ABCC11_EARWAX_COMPONENT'].includes(specific.ruleId))
      || (row.indexId === '1caef37040601ddb72e2' && specific.ruleId === 'ALDH2_RS671_COMPONENT'))
    ? (row.reportType === '营养代谢' ? specific.plainMeaning ?? specific.meaning : specific.meaning) : ''
}
/** Loci and allele wording belong in the locus section; the agreed result sentence names the gene and genotype at most. */
const LOCUS_WORDING = /rs\d|[ACGT]\/[ACGT]/
const templateResultText = (row: Row, level: string) => {
  const copy = getConsolidatedCopy(row)
  if (!copy) return ''
  if (row.reportType === '遗传性疾病') {
    const carrier = evaluateGeneV4Project(row)?.findings.find(f => f.type === 'carrier')
    if (!carrier) return `您检出${copy.title}的致病突变，建议到医院遗传科就诊确认。`
    return /X连锁/.test(carrier.effect) ? `您是${copy.title}的携带者，自己通常没有症状。` : `您是${copy.title}的携带者，自己不会发病。`
  }
  const bodies = copy.bodies as Record<string, string>
  return (bodies[level] ?? bodies[row.sourceLevel ?? ''] ?? '').trim()
}
const sourceGeneUserResultText = (row: Row, level: string, fallback = '') => {
  const marker = markerGradeFor(row, level)
  if (marker) return sparseMarkerGradeText(marker, row)
  if (level === '无法判断') return undeterminedResultText(row)
  const priority = confirmedPriorityResult(row, level)
  if (priority) return row.reportType === '遗传性疾病' ? templateResultText(row, level) || priority.findings.map(f => f.effect).join(' ') : priority.findings.map(f => f.effect).join(' ')
  const specific = confirmedSpecificResult(row, level)
  if (specific) return row.reportType === '营养代谢' ? specific.plainMeaning ?? specific.meaning : specific.meaning
  const copy = getConsolidatedCopy(row)
  if (level === '正常') return copy?.id === 'b1587ccb28ff9cfb0d9e' ? HTT_NORMAL_RESULT_TEXT : fallback
  const body = tiers.has(level) ? projectSentence(row, level) : copy ? ((copy.bodies as Record<string, string>)[level] ?? '').trim() : ''
  // Empty CSV cells must never erase a source-bound trait or an existing explanation.
  return body || confirmedTraitMeaning(row) || fallback.trim()
    || (copy && tiers.has(level) ? `${copy.title}的已有遗传计分处于${level}，本档位按本项纳入的位点记录计算。` : '')
}
const fullGeneUserResultText = (row: Row, level: string, fallback = '') => {
  const text = sourceGeneUserResultText(row, level, fallback)
  if (!LOCUS_WORDING.test(text)) return text
  const agreed = templateResultText(row, level)
  return agreed && !LOCUS_WORDING.test(agreed) ? agreed : undeterminedResultText(row)
}
/** Keep the source conclusion and its qualifiers; place examples in the folded supplement. */
export const compactGeneResultText = (value: string): string => {
  const text = value.trim()
  const first = /^[\s\S]*?[。！？](?:[”’」』])?/.exec(text)?.[0]
  if (!first || first.length === text.length) return text
  const rest = text.slice(first.length).trim()
  // A user-facing meaning clause is part of the result, not an optional example.
  if (/^这意味着[：:]/.test(rest)) return text
  // The advice on a high-risk result is part of the reviewed result.
  if (/^建议/.test(rest)) return text
  // A condition or a later result sentence belongs with the conclusion.
  if (/(?:低档|中档|高档)(?:表示|说明)|(?:您的|本次|该项|本项).*(?:结果|分档|份数|计分)|(?:偏干|偏湿|较粗|较细|较少|较多)/.test(rest)) return text
  // Introductions followed by the actual result must not lose that result.
  if (!/^(?:您|本次检测|本次结果|未显示|未检出|检出|EDAR|ABCC11|APOE|ALDH2|FUT2|ACTN3|MTHFR|HTT)/.test(first)) return text
  if (/^(?:但|然而|不过|仅在|只有|前提是|上述结论仅|该结论仅|这一结论仅)/.test(rest)) return text
  return first
}
export const geneUserResultText = (row: Row, level: string, fallback = '') => {
  const marker = markerGradeFor(row, level)
  if (marker) return sparseMarkerGradeText(marker, row)
  const text = fullGeneUserResultText(row, level, fallback)
  return row.reportType === '营养代谢' || confirmedPriorityResult(row, level) ? text : compactGeneResultText(text)
}

export const asGeneUserResultRow = <T extends Row>(row: T): T => {
  const level = geneUserResultLevel(row)
  return level === row.level ? row : { ...row, sourceLevel: row.sourceLevel ?? row.level, level }
}
export const applyGeneUserResultCopy = (display: VisualReportDetail, row: Row): VisualReportDetail => {
  if (display.associationDecision?.sparseMarkerGrade?.band === display.band) return display
  const level = geneUserResultLevel({ ...row, sourceLevel: row.sourceLevel ?? row.level, level: display.band })
  const specific = confirmedSpecificResult(row, level)
  const priority = confirmedPriorityResult(row, level)
  const priorityRefs = priority?.findings.map((f, i) => ({ id: `PRIORITY_${i}`, title: f.evidenceLabel, url: f.sourceUrl }))
  const riskRefs = priorityRefs ?? display.riskRefs
  const nutritionSpecific = row.reportType === '营养代谢' ? specific ?? evaluateGeneV4Project(row)?.specificResult : null
  const technical = nutritionSpecific?.plainMeaning ? `${nutritionSpecific.meaning} ${nutritionSpecific.basis}` : specific ? specific.basis : priority ? priority.findings.map(f => `${f.gene} ${f.coordinate} ${f.genotype ?? ''}；${f.evidenceLabel}；按${f.inheritance ?? '对应遗传方式'}独立判定`).join('；')
    : !tiers.has(display.band) && display.band !== '正常' && !/无法判断|当前位点不足/.test(display.riskMeaning)
    ? [display.band !== '无法判断' ? display.band : '', display.riskMeaning, display.resultBasis].filter(Boolean).map(s => s.replace(/[。；]+$/u, '')).join('；')
    : display.resultBasis
  const fullMeaning = fullGeneUserResultText(row, level, display.riskMeaning)
  const meaning = priority || row.reportType === '营养代谢' ? fullMeaning : compactGeneResultText(fullMeaning)
  const supplementLabel = '结果补充说明'
  const supplement = fullMeaning !== meaning ? fullMeaning : display.disclaimers.find(d => d.label === supplementLabel)?.text
  const noteLabel = '位点判定依据'
  const existing = display.disclaimers.find(d => d.label === noteLabel)
  const note = [existing?.text, technical].filter(Boolean).filter((value, i, all) => all.indexOf(value) === i).join('；')
  const notes = note ? [...display.disclaimers.filter(d => d.label !== noteLabel), { label: noteLabel, text: note, refs: riskRefs }] : display.disclaimers
  const supplemented = supplement ? [...notes.filter(d => d.label !== supplementLabel), { label: supplementLabel, text: supplement, refs: [] }] : notes
  const evidenceNote = geneProjectEvidenceNote(row, specific ? { specificResult: specific } : priority ? { findings: priority.findings } : {})
  const drugBasis = row.reportType === '药物指南' && getConsolidatedCopy(row)?.id === '38a5370187c8f55f35ca'
    ? { label: '药物分档依据', text: '本项沿用已保存的相关位点版本计数。低档、中档、高档对应本项计数归一化后的较低、中间、较高区间，分档对象是相关遗传指标。治疗前后的实际甘油三酯变化以血脂复查记录为准。', refs: [] } : specific || priority ? null : drugReadingBasis(row)
  const withDrugBasis = drugBasis ? [...supplemented.filter(d => d.label !== drugBasis.label), drugBasis] : supplemented
  const plainBasis = tiers.has(level) && !specific && !priority ? plainResultBasis(row) : null
  const withPlainBasis = plainBasis ? [...withDrugBasis.filter(d => d.label !== plainBasis.label), plainBasis] : withDrugBasis
  const disclaimers = evidenceNote ? [...withPlainBasis.filter(d => d.label !== evidenceNote.label), evidenceNote] : withPlainBasis
  let detected: ReturnType<typeof hereditaryDetectedResult> = null
  if (row.reportType === '遗传性疾病' && !priority) {
    let raw = null
    try { raw = row.rawDataJson ? JSON.parse(row.rawDataJson) : null } catch { raw = null }
    const evidence = getGeneVariantEvidence(raw)
    // Compact candidates keep every detected site, so a detected result does not need the whole panel.
    const compact = evidence.complete ? null : getGeneDisplayLoci(raw)
    if (evidence.complete) detected = hereditaryDetectedResult(display.title, evidence.rows)
    else if (compact) detected = hereditaryDetectedResult(display.title, compact.rows)
  }
  if (detected) return { ...display, band: detected.label, bandLabel: '检测结果', bandTone: 'high', showBand: true,
    headlineBeforeBand: `${display.title}的检测结果为`, headlineAfterBand: '。', riskMeaning: detected.text, resultStatus: '', resultBasis: '',
    assessmentTemplates: undefined, assessmentTemplatePreview: false, recordBand: undefined, riskRefs, references: display.references, disclaimers }
  const applied = display.associationDecision
  const legacy = !!applied?.sourceBandRestored && !priority && !specific && tiers.has(level)
  return { ...display, band: level, bandLabel: legacy ? '原报告档位' : priority ? '遗传线索' : specific && row.reportType === '营养代谢' ? '基因结果' : specific?.kind ?? (tiers.has(level) ? '分档' : '检测结果'), showBand: true,
    bandTone: level === '高档' ? 'high' : level === '中档' ? 'medium' : level === '低档' || level === '正常' ? 'low' : 'unrated',
    headlineBeforeBand: `${display.title}的${tiers.has(level) ? '报告分档' : '检测结果'}为`, headlineAfterBand: '。',
    riskMeaning: meaning, resultStatus: '', resultBasis: '',
    assessmentTemplates: undefined, assessmentTemplatePreview: false, recordBand: undefined,
    riskRefs, references: priorityRefs ? [...display.references, ...priorityRefs.filter(r => !display.references.some(p => p.url === r.url))] : display.references,
    disclaimers }
}
