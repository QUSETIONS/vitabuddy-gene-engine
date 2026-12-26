import locusFill from './geneLocusFill.json'

type Json = Record<string, any>
type Block = { label: string; text: string; refs: [] }

const NOISE = /^(?:LOC\d+|MIR\d+\w*|LINC\d+\w*|RNU\S+|SNOR\S+|ENSG\d+)$|-AS\d+$|-DT$/
// Overlapping annotations where the disease gene is not the first listed name.
const PREFERRED: Record<string, string> = {
  'GPHN;RDH12': 'RDH12', 'BCKDHA;EXOSC5': 'BCKDHA', 'DCLRE1C;MEIG1': 'DCLRE1C', 'CXorf65;IL2RG': 'IL2RG',
  'EDAR;RANBP2': 'EDAR', 'PYGM;RASGRP2': 'PYGM', 'AFG2A;SPATA5': 'AFG2A', 'ATP7B;TMEM272': 'ATP7B',
}

/** Disease gene for a locus row, without overlapping lncRNA, microRNA or antisense annotations. */
export const cleanGeneName = (value: unknown): string => {
  const raw = String(value ?? '').trim()
  if (PREFERRED[raw]) return PREFERRED[raw]
  return raw.split(';').map(s => s.trim()).find(s => s && s !== '未注释' && !NOISE.test(s)) ?? ''
}

const copiesOf = (row: Json): number | null => {
  const alleles = String(row.genotype ?? '').split(/[/|]/)
  if (alleles.length !== 2 || alleles.some(a => !/^[ACGT]$/i.test(a))) return null
  const effect = String(row.effect_allele ?? '').toUpperCase()
  return effect ? alleles.filter(a => a.toUpperCase() === effect).length : null
}
const pathogenicity = (row: Json) => String(row.source_classification ?? '') === 'Pathogenic' ? '已确认致病' : '很可能致病'
const resultWord = (row: Json) => {
  const n = copiesOf(row)
  return n === null ? '未读出' : n === 0 ? '未检出' : `检出${n}份`
}

/** Per-row text for the table column on single-gene disease pages. */
export const hereditaryLocusEffect = (row: Json): string => `${pathogenicity(row)}；${resultWord(row)}`

// Genes where one pathogenic copy can cause disease in at least some carriers; all other panel genes are recessive.
const ONE_COPY_GENES = new Set(['FBN1', 'COL1A1', 'COL1A2', 'PKD1', 'PKD2', 'KCNQ4', 'MYH9', 'VAMP1', 'TUBA4A', 'EDAR',
  'DMD', 'EMD', 'F8', 'F9', 'EDA', 'IL2RG', 'PHKA1', 'PHKA2'])

/** Result when this report detected listed pathogenic sites; null when none were detected. */
export const hereditaryDetectedResult = (disease: string, rows: Json[]): { label: string; text: string } | null => {
  const copies = new Map<string, number>()
  for (const row of rows) {
    const n = copiesOf(row) ?? 0
    if (n > 0) copies.set(cleanGeneName(row.gene), (copies.get(cleanGeneName(row.gene)) ?? 0) + n)
  }
  if (!copies.size) return null
  const needsCare = [...copies].some(([gene, n]) => n >= 2 || ONE_COPY_GENES.has(gene))
  return needsCare
    ? { label: '检出致病突变', text: `您检出${disease}的致病突变，建议到医院遗传科就诊确认。` }
    : { label: '携带者', text: `您是${disease}的携带者，自己通常不会发病。` }
}

export type LocusTableRow = { gene: string; locus: string; change: string; hit: string }
export type LocusTable = { title: string; rows: LocusTableRow[] }

// Widely replicated single sites; every other non-disease site is treated as a small additive effect.
const CAUSAL_SITES: Record<string, string> = {
  rs1815739: 'ACTN3 蛋白无法完整合成', rs671: '乙醛分解能力下降', rs17822931: 'ABCC11 转运泵失去功能',
  rs3827760: 'EDAR 受体信号增强', rs4244285: 'CYP2C19 酶失去功能', rs4986893: 'CYP2C19 酶失去功能',
  rs429358: '形成 APOE ε4 型', rs7412: '形成 APOE ε2 型', rs1047781: 'FUT2 酶活性降低',
  rs1801133: 'MTHFR 酶活性降低', rs9923231: 'VKORC1 表达降低', rs4149056: 'SLCO1B1 转运能力下降', rs1229984: 'ADH1B 酶活性增强',
  rs4988235: '成年后乳糖酶基因持续表达', rs1805007: 'MC1R 受体功能减弱', rs1805008: 'MC1R 受体功能减弱',
  rs12203592: '黑色素细胞中 IRF4 表达降低', rs1726866: 'TAS2R38 苦味受体对苯硫脲的敏感性改变',
  rs1800562: 'HFE 蛋白功能受损，铁吸收调节异常', rs855791: 'TMPRSS6 酶活性改变，铁调节受影响', rs7501331: 'BCO1 酶活性降低', rs12934922: 'BCO1 酶活性降低',
  rs2108622: 'CYP4F2 酶活性降低', rs3892097: 'CYP2D6 酶失去功能', rs1065852: 'CYP2D6 酶活性降低', rs28371725: 'CYP2D6 酶活性降低',
  rs12248560: 'CYP2C19 酶活性增强', rs3745274: 'CYP2B6 酶活性降低', rs2231142: 'ABCG2 转运能力下降', rs887829: 'UGT1A1 表达降低',
  rs1801131: 'MTHFR 酶活性降低', rs11591147: 'PCSK9 功能减弱', rs58542926: 'TM6SF2 功能下降，肝脏脂质输出减少', rs738409: 'PNPLA3 功能异常，肝内脂肪容易堆积',
  rs28399504: 'CYP2C19 酶失去功能', rs12769205: 'CYP2C19 酶失去功能', rs41291556: 'CYP2C19 酶失去功能', rs72552267: 'CYP2C19 酶失去功能', rs118203757: 'CYP2C19 酶失去功能', rs56337013: 'CYP2C19 酶失去功能',
  rs17884712: 'CYP2C19 酶活性降低', rs6413438: 'CYP2C19 酶活性降低', rs1564657013: 'CYP2C19 酶活性降低', rs375781227: 'CYP2C19 酶活性降低', rs192154563: 'CYP2C19 酶活性降低',
  rs1127354: 'ITPA 酶活性降低', rs7270101: 'ITPA 酶活性降低', rs12740374: '肝脏中 SORT1 表达改变', rs116843064: 'ANGPTL4 功能减弱', rs1260326: 'GCKR 调节能力下降',
  rs1800546: 'ALDOB 果糖分解酶失去功能', rs33972313: 'SLC23A1 维生素C转运能力下降',
}
const CYP2C19_DRUGS = /伏立康唑|奥美拉唑|泮托拉唑|地西泮|舍曲林|氟西汀|氯吡格雷/
// A causal site only explains the traits it was established for, not every panel that happens to include it.
const CAUSAL_SCOPE: Record<string, RegExp> = {
  rs1815739: /爆发|发力|快肌|ACTN3/, rs671: /宿醉|乙醛|脸红|酒精/, rs17822931: /腋|体味|耳垢/, rs3827760: /头发|发丝/,
  rs4244285: CYP2C19_DRUGS, rs4986893: CYP2C19_DRUGS, rs429358: /APOE|阿尔茨海默/, rs7412: /APOE|阿尔茨海默|非高密度/,
  rs1047781: /诺如/, rs1801133: /同型半胱氨酸|叶酸/, rs9923231: /华法林|凝血/, rs4149056: /他汀/, rs1229984: /酒精|乙醇/,
  rs4988235: /乳糖酶/, rs1805007: /肤色|晒伤/, rs1805008: /肤色|晒伤/, rs12203592: /晒黑|晒伤|眼睛颜色/, rs1726866: /苯硫脲/,
  rs1800562: /转铁蛋白|总铁结合力/, rs855791: /血红蛋白|平均红细胞体积/, rs7501331: /胡萝卜素/, rs12934922: /胡萝卜素/,
  rs2108622: /维生素K1|维生素E/, rs3892097: /氟西汀/, rs1065852: /氟西汀/, rs28371725: /氟西汀/, rs12248560: CYP2C19_DRUGS, rs3745274: /舍曲林/,
  rs2231142: /瑞舒伐他汀/, rs887829: /总胆红素/, rs1801131: /叶酸/, rs11591147: /非高密度/, rs58542926: /非高密度/, rs738409: /谷丙转氨酶|谷草转氨酶/,
  rs28399504: CYP2C19_DRUGS, rs12769205: CYP2C19_DRUGS, rs41291556: CYP2C19_DRUGS, rs72552267: CYP2C19_DRUGS, rs118203757: CYP2C19_DRUGS, rs56337013: CYP2C19_DRUGS, rs17884712: CYP2C19_DRUGS, rs6413438: CYP2C19_DRUGS, rs1564657013: CYP2C19_DRUGS, rs375781227: CYP2C19_DRUGS, rs192154563: CYP2C19_DRUGS,
  rs1127354: /利巴韦林/, rs7270101: /利巴韦林/, rs12740374: /非高密度|极低密度|ApoB/, rs116843064: /极低密度/, rs1260326: /甘油三酯/,
  rs1800546: /果糖/, rs33972313: /维生素C/,
}
const DISEASE_CATEGORIES = new Set(['遗传性疾病', '健康风险', '感染抗性'])
const MAX_TABLE_ROWS = 5

// Public annotations for sites the source left blank; source values always win.
const fillFor = (row: Json) => (locusFill as Record<string, string[]>)[String(row.id ?? '')] ?? ['', '']
const displayGene = (row: Json) => cleanGeneName(row.gene) || fillFor(row)[0]
const baseChange = (row: Json): string => {
  const ref = String(row.reference_allele ?? '').toUpperCase()
  const effect = String(row.effect_allele ?? '').toUpperCase()
  const seen = String(row.genotype ?? '').toUpperCase().split(/[/|]/).find(a => /^[ACGT]$/.test(a) && a !== ref)
  const fromId = String(row.id ?? '').split(':')[3]?.toUpperCase()
  const filled = fillFor(row)[1]
  const alt = effect && effect !== ref ? effect : seen ?? (fromId && fromId !== ref ? fromId : filled && filled !== ref ? filled : '')
  return ref && alt ? `${ref}→${alt}` : '—'
}
const hitWord = (row: Json): string => {
  const alleles = String(row.genotype ?? '').toUpperCase().split(/[/|]/)
  const ref = String(row.reference_allele ?? '').toUpperCase()
  if (alleles.length !== 2 || alleles.some(a => !/^[ACGT]$/.test(a)) || !ref) return '未读出'
  return alleles.some(a => a !== ref) ? '命中' : '未命中'
}
const tableRow = (row: Json): LocusTableRow => ({ gene: displayGene(row) || '—', locus: String(row.id ?? ''), change: baseChange(row), hit: hitWord(row) })
const hitsFirst = (rows: LocusTableRow[]) => [...rows.filter(r => r.hit === '命中'), ...rows.filter(r => r.hit !== '命中')]

/** Locus section: genes and sites, then separate tables for causal sites and additive sites. */
export const locusSections = (title: string, reportType: string, rows: Json[], totals?: { totalLoci: number; geneCount: number }): { summary: Block[]; tables: LocusTable[] } | null => {
  if (!rows.length) return null
  const totalLoci = totals?.totalLoci ?? rows.length
  const hereditary = reportType === '遗传性疾病'
  const causal = rows.filter(r => hereditary || CAUSAL_SCOPE[String(r.id)]?.test(title))
  const others = rows.filter(r => !causal.includes(r))
  const geneCount = totals?.geneCount ?? new Set(rows.map(r => cleanGeneName(r.gene)).filter(Boolean)).size
  const opening = geneCount
    ? `${title}与${geneCount}个基因有关，目前已有研究在这些基因上发现了${totalLoci}个可能的突变位点。`
    : `目前已有研究发现了${totalLoci}个与${title}有关的可能突变位点。`
  const outcome = DISEASE_CATEGORIES.has(reportType) ? '罹患该疾病' : '获得该表型'
  const capped = totalLoci > MAX_TABLE_ROWS
  const tables: LocusTable[] = []
  // Single-gene disease pages list every site as causal, so keep detected sites, then confirmed pathogenic ones.
  const rank = (r: Json) => (tableRow(r).hit === '命中' ? 2 : 0) + (String(r.source_classification ?? '') === 'Pathogenic' ? 1 : 0)
  const shownCausal = capped ? [...causal].sort((x, y) => rank(y) - rank(x)).slice(0, others.length ? MAX_TABLE_ROWS - 2 : MAX_TABLE_ROWS) : causal
  // Sites with the same effect share one clause, so long panels stay readable.
  const sitesByEffect = new Map<string, string[]>()
  for (const r of shownCausal) sitesByEffect.set(CAUSAL_SITES[String(r.id)], [...(sitesByEffect.get(CAUSAL_SITES[String(r.id)]) ?? []), String(r.id)])
  const named = hereditary ? '' : [...sitesByEffect].map(([effect, ids]) => `位点 ${ids.join('、')} 突变会导致${effect}`).join('；')
  const detail = hereditary ? '这些位点都已被数据库收录为致病或可能致病的突变。'
    : causal.length ? `其中${named}。${others.length ? '其他突变位点无明确的因果关系，但多个位点累加后同样会有相似风险。' : ''}`
      : totalLoci === 1 ? '这个位点没有明确的因果关系，它与这一特征的关联还在研究中。' : '这些位点都没有明确的因果关系，但多个位点累加后会有相应的影响。'
  // Every page keeps both groups, so an empty group says so instead of disappearing.
  tables.push(causal.length
    ? { title: `已知的具有明确因果关系的位点突变如下，这些位点突变会直接导致或者较容易导致${DISEASE_CATEGORIES.has(reportType) ? `${title}相关的异常` : `${title}的差异`}`, rows: hitsFirst(shownCausal.map(tableRow)) }
    : { title: '已知的具有明确因果关系的位点突变：目前暂无', rows: [] })
  // At most five rows on every page: the member's hits first, then named genes, then heaviest study weight.
  const weight = (r: Json) => Math.abs(Number(r.source_weight)) || 0
  const isHit = (r: Json) => hitWord(r) === '命中' ? 1 : 0
  const hasGene = (r: Json) => displayGene(r) ? 1 : 0
  const listed = capped
    ? [...others].sort((x, y) => isHit(y) - isHit(x) || hasGene(y) - hasGene(x) || weight(y) - weight(x)).slice(0, Math.max(0, MAX_TABLE_ROWS - shownCausal.length))
    : others
  const subject = DISEASE_CATEGORIES.has(reportType) ? '疾病' : '该表型'
  tables.push(listed.length
    ? { title: totalLoci === 1 ? '其他位点，这个位点单独不足以决定结果' : `其他位点，单一位点突变不会直接导致${subject}，但是多位点突变累加会增加${outcome}的风险`, rows: hitsFirst(listed.map(tableRow)) }
    : { title: '其他位点：目前暂无', rows: [] })
  const scope = capped ? `下表只列出其中${hereditary ? '最主要' : '您命中或影响较大'}的${shownCausal.length + listed.length}个位点。` : ''
  return { summary: [{ label: '', text: opening, refs: [] }, { label: '', text: detail + scope, refs: [] }], tables }
}
