import { collectGeneStrongSignals, ASSOCIATION_POLICY, readGenePanelScope } from './geneAssociationEvidence'
import catalog from './geneReportReaderCopy.json'
import { getConsolidatedCopy } from './geneConsolidatedCopy'
import { formatVerifiedAssessment } from './geneAssessmentText'
import { getReviewedResultCopy, getReviewedAssessmentTemplates, getReviewedPersonalAssessment, type ReviewedAssessmentTemplate } from './geneReviewedResults'
import { nutritionRecordBand, type NutritionRecordBand } from './geneNutritionRecordBand'
import drugReadings from './geneDrugReadingCopy.json'
import itemReadings from './geneItemReadingCopy.json'

type Json = Record<string, any>
type ReaderRow = {
  indexName: string; indexId?: string; reportType?: string; level: string
  sourceLevel?: string; rawDataJson?: string | null; readerEvidenceJson?: string | null
}
const object = (value: unknown): Json | null =>
  value !== null && typeof value === 'object' && !Array.isArray(value) ? value as Json : null
const parse = (value: unknown): Json | null => {
  if (typeof value !== 'string') return object(value)
  try { return object(JSON.parse(value)) } catch { return null }
}
const byId = new Map(catalog.items.map(item => [item.id, item]))
const bySource = new Map(catalog.items.map(item => [`${item.template}\0${item.sourceName}`, item]))
const readingById = new Map([...drugReadings.items, ...itemReadings.items].map(item => [item.id, item]))
const titleCandidates = new Map<string, Set<string>>()
for (const item of catalog.items) {
  const title = getConsolidatedCopy({ indexId: item.id, indexName: item.sourceName, reportType: item.template })?.title ?? item.title
  for (const name of [item.sourceName, item.sourceTitle, item.title, title]) {
    const titles = titleCandidates.get(name) ?? new Set<string>()
    titles.add(title)
    titleCandidates.set(name, titles)
  }
}
export const getReaderCopy = (row: Pick<ReaderRow, 'indexName' | 'indexId' | 'reportType'>) => {
  const csv = getConsolidatedCopy(row)
  if (!csv) return undefined
  const item = row.indexId ? byId.get(row.indexId) : bySource.get(`${row.reportType}\0${row.indexName}`)
  if (!item || item.id !== csv.id || item.sourceName !== row.indexName || item.template !== row.reportType) return undefined
  return { ...item, title: csv.title, introduction: csv.introduction }
}
export const getReaderTitle = (name: string): string => {
  const source = catalog.items.find(item => item.sourceName === name)
  if (source) return getReaderCopy({ indexId: source.id, indexName: name, reportType: source.template })?.title ?? name
  const candidates = titleCandidates.get(name)
  return candidates?.size === 1 ? [...candidates][0] : name
}

const evidenceKind = (raw: Json): unknown => {
  if (raw.report?.model_detail?.kind) return raw.report.model_detail.kind
  const identity = raw.canonical_item_id ?? raw.trait_id
  const copy = getReaderCopy({
    indexId: identity,
    indexName: raw.name_cn,
    reportType: raw.template_name,
  })
  // Two compact ALDH2 records omit both model name and kind. Restore the
  // marker kind only when the project identity and exact locus signature agree.
  const rows = raw.visual_report?.variant_table
  const aldh2Identity = identity === '1caef37040601ddb72e2' || identity === '17f27b1ff544553c7d80'
  if (aldh2Identity && copy?.id === identity && raw.source_model === '' && Array.isArray(rows)
    && rows.length === 1 && rows[0]?.id === 'rs671' && rows[0]?.gene === 'ALDH2'
    && rows[0]?.coordinate === 'chr12:111803962') return 'marker_count'
  // Model type is rule metadata, never a member's genotype, count or score.
  // Compact responses may omit it; restore it only for this exact identity/model.
  return copy && copy.id === identity && typeof raw.source_model === 'string' && raw.source_model.length > 0
    && copy.sourceModel === raw.source_model ? copy.modelKind : undefined
}

// Exact rs671 observations are carried with this member's evidence, not inferred from a grade.
const aldh2Genotype = (raw: Json): string | undefined => {
  const id = raw.canonical_item_id ?? raw.trait_id
  if (!['1caef37040601ddb72e2', '17f27b1ff544553c7d80'].includes(id)
    || raw.template_name !== '营养代谢' || raw.source_model !== '') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const r = rows[0]
  if (r?.id !== 'rs671' || r?.gene !== 'ALDH2' || r?.coordinate !== 'chr12:111803962'
    || r?.reference_allele !== 'G' || r?.qualified !== true || typeof r?.genotype !== 'string') return undefined
  const gt = r.genotype.toUpperCase()
  return ['G/G', 'G/A', 'A/G', 'A/A'].includes(gt) ? gt : undefined
}

// Only the exact, qualified CYP1A2 rs762551 call is used; the displayed band remains the original marker count.
const cyp1a2Genotype = (raw: Json): string | undefined => {
  if ((raw.canonical_item_id ?? raw.trait_id) !== '233783aafaf53bbc3859'
    || raw.template_name !== '营养代谢' || raw.name_cn !== '代谢速度' || raw.source_model !== 'CYP1A2') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const v = rows[0]
  if (v?.id !== 'rs762551' || v?.coordinate !== 'chr15:74749576' || v?.reference_allele !== 'C'
    || v?.qualified !== true || !['未注释', 'CYP1A2'].includes(v?.gene) || typeof v?.genotype !== 'string') return undefined
  const gt = v.genotype.toUpperCase()
  return ['A/A', 'A/C', 'C/A', 'C/C'].includes(gt) ? gt : undefined
}

// These observations come only from the current member's qualified, exact-locus calls.
const b6Observation = (raw: Json): Json | undefined => {
  if ((raw.canonical_item_id ?? raw.trait_id) !== '4966791eb8571163c11e'
    || raw.template_name !== '营养代谢' || raw.name_cn !== 'B6 需求' || raw.source_model !== 'NBPF3_ALPL') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 2) return undefined
  const one = rows.filter((r: Json) => r?.id === 'rs4654748'), two = rows.filter((r: Json) => r?.id === 'rs1256335')
  if (one.length !== 1 || two.length !== 1) return undefined
  const a = one[0], b = two[0]
  if (a?.qualified !== true || b?.qualified !== true || a?.coordinate !== 'chr1:21459575'
    || b?.coordinate !== 'chr1:21563893' || a?.reference_allele !== 'C' || b?.reference_allele !== 'G'
    || typeof a?.genotype !== 'string' || typeof b?.genotype !== 'string') return undefined
  const gt = a.genotype.toUpperCase(), other = b.genotype.toUpperCase()
  if (!['C/C','C/T','T/C','T/T'].includes(gt) || !['G/G','G/A','A/G','A/A'].includes(other)) return undefined
  return { gt, differences: (gt === 'C/C' ? 0 : 1) + (other === 'G/G' ? 0 : 1) }
}
const fructoseObservation = (raw: Json): string | undefined => {
  if ((raw.canonical_item_id ?? raw.trait_id) !== '26bd43f4296283c1902b'
    || raw.template_name !== '营养代谢' || raw.name_cn !== '果糖耐受' || raw.source_model !== 'PDF_ALDOB_SPECIFIED_COUNT') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const v = rows[0]
  if (v?.id !== 'rs1800546' || v?.gene !== 'ALDOB' || v?.coordinate !== 'chr9:101427574'
    || v?.reference_allele !== 'C' || v?.qualified !== true || typeof v?.genotype !== 'string') return undefined
  const gt = v.genotype.toUpperCase()
  return ['C/C', 'C/G', 'G/C', 'G/G'].includes(gt) ? gt : undefined
}

// Folate activity and plasma DHA associations are scoped to the measured SNP and original research.
const folateObservation = (raw: Json): Json | undefined => {
  if ((raw.canonical_item_id ?? raw.trait_id) !== '75c7523ecf72f38f1ad6'
    || raw.template_name !== '营养代谢' || raw.name_cn !== '叶酸活性转化' || raw.source_model !== 'MTHFR_MTRR') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 3) return undefined
  const expected = [
    ['rs1801133','chr1:11796321','G','A'], ['rs1801394','chr5:7870860','A','G'], ['rs1801131','chr1:11794419','T','G'],
  ]
  let gt = '', differences = 0
  for (const [id, coordinate, ref, alt] of expected) {
    const matches = rows.filter((v: Json) => v?.id === id)
    if (matches.length !== 1) return undefined
    const v = matches[0]
    if (v?.qualified !== true || v?.coordinate !== coordinate || v?.reference_allele !== ref || typeof v?.genotype !== 'string') return undefined
    const a = v.genotype.toUpperCase().split('/')
    if (a.length !== 2 || a.some((x: string) => ![ref,alt].includes(x))) return undefined
    if (a.some((x: string) => x !== ref)) differences++
    if (id === 'rs1801133') gt = a.join('/')
  }
  return { gt, differences }
}
const omegaObservation = (raw: Json): string | undefined => {
  if ((raw.canonical_item_id ?? raw.trait_id) !== '04457786fb1a27d7f5f1'
    || raw.template_name !== '营养代谢' || raw.name_cn !== 'Omega-3 利用' || raw.source_model !== 'FADS1') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const v = rows[0]
  if (v?.id !== 'rs174547' || v?.gene !== 'FADS1' || v?.coordinate !== 'chr11:61803311'
    || v?.reference_allele !== 'T' || v?.qualified !== true || typeof v?.genotype !== 'string') return undefined
  const gt = v.genotype.toUpperCase()
  return ['T/T','T/C','C/T','C/C'].includes(gt) ? gt : undefined
}

const vitaminAObservation = (raw: Json): string | undefined => {
  if ((raw.canonical_item_id ?? raw.trait_id) !== '4e48ed52336b44457bb3'
    || raw.template_name !== '营养代谢' || raw.name_cn !== '维A转化' || raw.source_model !== 'BCO1') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const v = rows[0]
  if (v?.id !== 'rs7501331' || !['未注释','BCO1'].includes(v?.gene) || v?.coordinate !== 'chr16:81280891'
    || v?.reference_allele !== 'C' || v?.qualified !== true || typeof v?.genotype !== 'string') return undefined
  const gt = v.genotype.toUpperCase()
  return ['C/C','C/T','T/C','T/T'].includes(gt) ? gt : undefined
}

// One research association is taken only from this member's qualified exact locus.
const nutritionObservation = (raw: Json, itemId: string, sourceName: string, model: string,
  id: string, coordinate: string, reference: string, genotypes: string[]): Json | undefined => {
  if ((raw.canonical_item_id ?? raw.trait_id) !== itemId || raw.template_name !== '营养代谢'
    || raw.name_cn !== sourceName || raw.source_model !== model) return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length === 0) return undefined
  const matched = rows.filter((v: Json) => v?.id === id)
  if (matched.length !== 1) return undefined
  const v = matched[0]
  if (v?.qualified !== true || v?.coordinate !== coordinate || v?.reference_allele !== reference
    || typeof v?.genotype !== 'string' || !genotypes.includes(v.genotype.toUpperCase())) return undefined
  const unique = new Set<string>(), bases = ['A','C','G','T']
  let differences = 0
  for (const r of rows) {
    if (typeof r?.id !== 'string' || unique.has(r.id) || r?.qualified !== true
      || typeof r?.genotype !== 'string' || !bases.includes(r?.reference_allele)) return undefined
    unique.add(r.id)
    const alleles = r.genotype.toUpperCase().split('/')
    if (alleles.length !== 2 || alleles.some((a: string) => !bases.includes(a))) return undefined
    if (alleles.some((a: string) => a !== r.reference_allele)) differences++
  }
  return { gt: v.genotype.toUpperCase(), visible: rows.length, differences }
}
const nutritionObservations = (raw: Json): Json => ({
  vitaminC: nutritionObservation(raw, 'c4a55eb373d17c30ad29', '维C维持', 'SLC23',
    'rs1279683', 'chr20:5002446', 'G', ['G/G','G/A','A/G','A/A']),
  vitaminK: nutritionObservation(raw, '7139a30666fec0dfe26d', '维K凝血', 'VKORC1_CYP4F2',
    'rs2108622', 'chr19:15879621', 'C', ['C/C','C/T','T/C','T/T']),
  vitaminB2: nutritionObservation(raw, '15e7bdfc6c5a22ebb4e7', 'B2', 'MTHFR_B2',
    'rs1801133', 'chr1:11796321', 'G', ['G/G','G/A','A/G','A/A']),
  zinc: nutritionObservation(raw, '4b7dee38af144aeb0945', '锌转运', 'SLC30',
    'rs11126936', 'chr2:27260233', 'G', ['G/G','G/T','T/G','T/T']),
  copper: nutritionObservation(raw, '1d5d5564e10caf7620f8', '铜稳态', 'CU_MARKERS',
    'rs1175550', 'chr1:3774964', 'A', ['A/A','A/G','G/A','G/G']),
})

// These five rules describe one independently published locus, not a calibrated three-band score.
// Coordinate and alleles are in GRCh38 forward-strand representation.
type SkinLocusRule = { name: string; model: string; locus: string; coordinate: string; ref: string; alt: string; gene: string }
const skinLocusRules: Record<string, SkinLocusRule> = {
  f4fa9829b41ed47b587b: { name: '头发粗细与质地遗传', model: 'PUBLISHED_MARKER_rs3827760', locus: 'rs3827760', coordinate: 'chr2:108897145', ref: 'A', alt: 'G', gene: 'EDAR' },
  b3fc657f44aa2e16fd0b: { name: '早期白发遗传风险', model: 'PUBLISHED_MARKER_rs12203592', locus: 'rs12203592', coordinate: 'chr6:396321', ref: 'C', alt: 'T', gene: 'IRF4' },
  '726361243fd431381da1': { name: '腋臭（狐臭）倾向', model: 'ABCC11_BODY_ODOR', locus: 'rs17822931', coordinate: 'chr16:48224287', ref: 'C', alt: 'T', gene: 'ABCC11' },
  '8ff9709a7c1bea5e5021': { name: '指甲强度与厚度', model: 'GWAS_ALT_COUNT_GCST90248187_6bde6694', locus: 'rs17580', coordinate: 'chr14:94380925', ref: 'T', alt: 'A', gene: 'SERPINA1' },
  '04d835803946a635d062': { name: '抵御黄褐斑能力', model: 'MELASMA_MC1R_GENOTYPE', locus: 'rs2228479', coordinate: 'chr16:89919532', ref: 'G', alt: 'A', gene: 'MC1R' },
}
const skinLocusObservation = (raw: Json): Json | undefined => {
  const id = raw.canonical_item_id ?? raw.trait_id
  const rule = typeof id === 'string' ? skinLocusRules[id] : undefined
  if (!rule || raw.template_name !== '皮肤特性' || raw.name_cn !== rule.name || raw.source_model !== rule.model) return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const v = rows[0]
  const genes = typeof v?.gene === 'string' ? v.gene.split(/[;,]/).map((x: string) => x.trim()) : []
  if (v?.id !== rule.locus || v?.coordinate !== rule.coordinate || v?.reference_allele !== rule.ref
    || v?.qualified !== true || typeof v?.genotype !== 'string'
    || (!genes.includes(rule.gene) && !(id === '726361243fd431381da1' && v?.gene === '未注释'))) return undefined
  const alleles = v.genotype.toUpperCase().split('/')
  if (alleles.length !== 2 || alleles.some((a: string) => ![rule.ref, rule.alt].includes(a))) return undefined
  return { id, genotype: alleles.join('/') }
}

// A source-specific single-locus comparison is separate from the uncalibrated grade.
const traitLocusRules: Record<string, SkinLocusRule & { hash: string }> = {
  '29ac26b898e615a6a961': { name: '头发粗细', model: 'PUBLISHED_MARKER_rs3827760', locus: 'rs3827760', coordinate: 'chr2:108897145', ref: 'A', alt: 'G', gene: 'EDAR', hash: '463ec28e54d8b42fca54a2a6a62db72b0db196594363009645199fcc9b1b6987' },
  '67d8dd722281e6731c9f': { name: '酒精耐受度', model: 'ALDH2_TOLERANCE_COMPONENT', locus: 'rs671', coordinate: 'chr12:111803962', ref: 'G', alt: 'A', gene: 'ALDH2', hash: 'fc1ea094556de50d7c69c207cd029fd1a81f51855f3f6ee7c442c2dedc2cbd97' },
  '85ee521171caa391d5bd': { name: '脂肪味觉敏感', model: 'CD36_FAT_TASTE_A_COPIES', locus: 'rs1761667', coordinate: 'chr7:80615623', ref: 'G', alt: 'A', gene: 'CD36', hash: '56ae9c20892f0cd613b6167c2f58908d2cbcfa59768e8bda9c4d11301b370ee8' },
}
const traitLocusObservation = (raw: Json): Json | undefined => {
  const id = raw.canonical_item_id ?? raw.trait_id
  const rule = typeof id === 'string' ? traitLocusRules[id] : undefined
  if (!rule || raw.template_name !== '遗传特征' || raw.name_cn !== rule.name || raw.source_model !== rule.model) return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const v = rows[0]
  const genes = typeof v?.gene === 'string' ? v.gene.split(/[;,]/).map((x: string) => x.trim()) : []
  if (v?.id !== rule.locus || v?.coordinate !== rule.coordinate || v?.reference_allele !== rule.ref
    || v?.qualified !== true || typeof v?.genotype !== 'string' || !genes.includes(rule.gene)) return undefined
  const alleles = v.genotype.toUpperCase().split('/')
  if (alleles.length !== 2 || alleles.some((a: string) => ![rule.ref, rule.alt].includes(a))) return undefined
  return { id, alleles }
}
const applyTraitLocusReading = (result: ReaderResult, row: ReaderRow, evidence: Json, observation: Json | undefined): ReaderResult => {
  const id = observation?.id
  const rule = typeof id === 'string' ? traitLocusRules[id] : undefined
  const copy = getReviewedResultCopy(row)
  const alleles = observation?.alleles
  if (!rule || !copy || row.indexId !== id || evidence.itemId !== id || row.reportType !== '遗传特征'
    || row.indexName !== rule.name || evidence.sourceModel !== rule.model || copy.sourceModel !== rule.model
    || copy.sourceSha256 !== rule.hash || (evidence.sourceRuleHash && evidence.sourceRuleHash !== rule.hash)
    || result.called !== 1 || !Array.isArray(alleles) || alleles.length !== 2
    || result.differences !== (alleles.includes(rule.alt) ? 1 : 0)) return result
  let readingHeadline: string
  let explanation: string
  if (id === '29ac26b898e615a6a961') {
    readingHeadline = '发丝粗细的遗传线索'
    explanation = `这意味着：在相关人群研究中，这种遗传结果与发丝相对较${alleles.includes('G') ? '粗' : '细'}有关。`
  } else if (id === '67d8dd722281e6731c9f') {
    readingHeadline = '乙醛分解的遗传线索'
    const copies = alleles.filter((a: string) => a === 'A').length
    explanation = copies === 0 ? '这意味着：从这项遗传线索看，您的乙醛分解功能受到的影响较小。'
      : copies === 1 ? '这意味着：从这项遗传线索看，您的乙醛分解可能较慢。'
      : '这意味着：从这项遗传线索看，您的乙醛分解可能明显较慢。'
  } else {
    readingHeadline = '油脂感知的遗传线索'
    const copies = alleles.filter((a: string) => a === 'A').length
    const comparison = copies === 0 ? '更敏感' : copies === 1 ? '处于中间水平' : '较不敏感'
    explanation = `这意味着：在一项21名肥胖参与者的研究中，这类遗传结果对应的油脂感知${comparison}。`
  }
  const evidenceText = ['低档', '中档', '高档', '暂不评级'].includes(result.sourceBand)
    ? `${result.evidenceText} 原报告遗传记录分档：${result.sourceBand}。`.trim() : result.evidenceText
  return { ...result, readingHeadline, explanation, evidenceText, meaning: `${readingHeadline}。${explanation}` }
}

// Only phase-unambiguous combinations of two qualified APOE sites are described.
const apoeObservation = (raw: Json): Json | undefined => {
  const id = raw.canonical_item_id ?? raw.trait_id
  if (id !== 'bbf35fed5f3342661662' || raw.template_name !== '遗传特征'
    || raw.name_cn !== 'APOE 分型' || raw.source_model !== 'APOE_E4_HAPLOTYPE_COUNT') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 2) return undefined
  const a = rows.filter((v: Json) => v?.id === 'rs429358')
  const b = rows.filter((v: Json) => v?.id === 'rs7412')
  if (a.length !== 1 || b.length !== 1) return undefined
  const valid = (v: Json, coordinate: string, ref: string): string[] | undefined => {
    const genes = typeof v?.gene === 'string' ? v.gene.split(/[;,]/).map((x: string) => x.trim()) : []
    if (!genes.includes('APOE') || v?.coordinate !== coordinate || v?.reference_allele !== ref
      || v?.qualified !== true || typeof v?.genotype !== 'string') return undefined
    const alleles = v.genotype.toUpperCase().split('/')
    return alleles.length === 2 && alleles.every((x: string) => ['C', 'T'].includes(x)) ? alleles : undefined
  }
  const first = valid(a[0], 'chr19:44908684', 'T')
  const second = valid(b[0], 'chr19:44908822', 'C')
  if (!first || !second) return undefined
  return { first, second }
}
const applyApoeReading = (result: ReaderResult, row: ReaderRow, evidence: Json, observation: Json | undefined): ReaderResult => {
  const id = 'bbf35fed5f3342661662', model = 'APOE_E4_HAPLOTYPE_COUNT'
  const hash = '73a6743e54f28a02fecc066dea1b219c2324a2929fc6520375b455d9fcdcb86e'
  const copy = getReviewedResultCopy(row), first = observation?.first, second = observation?.second
  if (!copy || row.indexId !== id || evidence.itemId !== id || row.reportType !== '遗传特征'
    || row.indexName !== 'APOE 分型' || evidence.sourceModel !== model || copy.sourceModel !== model
    || copy.sourceSha256 !== hash || (evidence.sourceRuleHash && evidence.sourceRuleHash !== hash)
    || !Array.isArray(first) || !Array.isArray(second) || first.length !== 2 || second.length !== 2
    || result.called !== 2 || result.differences !== Number(first.includes('C')) + Number(second.includes('T'))) return result
  const c = first.filter((x: string) => x === 'C').length, t = second.filter((x: string) => x === 'T').length
  const types: Record<string, string> = { '0/2': 'ε2/ε2', '0/1': 'ε2/ε3', '0/0': 'ε3/ε3', '1/0': 'ε3/ε4', '2/0': 'ε4/ε4' }
  const type = types[`${c}/${t}`]
  if (!type) return result // Includes double heterozygotes and nonstandard alleles: phase is not assumed.
  const readingHeadline = 'APOE 常见类型的位点线索'
  const explanation = `这意味着：本次两处位点的组合与 APOE ${type} 的常见分型定义一致。`
  const evidenceText = ['低档', '中档', '高档', '暂不评级'].includes(result.sourceBand)
    ? `${result.evidenceText} 原报告遗传记录分档：${result.sourceBand}。`.trim() : result.evidenceText
  return { ...result, readingHeadline, explanation, evidenceText, meaning: `${readingHeadline}。${explanation}` }
}

// Earwax is a two-category trait. Use only a complete GRCh38 forward-strand call.
const earwaxObservation = (raw: Json): Json | undefined => {
  if ((raw.canonical_item_id ?? raw.trait_id) !== 'e046ca658a3abad29be3'
    || raw.template_name !== '遗传特征' || raw.name_cn !== '耳垢类型' || raw.source_model !== '') return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const v = rows[0]
  const genes = typeof v?.gene === 'string' ? v.gene.split(/[;,]/).map((x: string) => x.trim()) : []
  if (v?.id !== 'rs17822931' || v?.coordinate !== 'chr16:48224287' || v?.reference_allele !== 'C'
    || v?.qualified !== true || typeof v?.genotype !== 'string'
    || (!genes.includes('ABCC11') && v?.gene !== '未注释')) return undefined
  const alleles = v.genotype.toUpperCase().split('/')
  if (alleles.length !== 2 || alleles.some((a: string) => !['C', 'T'].includes(a))) return undefined
  return { alleles }
}
const applyEarwaxReading = (result: ReaderResult, row: ReaderRow, evidence: Json, observation: Json | undefined): ReaderResult => {
  const copy = getReviewedResultCopy(row)
  const alleles = observation?.alleles
  if (!copy || row.indexId !== 'e046ca658a3abad29be3' || evidence.itemId !== row.indexId
    || row.reportType !== '遗传特征' || row.indexName !== '耳垢类型' || evidence.sourceModel !== ''
    || copy.sourceModel !== '' || (evidence.sourceRuleHash && evidence.sourceRuleHash !== copy.sourceSha256)
    || result.called !== 1 || !Array.isArray(alleles) || alleles.length !== 2
    || result.differences !== (alleles.includes('T') ? 1 : 0)) return result
  const dry = alleles.every((a: string) => a === 'T')
  const readingHeadline = '耳垢类型的遗传线索'
  const explanation = `这意味着，从这项遗传线索看，您的耳垢倾向于${dry ? '偏干、较易碎' : '偏湿、较黏'}。`
  return { ...result, readingHeadline, explanation, meaning: `${readingHeadline}。${explanation}` }
}

// These research results are exact-locus observations, not calibrated score bands.
const researchLocusRules: Record<string, {name: string; model: string; rs: string; gene: string; coordinate: string; ref: string; alt: string; hash: string}> = {
  'a01519c8797d86387e81': {name:'低氧耐受', model:'PDF_PDE10A_SPLEEN', rs:'rs3008052', gene:'PDE10A', coordinate:'chr6:165653494', ref:'C', alt:'T', hash:'8824ecf0fd684920814554c77b3a4aba65b12b7f2416a6c61f7376aa9a1a3fcf'},
  '5a958a6a93626c26f5e9': {name:'冷敏感性', model:'TARGET_COLD_TRPM8', rs:'rs10166942', gene:'TRPM8', coordinate:'chr2:233916448', ref:'T', alt:'C', hash:'b53c6083cc0bd58f7daef2d269959af1ac385e9334ca3cd6c68b97a9c2cff1a6'},
  '8b6be6bee6e54966a847': {name:'酒精代谢后的“宿醉”严重度', model:'ALDH2_HANGOVER_A_COPIES', rs:'rs671', gene:'ALDH2', coordinate:'chr12:111803962', ref:'G', alt:'A', hash:'faeec935403a101556bccafa2b9768a8ecf63a5f373319aa9b810afcc421fc19'},
}
const researchLocusObservation = (raw: Json): Json | undefined => {
  const id = raw.canonical_item_id ?? raw.trait_id
  const rule = typeof id === 'string' ? researchLocusRules[id] : undefined
  if (!rule || raw.template_name !== '研究项目' || raw.name_cn !== rule.name || raw.source_model !== rule.model) return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length !== 1) return undefined
  const v = rows[0]
  if (v?.id !== rule.rs || v?.gene !== rule.gene || v?.coordinate !== rule.coordinate
    || v?.reference_allele !== rule.ref || v?.qualified !== true || typeof v?.genotype !== 'string') return undefined
  const alleles = v.genotype.toUpperCase().split('/')
  if (alleles.length !== 2 || alleles.some((a: string) => ![rule.ref, rule.alt].includes(a))) return undefined
  return {id, alleles}
}
const applyResearchLocusReading = (result: ReaderResult, row: ReaderRow, evidence: Json, observation: Json | undefined): ReaderResult => {
  const id = observation?.id
  const rule = typeof id === 'string' ? researchLocusRules[id] : undefined
  const alleles = observation?.alleles
  if (!rule || row.indexId !== id || evidence.itemId !== id || row.reportType !== '研究项目'
    || row.indexName !== rule.name || evidence.sourceModel !== rule.model
    || (evidence.sourceRuleHash && evidence.sourceRuleHash !== rule.hash)
    || result.called !== 1 || !Array.isArray(alleles) || alleles.length !== 2
    || result.differences !== (alleles.includes(rule.alt) ? 1 : 0)) return result
  let readingHeadline = '', explanation = ''
  if (id === '5a958a6a93626c26f5e9') {
    readingHeadline = '冷痛反应的遗传线索'
    const isAlt = alleles.every((a: string) => a === 'C')
    const isRef = alleles.every((a: string) => a === 'T')
    explanation = isAlt ? '这意味着：在一项受控冷刺激研究中，这类遗传结果对应的人群通常在较低温度下感到冷痛。'
      : isRef ? '这意味着：在一项受控冷刺激研究中，这类遗传结果对应的人群通常在较高温度下感到冷痛。'
      : '这意味着：在一项受控冷刺激研究中，这类遗传结果对应的人群冷痛反应更接近研究中的常见类型。'
  } else if (id === 'a01519c8797d86387e81') {
    readingHeadline = '脾脏大小的研究线索'
    const copies = alleles.filter((a: string) => a === 'T').length
    explanation = copies === 0 ? '这意味着：在巴瑶族人群的研究中，这类遗传记录对应的脾脏大小相对较小。'
      : copies === 1 ? '这意味着：在巴瑶族人群的研究中，这类遗传记录对应的脾脏大小处于比较组中间。'
      : '这意味着：在巴瑶族人群的研究中，这类遗传记录对应的脾脏大小相对较大。'
  } else {
    readingHeadline = '乙醛分解的遗传线索'
    const copies = alleles.filter((a: string) => a === 'A').length
    explanation = copies === 0 ? '这意味着：从这项遗传线索看，您的乙醛分解功能受到的影响较小。'
      : copies === 1 ? '这意味着：从这项遗传线索看，您的乙醛分解功能有降低的倾向。'
      : '这意味着：从这项遗传线索看，您的乙醛分解功能有明显降低的倾向。'
  }
  const evidenceText = id === 'a01519c8797d86387e81' && result.sourceBand
    ? `${result.evidenceText} 原报告遗传记录分档：${result.sourceBand}。`.trim() : result.evidenceText
  return {...result, readingHeadline, explanation, evidenceText, meaning:`${readingHeadline}。${explanation}`}
}

/** Per-member facts only. Never take counts or scores from the copy catalog. */
export const makeReaderEvidence = (raw: Json): Json => ({
  schema: 'VB_READER_EVIDENCE_V1', name: raw.name_cn, template: raw.template_name,
  listedLocusCount: readGenePanelScope(raw.visual_report?.variant_summary).count,
  associationSignals: { policy: ASSOCIATION_POLICY.version, itemId: raw.canonical_item_id ?? raw.trait_id, sourceModel: raw.source_model, counts: counts(raw.visual_report?.variant_summary), signals: collectGeneStrongSignals(raw) },
  itemId: raw.canonical_item_id ?? raw.trait_id,
  band: raw.report_v2?.score_band ?? raw.level,
  kind: evidenceKind(raw),
  summary: raw.visual_report?.variant_summary,
  sourceModel: raw.source_model,
  sourceRuleHash: raw.report?.model_detail?.metadata?.source_sha256,
  bandMeanings: raw.report_v2?.band_meanings,
  clinicalRiskGrade: raw.report_v2?.clinical_risk_grade,
  clinicalRiskScore: raw.report_v2?.clinical_risk_score,
  clinicalPhenotypeMapping: raw.report_v2?.clinical_phenotype_mapping,
  aldh2Genotype: aldh2Genotype(raw),
  cyp1a2Genotype: cyp1a2Genotype(raw),
  b6Observation: b6Observation(raw),
  fructoseObservation: fructoseObservation(raw),
  folateObservation: folateObservation(raw),
  omegaObservation: omegaObservation(raw),
  vitaminAObservation: vitaminAObservation(raw),
  nutritionObservations: nutritionObservations(raw),
  nutritionRecordBand: nutritionRecordBand(raw),
})
const counts = (summary: unknown): { called: number; differences: number } | null => {
  if (!Array.isArray(summary)) return null
  const texts = summary.map(block => String(block?.text ?? ''))
  const modern = texts.flatMap(value => [...value.matchAll(/在\s*(\d+)\s*个有完整检测结果的位置中[，,]\s*(\d+)\s*个与参考\s*DNA\s*不同/g)])
  const legacyCalled = texts.flatMap(value => [...value.matchAll(/(\d+)\s*个位置得到符合本项规则的结果/g)])
  const legacyDiff = texts.flatMap(value => [...value.matchAll(/合格位置中有\s*(\d+)\s*个与参考\s*DNA\s*不同/g)])
  if (modern.length > 1 || legacyCalled.length > 1 || legacyDiff.length > 1) return null
  const valid = (called: number, differences: number): boolean => Number.isSafeInteger(called)
    && Number.isSafeInteger(differences) && called >= 0 && differences >= 0 && differences <= called
  if (modern.length === 1) {
    const called = Number(modern[0][1]), differences = Number(modern[0][2])
    if (!valid(called, differences)) return null
    if (legacyCalled.length || legacyDiff.length) {
      if (legacyCalled.length !== 1 || legacyDiff.length !== 1
        || Number(legacyCalled[0][1]) !== called || Number(legacyDiff[0][1]) !== differences) return null
    }
    return { called, differences }
  }
  if (legacyCalled.length !== 1 || legacyDiff.length !== 1) return null
  const called = Number(legacyCalled[0][1]), differences = Number(legacyDiff[0][1])
  return valid(called, differences) ? { called, differences } : null
}
export type ReaderResult = {
  assessmentTemplates?: ReviewedAssessmentTemplate[]
  recordBand?: NutritionRecordBand
  readingHeadline?: string
  showBand: boolean; label: string; sourceBand: string; reason: string
  called: number | null; differences: number | null; factLabel: string
  bandLabel: string; meaning: string
  subject: string; explanation: string; evidenceText: string; interpretationStatus: string
  interpretationState: 'verified-direction' | 'source-grade-only' | 'unrated' | 'unavailable'
  interpretationNote: string
}

const applyReviewedReading = (result: ReaderResult, row: ReaderRow, evidence: Json): ReaderResult => {
  if (evidence.itemId !== undefined && typeof evidence.itemId !== 'string') return result
  const identity = evidence.itemId ?? row.indexId
  if (typeof identity !== 'string' || (row.indexId && row.indexId !== identity)) return result
  const copy = readingById.get(identity)
  if (!copy || copy.sourceName !== row.indexName || copy.template !== row.reportType
    || copy.sourceModel !== evidence.sourceModel
    || (evidence.sourceRuleHash && evidence.sourceRuleHash !== copy.sourceSha256)) return result
  // Marker-only explanations require the recorded model kind as well as project identity.
  if ('requiredKind' in copy && copy.requiredKind && evidence.kind !== copy.requiredKind) return result
  const supplied = object(evidence.bandMeanings)
  if (supplied?.direction_verified === true && typeof supplied.source === 'string'
    && supplied.source.startsWith('https://') && typeof supplied[result.sourceBand] === 'string'
    && supplied[result.sourceBand].trim()) {
    const formatted = row.reportType === '营养代谢' ? formatVerifiedAssessment(
      getReaderCopy(row)?.title || row.indexName, result.sourceBand, supplied[result.sourceBand],
      'clinicalPhenotypeMapping' in copy && copy.clinicalPhenotypeMapping === true,
      result.interpretationState,
    ) : null
    return formatted ? {
      ...result, readingHeadline: formatted.headline, explanation: formatted.explanation,
      meaning: `${formatted.headline}${formatted.explanation}`,
    } : result
  }
  const bandText = (copy.bands as Record<string, string>)[result.sourceBand]
  if (!bandText) return result
  // Opted-in directional copy requires this member's usable-locus statistic.
  const unknownCalls = 'requiresCalledLoci' in copy && copy.requiresCalledLoci === true && result.called === null
  const noCalls = result.called === 0 || unknownCalls
  const subject = noCalls ? `${copy.metric}相关记录` : copy.subject
  let readingHeadline: string | undefined
  let explanation = `${copy.context}${unknownCalls ? '有效位点统计暂未读取，已有记录见下方。' : noCalls ? '本项当前暂无有效位点检测结果。' : bandText}`
  const gt = evidence.aldh2Genotype
  if (!noCalls && result.called === 1 && result.differences === (gt === 'G/G' ? 0 : 1)
    && ['1caef37040601ddb72e2', '17f27b1ff544553c7d80'].includes(identity)
    && ['G/G', 'G/A', 'A/G', 'A/A'].includes(gt)) {
    const flushing = identity === '17f27b1ff544553c7d80'
    const observation = gt === 'G/G'
      ? flushing ? '您的遗传结果提示，您饮酒后出现脸红的倾向较低。' : '从这项遗传结果看，您的乙醛分解能力受到的影响较小。'
      : flushing ? '您的遗传结果提示，您饮酒后脸红的倾向较高，可能伴有心跳加快或恶心。' : '您的遗传结果提示，您饮酒后乙醛分解可能较慢，更容易积累。'
    explanation = `这意味着：${observation}`
  }
  const caffeineGenotype = evidence.cyp1a2Genotype
  if (!noCalls && identity === '233783aafaf53bbc3859' && result.called === 1
    && ['A/A', 'A/C', 'C/A', 'C/C'].includes(caffeineGenotype)
    && result.differences === (caffeineGenotype === 'C/C' ? 0 : 1)) {
    explanation = caffeineGenotype === 'A/A'
      ? '这意味着：在吸烟人群的研究中，您的这项遗传结果与咖啡因分解较快有关。'
      : '这意味着：在吸烟人群的研究中，您的这项遗传结果与咖啡因分解较慢有关。'
  }
  const b6 = object(evidence.b6Observation)
  if (!noCalls && identity === '4966791eb8571163c11e' && result.called === 2 && b6
    && ['C/C','C/T','T/C','T/T'].includes(b6.gt) && result.differences === b6.differences) {
    const direction = b6.gt === 'T/T' ? '较高' : '较低'
    readingHeadline = `您的遗传特点与血液维生素B6水平${direction === '较高' ? '偏高' : '偏低'}有关。`
    explanation = `这意味着：您的这项遗传结果与${direction}的血液维生素B6水平有关。维生素B6帮助身体利用蛋白质。`
  }
  const folate = object(evidence.folateObservation)
  if (!noCalls && identity === '75c7523ecf72f38f1ad6' && result.called === 3 && folate
    && ['G/G','G/A','A/G','A/A'].includes(folate.gt) && result.differences === folate.differences) {
    const direction = folate.gt === 'G/G' ? '较高' : '较低'
    readingHeadline = `您的遗传特点与叶酸转化酶活性${direction === '较高' ? '偏高' : '偏低'}有关。`
    explanation = `这意味着：您的这项遗传结果与${direction}的叶酸转化酶活性有关。叶酸参与造血和细胞分裂。`
  }
  const omega = evidence.omegaObservation
  if (!noCalls && identity === '04457786fb1a27d7f5f1' && result.called === 1
    && ['T/T','T/C','C/T','C/C'].includes(omega) && result.differences === (omega === 'T/T' ? 0 : 1)) {
    const direction = omega === 'T/T' ? '较高' : '较低'
    readingHeadline = `您的遗传特点与血浆DHA比例${direction === '较高' ? '偏高' : '偏低'}有关。`
    explanation = `这意味着：在一项中国成年人研究中，这类遗传特点与${direction}的血浆DHA比例有关。DHA是Omega-3脂肪酸的一种。`
  }
  const vitaminA = evidence.vitaminAObservation
  if (!noCalls && identity === '4e48ed52336b44457bb3' && result.called === 1
    && ['C/C','C/T','T/C','T/T'].includes(vitaminA) && result.differences === (vitaminA === 'C/C' ? 0 : 1)) {
    readingHeadline = vitaminA === 'C/C'
      ? '本次所查位点未检出与胡萝卜素转化效率偏低相关的版本。'
      : '您的遗传特点与胡萝卜素转化效率偏低有关。'
    explanation = vitaminA === 'C/C'
      ? '这意味着：本次在所查位点未检出与胡萝卜素转化效率较低相关的版本。'
      : '这意味着：在一项女性参与者研究中，这类遗传特点与胡萝卜素转化为维生素A的效率较低有关。'
  }
  const observed = object(evidence.nutritionObservations)
  const trustworthy = (value: Json | null): boolean => Boolean(value && result.called !== null && result.differences !== null
    && Number.isSafeInteger(value.visible) && Number.isSafeInteger(value.differences)
    && value.visible > 0 && value.differences >= 0 && value.differences <= value.visible
    && result.called >= value.visible && result.differences >= value.differences
    && result.differences <= value.differences + result.called - value.visible)
  const vitaminC = object(observed?.vitaminC)
  if (!noCalls && identity === 'c4a55eb373d17c30ad29' && trustworthy(vitaminC)
    && ['G/G','G/A','A/G','A/A'].includes(vitaminC?.gt)) {
    const direction = vitaminC?.gt === 'G/G' ? '较低' : '较高'
    readingHeadline = `您的遗传特点与血浆维生素C水平${direction === '较高' ? '偏高' : '偏低'}有关。`
    explanation = `这意味着：在一项人群研究中，这类遗传特点与${direction}的血浆维生素C水平有关。维生素C参与胶原蛋白合成。`
  }
  const vitaminK = object(observed?.vitaminK)
  if (!noCalls && identity === '7139a30666fec0dfe26d' && trustworthy(vitaminK)
    && ['C/C','C/T','T/C','T/T'].includes(vitaminK?.gt)) {
    const direction = vitaminK?.gt === 'C/C' ? '较快' : '较慢'
    readingHeadline = `您的遗传特点与维生素K1分解${direction === '较快' ? '偏快' : '偏慢'}有关。`
    explanation = `这意味着：在肝脏实验中，这类遗传特点与维生素K1分解${direction}有关。维生素K参与凝血蛋白的生成。`
  }
  const vitaminB2 = object(observed?.vitaminB2)
  if (!noCalls && identity === '15e7bdfc6c5a22ebb4e7' && trustworthy(vitaminB2)
    && ['G/G','G/A','A/G','A/A'].includes(vitaminB2?.gt)) {
    const direction = vitaminB2?.gt === 'G/G' ? '较高' : '较低'
    readingHeadline = `您的遗传特点与叶酸转化酶活性${direction === '较高' ? '偏高' : '偏低'}有关。`
    explanation = `这意味着：您的这项遗传结果与${direction}的叶酸转化酶活性有关。维生素B2帮助这种酶工作。`
  }
  const zinc = object(observed?.zinc)
  if (!noCalls && identity === '4b7dee38af144aeb0945' && trustworthy(zinc)
    && ['G/G','G/T','T/G','T/T'].includes(zinc?.gt)) {
    const direction = zinc?.gt === 'G/G' ? '较低' : '较高'
    readingHeadline = `您的遗传特点与血液锌水平${direction === '较高' ? '偏高' : '偏低'}有关。`
    explanation = `这意味着：在一项人群研究中，这类遗传特点与${direction}的血液锌水平有关。锌参与免疫功能和伤口愈合。`
  }
  const copper = object(observed?.copper)
  if (!noCalls && identity === '1d5d5564e10caf7620f8' && trustworthy(copper)
    && ['A/A','A/G','G/A','G/G'].includes(copper?.gt)) {
    const direction = copper?.gt === 'G/G' ? '较高' : '较低'
    readingHeadline = `您的遗传特点与红细胞铜含量${direction === '较高' ? '偏高' : '偏低'}有关。`
    explanation = `这意味着：在一项澳大利亚人群研究中，这类遗传特点与${direction}的红细胞铜含量有关。铜参与身体对铁的利用。`
  }
  const fructose = evidence.fructoseObservation
  if (!noCalls && identity === '26bd43f4296283c1902b' && result.called === 1
    && ['C/C','C/G','G/C','G/G'].includes(fructose) && result.differences === (fructose === 'C/C' ? 0 : 1)) {
    readingHeadline = fructose === 'C/C'
      ? '本次未检出所查的果糖代谢相关变异。' : '本次检出所查的果糖代谢相关变异。'
    const observed = fructose === 'C/C' ? '未检出所查变异' : fructose === 'G/G' ? '检出两份所查变异' : '检出一份所查变异'
    explanation = `这意味着：本次果糖代谢位点${observed}。果糖常见于水果、蜂蜜等食物。`
  }
  const arsenicRecord = object(evidence.nutritionRecordBand)
  if (!noCalls && identity === '23b78c19e3201f92517f' && result.called !== null && result.called > 0
    && result.differences !== null && arsenicRecord?.called === result.called && arsenicRecord.copies !== null) {
    readingHeadline = result.differences === 0
      ? '本次未检出所查的砷代谢相关差异。' : '本次检出所查的砷代谢相关差异。'
    explanation = result.differences === 0
      ? `这意味着：本次检查的${result.called}处砷代谢相关位点，结果均与参考版本一致。`
      : `这意味着：本次检查的${result.called}处砷代谢相关位点，其中${result.differences}处检出与参考版本不同的记录。`
  }
  return {
    ...result, subject, explanation, readingHeadline, bandLabel: copy.bandLabel,
    meaning: `${subject}：${result.sourceBand}。${explanation}`,
    interpretationNote: copy.scopeNote,
    recordBand: !noCalls && evidence.nutritionRecordBand?.called === result.called
      ? evidence.nutritionRecordBand : undefined,
  }
}

// A locus-supported direction is separate from the uncalibrated source band.
const applySkinLocusReading = (result: ReaderResult, row: ReaderRow, evidence: Json, observation: Json | undefined): ReaderResult => {
  const id = observation?.id
  const rule = typeof id === 'string' ? skinLocusRules[id] : undefined
  const copy = getReviewedResultCopy(row)
  if (!rule || !copy || row.indexId !== id || evidence.itemId !== id || row.reportType !== '皮肤特性'
    || row.indexName !== rule.name || evidence.sourceModel !== rule.model || copy.sourceModel !== rule.model
    || (evidence.sourceRuleHash && evidence.sourceRuleHash !== copy.sourceSha256)
    || result.called !== 1 || typeof observation?.genotype !== 'string') return result
  const alleles = observation.genotype.split('/')
  if (alleles.length !== 2 || alleles.some((a: string) => ![rule.ref, rule.alt].includes(a))) return result
  if (result.differences !== (alleles.some((a: string) => a !== rule.ref) ? 1 : 0)) return result
  const hasAlt = alleles.includes(rule.alt)
  let headline = '', body = ''
  if (id === 'f4fa9829b41ed47b587b') {
    headline = '头发粗细的遗传线索'
    body = `您的发丝粗细倾向相对较${hasAlt ? '粗' : '细'}。`
  } else if (id === 'b3fc657f44aa2e16fd0b') {
    headline = '头发变白的遗传线索'
    body = `您的头发变白倾向相对较${hasAlt ? '高' : '低'}。`
  } else if (id === '726361243fd431381da1') {
    headline = '腋下体味的遗传线索'
    body = `您的腋下体味较明显的遗传倾向相对较${alleles.includes('C') ? '高' : '低'}。`
  } else if (id === '8ff9709a7c1bea5e5021') {
    headline = '角蛋白16水平的遗传线索'
    body = `您的角蛋白16水平的遗传倾向相对偏${hasAlt ? '高' : '低'}。`
  } else if (id === '04d835803946a635d062' && alleles.includes('G') && alleles.includes('A')) {
    headline = '黄褐斑的遗传线索'
    body = '在一项爪哇女性研究中，黄褐斑发生倾向相对较高。'
  }
  if (!headline) return result
  const explanation = `这意味着，从这项遗传线索看，${body}`
  return { ...result, readingHeadline: headline, explanation, meaning: `${headline}。${explanation}` }
}

const applyApprovedTemplates = (result: ReaderResult, row: ReaderRow, evidence: Json): ReaderResult => {
  const copy = getReviewedResultCopy(row)
  if (!copy || copy.status !== 'approved' || evidence.itemId !== copy.id
    || copy.sourceModel !== evidence.sourceModel
    || (evidence.sourceRuleHash && evidence.sourceRuleHash !== copy.sourceSha256)) return result
  const assessmentTemplates = getReviewedAssessmentTemplates(row)
  const next = { ...result, assessmentTemplates }
  // The source direction must independently match the CSV text before presenting it as personal.
  if (result.interpretationState === 'verified-direction') {
    const csv = getConsolidatedCopy(row)
    const supplied = object(evidence.bandMeanings)?.[result.sourceBand]
    const body = csv && (csv.bodies as Record<string, string>)[result.sourceBand]
    const diseaseMapped = !['健康风险', '遗传性疾病'].includes(row.reportType ?? '')
      || evidence.clinicalPhenotypeMapping === true
    if (csv?.status === 'approved' && diseaseMapped && typeof supplied === 'string'
      && body && body.trim() === supplied.trim()) {
      const readingHeadline = `${csv.title}：${result.sourceBand}。`
      return { ...next, readingHeadline, explanation: body, meaning: `${readingHeadline}${body}` }
    }
    return next
  }
  // Copy approval alone must not replace a disease's existing personal result.
  if (row.reportType === '健康风险' && copy.clinicalPhenotypeMapping !== true) return next
  if (result.called === null || result.called === 0) return next
  const personal = getReviewedPersonalAssessment(row, result.sourceBand, result.interpretationState)
  if (personal) return { ...next, readingHeadline: personal.headline, explanation: personal.explanation,
    meaning: `${personal.headline}${personal.explanation}` }
  // Keep the matched model's reading, including exact-locus findings that have no separate headline.
  const reading = readingById.get(copy.id)
  const hasScopedReading = reading?.template === row.reportType && reading.sourceName === row.indexName
    && reading.sourceModel === evidence.sourceModel
    && (!evidence.sourceRuleHash || evidence.sourceRuleHash === reading.sourceSha256)
    && (!('requiredKind' in reading) || !reading.requiredKind || evidence.kind === reading.requiredKind)
  if (result.readingHeadline || hasScopedReading) return next
  const sourceGradeTitle = row.reportType === '皮肤特性' ? (getReaderCopy(row)?.title ?? copy.assessmentTitle) : copy.assessmentTitle
  const readingHeadline = `${sourceGradeTitle}的原报告分档为${result.sourceBand}。`
  const explanation = `本次读取${result.called}处有效检测结果，其中${result.differences}处与参考序列不同。`
  return { ...next, readingHeadline, explanation, meaning: `${readingHeadline}${explanation}` }
}

// Explain the measured endpoint without equating an uncalibrated record band with a personal trait.
const traitEndpointCopy: Record<string, string> = {
  'fce2dedade42e316ca82': '这项研究关注看电视时长，展示的是与这一指标相关的遗传记录。',
  '3f9ae13c80b2df760571': '这项研究关注休闲电脑使用时长，展示的是与这一指标相关的遗传记录。',
  '010aabc974799d4f15d8': '这项研究关注看电视时长，展示的是与这一指标相关的遗传记录。',
  '32135e3927cdc25d3856': '这项研究关注看电视时长，展示的是与这一指标相关的遗传记录。',
  '335688f8f55018ffdbcb': '这项研究关注新问题的推理任务表现，展示的是与这一指标相关的遗传记录。',
  'ffe85a9a565ff199f76e': '这项研究关注新问题的推理任务表现，展示的是与这一指标相关的遗传记录。',
  '9b6af79493e2a5b7497b': '这项研究关注新问题的推理任务表现，展示的是与这一指标相关的遗传记录。',
  'c83f03b84944cdf0b814': '这项研究关注新问题的推理任务表现，展示的是与这一指标相关的遗传记录。',
}
const applyTraitEndpointReading = (result: ReaderResult, row: ReaderRow, evidence: Json): ReaderResult => {
  const copy = getReviewedResultCopy(row)
  const explanation = typeof row.indexId === 'string' ? traitEndpointCopy[row.indexId] : undefined
  if (!copy || !explanation || evidence.itemId !== copy.id || row.indexId !== copy.id
    || row.reportType !== '遗传倾向' || copy.sourceModel !== evidence.sourceModel
    || (evidence.sourceRuleHash && evidence.sourceRuleHash !== copy.sourceSha256)
    || !['低档', '中档', '高档'].includes(result.sourceBand)
    || result.called === null || result.called < 1 || result.interpretationState === 'verified-direction') return result
  const readingHeadline = `${row.indexName}的原报告分档为${result.sourceBand}。`
  return { ...result, readingHeadline, explanation, meaning: `${readingHeadline}${explanation}` }
}

// Skin source grades describe the measured research endpoint, not a calibrated skin condition.
const skinEndpointCopy: Record<string, string> = {
  'a0617c7f1259f599772a': '这项研究观察面颊皮肤弹性，测量皮肤受力后的回弹表现。',
  '75ef847ab69e19f11e11': '这项研究观察眼角鱼尾纹的明显程度。',
  '2d2182b63a75998935ac': '这项研究观察眉间皮脂量，也就是两眉之间皮肤表面的油脂。',
  '1f6ef033d8ab3ad95541': '这项研究观察皮肤表面毛孔大小。',
  '5fe750f2007d990cdddd': '这项研究观察眼睛下方的眼下皱纹。',
}
const applySkinEndpointReading = (result: ReaderResult, row: ReaderRow, evidence: Json): ReaderResult => {
  const copy = getReviewedResultCopy(row)
  const explanation = typeof row.indexId === 'string' ? skinEndpointCopy[row.indexId] : undefined
  if (!copy || !explanation || evidence.itemId !== copy.id || row.indexId !== copy.id
    || row.reportType !== '皮肤特性' || copy.sourceModel !== evidence.sourceModel
    || (evidence.sourceRuleHash && evidence.sourceRuleHash !== copy.sourceSha256)
    || !['低档', '中档', '高档'].includes(result.sourceBand)
    || result.called === null || result.called < 1 || result.interpretationState === 'verified-direction') return result
  const readingHeadline = `${copy.assessmentTitle}的原报告分档为${result.sourceBand}。`
  return { ...result, readingHeadline, explanation, meaning: `${readingHeadline}${explanation}` }
}

// Present explicit report observations for the matching member and disease.
const applyHereditaryObservation = (result: ReaderResult, row: ReaderRow, evidence: Json): ReaderResult => {
  const copy = getReviewedResultCopy(row)
  if (row.reportType !== '遗传性疾病' || !copy || !row.indexId || copy.id !== row.indexId
    || (evidence.itemId != null && evidence.itemId !== row.indexId)
    || (evidence.sourceModel != null && copy.sourceModel !== evidence.sourceModel)
    || (evidence.sourceRuleHash && evidence.sourceRuleHash !== copy.sourceSha256)
    || !['低档', '中档', '高档'].includes(result.sourceBand)
    || result.interpretationState === 'verified-direction' || result.called === null || result.called < 1
    || result.differences === null || !Array.isArray(evidence.summary)) return result
  const explicitModels = ['native_strict_SNV', 'native_strict_SNV + dual_ploidy_robust_absence',
    'condition_specific_RCV', 'condition_specific_RCV_rescue']
  const matches = evidence.summary.flatMap((block: Json) =>
    [...String(block?.text ?? '').matchAll(/本项指定致病变异的实测份数为(\d+)/g)])
  if (matches.length > 1) return result
  let explanation = ''
  if (explicitModels.includes(copy.sourceModel) && matches.length === 1) {
    const observed = Number(matches[0][1])
    if (!Number.isSafeInteger(observed) || observed < 0 || observed > 2 * result.called) return result
    explanation = observed === 0
      ? `这意味着：本次获得结果的${result.called}个位点中，未检出本项清单列出的指定致病变异。`
      : `这意味着：本项报告记录了${observed}份清单列出的指定致病变异。`
  } else if (explicitModels.includes(copy.sourceModel) && matches.length === 0
    && !['枫糖尿病', '地中海贫血'].includes(row.indexName)) {
    // Older reports count selected scoring positions, not pathogenic variant copies.
    const selected = evidence.summary.flatMap((block: Json) =>
      [...String(block?.text ?? '').matchAll(/(\d+)\s*个位置检出本项指定的计分版本/g)])
    if (selected.length !== 1) return result
    const observedPositions = Number(selected[0][1])
    if (!Number.isSafeInteger(observedPositions) || observedPositions < 0 || observedPositions > result.called) return result
    explanation = observedPositions === 0
      ? `这意味着：本次用于评估的${result.called}个检测位点中，没有发现本项目计分所用的基因版本。`
      : `这意味着：本次用于评估的${result.called}个检测位点中，有${observedPositions}处检出本项目计分所用的基因版本。`
  } else if (['枫糖尿病', '地中海贫血', '常染色体显性痉挛性共济失调'].includes(row.indexName)) {
    explanation = result.differences === 0
      ? `这意味着：本次获得结果的${result.called}个位点中，未发现与参考DNA不同的记录。`
      : `这意味着：本次获得结果的${result.called}个位点中，${result.differences}处与参考DNA不同。`
  }
  if (!explanation) return result
  const readingHeadline = `${row.indexName}的遗传记录评估等级为${result.sourceBand}。`
  return {...result, readingHeadline, explanation, meaning: `${readingHeadline}${explanation}`}
}

export const getReaderResult = (row: ReaderRow, raw?: Json | null): ReaderResult => {
  const sourceBand = row.sourceLevel ?? row.level
  const hasBand = ['低档', '中档', '高档', '暂不评级'].includes(sourceBand)
  const title = getReaderCopy(row)?.title || getReaderTitle(row.indexName)
  const subjectName = title.replace(/相关遗传记录$/, '').replace(/相关位点记录$/, '')
  const fallback: ReaderResult = {
    showBand: hasBand, label: hasBand ? sourceBand : '查看位点结果', sourceBand,
    reason: 'missing-evidence', called: null, differences: null, factLabel: '查看位点结果',
    bandLabel: '原报告分档', meaning: hasBand ? `${title}原报告分档：${sourceBand}。` : `${title}的检测记录见下方。`,
    subject: `${title}原报告分档`, explanation: `${title}的检测与计分记录见下方。`, evidenceText: '', interpretationStatus: '',
    interpretationState: sourceBand === '暂不评级' ? 'unrated' : hasBand ? 'source-grade-only' : 'unavailable',
    interpretationNote: '本页保留原报告分档。具体分档对象、方向和个人结论需与对应解释规则核对；缺失记录未按正常或零值补入。',
  }
  const full = raw ?? parse(row.rawDataJson)
  const evidence = full ? makeReaderEvidence(full) : parse(row.readerEvidenceJson)
  if (evidence?.schema !== 'VB_READER_EVIDENCE_V1' || evidence.name !== row.indexName
    || evidence.template !== row.reportType || evidence.band !== sourceBand) return fallback
  const finish = (result: ReaderResult): ReaderResult => applyHereditaryObservation(applySkinEndpointReading(applyTraitEndpointReading(applyApprovedTemplates(applyApoeReading(applyTraitLocusReading(applyResearchLocusReading(applySkinLocusReading(applyEarwaxReading(applyReviewedReading(result, row, evidence), row, evidence, full ? earwaxObservation(full) : undefined), row, evidence, full ? skinLocusObservation(full) : undefined), row, evidence, full ? researchLocusObservation(full) : undefined), row, evidence, full ? traitLocusObservation(full) : undefined), row, evidence, full ? apoeObservation(full) : undefined), row, evidence), row, evidence), row, evidence), row, evidence)
  const facts = counts(evidence.summary)
  if (!facts) {
    const summaries = Array.isArray(evidence.summary)
      ? evidence.summary.map((block: Json) => String(block?.text ?? '')) : []
    const repeat = evidence.kind === 'repeat'
      ? summaries.find((value: string) => /^本次检查HTT基因的一处CAG重复区域，两条序列的结果均为\d+次。$/.test(value)) : undefined
    if (repeat) return finish({ ...fallback, explanation: repeat, evidenceText: '结果依据：本次检测了HTT基因的一处CAG重复区域。' })
    const scoringRecords = summaries.map((value: string) => value.match(/^目前有(\d+)个位置的合格计分记录/)).filter(Boolean)
    if (scoringRecords.length === 1) return finish({
      ...fallback, evidenceText: `结果依据：本次纳入${scoringRecords[0]![1]}个位置的合格计分记录。`,
    })
    return finish({ ...fallback, evidenceText: '结果依据：检测范围与位点记录见下方。' })
  }
  const factLabel = facts.called === 0 ? '暂无有效结果' : facts.differences === 0 ? '未检出差异' : `检出${facts.differences}处差异`
  const isCount = ['clinical_count', 'marker_count', 'source_association_group'].includes(evidence.kind)
    || /^GWAS_(?:ALT|NONREF)_COUNT_/.test(String(evidence.sourceModel ?? ''))
  const isMedicine = row.reportType === '药物指南'
  const bandLabel = facts.called === 0 ? '原报告分档' : isMedicine ? '药物关联分档'
    : isCount ? '关联记录分档' : ['遗传倾向', '遗传特征', '心理特质', '饮食偏好'].includes(row.reportType ?? '')
      ? '遗传倾向分档' : '项目结果分档'
  // A reference genotype is a called result. Its non-reference count does not
  // replace the source score, its thresholds or its effect-allele direction.
  const suppliedMeanings = object(evidence.bandMeanings)
  const supplied = suppliedMeanings?.[sourceBand]
  const reviewedIdentity = getReviewedResultCopy(row)
  // A clinical score is distinct from an uncalibrated source or marker score.
  const clinicalScore = evidence.clinicalRiskScore
  const scoreBand = typeof clinicalScore === 'number' && Number.isFinite(clinicalScore)
    && clinicalScore >= 0 && clinicalScore <= 100
    ? clinicalScore < 50 ? '低档' : clinicalScore < 70 ? '中档' : '高档'
    : null
  const clinicalGrade = evidence.clinicalRiskGrade ?? scoreBand
  const scoreMatches = clinicalScore == null || (scoreBand !== null && scoreBand === clinicalGrade)
  const hasMeaning = facts.called > 0 && reviewedIdentity !== undefined
    && typeof row.indexId === 'string' && reviewedIdentity.id === row.indexId
    && evidence.itemId === reviewedIdentity.id && evidence.sourceModel === reviewedIdentity.sourceModel
    && (!evidence.sourceRuleHash || evidence.sourceRuleHash === reviewedIdentity.sourceSha256)
    && suppliedMeanings?.direction_verified === true
    && typeof suppliedMeanings?.source === 'string' && suppliedMeanings.source.startsWith('https://')
    && typeof supplied === 'string' && supplied.trim().length > 0
    && (row.reportType !== '遗传性疾病' || (evidence.clinicalPhenotypeMapping === true
      && clinicalGrade === sourceBand && scoreMatches))
  const isDisease = ['健康风险', '遗传性疾病'].includes(row.reportType ?? '')
  const isTaste = row.indexName === '味觉地图差异' && row.reportType === '研究项目'
  // A source band is not a new phenotype. Only an explicit, verified mapping
  // may turn an uncalibrated trait score into a concrete direction of tendency.
  const subject = facts.called === 0 || sourceBand === '暂不评级' ? `${title}相关遗传结果`
    : hasMeaning ? isDisease ? `${title}发生的相关遗传倾向` : `${title.replace(/倾向性?$/, '')}的相关遗传倾向`
    : isMedicine ? `${title}相关药物遗传评分`
    : isCount ? `${subjectName}相关遗传记录分档`
    : isTaste ? '味觉感知相关遗传评分' : `${title}相关遗传评分`
  const explanation = hasMeaning ? supplied.trim()
    : isTaste ? '本项分析与甜、咸、酸、苦、鲜等味道感受有关的遗传记录。'
    : isDisease && !isCount ? `本项综合计分使用与${title}相关的位点记录。`
    : isMedicine ? `本项整理与${title}用药反应有关的遗传记录。`
    : `本项结合${title}的相关位点记录与已有计分规则进行分档。`
  const evidenceText = facts.called > 0
    ? `结果依据：本次纳入${facts.called}个位点的有效检测结果。`
    : '结果依据：本项暂无可用的位点检测结果。'
  // Review status belongs in the audit ledger and folded evidence, not in a
  // patient-facing headline masquerading as a completed personal conclusion.
  const interpretationStatus = ''
  const interpretationState = sourceBand === '暂不评级' ? 'unrated'
    : hasMeaning && facts.called > 0 ? 'verified-direction' : 'source-grade-only'
  const interpretationNote = interpretationState === 'verified-direction' ? ''
    : sourceBand === '暂不评级' ? '本项原报告为暂不评级；保留已有检测记录，具体分档和个人解释仍需对应规则支持。'
    : isMedicine ? '本项保留原报告遗传计分档位；代谢型、疗效和特定不良反应需要各自的基因型到表型转换规则，现有分档未提供这些对应关系。'
    : isDisease ? '本项保留原报告遗传计分档位；现有字段没有提供将该档位转换为疾病发生倾向等级或个人患病概率的校准依据。'
    : isTaste ? '本项保留原报告分档。现有材料尚未建立高中低档与味道感知强弱、出现某种差异的倾向之间的对应关系。'
    : '本项保留原报告遗传计分档位；具体性状、变化方向以及高中低档的对应关系需要按本项目解释规则分别核对。'
  const meaning = `${subject}：${sourceBand}。${hasMeaning ? explanation : ''}`
  const reason = facts.called === 0 ? 'no-called-loci' : facts.differences === 0 ? 'reference-only'
    : isCount ? 'count-only' : 'source-score'
  const diseaseAssessment = row.reportType === '遗传性疾病' && hasMeaning
    ? formatVerifiedAssessment(reviewedIdentity!.assessmentTitle, sourceBand, supplied, true, interpretationState)
    : null
  const formattedDisease = diseaseAssessment ? {
    readingHeadline: diseaseAssessment.headline,
    explanation: diseaseAssessment.explanation.replace('从基因层面而言，', '从遗传角度看，'),
  } : {}
  return finish({ ...fallback, ...facts, factLabel, bandLabel, subject, explanation, evidenceText, interpretationStatus, interpretationState, interpretationNote, meaning, reason, ...formattedDisease })

}

/** Presentation clone; the transport row and stored source score remain untouched. */
export const asReaderReportRow = <T extends ReaderRow>(row: T): T => ({
  ...row, sourceLevel: row.sourceLevel ?? row.level, level: getReaderResult(row).label,
})

export const isTechnicalGeneCategory = (value: unknown): boolean =>
  /^(?:全基因组(?:测序|检测|分析)?(?:wgs|wgi)?|wgs|wgi)$/i.test(String(value ?? '').replace(/[（()）\s_-]/g, ''))

/** Display aliases only; API identities and catalog lookup keys stay unchanged. */
export const getReaderCategoryTitle = (value: string): string =>
  isTechnicalGeneCategory(value) ? '基因检测结果'
    : ({ 运动基因: '运动能力', 皮肤特性: '皮肤特征' } as Record<string, string>)[value] ?? value
