import { FAMILY_GENETIC_RULES, FAMILY_GENETIC_RULE_RELEASE } from '../../health/model/familyGeneticRules'
import { getConsolidatedCopy } from './geneConsolidatedCopy'
import { buildStrongPriorityFinding, type StrongAssociationSignal } from './geneStrongPriority'
export type { StrongAssociationSignal } from './geneStrongPriority'

type Json = Record<string, any>
export const ASSOCIATION_POLICY = { version: 'VB_ASSOCIATION_POLICY_V3', minimumListedLoci: 5, strongPriority: 100, ordinaryPriority: 1 } as const
const object = (x: unknown): Json | null => x !== null && typeof x === 'object' && !Array.isArray(x) ? x as Json : null
const rows = (x: unknown): Json[] => Array.isArray(x) ? x.map(object).filter((x): x is Json => x !== null) : []
const text = (x: unknown): string => typeof x === 'string' ? x.trim() : ''
/** Panel scope, called loci and non-reference findings are distinct quantities. */
export const readGenePanelScope = (summary: unknown, declaredCount?: unknown): { count: number | null; conflict: boolean } => {
  const texts = rows(summary).map(block => text(block.text))
  const uniqueCount = (values: number[]) => {
    const unique = [...new Set(values)]
    return { count: unique.length === 1 ? unique[0] : null, conflict: unique.length > 1 }
  }
  const local: number[] = []
  for (const value of texts) {
    for (const pattern of [
      /清单(?:中)?(?:含|包含|包括|覆盖)\s*(\d+)\s*个(?:不同)?\s*DNA\s*(?:位置|位点)/g,
      /(?:本地|本次|当前)清单\s*(\d+)\s*个(?:不同)?\s*(?:DNA\s*)?(?:位点|位置)/g,
      /清单\s*\d+\s*条记录对应\s*(\d+)\s*个(?:不同)?位置/g,
      /本次清单[^。；]*共\s*(\d+)\s*个(?:有合格记录的)?\s*DNA\s*位置/g,
    ]) for (const match of value.matchAll(pattern)) local.push(Number(match[1]))
  }
  let parsed = uniqueCount(local)
  if (!local.length) {
    const explicitlyMapped: number[] = []
    for (const value of texts) {
      const all = /来源模型包含\s*(\d+)\s*个位点[，,]\s*本次\s*(\d+)\s*个均有合格/.exec(value)
      if (all && all[1] === all[2]) explicitlyMapped.push(Number(all[1]))
      const partition = /来源模型包含\s*(\d+)\s*个位点[，,]\s*本次\s*(\d+)\s*个有合格[^。]*。其余\s*(\d+)\s*个位点未纳入/.exec(value)
      if (partition && Number(partition[1]) === Number(partition[2]) + Number(partition[3])) explicitlyMapped.push(Number(partition[1]))
      if (/本次检查HTT基因的(?:一|1)处CAG重复区域/.test(value)) explicitlyMapped.push(1)
    }
    parsed = uniqueCount(explicitlyMapped)
  }
  if (declaredCount !== undefined && declaredCount !== null) {
    if (!Number.isSafeInteger(declaredCount) || Number(declaredCount) < 0) return { count: null, conflict: true }
    if (parsed.conflict || (parsed.count !== null && parsed.count !== declaredCount)) return { count: null, conflict: true }
    return { count: Number(declaredCount), conflict: false }
  }
  if (parsed.count !== null && (!Number.isSafeInteger(parsed.count) || parsed.count < 0)) return { count: null, conflict: true }
  return parsed
}

const locusKey = (row: Json): string => text(row.coordinate) && text(row.reference_allele)
  ? `${text(row.coordinate)}:${text(row.reference_allele).toUpperCase()}` : ''
const callKey = (row: Json): string => text(row.genotype).toUpperCase().split(/[/|]/).sort().join('/')
export const geneCallQualityPasses = (row: Json): boolean => [['depth', 8], ['genotype_quality', 20]].every(([key, minimum]) =>
  row[key] == null || (Number.isFinite(Number(row[key])) && Number(row[key]) >= Number(minimum)))
export const geneLocusStatus = (row: Json): 'difference' | 'reference' | 'unknown' | 'repeat' => {
  if (text(row.id) === 'CAG 重复区' && text(row.evidence_status) === 'dedicated_repeat_call') return 'repeat'
  if (row.qualified !== true) return 'unknown'
  const reference = text(row.reference_allele).toUpperCase(), alleles = text(row.genotype).toUpperCase().split(/[/|]/)
  if (!/^[ACGT]+$/.test(reference) || ![1, 2].includes(alleles.length) || alleles.some(a => !/^[ACGT]+$/.test(a))) return 'unknown'
  return alleles.every(a => a === reference) ? 'reference' : 'difference'
}

/** Deduplicate physical loci; discordant calls remain unknown instead of picking one. */
export const deduplicateGeneLoci = (input: Json[]): Json[] => {
  const unique = new Map<string, Json>()
  input.forEach((row, index) => {
    const key = locusKey(row) || `unresolved:${index}`, previous = unique.get(key)
    if (!previous) unique.set(key, row)
    else {
      const gene = [...new Set([text(previous.gene), text(row.gene)].flatMap(value => value.split(/[;,]/)).map(value => value.trim()).filter(Boolean))].join(';')
      if (previous.qualified === false || row.qualified !== true || callKey(previous) !== callKey(row)) {
        unique.set(key, { ...previous, gene, qualified: false, evidence_status: 'conflicting_or_unqualified_duplicate' })
      } else {
        const previousClass = text(previous.source_classification), currentClass = text(row.source_classification)
        const xDosageConflict = text(row.coordinate).startsWith('chrX:')
          && (previous.x_copy_number !== row.x_copy_number || previous.x_copy_number_verified !== row.x_copy_number_verified
            || !geneCallQualityPasses(previous) || !geneCallQualityPasses(row))
        unique.set(key, { ...previous, gene, source_classification: previousClass && currentClass && previousClass !== currentClass ? 'conflicting_classifications' : previousClass || currentClass,
          ...(xDosageConflict ? { x_copy_number_verified: false } : {}) })
      }
    }
  })
  return [...unique.values()]
}

/** Compact locus candidates written at ingest for projects too large to store in full. Same identity rules as full rows. */
export const getGeneDisplayLoci = (raw: Json | null) => {
  const d = object(raw?.display_loci), sample = text(raw?.report_v2?.sample_alias)
  const valid = d?.schema === 'VB_DISPLAY_LOCI_V1' && d.item_id === (raw?.canonical_item_id ?? raw?.trait_id)
    && d.template === raw?.template_name && d.source_model === raw?.source_model && sample !== '' && d.sample_alias === sample
    && Array.isArray(d.rows) && d.rows.length > 0 && Number.isSafeInteger(d.total_loci) && d.total_loci >= d.rows.length
    && Number.isSafeInteger(d.gene_count)
  return valid ? { rows: d!.rows as Json[], totalLoci: d!.total_loci as number, geneCount: d!.gene_count as number } : null
}

/** Full rows are accepted only for the same project, model and sample; no cross-member borrowing. */
export const getGeneVariantEvidence = (raw: Json | null) => {
  const fallback = deduplicateGeneLoci(rows(raw?.visual_report?.variant_table))
  if (raw?.report?.model_detail?.kind === 'repeat') return { rows: fallback, complete: false, rejectedFullEvidence: false }
  const full = object(raw?.full_variant_evidence), sample = text(raw?.report_v2?.sample_alias)
  const supplied = rows(full?.rows), unique = deduplicateGeneLoci(supplied)
  const valid = full?.schema === 'VB_FULL_VARIANT_EVIDENCE_V1' && full.complete === true
    && full.item_id === (raw?.canonical_item_id ?? raw?.trait_id) && full.template === raw?.template_name
    && full.source_model === raw?.source_model && sample !== '' && full.sample_alias === sample
    && full.genome_build === 'GRCh38' && Array.isArray(full.rows)
    && Number.isSafeInteger(full.total_loci) && full.total_loci === unique.length
    && supplied.every(row => Boolean(locusKey(row)) || (row.qualified !== true && Boolean(text(row.id))))
  return { rows: valid ? unique : fallback, complete: Boolean(valid), rejectedFullEvidence: Boolean(full && !valid) }
}

const projectConditions: Record<string, string[]> = {
  乳腺癌: ['HBOC'], 结直肠癌: ['LYNCH', 'FAP'], 马凡综合征: ['MARFAN'], 多囊肾: ['ADPKD'],
  囊性纤维化: ['CF'], 镰状细胞贫血: ['SCD'], 家族性高胆固醇血症: ['FH'], 肥厚型心肌病: ['HCM'],
}
export const hasKnownGeneConditionRule = (name: string): boolean => Object.prototype.hasOwnProperty.call(projectConditions, name)
const sameKnownProject = (raw: Json): boolean => Boolean(getConsolidatedCopy({
  indexId: raw.canonical_item_id ?? raw.trait_id, indexName: raw.name_cn, reportType: raw.template_name,
}))

/** Priority is a report-order weight, not a new clinical probability or a replacement PGS coefficient. */
export const collectGeneStrongSignals = (raw: Json): StrongAssociationSignal[] => {
  if (!sameKnownProject(raw) || raw.visual_report?.schema !== 'VB_VISUAL_REPORT_V3') return []
  const build = raw.full_variant_evidence?.genome_build ?? raw.genome_build ?? raw.visual_report?.genome_build
  // Legacy V3 report coordinates have a fixed GRCh38 contract; an explicit different assembly is rejected.
  if (build != null && build !== 'GRCh38') return []
  const evidence = getGeneVariantEvidence(raw)
  if (evidence.rejectedFullEvidence) return []
  const signals = new Map<string, StrongAssociationSignal>()
  const conditionRules = ['健康风险', '遗传性疾病'].includes(raw.template_name)
    ? FAMILY_GENETIC_RULES.filter(rule => projectConditions[raw.name_cn]?.includes(rule.conditionId)) : []
  const uniformRepeat = /两条序列的结果均为(\d+)次/.exec(rows(raw.visual_report?.variant_summary).map(b => text(b.text)).join(' '))
  for (const row of evidence.rows) {
    const repeat = /^(\d+)\s*[/|]\s*(\d+)(?:次)?$/.exec(text(row.genotype))
    if (raw.canonical_item_id === 'b1587ccb28ff9cfb0d9e' && raw.name_cn === '亨廷顿舞蹈症'
      && raw.template_name === '遗传性疾病' && raw.report?.model_detail?.kind === 'repeat'
      && row.gene === 'HTT' && row.coordinate === 'chr4:3074876-3074933' && row.qualified === true
      && row.evidence_status === 'dedicated_repeat_call' && repeat
      && (!uniformRepeat || (Number(repeat[1]) === Number(uniformRepeat[1]) && Number(repeat[2]) === Number(uniformRepeat[1])))
      && Math.max(Number(repeat[1]), Number(repeat[2])) >= 36) {
      signals.set('HTT_CAG_EXPANSION', { ruleId: 'HTT_CAG_EXPANSION', type: 'disease', gene: 'HTT', coordinate: row.coordinate,
        effect: `HTT 专项检测最长CAG重复为${Math.max(Number(repeat[1]), Number(repeat[2]))}次，属于${Math.max(Number(repeat[1]), Number(repeat[2])) >= 40 ? '高外显率' : '外显率降低'}相关重复扩增类别，作为疾病相关遗传线索单独报告。`,
        sourceUrl: 'https://www.ncbi.nlm.nih.gov/books/NBK1305/', genotype: row.genotype, qualified: true, reportingPriority: ASSOCIATION_POLICY.strongPriority })
    }
    if (!['difference', 'reference'].includes(geneLocusStatus(row))) continue
    const alleles = text(row.genotype).toUpperCase().split(/[/|]/), genes = text(row.gene).split(/[;,]/).map(s => s.trim())
    if (raw.name_cn === '耳垢类型' && raw.canonical_item_id === 'e046ca658a3abad29be3'
      && raw.template_name === '遗传特征' && raw.source_model === '' && genes.includes('ABCC11')
      && row.id === 'rs17822931' && row.coordinate === 'chr16:48224287' && row.reference_allele === 'C'
      && alleles.length === 2 && alleles.every(a => ['C', 'T'].includes(a))) {
      signals.set('ABCC11_EARWAX', { ruleId: 'ABCC11_EARWAX', type: 'trait', gene: 'ABCC11', coordinate: row.coordinate,
        effect: `ABCC11 位点的实测基因型对应${alleles.every(a => a === 'T') ? '偏干型' : '偏湿型'}耳垢倾向。`,
        sourceUrl: 'https://pubmed.ncbi.nlm.nih.gov/16444273/', genotype: row.genotype, qualified: true, reportingPriority: ASSOCIATION_POLICY.strongPriority })
    }
    if (['1caef37040601ddb72e2', '17f27b1ff544553c7d80'].includes(raw.canonical_item_id)
      && raw.template_name === '营养代谢' && ['乙醛清除', '脸红反应'].includes(raw.name_cn) && raw.source_model === ''
      && genes.includes('ALDH2') && row.id === 'rs671' && row.coordinate === 'chr12:111803962'
      && row.reference_allele === 'G' && alleles.length === 2 && alleles.every(a => ['G', 'A'].includes(a))) {
      signals.set('ALDH2_RS671', { ruleId: 'ALDH2_RS671', type: 'trait', gene: 'ALDH2', coordinate: row.coordinate,
        effect: alleles.includes('A') ? 'ALDH2 rs671 检出A版本，与乙醛分解功能降低的遗传倾向相关。'
          : 'ALDH2 rs671 为G/G，本位点未检出与乙醛分解功能降低相关的A版本。',
        sourceUrl: 'https://pubmed.ncbi.nlm.nih.gov/2024727/', genotype: row.genotype, qualified: true, reportingPriority: ASSOCIATION_POLICY.strongPriority })
    }
    if (/conflict|uncertain|benign|良性|意义未明|冲突/i.test(text(row.source_classification))) continue
    for (const rule of conditionRules) {
      if (alleles.length !== 2 || !['健康风险', '遗传性疾病'].includes(raw.template_name) || !projectConditions[raw.name_cn]?.includes(rule.conditionId)
        || !['pathogenic', 'likely_pathogenic'].includes(rule.classification) || !['autosomal_dominant', 'autosomal_recessive'].includes(rule.inheritance)
        || !genes.includes(rule.gene) || rule.coordinate !== row.coordinate || rule.ref !== row.reference_allele
        || alleles.some(a => ![rule.ref, rule.alt].includes(a))) continue
      const copies = alleles.filter(a => a === rule.alt).length
      if (copies === 0) continue
      const carrier = rule.inheritance === 'autosomal_recessive' && copies === 1
      const classification = rule.classification === 'pathogenic' ? '致病' : '可能致病'
      const ruleId = `${FAMILY_GENETIC_RULE_RELEASE}:${rule.conditionId}:${rule.coordinate}:${rule.alt}`
      signals.set(ruleId, { ruleId, type: carrier ? 'carrier' : 'disease', gene: rule.gene, coordinate: rule.coordinate,
        effect: carrier ? `${rule.gene} 检出一份该项目已收录的${classification}等位基因，属于携带线索。`
          : `${rule.gene} 检出符合本项目遗传方式的已收录${classification}等位基因，作为疾病相关遗传线索单独报告。`,
        sourceUrl: rule.sourceUrl, genotype: row.genotype, qualified: true, reportingPriority: ASSOCIATION_POLICY.strongPriority })
    }
  }
  return [...signals.values()].map(describeKnownStrongSignal).filter((s): s is NonNullable<typeof s> => s !== null)
}

/** Classification comes from the registered rule, never from transport-supplied category/weight fields. */
export const describeKnownStrongSignal = (signal: StrongAssociationSignal) => {
  const rule = FAMILY_GENETIC_RULES.find(r => signal.ruleId === `${FAMILY_GENETIC_RULE_RELEASE}:${r.conditionId}:${r.coordinate}:${r.alt}`)
  const repeat = /^(\d+)\s*[/|]\s*(\d+)(?:次)?$/.exec(signal.genotype ?? '')
  const repeatLength = repeat ? Math.max(Number(repeat[1]), Number(repeat[2])) : null
  const evidenceClass = signal.ruleId === 'HTT_CAG_EXPANSION' && repeatLength !== null
    ? repeatLength >= 40 ? 'pathogenic-high-penetrance' as const : 'pathogenic-reduced-penetrance' as const
    : signal.type === 'trait' ? 'trait-association' as const : 'pathogenic-penetrance-unspecified' as const
  return buildStrongPriorityFinding({ ...signal, evidenceClass, evidenceCertainty: rule?.classification === 'likely_pathogenic' ? 'likely' : 'established',
    inheritance: rule?.inheritance ?? (signal.ruleId === 'HTT_CAG_EXPANSION' ? 'autosomal_dominant' : 'trait-genotype-rule') })
}

/** Compact signals are only the known, same-project summaries emitted by the importer. */
export const isKnownGeneStrongSignal = (signal: unknown, project: { id: string; sourceName: string; template: string }): signal is StrongAssociationSignal => {
  const s = object(signal)
  if (!s || s.reportingPriority !== ASSOCIATION_POLICY.strongPriority || typeof s.effect !== 'string' || !s.effect.trim()) return false
  if (s.genotype !== undefined) {
    if (s.qualified !== true || typeof s.genotype !== 'string') return false
    if (s.ruleId === 'HTT_CAG_EXPANSION') {
      const repeat = /^(\d+)\s*[/|]\s*(\d+)(?:次)?$/.exec(s.genotype)
      if (!repeat || Math.max(Number(repeat[1]), Number(repeat[2])) < 36) return false
    } else {
      const alleles = s.genotype.toUpperCase().split(/[/|]/)
      if (alleles.length !== 2 || alleles.some(a => !/^[ACGT]+$/.test(a))) return false
      if (s.ruleId === 'ABCC11_EARWAX' && alleles.some(a => !['C', 'T'].includes(a))) return false
      if (s.ruleId === 'ALDH2_RS671' && alleles.some(a => !['G', 'A'].includes(a))) return false
      const rule = FAMILY_GENETIC_RULES.find(r => s.ruleId === `${FAMILY_GENETIC_RULE_RELEASE}:${r.conditionId}:${r.coordinate}:${r.alt}`)
      if (rule) {
        const copies = alleles.filter(a => a === rule.alt).length
        if (!copies || alleles.some(a => ![rule.ref, rule.alt].includes(a))) return false
        if (s.type !== (rule.inheritance === 'autosomal_recessive' && copies === 1 ? 'carrier' : 'disease')) return false
      }
    }
  }
  if (s.ruleId === 'ABCC11_EARWAX') return project.id === 'e046ca658a3abad29be3' && s.type === 'trait'
    && s.gene === 'ABCC11' && s.coordinate === 'chr16:48224287' && s.sourceUrl === 'https://pubmed.ncbi.nlm.nih.gov/16444273/'
  if (s.ruleId === 'ALDH2_RS671') return ['1caef37040601ddb72e2', '17f27b1ff544553c7d80'].includes(project.id) && s.type === 'trait'
    && s.gene === 'ALDH2' && s.coordinate === 'chr12:111803962' && s.sourceUrl === 'https://pubmed.ncbi.nlm.nih.gov/2024727/'
  if (s.ruleId === 'HTT_CAG_EXPANSION') return project.id === 'b1587ccb28ff9cfb0d9e' && s.type === 'disease'
    && s.gene === 'HTT' && s.coordinate === 'chr4:3074876-3074933' && s.sourceUrl === 'https://www.ncbi.nlm.nih.gov/books/NBK1305/'
  return ['健康风险', '遗传性疾病'].includes(project.template) && FAMILY_GENETIC_RULES.some(rule =>
    projectConditions[project.sourceName]?.includes(rule.conditionId)
    && s.ruleId === `${FAMILY_GENETIC_RULE_RELEASE}:${rule.conditionId}:${rule.coordinate}:${rule.alt}`
    && s.gene === rule.gene && s.coordinate === rule.coordinate && s.sourceUrl === rule.sourceUrl
    && (s.type === 'disease' || (s.type === 'carrier' && rule.inheritance === 'autosomal_recessive')))
}
