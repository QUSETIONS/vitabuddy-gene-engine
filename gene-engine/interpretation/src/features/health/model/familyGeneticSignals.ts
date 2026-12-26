import { FAMILY_HISTORY_KNOWLEDGE } from './familyHistoryAssessment.ts'
import { FAMILY_GENETIC_RULE_RELEASE, FAMILY_GENETIC_RULES } from './familyGeneticRules.ts'

type ObjectRecord = Record<string, unknown>

export interface FamilyGeneticReportRow {
  userId: number
  relationId?: number | null
  sampleId: string
  reportType: string
  indexName: string
  rawDataJson?: string | null
}

export interface FamilyGeneticFinding {
  conditionId: string
  name: string
  description: string
  gene: string
  coordinate: string
  genotype: string
  classification: string
  sourceUrl: string
}

export interface FamilyGeneticTrait {
  conditionId: string
  name: string
  phenotype: string
  explanation: string
  gene: string
  coordinate: string
  genotype: string
  sourceUrl: string
}

export interface FamilyGeneticAssessment {
  status: 'ready' | 'no_usable_report' | 'mixed_samples'
  sampleId: string
  reviewedReportCount: number
  reviewedDiseaseReportCount: number
  reviewedTraitReportCount: number
  findings: FamilyGeneticFinding[]
  traits: FamilyGeneticTrait[]
  release: string
}

/** GRCh38 plus strand. The linked source describes C/T and C/C as wet, T/T as dry. */
export const FAMILY_EARWAX_TRAIT_LOCUS = {
  conditionId: 'EARWAX', reportType: '遗传特征', indexName: '耳垢类型',
  gene: 'ABCC11', id: 'rs17822931', coordinate: 'chr16:48224287', ref: 'C', alt: 'T',
} as const

const object = (value: unknown): ObjectRecord | null =>
  value !== null && typeof value === 'object' && !Array.isArray(value)
    ? value as ObjectRecord
    : null

const text = (value: unknown): string => typeof value === 'string' ? value.trim() : ''

const parseReport = (raw: string | null | undefined): ObjectRecord | null => {
  if (!raw) return null
  try {
    return object(JSON.parse(raw))
  } catch {
    return null
  }
}

/** Exact disease assertions and an independently sourced trait genotype stay separate. */
export const assessPersonalFamilyGeneticSignals = (
  rows: readonly FamilyGeneticReportRow[],
  userId: number,
  relationId: number,
): FamilyGeneticAssessment => {
  const scoped = rows.filter((row) =>
    row.userId === userId && row.relationId === relationId
    && ['遗传性疾病', '健康风险', FAMILY_EARWAX_TRAIT_LOCUS.reportType].includes(row.reportType)
    && Boolean(row.sampleId?.trim()),
  )
  const sampleIds = [...new Set(scoped.map((row) => row.sampleId.trim()))]
  const empty: FamilyGeneticAssessment = {
    status: 'no_usable_report', sampleId: sampleIds[0] ?? '',
    reviewedReportCount: 0, reviewedDiseaseReportCount: 0, reviewedTraitReportCount: 0,
    findings: [], traits: [], release: FAMILY_GENETIC_RULE_RELEASE,
  }
  if (sampleIds.length > 1) return { ...empty, status: 'mixed_samples', sampleId: '' }

  const conditionById = new Map(FAMILY_HISTORY_KNOWLEDGE.map((row) => [row.id, row]))
  const findings = new Map<string, FamilyGeneticFinding>()
  const earwaxCalls = new Set<string>()
  let reviewedReportCount = 0
  let reviewedDiseaseReportCount = 0
  let reviewedTraitReportCount = 0

  for (const row of scoped) {
    const raw = parseReport(row.rawDataJson)
    const visual = object(raw?.visual_report)
    const readable = object(raw?.report_v2)
    if (text(visual?.schema) !== 'VB_VISUAL_REPORT_V3'
      || text(readable?.schema) !== 'VB_READABLE_REPORT_BAND_ONLY_V1'
      || text(raw?.template_name) !== row.reportType
      || text(raw?.name_cn) !== row.indexName
      || !Array.isArray(visual?.variant_table)) continue
    reviewedReportCount += 1
    if (row.reportType === FAMILY_EARWAX_TRAIT_LOCUS.reportType) reviewedTraitReportCount += 1
    else reviewedDiseaseReportCount += 1

    for (const record of visual.variant_table) {
      const variant = object(record)
      if (!variant || variant.qualified !== true) continue
      const gene = text(variant.gene)
      const coordinate = text(variant.coordinate)
      const reference = text(variant.reference_allele).toUpperCase()
      const genotype = text(variant.genotype).toUpperCase()
      const sourceClass = text(variant.source_classification)
      const alleles = /^([ACGT])[/|]([ACGT])$/.exec(genotype)
      if (!alleles) continue

      const traitRule = FAMILY_EARWAX_TRAIT_LOCUS
      if (row.reportType === traitRule.reportType && row.indexName === traitRule.indexName
        && gene === traitRule.gene && text(variant.id) === traitRule.id
        && coordinate === traitRule.coordinate && reference === traitRule.ref
        && [traitRule.ref, traitRule.alt].includes(alleles[1] as 'C' | 'T')
        && [traitRule.ref, traitRule.alt].includes(alleles[2] as 'C' | 'T')) {
        earwaxCalls.add([alleles[1], alleles[2]].sort().join('/'))
      }

      if (!['pathogenic', 'likely pathogenic', 'pathogenic/likely pathogenic'].includes(sourceClass.toLowerCase())) continue

      for (const rule of FAMILY_GENETIC_RULES) {
        if (rule.gene !== gene || rule.coordinate !== coordinate || rule.ref !== reference) continue
        if (![rule.ref, rule.alt].includes(alleles[1]) || ![rule.ref, rule.alt].includes(alleles[2])) continue
        const copies = Number(alleles[1] === rule.alt) + Number(alleles[2] === rule.alt)
        if (copies === 0 || (rule.inheritance === 'autosomal_recessive' && copies !== 2)) continue
        const condition = conditionById.get(rule.conditionId)
        if (!condition || condition.kind !== 'hereditary_disease') continue
        const key = `${rule.conditionId}:${rule.gene}:${rule.coordinate}:${rule.alt}`
        findings.set(key, {
          conditionId: rule.conditionId,
          name: condition.name,
          description: condition.description,
          gene,
          coordinate,
          genotype,
          classification: rule.classification,
          sourceUrl: rule.sourceUrl,
        })
      }
    }
  }

  const traits: FamilyGeneticTrait[] = []
  const earwaxGenotype = [...earwaxCalls][0]
  const earwaxCondition = conditionById.get(FAMILY_EARWAX_TRAIT_LOCUS.conditionId)
  if (earwaxCalls.size === 1 && earwaxCondition?.kind === 'inherited_trait') {
    const dry = earwaxGenotype === 'T/T'
    traits.push({
      conditionId: earwaxCondition.id,
      name: earwaxCondition.name,
      phenotype: dry ? '干性耳垢倾向' : '湿性耳垢倾向',
      explanation: dry
        ? '研究中，与您相同的 ABCC11 基因组合通常对应干性耳垢。'
        : '研究中，与您相同的 ABCC11 基因组合通常对应湿性耳垢。',
      gene: FAMILY_EARWAX_TRAIT_LOCUS.gene,
      coordinate: FAMILY_EARWAX_TRAIT_LOCUS.coordinate,
      genotype: earwaxGenotype,
      sourceUrl: earwaxCondition.sourceUrl,
    })
  }

  return {
    status: reviewedReportCount ? 'ready' : 'no_usable_report',
    sampleId: sampleIds[0] ?? '',
    reviewedReportCount,
    reviewedDiseaseReportCount,
    reviewedTraitReportCount,
    findings: [...findings.values()].sort((a, b) => a.name.localeCompare(b.name, 'zh-CN')),
    traits,
    release: FAMILY_GENETIC_RULE_RELEASE,
  }
}
