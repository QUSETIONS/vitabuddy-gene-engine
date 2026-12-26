export type StrongEvidenceClass = 'pathogenic-high-penetrance' | 'pathogenic-low-penetrance' | 'pathogenic-reduced-penetrance' | 'pathogenic-penetrance-unspecified' | 'risk-allele' | 'trait-association'
export type StrongAssociationSignal = {
  ruleId: string; type: 'disease' | 'carrier' | 'trait' | 'risk-allele'; gene: string; coordinate: string
  effect: string; sourceUrl: string; reportingPriority: number; genotype?: string; qualified?: boolean
  evidenceClass?: StrongEvidenceClass; evidenceCertainty?: 'established' | 'likely' | 'uncertain'; inheritance?: string
  decisionWeight?: number; evidenceLabel?: string; outcomeLabel?: string
}
export type StrongPriorityFinding = StrongAssociationSignal & {
  evidenceClass: StrongEvidenceClass; evidenceCertainty: 'established' | 'likely'; decisionWeight: number
  mandatoryReport: true; aggregationMode: 'independent-rule'; evidenceLabel: string; outcomeLabel: string
}

/** Engineering precedence, not an effect size, penetrance, probability or PGS coefficient. */
export const STRONG_RULE_WEIGHTS = { established: 100, likely: 80, uncertain: 0 } as const
const labels: Record<StrongEvidenceClass, string> = {
  'pathogenic-high-penetrance': '高外显率相关变异',
  'pathogenic-low-penetrance': '低外显率相关变异',
  'pathogenic-reduced-penetrance': '外显率降低相关变异',
  'pathogenic-penetrance-unspecified': '致病相关变异 · 外显率未注明',
  'risk-allele': '风险等位基因', 'trait-association': '明确性状关联',
}
export const buildStrongPriorityFinding = (signal: StrongAssociationSignal): StrongPriorityFinding | null => {
  const evidenceClass = signal.evidenceClass ?? (signal.type === 'trait' ? 'trait-association' : signal.type === 'risk-allele' ? 'risk-allele' : 'pathogenic-penetrance-unspecified')
  const certainty = signal.evidenceCertainty ?? 'established'
  if ((certainty !== 'established' && certainty !== 'likely') || !labels[evidenceClass] || !signal.ruleId || !signal.sourceUrl || !signal.effect.trim()) return null
  if ((signal.type === 'trait') !== (evidenceClass === 'trait-association') || (signal.type === 'risk-allele') !== (evidenceClass === 'risk-allele')) return null
  return { ...signal, evidenceClass, evidenceCertainty: certainty, decisionWeight: STRONG_RULE_WEIGHTS[certainty],
    mandatoryReport: true, aggregationMode: 'independent-rule', evidenceLabel: labels[evidenceClass],
    outcomeLabel: signal.type === 'carrier' ? '携带状态' : signal.type === 'trait' ? '性状倾向' : signal.type === 'risk-allele' ? '易感风险线索' : '疾病相关风险线索' }
}

/** Every matching finding survives; ranking chooses order, never averages away a finding. */
export const resolveStrongPriority = (signals: StrongAssociationSignal[]) => {
  const findings = signals.map(buildStrongPriorityFinding).filter((s): s is StrongPriorityFinding => s !== null)
    .sort((a, b) => b.decisionWeight - a.decisionWeight || a.ruleId.localeCompare(b.ruleId))
  const types = new Set(findings.map(s => s.type))
  const label = types.size !== 1 ? '多类遗传线索' : types.has('carrier') ? '携带线索' : types.has('trait') ? '明确性状线索' : types.has('risk-allele') ? '风险等位基因' : '强关联线索'
  return { findings, label, route: findings.length ? 'priority-rule' as const : 'ordinary-model' as const,
    decisionWeight: findings[0]?.decisionWeight ?? 0, thresholdBypassed: findings.length > 0,
    polygenicScoreHandling: 'preserve-separately' as const }
}
