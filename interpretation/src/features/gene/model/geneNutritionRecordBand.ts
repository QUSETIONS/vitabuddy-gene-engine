import rules from './geneNutritionRecordRules.json'

type Json = Record<string, any>
export type NutritionRecordBand = {
  band: string; called: number; copies: number | null; headline: string; meaning: string
  ruleVersion: string; basis: string
  rules: Array<{ band: string; minimum: number; maximum: number; meaning: string }>
}
const bands = ['低档', '中档', '高档']
const classify = (copies: number, called: number) =>
  100 * copies < 50 * (2 * called) ? bands[0] : 100 * copies < 70 * (2 * called) ? bands[1] : bands[2]
const rangeText = (lo: number, hi: number) => lo === hi ? `${lo}份` : `${lo}～${hi}份`

/** Source-count explanations only: never converts an allele count into a nutrient measurement. */
export const nutritionRecordBand = (raw: Json): NutritionRecordBand | undefined => {
  const id = raw.canonical_item_id ?? raw.trait_id
  const rule = rules.items.find(item => item.id === id)
  if (!rule || raw.name_cn !== rule.name || raw.template_name !== '营养代谢'
    || raw.source_model !== rule.model
    || (raw.report?.model_detail?.kind !== undefined && raw.report.model_detail.kind !== rule.kind)) return undefined
  const sourceHash = raw.report?.model_detail?.metadata?.source_sha256
  if (sourceHash && sourceHash !== rule.sourceSha256) return undefined
  const rawBand = raw.report_v2?.score_band
  const originalBand = rawBand === '暂不评级'
    && raw.report_v2?.display_band_rule === 'SOURCE_RULE_ONLY_NO_VALIDATED_PERSONAL_PHENOTYPE'
    ? raw.report_v2?.source_score_band : rawBand
  if (!bands.includes(originalBand)) return undefined
  const summary = raw.visual_report?.variant_summary
  if (!Array.isArray(summary)) return undefined
  const matches = summary.map(v => String(v?.text ?? '').match(/在(\d+)个有完整检测结果的位置中[，,]\s*(\d+)个与参考DNA不同/)).filter(Boolean)
  if (matches.length !== 1) return undefined
  const called = Number(matches[0]![1]), differences = Number(matches[0]![2])
  if (!Number.isSafeInteger(called) || called < 1 || called > 10000 || differences > called) return undefined
  const rows = raw.visual_report?.variant_table
  if (!Array.isArray(rows) || rows.length < 1 || rows.length > called) return undefined
  const unique = new Set<string>()
  let copies = 0, visibleDifferences = 0
  for (const row of rows) {
    const expected = rule.loci.find(locus => locus.id === row?.id)
    if (!expected || unique.has(row.id) || row.qualified !== true || row.coordinate !== expected.coordinate
      || row.reference_allele !== expected.reference || typeof row.genotype !== 'string') return undefined
    unique.add(row.id)
    const alleles = row.genotype.toUpperCase().split('/')
    const count = String(row.interpretation ?? '').match(/^指定([ACGT])版本([012])份；按本项来源规则计入$/)
    if (alleles.length !== 2 || alleles.some((a: string) => !/^[ACGT]$/.test(a))
      || !count || count[1] !== expected.specified) return undefined
    const actual = alleles.filter((a: string) => a === expected.specified).length
    if (actual !== Number(count[2])) return undefined
    copies += actual
    if (alleles.some((a: string) => a !== expected.reference)) visibleDifferences++
  }
  if (visibleDifferences > differences || differences > visibleDifferences + called - rows.length) return undefined
  const definitions = bands.map(band => {
    const minimum = band === bands[0] ? 0 : Math.ceil((band === bands[1] ? 50 : 70) * 2 * called / 100)
    const maximum = band === bands[0] ? Math.ceil(50 * 2 * called / 100) - 1
      : band === bands[1] ? Math.ceil(70 * 2 * called / 100) - 1 : 2 * called
    return { band, minimum, maximum, meaning: `这意味着：在本项${called}个已测清位点中，指定版本合计${rangeText(minimum, maximum)}。` }
  })
  const selected = definitions.find(d => d.band === originalBand)!
  // A selected band must remain possible for the undisplayed calls; partial tables never become full totals.
  if (copies > selected.maximum || copies + 2 * (called - rows.length) < selected.minimum) return undefined
  const complete = rows.length === called
  if (complete && classify(copies, called) !== originalBand) return undefined
  return {
    band: originalBand, called, copies: complete ? copies : null, ruleVersion: rules.ruleVersion,
    headline: `${rule.title}的原始记录分档为${originalBand}。`,
    meaning: complete ? `这意味着：本次${called}个已测清位点中，共记录了${copies}份本项指定版本。`
      : `${selected.meaning}当前重点表展示${rows.length}个位点，完整计数以原始记录为准。`,
    rules: definitions,
    basis: '原规则按指定版本份数占已测清位点两份DNA的比例分档：低于50%为低档，50%至不足70%为中档，70%及以上为高档。分档对象是遗传记录数量；身体表现见上方逐项解释。',
  }
}
