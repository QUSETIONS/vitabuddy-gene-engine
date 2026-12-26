import type { BioReportResult } from '../api/gene'
import type { VisualReportDetail } from './visualReportDetail'

const object = (x: unknown): Record<string, unknown> | null =>
  x && typeof x === 'object' && !Array.isArray(x) ? x as Record<string, unknown> : null
const str = (x: unknown) => typeof x === 'string' ? x.trim() : ''
const allele = (x: unknown) => /^[ACGT]+$/.test(str(x)) ? str(x) : ''

export function readResearchLoci(row: BioReportResult, raw: unknown) {
  const data = object(object(raw)?.research_loci_v1)
  if (data?.schema !== 'VB_RESEARCH_LOCI_V1' || data.project !== row.indexId ||
      data.template !== row.reportType || data.sample !== row.sampleId ||
      !Array.isArray(data.rows) || data.rows.length > 3) return null
  const variants: VisualReportDetail['variants'] = []
  const seen = new Set<string>()
  for (const entry of data.rows) {
    const v = object(entry), coordinate = str(v?.coordinate), id = str(v?.id)
    if (!v || !/^chr(?:[1-9]|1[0-9]|2[0-2]|X):[1-9]\d*$/.test(coordinate) || seen.has(coordinate)) return null
    seen.add(coordinate)
    const parts = str(v.genotype).split(/[/|]/)
    const available = v.qualified === true && [1, 2].includes(parts.length) && parts.every(x => Boolean(allele(x)))
    const genotype = available ? str(v.genotype) : '未读出'
    const zygosity = !available ? '未判定' : parts.length === 1 ? '单等位记录' : parts[0] === parts[1] ? '纯合' : '杂合'
    const effect = allele(v.effect_allele)
    variants.push({
      gene: str(v.gene) || '未注释', locus: id || coordinate, coordinate,
      genotype, zygosity, interpretation: '',
      effect: effect ? `来源标注的关联等位基因：${effect}` : '原记录未注明',
      sourceUrl: /^https:\/\//.test(str(v.source_url)) ? str(v.source_url) : '',
    })
  }
  const listed = Number.isSafeInteger(data.listed) && Number(data.listed) >= variants.length ? Number(data.listed) : null
  return { variants, listed }
}
