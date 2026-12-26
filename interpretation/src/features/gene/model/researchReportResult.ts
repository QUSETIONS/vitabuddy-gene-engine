import type { BioReportResult } from '../api/gene'

const tiers = {
  VB_RESEARCH_LOW: { label: '低档', color: '#20815f' },
  VB_RESEARCH_MID: { label: '中档', color: '#9c6500' },
  VB_RESEARCH_HIGH: { label: '高档', color: '#c53c3c' },
  VB_RESEARCH_NONE: { label: '无法判断', color: '#64748b' },
  VB_RESEARCH_SPECIAL: { label: '待专项检测', color: '#64748b' },
}
const own = (value: object, key: string) => Object.prototype.hasOwnProperty.call(value, key)
const object = (x: unknown): Record<string, unknown> | null =>
  x && typeof x === 'object' && !Array.isArray(x) ? x as Record<string, unknown> : null
const count = (x: unknown): x is number => typeof x === 'number' && Number.isSafeInteger(x) && x >= 0

type ResearchRow = Pick<BioReportResult, 'level'> & Partial<Pick<BioReportResult, 'id' | 'indexId' | 'indexName' | 'reportType' | 'sampleId'>>
const positivePair = (x: unknown): x is [number, number] =>
  Array.isArray(x) && x.length === 2 && x.every(v => count(v) && v > 0)

// The old research sentinel remains the transport type, including in the pair index.
// Only accept a bound, completed normal-range call; missing evidence is never a negative.
function readHtt(row: ResearchRow, raw: Record<string, unknown> | null) {
  if (row.level !== 'VB_RESEARCH_SPECIAL' || row.reportType !== '遗传性疾病' ||
      row.indexName !== '亨廷顿舞蹈症' || row.indexId !== '遗传性疾病#/genetic_disorder/categories/0/traits/4' ||
      !row.sampleId || !/^VB_RESEARCH_20261207_R1_(A|B|C1|C2)$/.test(row.sampleId) ||
      !count(row.id) || !row.id || raw?.research_preview !== true) return
  const band = object(raw.research_band_v1)
  const call = object(raw.research_htt_v1)
  if (band?.reason !== 'dedicated_repeat_call' || band.band !== null || band.used !== 0 || band.listed !== 2 ||
      call?.schema !== 'VB_RESEARCH_HTT_V1' || call.sample !== row.sampleId || call.project !== row.indexId ||
      call.item !== row.id || call.status !== 'computed' || call.classification !== 'normal_range') return
  const detail = object(call.detail)
  if (detail?.method !== 'ExpansionHunter v5.0.0' || detail.reference !== 'GRCh38' ||
      detail.region !== 'chr4:3074876-3074933' || detail.repeat_unit !== 'CAG') return
  const { repeat_counts: repeats, confidence_intervals: intervals, coverage, spanning_reads, anchor_templates: anchors } = detail
  if (!positivePair(repeats) || !positivePair(spanning_reads) || !positivePair(anchors) ||
      typeof coverage !== 'number' || !Number.isFinite(coverage) || coverage < 10 ||
      !Array.isArray(intervals) || intervals.length !== 2 || !repeats.every((n, i) => {
        const range = intervals[i]
        return positivePair(range) && range[0] <= n && n <= range[1] && range[1] <= 26
      })) return
  const weak = repeats.filter((_, i) => anchors[i] === 1)
  return {
    counts: [...repeats].sort((a, b) => a - b).join(' / ') + ' 次',
    note: weak.length ? weak.join('、') + ' 次的结果仅有一个完整匹配两侧序列的片段支持，证据较弱，建议复核。' : '',
  }
}

export function readResearchResult(row: ResearchRow, source: unknown) {
  const raw = object(source)
  const level = row.level as keyof typeof tiers
  const isOldResearch = row.level === 'VB_RESEARCH_FULL' || row.level === 'VB_RESEARCH_PARTIAL'
  if (!own(tiers, level) && !isOldResearch && raw?.research_preview !== true) return null
  const htt = readHtt(row, raw)
  if (htt) {
    const conclusion = '根据本次测序数据估计，您的 HTT 基因 CAG 重复次数在正常范围内。'
    return { htt, label: '正常范围（研究估计）', field: '报告结果', color: '#64748b',
      coverage: 'CAG 重复次数：' + htt.counts, conclusion, description: 'HTT CAG 重复次数：正常范围（研究估计）' }
  }
  const payload = object(raw?.research_band_v1)
  const { label, color } = own(tiers, level) ? tiers[level] : { label: '档位待更新', color: '#64748b' }
  const used = payload?.used
  const listed = payload?.listed
  const coverage = count(used) && count(listed) && used <= listed && listed > 0
    ? `纳入位点：${used} / ${listed}` : ''
  const conclusion = label === '待专项检测' ? '本项需要专项检测，本次报告未包含这项结果。'
    : label === '无法判断' ? (payload?.reason === 'reference_or_quality' ? '本项位点记录未满足判读要求。' : '没有符合本项目判读要求的位点。')
    : label === '档位待更新' ? '此处尚未载入原报告档位。' : `本项目为${label}。`
  const field = ['高档', '中档', '低档'].includes(label) ? '报告档位' : '报告结果'
  return { htt, label, field, coverage, conclusion, color, description: [label, conclusion, coverage].filter(Boolean).join('；') }
}
