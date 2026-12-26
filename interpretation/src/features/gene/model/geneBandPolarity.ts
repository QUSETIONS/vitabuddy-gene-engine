// Source rows named for the opposite pole of their display title carry a mirrored band,
// e.g. 抗暴力行为能力 is high when 攻击性倾向 is low on the same loci and weights.
// Listed by hand after comparing each band with its own score position; never infer from names.
const MIRRORED_ITEM_IDS = new Set([
  '3bfaf10d5c054e6ea0cf', 'cb595eb1953546352f3c', 'e414e894da50a4666ee6', '5dd8cfc7280261da697f', 'e82272a828ada9ead07a',
  '7a914423e59c15c82917', '3d3349ece087392eba22', '885f2bf95d5a2aa21f47', 'e496592e9e8e26170cde', 'c76a0ad79ae2684b83de',
  '0ae4c7f8b5c2010727e7', '9b53623638fa792628a3', 'd69eea9cbc3f67580731', 'd74428b354e4910b1995',
  'eb8c1a6395c122df76a1', '9d92421abd7e5f87d05b', '2417190cc3db578b6815', 'bafb8954543ff9360f97', '2ab6c102099ed39ca57b',
  '0eb2d2a432e563fdaa76', '91c6344dc956ed9019b4', '5c9fe21239c83c5cb2c2', '79a46a1d444168346ac6', '7c6db471c8ce2891eb89', '2048aa3020ade0a8e811', '77cbaa710cd9d54c584c', '56e72b621ac3e9aae732',
])
const scorePosition = (rawDataJson?: string | null): number | null => {
  try {
    const raw = JSON.parse(rawDataJson ?? '')
    const stored = raw?.display_loci?.score_position
    const rows = raw?.full_variant_evidence?.rows
    if (!Array.isArray(rows)) return typeof stored === 'number' ? stored : null
    let score = 0, low = 0, high = 0
    for (const row of rows) {
      const weight = Number(row.source_weight), dose = Number(row.observed_dose)
      if (row.source_weight === '' || row.observed_dose === '' || !Number.isFinite(weight) || !Number.isFinite(dose)) continue
      score += weight * dose
      low += Math.min(0, 2 * weight)
      high += Math.max(0, 2 * weight)
    }
    return high > low ? (score - low) / (high - low) : null
  } catch {
    return null
  }
}

/**
 * Band for the title's direction. The source reports 100 minus its index, cut at 50 and 70, so a reported
 * high or middle band always means a low source index; only a reported low band needs the member's own score.
 */
export const alignedBand = (itemId: string | undefined, band: string, rawDataJson?: string | null): string => {
  if (!itemId || !MIRRORED_ITEM_IDS.has(itemId)) return band
  if (band === '高档' || band === '中档') return '低档'
  if (band !== '低档') return band
  const position = scorePosition(rawDataJson)
  return position !== null && position >= 0.7 ? '高档' : '中档'
}
