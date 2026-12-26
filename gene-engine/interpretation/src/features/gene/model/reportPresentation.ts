import type { VisualReportDetail } from './visualReportDetail'
import { hasResultDirection } from './geneAssociationDecision'

// This layer only translates validated catalogue results. Do not edit a source score or genotype.
export function presentReportResult(view: VisualReportDetail, id?: string): VisualReportDetail {
  if (!id) return view
  if (id === 'd0342fcbc632cb2152a9') return { ...view, title: '香菜喜好', originalTitle: null }
  if (!['低档', '中档', '高档'].includes(view.band)) return view

  if (!hasResultDirection(id)) {
    return { ...view, band: '无法判断', bandTone: 'unrated', bandLabel: '报告结果',
      riskMeaning: id === '502339e62311e28475bb' ? '目前还无法判断您的左手中指指纹类型。' : view.riskMeaning }
  }

  // The source axes describe the taste threshold, not sensitivity. Retain the selected sentence.
  if (id === '7d004ad5204c0d6e81fc' || id === '85ee521171caa391d5bd') {
    const band = view.band === '低档' ? '高档' : view.band === '高档' ? '低档' : '中档'
    return { ...view, band, bandLabel: '味觉敏感度',
      bandTone: band === '高档' ? 'high' : band === '低档' ? 'low' : 'medium' }
  }

  if (id === 'e046ca658a3abad29be3') {
    const dry = view.riskMeaning.includes('偏干')
    const wet = view.riskMeaning.includes('偏湿')
    if (dry !== wet) return { ...view, band: dry ? '偏干' : '偏湿', bandLabel: '耳垢类型', bandTone: 'unrated' }
  }

  // ABCC11 copy distinguishes two outcomes, not three symmetric levels.
  if (id === '726361243fd431381da1') {
    const meaning = view.riskMeaning
    const light = meaning === '您的腋下体味较轻。' || meaning.endsWith('体味较明显的遗传倾向相对较低。')
    const noticeable = meaning === '您的腋下体味较明显。' || meaning.endsWith('体味较明显的遗传倾向相对较高。')
    if (light || noticeable) {
      const band = light ? '较轻' : '较明显'
      return { ...view, band, bandLabel: '体味倾向', bandTone: 'unrated',
        riskMeaning: '从基因看，您的腋下体味可能' + band + '。' }
    }
  }
  return view
}
