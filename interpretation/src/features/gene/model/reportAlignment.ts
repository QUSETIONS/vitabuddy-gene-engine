import type { VisualReportDetail } from './visualReportDetail'

// Only used after the source path, name and category have resolved to a catalogue ID.
const arsenic = new Set(['6525e786631741ab333a', '23b78c19e3201f92517f'])
const sleep = new Set(['5058100e5b996b120a59', '89a9ec601d7cc41d5c19', '11e20ed433a9faa286a9'])
export const fastFiber = 'd7578ed65540002f6d1d'
const kinase = new Map([['b7d805ff9239045ec9a6', '日本'], ['72ea06321b2c8dbfb977', '冰岛']])
const reasoning = new Set(['6b74cb44e8d34f7ce6d5', 'f9cbcc0a71719381f55b', 'b2862d00ca306728d1b1'])

export function alignedTitle(item: { id: string; title: string }) {
  const { id, title } = item
  if (arsenic.has(id)) return '尿液中不同形态砷的比例'
  if (kinase.has(id)) return `肌酸激酶水平（${kinase.get(id)}人群研究）`
  if (id === fastFiber) return 'IIx 型快肌纤维与 ACTN3 分型'
  if (id === '84f9b28008c341fc471c' || reasoning.has(id)) return title + '（多基因研究）'
  if (id === '0f56de1ccd3ea5ec1b15') return '基础代谢率'
  if (id === '29426d480276168909b0') return '铁蛋白水平'
  if (id === 'd0342fcbc632cb2152a9') return '香菜喜好'
  if (id === 'eac08278f29bb2995281') return '弓形虫 IgG 抗体阳性倾向'
  if (id === 'ddd8b5e71ba8f7b1fa2d') return '隐球菌病发生倾向（HIV 感染人群）'
  return title
}

const blocks = (...lines: string[]) => lines.map(text => ({ label: '', text, refs: [] }))
const noDirection = (riskMeaning: string) => ({
  band: '无法判断', bandTone: 'unrated' as const, bandLabel: '报告结果', riskMeaning, resultStatus: '',
})

// Resolve the wording, not the stored result. Never infer a concentration, subtype or
// percentage from the direction of a marker count. The original source remains intact.
export function alignResearchDetail(id: string, view: VisualReportDetail, fiberType?: string): VisualReportDetail {
  const unavailable = (message: string) => view.band === '待专项检测'
    ? { riskMeaning: `本次未包含${view.title}的专项检测结果。` }
    : noDirection(message)
  if (arsenic.has(id)) {
    return { ...view,
      introduction: blocks('尿液中的砷有不同形态。这个项目关注无机砷、单甲基砷和二甲基砷各自所占的比例。各成分的占比和尿液中的总砷含量是不同的指标。'),
      ...unavailable('现有记录没有分别给出无机砷、单甲基砷和二甲基砷的结果，无法判断哪一种占比偏高或偏低。') }
  }
  if (sleep.has(id)) {
    return { ...view,
      introduction: blocks('夜间睡眠有几个不同的特点：几点入睡、睡了多久，以及睡眠是否连续。睡眠总时长和深睡时长也需要分开看。'),
      ...unavailable('这项记录同时涉及入睡时间、睡眠时长和睡眠质量，无法单独判断您的深睡时长或缺觉后的耐受程度。') }
  }
  if (id === fastFiber) {
    const result = fiberType
      ? { band: '已分型', bandTone: 'unrated' as const, bandLabel: 'ACTN3', resultStatus: '',
          riskMeaning: `您的 ACTN3 分型为 ${fiberType} 型。仅凭这一结果无法确定 IIx 型快肌纤维在您肌肉中的比例。` }
      : unavailable('本次没有可判读的 ACTN3 分型，无法判断您的 IIx 型快肌纤维比例。')
    return { ...view, ...result,
      introduction: blocks('IIx 型快肌纤维能快速收缩。研究比较了不同 ACTN3 分型人群的肌纤维组成。本项展示分型，个人的肌纤维比例需要另外测量。'),
      actions: view.actions.map((action, i) => i ? action : { ...action, title: '记录短时发力的实际表现',
        text: '比较短跑或起跳表现时，尽量使用相同的距离、场地和测量方式。用几次实际表现安排练习，不要把分型当成肌纤维百分比。' }) }
  }
  const cohort = kinase.get(id)
  if (cohort) {
    const introduction = blocks(`这项${cohort}人群研究关注血液中的肌酸激酶（CK）水平，并未单独报告某一种同工酶。两项肌酸激酶研究使用的位点不同，结果分别展示。`)
    if (!['低档', '中档', '高档'].includes(view.band) || view.riskMeaning.includes('无法判断')) {
      return { ...view, introduction, ...unavailable(`本次没有足够的记录来判断${cohort}人群研究对应的肌酸激酶结果。`) }
    }
    return { ...view, introduction, bandLabel: '研究分档',
      riskMeaning: `在${cohort}人群研究对应的肌酸激酶项目中，您的结果为${view.band}。这一档位不代表血液中 CK 的实测值，也不能用来判断 CK-MB 水平。` }
  }
  if (view.band === '中档' && view.title === '即时回报偏好' && view.riskMeaning.includes('介于两者之间')) {
    return { ...view, riskMeaning: '从基因看，您在立即得到回报和等待更大回报之间没有明显偏好。' }
  }
  if (view.band === '中档' && ['尽责性','外向性','经验开放性（多基因研究）','宜人性','作息偏晚倾向'].includes(view.title) &&
      view.riskMeaning.includes('介于两者之间')) {
    const riskMeaning = view.title === '作息偏晚倾向'
      ? '从基因看，您的作息介于早睡早起和晚睡晚起之间。'
      : `从基因看，您的${view.title.replace('（多基因研究）', '')}处于中等水平。`
    return { ...view, riskMeaning }
  }
  if (view.title === '咖啡因诱发失眠') {
    return { ...view, riskMeaning: view.riskMeaning.replace('您咖啡、茶等含咖啡因的饮品可能诱发失眠', '您饮用咖啡、茶等含咖啡因的饮品后出现失眠') }
  }
  return view
}
