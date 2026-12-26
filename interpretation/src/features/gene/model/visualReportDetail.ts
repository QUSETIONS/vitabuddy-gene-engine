import type { GeneAssociationDecision } from './geneAssociationDecision'
import { geneLocusStatus as locusStatus, getGeneDisplayLoci, getGeneVariantEvidence, type StrongAssociationSignal } from './geneAssociationEvidence'
import type { NutritionRecordBand } from './geneNutritionRecordBand'
import { formatGeneConsequence } from './geneReportConsequence'
import { cleanGeneName, hereditaryLocusEffect, locusSections, type LocusTable } from './geneTemplateLocusText'
import type { BioReportResult } from '@/api/gene'
import { getBioReportDisplayTitle } from './bioReportDisplayFields'
import { getReaderCopy, getReaderResult, getReaderCategoryTitle } from './geneReportReader'

type JsonObject = Record<string, unknown>
type Reference = { id: string; title: string; url: string }
type TextBlock = { label: string; text: string; refs: Reference[] }

// Approved report-wide wording; item-specific limits remain in disclaimer_blocks.
export const VISUAL_REPORT_DISCLAIMERS = [
  { title: '报告用途', text: '这份报告用于了解基因与健康的关系，不用于诊断，也不能证明目前患病或排除疾病。' },
  { title: '命中的含义', text: '命中说明您带有与参考序列不同的碱基，不等于风险升高，也不等于致病；位点是否致病要结合具体变异和疾病判断。' },
  { title: '如何理解结果', text: '结果说的是基因方面的倾向，不是目前的身体状况。倾向低不代表不会发生，倾向高也不代表已经发生。' },
  { title: '检测范围', text: '检测只覆盖已知的部分位点，没有读出的位点不当作正常。年龄、生活方式和家族史同样会影响结果。' },
  { title: '就医与用药', text: '用药请遵医嘱。不要仅凭这份报告开始、停用或调整药物；如有不适或疑问，请咨询医生。' },
]
/** Terms that actually appear in the locus tables. */
const LOCUS_TABLE_TERMS: TextBlock[] = [
  { label: '位点', text: 'DNA 上的一个具体位置，通常用 rs 开头的编号表示。', refs: [] },
  { label: '碱基突变情况', text: '箭头前是参考碱基，箭头后是这个位置可能出现的另一个碱基。', refs: [] },
  { label: '命中', text: '您带有这个变化，有 1 份或 2 份都算命中，不等于风险升高。', refs: [] },
  { label: '未命中', text: '您两份都是参考碱基，没有带这个变化。', refs: [] },
  { label: '未读出', text: '这个位置没有测出可靠结果，不当作正常。', refs: [] },
]
/** Internal review notes stay in the data; members only see the fuller wording of their result. */
export const visibleReportNotes = <T extends { label: string }>(notes: T[]): T[] => notes.filter(note => note.label === '结果补充说明')
const INTRO_GENE = /(?<![A-Za-z0-9-])[A-Z][A-Z0-9]*\d[A-Z0-9]*(?![A-Za-z0-9])|(?<![A-Za-z0-9-])[A-Z]{3,}(?![A-Za-z0-9])/g
const NOT_GENES = new Set(['DNA', 'RNA', 'BMI', 'MRI', 'HIV', 'PSA', 'GWAS', 'LDL', 'HDL', 'ATP', 'SNP', 'CAG', 'PM2', 'UVA', 'UVB', 'FEV1', 'TEWL'])
/** Emphasis for the introduction: the project name once, and each gene name the first time it appears. */
export const introParts = (value: string, title: string): Array<{ text: string; strong: boolean }> => {
  const marks: Array<[number, number]> = []
  const start = title ? value.indexOf(title) : -1
  if (start >= 0) marks.push([start, start + title.length])
  const seen = new Set<string>()
  for (const match of value.matchAll(INTRO_GENE)) {
    if (NOT_GENES.has(match[0]) || seen.has(match[0])) continue
    seen.add(match[0])
    const from = match.index ?? 0
    if (!marks.some(([a, b]) => from < b && from + match[0].length > a)) marks.push([from, from + match[0].length])
  }
  marks.sort((x, y) => x[0] - y[0])
  const parts: Array<{ text: string; strong: boolean }> = []
  let at = 0
  for (const [a, b] of marks) {
    if (a > at) parts.push({ text: value.slice(at, a), strong: false })
    parts.push({ text: value.slice(a, b), strong: true })
    at = b
  }
  if (at < value.length) parts.push({ text: value.slice(at), strong: false })
  return parts
}
/** Source advice was written with internal scoring terms. */
const plainActionText = (value: string): string => value
  .replace(/(?:本页|本项基因|本项|特质|遗传|基因|研究)?档位/g, '基因结果').replace(/来源研究关注/g, '研究关注').replace(/来源研究/g, '研究')
  .replace(/本页/g, '这份结果').replace(/本项/g, '这一项').replace(/已纳入|纳入/g, '检测的')


export type VisualReportDetail = {
  associationDecision?: GeneAssociationDecision
  strongSignals?: StrongAssociationSignal[]
  variantDetailsComplete?: boolean
  assessmentTemplatePreview?: boolean
  assessmentTemplates?: Array<{ level: string; headline: string; explanation: string }>
  recordBand?: NutritionRecordBand
  title: string
  originalTitle: string | null
  reportType: string
  sampleAlias: string
  band: string
  bandTone: 'low' | 'medium' | 'high' | 'unrated'
  bandLabel: string
  showBand: boolean
  introHeading: string
  actionsHeading: string
  illustration: string
  illustrationAlt: string
  introduction: TextBlock[]
  variantSummary: TextBlock[]
  reviewPanel?: import('./reviewLoci').ReviewPanel
  locusTables?: LocusTable[]
  variants: Array<{
    gene: string
    locus: string
    coordinate: string
    genotype: string
    zygosity: string
    interpretation: string
    effect: string
    sourceUrl: string
  }>
  tableNote: string
  variantEmptyText: string
  unknownResultCount: number
  glossary: TextBlock[]
  headlineBeforeBand: string
  headlineAfterBand: string
  riskMeaning: string
  resultBasis: string
  resultStatus: string
  riskRefs: Reference[]
  actions: Array<{ title: string; text: string; icon: string; medicalReferenceOnly: boolean; refs: Reference[] }>
  disclaimers: TextBlock[]
  references: Reference[]
}

const object = (value: unknown): JsonObject | null =>
  value && typeof value === 'object' && !Array.isArray(value) ? value as JsonObject : null

const text = (value: unknown): string => typeof value === 'string' ? value.trim() : ''

const records = (value: unknown): JsonObject[] =>
  Array.isArray(value) ? value.map(object).filter((row): row is JsonObject => row !== null) : []

const ILLUSTRATIONS = new Set([
  'template-ancestry', 'template-exposure', 'template-food', 'template-health',
  'template-infection', 'template-inherited', 'template-laboratory',
  'template-lifestyle', 'template-medicine', 'template-metabolism',
  'template-mind', 'template-research', 'template-skin', 'template-sport',
  'template-tendency', 'template-traits',
])

const actionIcon = (name: unknown): string => {
  const icon = text(name)
  return `/pagesGene/static/visual-report/${['salad', 'pill', 'stethoscope'].includes(icon) ? icon : 'salad'}.png`
}

const illustrationPath = (value: unknown): string => {
  const match = /^report_assets\/(template-[a-z-]+)\.png$/.exec(text(value))
  return match && ILLUSTRATIONS.has(match[1])
    ? `/pagesGene/static/visual-report/${match[1]}.webp`
    : ''
}

const sourceUrlTitle = (url: string): string => {
  const match = /^https:\/\/([^/?#]+)(?:\/([^?#]*))?/.exec(url)
  if (!match) return '来源资料'
  const host = match[1].replace(/^www\./, '')
  const path = (match[2] || '').split('/').filter(Boolean).slice(-2).join('/')
  return path ? `${host} · ${path}` : host
}

// The source titles of these research items are broader than the measured endpoint.
// Describe the endpoint directly in the article instead of repeating caveats.
const RESEARCH_INTRO: Record<string, [string, string]> = {
  足弓高度: ['足弓是脚掌内侧自然形成的弧度；脚型还会受到体重、鞋履和活动习惯影响。', '来源研究记录了参与者的扁平足情况，并比较相关遗传位点。'],
  包皮过长: ['包皮长度、翻开情况和有无炎症是不同的观察内容。', '来源研究合并记录了包皮冗长、包茎和硬化性苔藓等表现，并比较相关遗传位点。'],
  脊柱侧弯遗传倾向: ['青少年特发性脊柱侧弯是生长期出现的脊柱侧向弯曲。', '来源研究比较了青少年特发性脊柱侧弯与遗传位点之间的关联。'],
  恐音症: ['有些人听到咀嚼等特定声音时会产生强烈烦躁或愤怒。', '来源研究记录参与者听到他人进食或咀嚼声音时的情绪反应，并比较相关遗传位点。'],
  晕动症严重程度: ['晕动症可在乘车、乘船等过程中引起恶心、头晕或不适。', '来源研究记录人群的晕车等晕动症易感表现；每次发作的程度还与路况和当时身体状态有关。'],
  '痛感缺失/极度敏感': ['疼痛强度通常由本人在具体时点给出评分，可能随疾病、受伤和时间变化。', '来源研究比较了参与者的疼痛强度评分及相关遗传位点。'],
  软组织修复能力: ['PCOLCE2参与胶原蛋白的加工，与软组织结构的形成有关。', '来源研究测量了PCOLCE2蛋白水平，并比较相关遗传位点。'],
  'DNA 修复能力': ['RAD51参与DNA双链断裂后的同源重组修复。', '来源研究测量了RAD51蛋白水平，并比较相关遗传位点。'],
  细胞凋亡效率: ['TRAIL参与向细胞传递凋亡信号。', '来源研究测量了TRAIL蛋白水平，并比较相关遗传位点。'],
  冷敏感性: ['冷痛阈值描述人在受控降温刺激中何时开始感到疼痛。', '来源研究测量了实验条件下的冷痛阈值，并比较相关遗传位点。'],
  '手速/点击反应频率': ['反应时间是接收信号后到做出指定动作所经过的时间。', '来源研究记录参与者的反应时间，并比较相关遗传位点。'],
  香菜厌恶: ['香菜喜好是对香菜气味和味道的主观评价，也受烹调方式和饮食经历影响。', '来源研究记录参与者喜欢香菜的程度，并比较相关遗传位点。'],
  吃完芦笋后的尿液气味感知: ['吃芦笋后可能出现特殊尿液气味；是否产生气味与能否闻到气味属于不同环节。', '来源研究关注对芦笋相关尿液气味的感知差异，特别是闻不到该气味的情况。'],
  '酒精代谢后的“宿醉”严重度': ['饮酒后的不适与摄入量、乙醛代谢、睡眠和身体状态有关。', '本项记录ALDH2指定DNA版本的份数，来源研究讨论的是基因型与宿醉易感性的关联。'],
  '嗜甜症/嗜盐症': ['甜食喜好是对甜味食物的主观偏好，实际选择还受到饮食习惯和食物环境影响。', '本次来源指标为甜食喜好，相关位点用于展示甜食偏好的研究线索。'],
  对特定香水成分的嗅盲: ['不同人闻到同一种气味时感受到的强度可能不同。佳乐麝香是一种特定麝香香料成分。', '来源研究考察OR4D6相关位点与佳乐麝香气味强度感知的关联。'],
  长寿老人的共性基因图谱: ['寿命受健康状况、环境和生活经历等多种因素影响。', '来源研究分析人群寿命与遗传位点的统计关联。'],
  低氧耐受: ['低氧耐受涉及呼吸、循环和长期适应等多种生理过程。', '来源研究在巴瑶族潜水人群中观察PDE10A附近变异与脾脏大小的关联。'],
}

const conciseIntroduction = (blocks: TextBlock[], sourceTitle: string, title: string): TextBlock[] => {
  if (sourceTitle === '味觉地图差异' && blocks.length >= 2) {
    return [
      { ...blocks[0], text: '不同人对甜、咸、酸、苦、鲜的感受会有差异。本项目关注与味觉感受有关的遗传线索。' },
      { ...blocks[1], text: '来源研究记录了超重或肥胖且有代谢综合征的老年参与者的味觉总分，其中包括苯硫脲感知。' },
    ]
  }
  if (sourceTitle === '注意任务表现' && blocks.length >= 2) {
    return [
      { ...blocks[0], text: '注意任务表现描述人在特定任务中维持注意并作出反应的情况。' },
      { ...blocks[1], text: '来源研究记录参与者完成注意任务时的观察或测量结果，并比较人群差异。' },
    ]
  }
  const researchIntro = RESEARCH_INTRO[sourceTitle]
  if (researchIntro && blocks.length >= 2) {
    return [{ ...blocks[0], text: researchIntro[0] }, { ...blocks[1], text: researchIntro[1] }]
  }
  return blocks.map((block) => {
    const original = block.text
    const readerText = original
      .replace(/^本页只整理与(.+?)有关的已纳入遗传位点；实际数值仍需查看化验单，不把遗传档位写成异常检验结果。$/, '来源研究比较了$1相关指标与遗传位点的关联。')
      .replace(/^本页统计与(.+?)相关的已纳入位点，没有对本人进行问卷、行为任务或心理测评。$/, '来源研究比较了$1相关表现与遗传位点的关联。')
      .replace(/^本页显示与(.+?)相关的已纳入遗传位点，没有直接观察本人的外观、行为或任务表现。$/, '来源研究比较了$1相关表现与遗传位点的关联。')
      .replace(/^本页显示与(.+?)相关的已纳入遗传位点，没有直接测出本人的相应生理或化验数值。$/, '来源研究比较了$1相关指标与遗传位点的关联。')
      .replace(/^本页只计算与(.+?)相关的已纳入位点，没有测量本人的实际体能、训练反应或化验数值。$/, '来源研究比较了$1相关指标与遗传位点的关联。')
      .replace(/^本页只计算与(.+?)相关的已纳入位点，没有记录本人的饮食摄入或体重变化。$/, '来源研究比较了$1相关表现与遗传位点的关联。')
      .replace(/^本页只计算与(.+?)相关的已纳入位点，没有检查本人是否已有损伤。$/, '来源研究比较了$1相关表现与遗传位点的关联。')
      .replace(/^本页展示与(.+?)有关的已纳入位点，没有检测本人是否感染或患病。$/, '来源研究比较了$1相关表现与遗传位点的关联。')
      .replace(/^本页展示与(.+?)有关的已纳入位点，没有测量本人的抗体或免疫蛋白水平。$/, '来源研究比较了$1相关免疫指标与遗传位点的关联。')
      .replace(/^本页整理与(.+?)有关的已纳入位点，没有测定实际接触剂量或确认本人出现损伤。$/, '来源研究比较了$1相关反应与遗传位点的关联。')
      .replace(/^本页只显示与(.+?)相关的已纳入位点；没有读取本人的实际接触、摄入或运动记录。$/, '来源研究比较了$1相关表现与遗传位点的关联。')
      .replace(/^这里问的是对(.+?)这种饮品的主观喜爱，不是喝下去后的过敏或耐受反应。$/, '本项研究对$1的主观喜好。')
      .replace(/^来源研究询问参加者对(.+?)的喜好，本页只展示相关位点的研究档位，不判断食物风险、过敏或营养缺乏。$/, '来源研究询问参与者对$1的喜好；本页展示相关位点的计分档位。')
      .replace('来源关注这一类药物相关肝损伤的遗传位点，不是本人发生肝损伤的概率。', '来源研究记录这一类药物相关肝损伤的遗传位点；本页展示相关计分。')
      .replace('来源研究哮喘患者吸入治疗后的肺功能变化，不是本人是否患哮喘。', '来源研究记录哮喘患者吸入治疗后的肺功能变化；本页展示相关位点。')
      .replace('来源研究这一类药物使用后出现咳嗽的相关位点，不是降压疗效。', '来源研究记录这一类药物使用后出现咳嗽的相关位点；本页展示相关计分。')
      .replace('来源研究糖皮质激素相关肾上腺抑制，不是本人皮肤变薄或骨质疏松风险。', '来源研究记录糖皮质激素相关肾上腺抑制；本页展示相关位点。')
      .replace(/^来源关注这一类药物的治疗反应，没有单独验证本人使用(.+?)的效果。$/, '来源研究考察这一类药物的治疗反应，其中包括$1。')
      .replace('本页只有药物代谢相关位点规则，没有测本人胃酸变化或药物暴露。', '来源研究分析了药物代谢与相关遗传位点。')
      .replace('来源研究精神分裂症患者的药物治疗反应，没有测试本人用药效果。', '来源研究记录精神分裂症患者的药物治疗反应。')
      .replace('本页关注身体如何代谢药物，不判断本人是否患有这些疾病。', '来源研究分析了舍曲林代谢与相关遗传位点。')
      .replace('具体判断应看实际皮损和病程，不能由鼻部外观或基因结果直接确定。', '常见表现及触发因素会随病程变化。')
      .replace('基因结果有助于查找原因，但听力检查才用于确定实际听力及是否需要干预。', '听力检查用于评估听力程度及干预需要。')
      .replace('本报告位点清单主要涉及EPCAM相关情况，并未覆盖先天性腹泻的全部原因。', '相关遗传类型之一涉及EPCAM基因。')
      .replace('主观幸福感是本人对生活状态的感受，不等于乐观或悲观人格标签。', '来源研究记录参与者对生活状态的主观幸福感。')
      .replace('这个宽泛名称在本项只用于咖啡因相关规则。', '本项使用咖啡因代谢相关规则。')
      .replace('本项来源实际只涉及肌酸激酶总水平。', '来源研究测量肌酸激酶总水平。')
      .replace('本报告当前位点清单主要涉及α珠蛋白相关情况。', '当前纳入位点主要涉及α珠蛋白相关情况。')
    if (readerText !== original) return { ...block, text: readerText }
    const measured = /原研究记录的指标原名为“(.+?)”/.exec(original)
    if (measured) return { ...block, text: `来源研究记录的指标为“${measured[1]}”，并比较相关DNA位点。` }
    if (original.startsWith('当前规则只汇总指定DNA版本或基因型分组')) {
      return { ...block, text: '本项按指定DNA版本或基因型分组计算档位。' }
    }
    if (original.startsWith('这里实际对应“')) {
      return { ...block, text: `本项目研究“${title}”这一来源指标，并展示相关遗传位点。` }
    }
    if (original.startsWith('这里记录的是“')) {
      return { ...block, text: `本项目汇总与“${sourceTitle}”条目对应的指定DNA版本和基因型。` }
    }
    if (/^“.+?”对应原研究中的具体指标。/.test(original)) {
      const kind = original.includes('化验或检查') ? '体检或化验指标'
        : original.includes('皮肤或毛发') ? '皮肤或毛发特征'
          : original.includes('心理') || original.includes('行为') ? '心理或行为指标'
            : '人群观察指标'
      return { ...block, text: `“${title}”是来源研究中的${kind}，研究比较了这一指标与遗传位点的关联。` }
    }
    return { ...block, text: original
      .replace('；个人实际表现需要直接观察或检查确认。', '。')
      .replace('；本次保留的是该分组的关联规则，不能换算成本人的绝对发病概率。', '；本页展示相关位点分组结果。')
      .trim() }
  })
}

// Saved reports can contain older introductions even after the prepared bundle is revised.
// Keep the measured subject in the introduction; report limits belong in the folded notes.
const readableIntroduction = (blocks: TextBlock[], sourceTitle: string): TextBlock[] => blocks.map((block) => {
  const sentences = block.text.match(/[^。！？]+[。！？]?/g) || []
  const cleaned = sentences.map((sentence) => {
    let result = sentence.trim()
    if (/^这项目前只有指定变异规则，尚无经过验证的个人表型模型/.test(result)) return ''
    for (const delimiter of result.matchAll(/[，；]/g)) {
      const before = result.slice(0, delimiter.index).trim()
      const after = result.slice(delimiter.index + 1).trim()
      const localLead = before.split('；').pop()?.trim() || before
      const sourceLead = /^(?:来源|原研究|本页|本项|本报告|这里|这个宽泛名称)/.test(localLead)
        || /(?:在本项中|在来源研究中)/.test(localLead)
      const reportCaveat = /^(?:(?:但|而|并)?(?:不是|不能|不等于|不代表|没有|并未|未直接|未测|未连续|不测量|不检查)|(?:本页|本项|本报告|本项目|这里|这个名称|这个标题|基因结果|遗传位点|基因位点).*(?:没有|不能|不是|不代表|未直接|未测|不检查|只|仅)|(?:实际|个人实际).*(?:需|要|为准)|(?:单凭|仅凭).*(?:基因|遗传|档位).*(?:不能|无法)|(?:个人|本人|也不能).*(?:不能|没有|基因)|(?:需要|需).*(?:本人|个人|测量|检查))/.test(after)
      const personalCaveat = /(?:本人|个人|基因|遗传|DNA|位点|档位|本页|本项|本报告|本项目|实际.{0,8}(?:测量|表现|数值))/.test(after)
      if (reportCaveat && (sourceLead || personalCaveat)) {
        result = `${before}。`
        break
      }
    }
    if (/^(?:本页|本项|本报告|本项目名称).*(?:不是|不能|没有|不代表|未直接)/.test(result)) {
      const positive = result.split(/[，；]/)[0]
      result = positive !== result ? `${positive}。` : `来源研究记录“${sourceTitle}”相关指标，并比较相关遗传位点。`
    }
    return result
      .replace(/[，；]本页(?:展示|未做|不判断)[^。！？]*[。！？]?$/, '。')
      .replace(/^本页(?:只|仅)?(?:整理|汇总|统计|记录|显示|查看|展示)/, '本项展示')
      .replace(/^本页关注/, '本项展示')
      .replace(/^本页只有/, '本项展示')
      .replace(/^本页只计算/, '本项计算')
      .replace(/^本页只计数/, '本项展示')
      .replace(/^本页仅有/, '本项展示')
      .replace(/^本项目前只有/, '本项展示')
      .replace(/^本项只有/, '本项展示')
      .replace(/^来源只研究/, '来源研究聚焦')
      .replace(/^来源只记录/, '来源研究记录')
      .replace(/^来源只统计/, '来源研究统计')
      .replace(/^来源只测/, '来源研究测量')
      .replace(/^来源关注/, '来源研究关注')
      .replace(/^来源测量/, '来源研究测量')
      .replace(/^来源测(?!量)/, '来源研究测量')
      .replace(/^来源分析/, '来源研究分析')
      .replace(/^来源实际测/, '来源研究测量')
      .replace(/^来源使用/, '来源研究使用')
      .replace(/；实际(?:表现|数值|情况|皮肤状况)[^。！？]*[。！？]?$/, '。')
      .replace(/[，；]。$/, '。')
  }).filter(Boolean).join('')
  return { ...block, text: cleaned || `来源研究记录“${sourceTitle}”相关指标，并比较相关遗传位点。` }
})

const conciseRiskMeaning = (meaning: string, band: string): string => {
  if (meaning === '本次只核对到指定DNA版本的计数或分组规则，未取得把它转成个人表型高中低档的完整依据；原计算值与旧档位仅留在溯源记录中。') {
    return '本项展示已测指定DNA版本及基因型分组，目前暂不评级。'
  }
  const generic = /^这个档位仅来自当前规则已纳入的DNA记录；所对应的来源指标是“(.+?)”。(?:它不是本人实际表现的测量值。|研究档位不能直接换算成您当前的患病、感染、化验异常或药物反应概率。)$/.exec(meaning)
  if (generic) return `来源研究的指标为“${generic[1]}”；您的档位依据相关DNA位点计算。`
  if (/^这个档位仅来自当前规则已纳入的指定DNA版本或基因型分组。(?:它不是本人实际表现的测量值。|研究档位不能直接换算成您当前的患病、感染、化验异常或药物反应概率。)$/.test(meaning)) {
    return band === '暂不评级'
      ? '本项展示已测指定DNA版本或基因型分组，目前暂不评级。'
      : '本项档位依据已测指定DNA版本或基因型分组计算。'
  }
  return meaning
}

const conciseActionText = (sourceTitle: string, index: number, original: string): string => {
  if (sourceTitle === '味觉地图差异') {
    return [
      '尝试不同烹调方式和替代食物，结合自己的真实口味安排饮食。',
      '若长期避开蔬果或蛋白质食物，核对相应替代食物的摄入。',
      '嗅味觉突然变化或伴随其他症状时就诊。',
    ][index] || original
  }
  // Both rows use a folate supplement-use model, so advice must not read as a dietary intake result.
  if (sourceTitle === 'B9' || sourceTitle === '维生素补充剂偏好') {
    return [
      '饮食上保持多样，多吃深绿叶菜和豆类；这项结果不能说明您吃得够不够。',
      '是否需要服用叶酸补充剂，不由基因结果决定；备孕和孕期请按医生建议补充。',
      '如需判断是否缺乏叶酸，可以到医院抽血检查，由医生判断。',
    ][index] || original
  }
  let result = original
  for (const prefix of [`关于“${sourceTitle}”：`, `关于${sourceTitle}：`, `针对“${sourceTitle}”：`, `针对${sourceTitle}：`]) {
    if (result.startsWith(prefix)) result = result.slice(prefix.length)
  }
  // Keep practical advice in the open article; detailed scoring and treatment limits
  // remain available in the folded project and report notes.
  if (/^没有与.+?对应的已证实专用补剂；如长期限制性饮食，再检查实际摄入缺口。$/.test(result)
    || /^没有依据通过补剂改变.+?；保持正常饮食，额外产品仅针对独立的已证实缺口。$/.test(result)
    || result === '没有能从这项遗传档位推导的专用营养补剂；维持正常饮食，补充需求只看实际情况。') {
    return '保持正常饮食；如长期限制某类食物或考虑营养补充，先核对实际摄入与检查结果。'
  }
  if (/^规律进餐并留意咖啡因对睡眠和注意的影响；没有据此提高.+?的专用“脑力补剂”。$/.test(result)) {
    return '保持规律作息与均衡饮食；营养补充结合实际摄入和需要。'
  }
  const measuredAction = /^“(.+?)”只对应来源研究表型；先看本人实际外观、行为或相应检查，不把DNA档位当作能力评价。$/.exec(result)
  if (measuredAction) return `来源研究关注“${measuredAction[1]}”；可结合自己的实际表现或相应检查理解。`
  const trainingAction = /^“(.+?)”只对应来源研究的指标；训练安排应以实际体能、训练记录和身体状态为准。$/.exec(result)
  if (trainingAction) return `来源研究关注“${trainingAction[1]}”；训练安排结合实际体能、训练记录和身体状态。`
  if (/^.+?没有对应的“防感染补剂”；重点是/.test(result)) {
    if (sourceTitle.startsWith('疫苗诱导的抗体产生水平')) return '结合接种记录和适用的抗体检测理解结果；保持正常饮食。'
    if (sourceTitle.startsWith('粘膜免疫球蛋白')) return '如关注免疫球蛋白水平，可结合实际症状和相应检查理解；保持正常饮食。'
    if (result.includes('腹泻时的补液及进食')) return '出现腹泻时注意补液和进食；持续不适时及时就医。'
    if (result.includes('发热期间维持饮水和进食')) return '发热期间注意饮水和进食；进食困难时及时评估补液与营养。'
    return '保持正常饮食；感染期间若进食受限，及时评估补液和基础营养。'
  }
  if (result === `${sourceTitle}：长期使用含激素吸入药者可与医生核对骨健康；其他吸入药没有凭基因档位必须补充的营养素。`) {
    return ['氟替卡松', '布地奈德', '倍氯米松'].includes(sourceTitle)
      ? '长期使用较高剂量吸入糖皮质激素者，可与医生核对骨健康和相关营养摄入。'
      : '保持均衡饮食；营养补充结合实际用药与检查结果。'
  }
  if (/^对.+?，先记录近期剧烈运动、肌痛及用药；补剂不能解释或治疗实测升高，尤其肌钙蛋白异常应尽快由医生判断。$/.test(result)) {
    return sourceTitle === '心肌肌钙蛋白 I'
      ? '记录症状和近期活动；心肌肌钙蛋白实测异常时及时就医评估。'
      : '记录近期剧烈运动、肌痛及用药；指标异常时结合症状与其他检查评估。'
  }
  return result
    .replace('正常饮食即可；没有可凭该档位改变性格或社交能力的专用补剂。', '保持正常饮食和规律作息；可结合生活经历理解自己的实际表现。')
    .replace('没有能根据这一遗传档位改变性格或认知表现的专用补剂；保持正常饮食和睡眠安排。', '保持正常饮食和睡眠安排；可结合生活经历理解自己的实际表现。')
    .replace('核对下午或晚间咖啡因摄入；没有依据凭该档位购买褪黑素或其他助眠补剂。', '核对下午或晚间咖啡因摄入，先调整作息与睡眠环境。')
    .replace('没有因这项遗传档位而需要的‘排毒’补剂；必要的营养安排应看实际饮食和检查。', '优先减少实际暴露；营养安排结合饮食与检查结果。')
    .replace('正常餐次满足运动所需；没有凭遗传档位使用胶原、钙或关节补剂的统一方案。', '正常餐次满足运动所需；如考虑营养补充，先核对实际摄入与检查结果。')
    .replace('先检查真实摄入；铁、锌或蛋白质补充须有饮食或化验依据，不能凭档位使用生发补剂。', '核对实际饮食；铁、锌和蛋白质的补充结合摄入与检查结果。')
    .replace('外用保湿与口服补剂不同；没有证据凭本项档位买胶原蛋白或神经酰胺补剂。', '日常护肤关注清洁和保湿；补充营养素前核对实际摄入。')
    .replace(/^对(.+?)，把同名实测值、饮食和现用补剂放在一起看；仅在确认缺口或相关疾病后讨论补充，不把基因档位当化验异常。$/, '核对$1的实测值、饮食和现用补剂；营养调整根据检查结果安排。')
    .replace(/^对(.+?)，营养卡先核对实际进食和疾病状态；没有可凭基因档位提升该化验值的“免疫补剂”。若实测异常，应先找感染、炎症或用药等原因。$/, '核对$1的实测值、近期症状及用药；出现异常时，结合感染或炎症等原因评估。')
    .replace('先以正常膳食满足训练日能量、碳水与蛋白质；补剂只在明确用途和成分核对后考虑。', '训练日以正常膳食满足能量、碳水与蛋白质需要；额外补充前核对用途和成分。')
    .replace('如果你经常选择羊肉，若常吃，', '如果经常吃羊肉，')
    .replace('记录咖啡、茶和能量饮料的摄入时间与睡眠、心悸等实际反应；血浆代谢物比值的研究档位不能换算成安全摄入量。', '记录咖啡、茶和能量饮料的摄入时间，并留意睡眠、心悸等实际反应。')
    .replace('本项不提示缺乏任何营养素，也没有能据此‘加快咖啡因代谢’的专用补剂；核对能量饮料和补剂中的咖啡因含量。', '核对能量饮料和补充产品中的咖啡因含量，结合睡眠与实际反应调整摄入。')
    .replace(/^“(?:艾司奥美拉唑|地西泮|氟西汀)”目前只是指定DNA记录；日常安排以真实饮食、症状和检查结果为准，不为了这个档位改变活动或禁食。$/, '日常安排结合真实饮食、症状、用药记录和检查结果。')
    .replace('；偏好档位不代表已摄入。', '。')
    .replace('这项偏好不等于实际摄入量。', '')
    .replace('；记录抽血前运动、进食、药物与饮酒，而不是据DNA档位判为异常。', '；记录抽血前运动、进食、药物与饮酒。')
    .replace('，而不是据档位用药。', '。')
    .replace('；遗传倾向不是现有习惯记录。', '。')
    .replace('；DNA档位不是实际暴露浓度。', '。')
    .replace('当前遗传档位不能说明缺乏胶原蛋白、维生素或其他营养素，也不能据此选择抗老或美白补剂。', '补剂选择以实际营养状况为依据。')
    .replace('“主观幸福感”要结合本人在真实生活中的体验，不能由几处DNA位点评判人格、学习能力或价值。', '留意自己在真实生活中的情绪和体验。')
    .replace('营养补剂不能替代针对具体病原体的检测、接种或治疗；保持正常饮食，不按遗传档位加用产品。', '保持正常饮食；检测、接种和治疗依具体病原体及医生建议安排。')
    .replace(/^“[^”]+”的研究位点不能判断本人是否已经感染或获得免疫保护；结合真实接触、症状和适用的检测阅读。/, '结合真实接触、症状和适用的检测结果判断感染或免疫状态。')
    .replace(/^“[^”]+相关位点记录”目前只是指定DNA记录；日常安排以真实饮食、症状和检查结果为准，不为了这个档位改变活动或禁食。/, '日常活动与饮食结合真实症状和检查结果安排。')
    .replace('这条规则没有测出营养缺乏或补剂需要；若正在服用营养产品，请核对成分和总摄入量，不按位点计数加量。', '若正在服用营养产品，核对成分、总摄入量及相互作用。')
    .replace('抗氧化或美白补剂不能替代防晒，高剂量维生素A还需核对风险。', '户外以遮阳和合适防晒为主；高剂量维生素A需核对风险。')
    .replace('DNA档位不能算出蛋白质、铁或其他补剂的个人需求；根据真实饮食和必要检查评估。', '根据实际饮食和必要检查评估蛋白质、铁及其他补剂的需要。')
    .replace('是喜好研究，不是忌口依据；', '是来源研究中的喜好指标；')
    .replace('喜好档位不能推出营养缺口；只有实际饮食不足或明确检查结果才需要评估补充方案。', '根据实际饮食和检查结果评估补充方案。')
    .replace('味觉或嗅觉差异不等于营养缺乏；若因此长期避开蔬果或蛋白质食物，再核对替代来源。', '若长期避开蔬果或蛋白质食物，核对替代来源。')
    .replace('；不能从档位推算当前疾病。', '。')
    .replace('本项不能证明某种激素或营养素缺乏；补充方案须依据真实饮食、化验及用药核对。', '补充方案依据真实饮食、化验及用药情况评估。')
    .replace('，不能凭遗传档位推定缺铁。', '。')
    .replace('，不能把遗传档位当成代谢速度或耐受量。', '。')
    .replace('这项DNA结果不能计算个人营养需求或补充剂剂量；先看真实饮食和必要的实验室指标。', '补充方案依据实际饮食和必要检查结果评估。')
    .replace('；这页的DNA档位不是化验单。', '。')
    .replace('不能从遗传档位推断缺乏或过量；营养调整和补剂选择要结合饮食、用药与实际检测。', '营养调整和补剂选择结合饮食、用药与实际检测。')
    .replace(/^(.+?)要结合本人在真实生活中的体验，不能由几处DNA位点评判人格、学习能力或价值。/, '$1可与本人在真实生活中的体验对照。')
    .replace(/，而不是给遗传档位贴“[^”]+”或“[^”]+”标签/, '')
    .replace('；没有据此提高能力的专用脑力补剂。', '。')
    .replace('；不用遗传档位决定药物。', '。')
    .replace(/[；，]?遗传特质结果不是诊断。/, '。')
    .replace(/。{2,}/g, '。')
    .trim()
}

const explainVariantScope = (blocks: TextBlock[]): TextBlock[] => {
  const conciseBlocks = blocks.map((block) => ({ ...block, text: block.text
    .replace('DNA 差异本身不等于致病突变。', '')
    .replace('这里统计的是DNA差异，不是高风险或致病突变的数量。', '')
    .trim() }))
  if (conciseBlocks.length < 2) return conciseBlocks
  const scope = conciseBlocks[0].text.match(/清单含(\d+)个不同DNA位置，(\d+)个有可用于本项计算的记录。目前注释到(\d+)个基因/)
  const observed = conciseBlocks[1].text.match(/在(\d+)个有完整检测结果的位置中，(\d+)个与参考DNA不同/)
  if (!scope || !observed || scope[2] !== observed[1]) return conciseBlocks
  return [
    { ...conciseBlocks[0], label: '检测范围', text: `本项目的清单覆盖${scope[1]}个DNA位点，目前注释到${scope[3]}个基因；其中${scope[2]}个位点有可用于本项计算的记录。` },
    { ...conciseBlocks[1], label: '您的结果', text: `您在${observed[1]}个位点有完整检测结果，其中${observed[2]}个与参考序列不同。下表列出重点记录。` },
  ]
}

const locusEffect = (row: JsonObject, medicine: boolean): string => {
  if (locusStatus(row) === 'unknown') return '本次位点结果未知，保留原始检测记录'
  if (locusStatus(row) === 'reference') return '实测基因型与参考序列一致'
  if (locusStatus(row) === 'repeat') return '重复次数由专门方法测量；具体含义见结果解读'
  const consequence = formatGeneConsequence(row.consequence || object(row.functional_annotation)?.consequence)
  if (consequence) return consequence
  // A variant-level source label must not be attached to this person's genotype
  // without matching the classified allele, condition and genome assembly.
  return medicine
    ? '药物关联研究位点；本次检出DNA差异'
    : '相关研究位点；本次检出DNA差异'
}

const reportedDifferenceCount = (blocks: JsonObject[]): number | null => {
  const result = text(blocks[1]?.text).match(/(?:有|其中|中，)\s*(\d+)\s*个与参考\s*(?:DNA|序列)\s*不同/)
  return result ? Number(result[1]) : null
}

const medicineMeaning = (title: string, band: string, source: JsonObject, risk: JsonObject | null): string => {
  const called = object(risk?.evidence_anchor)?.called_loci
  const count = typeof called === 'number' && Number.isFinite(called) ? `${called}个位点` : '已纳入的位点'
  const pgx = object(source.pgx_interpretation)
  const missing = Array.isArray(pgx?.missing_genes) ? pgx.missing_genes.map(text).filter(Boolean) : []
  const missingText = missing.length
    ? `还需核对${missing.join('、')}的完整功能型。`
    : '具体用药需结合临床资料判断。'
  return `本次${count}在“${title}”来源规则内计为${band}。该档位描述关联位点计分；药物敏感度、过敏、疗效及剂量需另行评估。${missingText}`
}

/** Older imported reports keep source URLs in report.references, not visual_references. */
const reportReferences = (rawData: JsonObject | null): Reference[] => {
  const urls = object(rawData?.report)?.references
  if (!Array.isArray(urls)) return []
  return [...new Set(urls.map(text).filter((url) => /^https:\/\/[^/?#]+/.test(url)))].map((url, index) => ({
    id: `SOURCE-${index + 1}`,
    title: sourceUrlTitle(url),
    url,
  }))
}

/** Apply the formal report's existing card copy, icons and medical-note handling. */
export const buildTemplateActionCards = (
  sourceTitle: string, actions: unknown, blockRefs: (value: unknown) => Reference[],
): VisualReportDetail['actions'] => records(actions).map((row, index) => ({
  title: text(row.title),
  text: plainActionText(conciseActionText(sourceTitle, index, text(row.text))),
  icon: actionIcon(row.icon),
  medicalReferenceOnly: row.medical_reference_only === true,
  refs: blockRefs(row.refs),
})).filter((row) => row.title && row.text)

/** Only records deliberately imported from the reviewed visual-report bundle use this layout. */
export const buildVisualReportDetailDisplay = (
  item: Pick<BioReportResult, 'indexName' | 'level' | 'reportType'> & Partial<Pick<BioReportResult, 'indexId' | 'sourceLevel'>>,
  rawData: JsonObject | null,
): VisualReportDetail | null => {
  const visual = object(rawData?.visual_report)
  const source = object(rawData?.report_v2)
  if (!visual || text(visual.schema) !== 'VB_VISUAL_REPORT_V3' || !source) return null

  const band = text(source.score_band)
  const sourceTitle = text(rawData?.name_cn)
  const copy = getReaderCopy({ indexName: sourceTitle, indexId: text(rawData?.canonical_item_id) || text(rawData?.trait_id), reportType: text(rawData?.template_name) })
  const title = copy ? getBioReportDisplayTitle(item) : getBioReportDisplayTitle(text(visual.display_title) || sourceTitle)
  const reportType = text(rawData?.template_name)
  // A stale or mismatched sidecar must not overwrite the account-scoped API row.
  if (!['低档', '中档', '高档', '暂不评级'].includes(band)
    || band !== (item.sourceLevel ?? item.level) || sourceTitle !== item.indexName || reportType !== item.reportType) return null

  const reader = getReaderResult(item, rawData)
  const risk = object(visual.risk_reading)
  const headline = text(risk?.headline)
  const isDisease = source.disease_template_applied === true
  const isMedicine = reportType === '药物指南'
  const variantEvidence = getGeneVariantEvidence(rawData)
  const tableRows = variantEvidence.rows
  const differenceRows = tableRows.filter((row) => ['difference', 'repeat'].includes(locusStatus(row)))
  const visibleRows = differenceRows.length ? [...differenceRows, ...tableRows.filter(row => locusStatus(row) === 'unknown')] : tableRows
  const unknownResultCount = tableRows.filter((row) => locusStatus(row) === 'unknown').length
  // Single-gene disease pages follow the reviewed template when the full pathogenic-site list is present.
  const templateHereditary = reportType === '遗传性疾病' && variantEvidence.complete
  const displayLoci = variantEvidence.complete ? null : getGeneDisplayLoci(rawData)
  const sections = variantEvidence.complete ? locusSections(title, reportType, tableRows)
    : displayLoci ? locusSections(title, reportType, displayLoci.rows, displayLoci) : null
  const totalDifferences = reportedDifferenceCount(records(visual.variant_summary))
  const visibleDifferences = visibleRows.filter((row) => locusStatus(row) === 'difference').length
  const hasHiddenDifferences = totalDifferences !== null && totalDifferences > visibleDifferences
  const tableNote = visibleRows.length
    ? `下表展示${visibleRows.length}条${differenceRows.length ? '差异或重复长度' : '参考型'}重点记录。${hasHiddenDifferences ? `另有${Math.max(0, (totalDifferences ?? 0) - visibleDifferences)}处差异未逐项展示。` : ''}`
    : ''
  const variantEmptyText = totalDifferences === 0
    ? '本项合格位点中未检出与参考序列不同的记录。'
    : totalDifferences !== null && totalDifferences > 0
      ? `摘要记录了${totalDifferences}处DNA差异，当前重点表暂无可展示的位点。`
      : '暂无可展示的差异位点。'
  const interpretedHeadline = !isMedicine && title !== sourceTitle
    ? `本项位点计分为${band}。`
    : headline
  const interpretedBandAt = interpretedHeadline.indexOf(band)
  const earwax = sourceTitle === '耳垢类型'
    && tableRows.some((row) => text(row.id) === 'rs17822931' && text(row.genotype).toUpperCase() === 'T/T')
  const riskMeaning = isMedicine
    ? medicineMeaning(sourceTitle, band, source, risk)
    : sourceTitle === '味觉地图差异'
      ? `本项依据已纳入的味觉相关位点计算${band}研究档位，可与您日常对不同味道的感受对照。`
    : earwax
      ? '本次 ABCC11 rs17822931 为 T/T；该基因型在来源研究中与偏干型耳垢相关。本项档位描述位点计分，耳垢外观以实际观察为准。'
      : sourceTitle === '足弓高度'
        ? `本项${band}对应来源研究的扁平足记录相关位点计分；实际足弓高度需测量。`
        : sourceTitle === '亨廷顿舞蹈症' && text(risk?.meaning) === '该档位来自重复长度展示规则，不是对当前患病状态的判断。'
          ? '该档位依据HTT重复长度规则展示；当前疾病状态需结合临床评估判断。'
        : sourceTitle === '冷敏感性' && band === '暂不评级'
          ? '来源研究测量的是实验条件下的冷痛阈值；本页保留位点记录，暂不评级。'
          : conciseRiskMeaning(text(risk?.meaning), band)
  const glossary = object(visual.glossary) ?? {}
  const visualReferences = records(rawData?.visual_references)
    .map((ref) => ({ id: text(ref.id), title: text(ref.title), url: text(ref.url) }))
    .filter((ref) => ref.id && /^https:\/\//.test(ref.url))
  const references = visualReferences.length ? visualReferences : reportReferences(rawData)
  const referenceById = new Map(references.map((ref) => [ref.id, ref]))
  const blockRefs = (value: unknown): Reference[] =>
    Array.isArray(value) ? value.map((id) => referenceById.get(text(id))).filter((ref): ref is Reference => Boolean(ref)) : []

  return {
    title,
    originalTitle: title !== sourceTitle ? sourceTitle : null,
    reportType: getReaderCategoryTitle(reportType),
    sampleAlias: text(source.sample_alias),
    band,
    showBand: reader.readingHeadline ? false : reader.showBand,
    bandTone: band === '低档' ? 'low' : band === '中档' ? 'medium' : band === '高档' ? 'high' : 'unrated',
    bandLabel: reader.bandLabel,
    introHeading: isDisease ? '疾病介绍' : '项目介绍',
    actionsHeading: isDisease ? '预防措施' : '使用建议',
    illustration: illustrationPath(visual.illustration),
    illustrationAlt: text(visual.illustration_alt) || `${reportType}主题插图`,
    introduction: copy ? [{ label: '项目是什么', text: copy.introduction, refs: blockRefs([...new Set(records(visual.introduction_blocks).flatMap(block => Array.isArray(block.refs) ? block.refs : []))]) }] : readableIntroduction(conciseIntroduction(records(visual.introduction_blocks).map((block) => ({
      label: text(block.label), text: text(block.text), refs: blockRefs(block.refs),
    })).filter((block) => block.text), sourceTitle, title), sourceTitle),
    variantSummary: sections?.summary || explainVariantScope(records(visual.variant_summary).map((block) => ({
      label: text(block.label), text: text(block.text), refs: blockRefs(block.refs),
    })).filter((block) => block.text)),
    locusTables: sections?.tables,
    variants: (templateHereditary ? tableRows : visibleRows).map((row) => ({
      gene: (templateHereditary && cleanGeneName(row.gene)) || text(row.gene) || '未注释',
      locus: text(row.id) || '未标注',
      coordinate: text(row.coordinate) || '未核实',
      genotype: text(row.genotype) || '未核实',
      zygosity: text(row.zygosity) || '未判定',
      interpretation: text(row.interpretation) || '待核对',
      effect: templateHereditary ? hereditaryLocusEffect(row) : locusEffect(row, isMedicine),
      sourceUrl: text(row.source_url),
    })),
    tableNote: templateHereditary ? `下表列出本次检查的全部${tableRows.length}个致病位点。` : variantEvidence.complete ? `完整明细已接入，共${visibleRows.length}条记录，支持分页查看。` : tableNote,
    variantDetailsComplete: variantEvidence.complete,
    variantEmptyText,
    unknownResultCount: templateHereditary ? 0 : unknownResultCount,
    glossary: sections ? LOCUS_TABLE_TERMS : Object.entries(glossary).map(([label, meaning]) => ({ label, text: text(meaning), refs: [] })).filter((row) => row.text),
    headlineBeforeBand: reader.readingHeadline ?? (reader.showBand ? (['饮食偏好', '营养代谢'].includes(item.reportType) && reader.subject.endsWith('的遗传评估等级') ? `${reader.subject}为` : `${reader.subject}：`) : '本项检测记录见下方。'),
    headlineAfterBand: !reader.readingHeadline && reader.showBand ? '。' : '',
    riskMeaning: reader.explanation,
    assessmentTemplates: reader.assessmentTemplates,
    resultBasis: reader.evidenceText,
    resultStatus: reader.interpretationStatus,
    recordBand: reader.recordBand,

    riskRefs: blockRefs(risk?.refs),
    actions: buildTemplateActionCards(sourceTitle, visual.actions, blockRefs),
    disclaimers: [...(copy ? records(visual.introduction_blocks).filter(block => /原研究|来源|研究测量/.test(text(block.label))).map(block => ({ label: '研究记录', text: text(block.text), refs: blockRefs(block.refs) })) : []), ...(reader.interpretationNote ? [{ label: '分档解释核对', text: reader.interpretationNote, refs: [] }] : []), { label: '原始计分', text: `来源记录：${band}。展示状态：${reader.label}。`, refs: [] }, ...records(visual.disclaimer_blocks).map((row) => ({
      label: text(row.label), text: text(row.text), refs: blockRefs(row.refs),
    })).filter((row) => row.text)],
    references,
  }
}
