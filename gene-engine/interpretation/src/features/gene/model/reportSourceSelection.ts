import type { BioReportResult, BioReportTypeSummary, getBioReportResultPublicListApi } from '../api/gene'
import { memberPages } from '@/features/health/model/memberPageCache.mjs'
import { getConsolidatedCopy } from './geneConsolidatedCopy'
import { getResearchTemplateCopy } from './researchReportTemplate'
import { asFinalReportRow } from './finalReportDisplay'

// Explicit catalogue identities only. Similar names outside these conflict groups are not aliases.
const groupById = new Map<string, string>([
  ['6b722c07a051f34870e1', '男性型脱发倾向'],
  ['aa588476d3475458b372', '男性型脱发倾向'],
  ['cb595eb1953546352f3c', '雀斑形成倾向'],
  ['f8908eef7ed9b39b4c02', '雀斑形成倾向'],
  ['3b815072fcfdb0a05481', '主观幸福感'],
  ['74d906fe6d1f447c701f', '主观幸福感'],
  ['58692dd492ccf6a7510a', '主观幸福感'],
  ['2417190cc3db578b6815', '主观幸福感'],
  ['fb7ce2622510e3827858', '主观幸福感'],
  ['42043cce5ba3e230f5e8', '冲动反应倾向'],
  ['222045f2bf1686acca70', '冲动反应倾向'],
  ['f69022ab0ce2c6867c24', '基础代谢率'],
  ['0f56de1ccd3ea5ec1b15', '基础代谢率'],
  ['3a478d50d7b858351997', '外向性'],
  ['d800050332f2be6ce53f', '外向性'],
  ['8d80b2617dbefe44cab5', '孤独感倾向'],
  ['77cbaa710cd9d54c584c', '孤独感倾向'],
  ['65c66fd434d7f7465bcb', '孤独感倾向'],
  ['c93ca10bbe2e14fc68ef', '尽责性'],
  ['a6b23cfef07bec724466', '尽责性'],
  ['4721b0531b1406db364c', '尽责性'],
  ['f1e9a9305690a7d206ae', '情绪波动倾向'],
  ['00682dcb759308d85a0f', '情绪波动倾向'],
  ['5d539df8bb0123915522', '晕动症倾向'],
  ['319f1b92d95101bab5a0', '晕动症倾向'],
  ['6837c2cee48c08269144', '最大摄氧量'],
  ['6506e269baff026371e9', '甜食喜好'],
  ['65ff75ec203454181ac8', '甜食喜好'],
  ['3b406c9ab81f89c95ffa', '疼痛强度感受'],
  ['c481adf1eeabc2edf3df', '疼痛强度感受'],
  ['8a1feb30203ec7759227', '铁蛋白'],
  ['29426d480276168909b0', '铁蛋白'],
])

export const isSkinSourceGroup = (group?: string) =>
  group === '男性型脱发倾向' || group === '雀斑形成倾向'

// Same-result duplicates only. Each list is ordered by preferred category, not API row order.
// A template can be reused across categories, so neither the name nor the ID alone is sufficient.
const repeatTitles: [string, string[]][] = [
  ['自然绝经年龄', ['遗传特征:ac9c95e0b5ad094bd2d5', '遗传倾向:ac9c95e0b5ad094bd2d5']],
  ['长寿倾向', ['遗传特征:a8ffca6c0936ef1fd36f', '遗传倾向:a8ffca6c0936ef1fd36f']],
  ['右手握力', ['运动基因:4bd52a8af8048015ab37', '遗传特征:4bd52a8af8048015ab37', '遗传倾向:4bd52a8af8048015ab37']],
  ['心率', ['遗传特征:9ed169610c48e77172dd', '遗传倾向:9ed169610c48e77172dd']],
  ['用力肺活量', ['遗传特征:b1d09d8e278275eb3370', '运动基因:b1d09d8e278275eb3370', '遗传倾向:b1d09d8e278275eb3370']],
  ['尿酸', ['体检分析助手:8f5a3567a748f90474b4', '遗传特征:8f5a3567a748f90474b4']],
  ['血清甘油三酯', ['体检分析助手:1b6945c75d245d7f2077', '遗传特征:1b6945c75d245d7f2077']],
  ['血清总胆固醇', ['体检分析助手:067f9e36141cdb84c658', '遗传特征:067f9e36141cdb84c658']],
  ['血红蛋白浓度', ['体检分析助手:8846ee24c288812fbc5c', '遗传特征:8846ee24c288812fbc5c']],
  ['空腹血糖', ['体检分析助手:689290d405293faf73dd', '遗传特征:689290d405293faf73dd']],
  ['基础代谢率', ['遗传倾向:0f56de1ccd3ea5ec1b15', '遗传特征:f69022ab0ce2c6867c24', '运动基因:f69022ab0ce2c6867c24']],
  ['最大摄氧量', ['遗传特征:6837c2cee48c08269144', '运动基因:6837c2cee48c08269144']],
  ['躯干去脂体重', ['运动基因:16cdd983c1a0fc2f8de3', '遗传特征:16cdd983c1a0fc2f8de3']],
  ['骨矿物质密度', ['遗传特征:e8bc80b898361a1bc47c', '运动基因:e8bc80b898361a1bc47c', '遗传倾向:e8bc80b898361a1bc47c']],
  ['日常身体活动量', ['遗传特征:f983986c3799c73febf2', '运动基因:f983986c3799c73febf2', '遗传倾向:f983986c3799c73febf2']],
  ['双手平均握力', ['运动基因:eae0dac16e2408eaa9c2', '遗传特征:eae0dac16e2408eaa9c2']],
  ['短时快速发力倾向', ['运动基因:fc678de643a04a32058c', '遗传特征:fc678de643a04a32058c']],
  ['睡眠时长', ['遗传特征:92334d29473bbba1c8d8', '遗传倾向:84fe588e5bdae611951e']],
  ['睡眠磨牙倾向', ['遗传特征:51b2e783dbafbb2ad5e5', '遗传倾向:51b2e783dbafbb2ad5e5']],
  ['夜间睡眠特征', ['遗传特征:5058100e5b996b120a59', '遗传倾向:89a9ec601d7cc41d5c19', '遗传倾向:11e20ed433a9faa286a9']],
  ['注意任务表现', ['心理特质:bc20c1d09e5507bc9b5c', '遗传特征:792b5a639d11ef030bd2', '心理特质:58e29110fc8c716844b8', '遗传倾向:792b5a639d11ef030bd2', '遗传倾向:bc20c1d09e5507bc9b5c']],
  ['孤独感倾向', ['遗传特征:8d80b2617dbefe44cab5', '心理特质:77cbaa710cd9d54c584c', '心理特质:65c66fd434d7f7465bcb']],
  ['感觉运动操作表现', ['遗传特征:3f8c63ad9ec6ae01e457', '遗传倾向:3f8c63ad9ec6ae01e457']],
  ['单词阅读表现', ['心理特质:3dbabf1b3921001c168d', '遗传特征:3dbabf1b3921001c168d']],
  ['视觉空间任务表现', ['心理特质:5d32e0b448c02c4f844a', '遗传特征:13e718e17c9d230c3973', '遗传倾向:13e718e17c9d230c3973']],
  ['心理复原力', ['心理特质:a575548a97dc0ca07a5c', '心理特质:4ef7d4505b92a84d9f5c', '遗传特征:50c690a94c22801bb92b', '遗传特征:504d8a9088c17d341839', '心理特质:c4ae79e9a141835e2928', '心理特质:5728cbdb436d9c8011c1', '心理特质:ffb23ef00feb14c111ca', '心理特质:125f15937391f5258acb', '遗传倾向:963ea31ef00f9fc34f6c', '遗传倾向:a575548a97dc0ca07a5c', '遗传倾向:7c346c63978e055ae08b']],
  ['易怒倾向', ['心理特质:7c6db471c8ce2891eb89', '遗传特征:7c6db471c8ce2891eb89']],
  ['作息偏晚倾向', ['遗传特征:04fbe5dc04af87035f37', '遗传特征:56e72b621ac3e9aae732', '遗传倾向:4be3d38b22e4595a2a87', '遗传倾向:9b53623638fa792628a3']],
  ['主观幸福感', ['遗传特征:3b815072fcfdb0a05481', '心理特质:74d906fe6d1f447c701f', '心理特质:58692dd492ccf6a7510a', '心理特质:2417190cc3db578b6815', '心理特质:fb7ce2622510e3827858']],
  ['创造性想法与尝试倾向', ['心理特质:cff415af41a75f41ab52', '遗传特征:cff415af41a75f41ab52']],
  ['言语学习任务表现', ['遗传特征:b75a8093a5f14701a174', '遗传倾向:b75a8093a5f14701a174']],
  ['数学任务表现', ['遗传特征:91226f4ce2888b6b5d78', '遗传倾向:4a2a44556b655abc7196']],
  ['工作记忆任务表现', ['心理特质:552d62059a20c01c0542', '遗传特征:ec7d219db1423aa8fef2', '遗传倾向:31065a6d2029182c8f75']],
  ['风险承担倾向', ['遗传特征:b97e11e0d6fff74cd48c', '心理特质:1177657f1811119a3111', '心理特质:fcdc4f6c1063aafe43a4', '心理特质:705d88e383d0eb12e306', '遗传倾向:d69eea9cbc3f67580731', '遗传倾向:de9e896c79a999fc7594']],
  ['开始吸烟倾向', ['遗传特征:d056c98c94d057e7d24a', '遗传倾向:d056c98c94d057e7d24a']],
  ['疼痛强度感受', ['研究项目:c481adf1eeabc2edf3df', '遗传特征:3b406c9ab81f89c95ffa', '遗传倾向:3b406c9ab81f89c95ffa']],
  ['晕动症倾向', ['遗传特征:5d539df8bb0123915522', '研究项目:319f1b92d95101bab5a0', '遗传倾向:5d539df8bb0123915522']],
  ['见光喷嚏倾向', ['遗传特征:640f463f434e51739074', '研究项目:640f463f434e51739074']],
  ['咖啡因诱发失眠', ['运动基因:5f388987864502b658e4', '遗传特征:5f388987864502b658e4', '营养代谢:18712d11d4c37d6fa205', '营养代谢:c6520677bec3df1bb276']],
  ['髋骨大小', ['遗传特征:356da3916ffc9d33497b', '遗传倾向:356da3916ffc9d33497b']],
  ['坐高占身高比例', ['遗传特征:3d3cc41f7ff6017390df', '遗传倾向:3d3cc41f7ff6017390df']],
  ['腰臀比', ['遗传特征:0dd51fb224ed04cdb4c7', '遗传倾向:0dd51fb224ed04cdb4c7']],
  ['成年身高', ['遗传特征:0293665edeea2d7447b6', '遗传倾向:0293665edeea2d7447b6']],
  ['指长比', ['遗传特征:320654d0ec829664d4ce', '遗传倾向:320654d0ec829664d4ce']],
  ['烧伤后瘢痕柔软度', ['遗传特征:b969e1ddd8fff7d7aaa4', '遗传倾向:cab9417e499a62a12cb8']],
  ['面部皮肤弹性', ['遗传特征:89defc8c181565ff066a', '遗传倾向:89defc8c181565ff066a']],
  ['面部皱纹明显程度', ['遗传特征:5dd8cfc7280261da697f', '皮肤特性:5dd8cfc7280261da697f', '遗传倾向:5dd8cfc7280261da697f']],
  ['眼睛颜色深浅', ['遗传特征:7ac31bb4ffa463e26b4b', '遗传倾向:7ac31bb4ffa463e26b4b']],
  ['头发变白倾向', ['皮肤特性:b3fc657f44aa2e16fd0b', '遗传特征:b3fc657f44aa2e16fd0b', '遗传倾向:b3fc657f44aa2e16fd0b']],
  ['头发卷曲程度', ['遗传特征:1976479187d1360ed491', '遗传倾向:1976479187d1360ed491']],
  ['男性型脱发倾向', ['皮肤特性:6b722c07a051f34870e1', '遗传特征:aa588476d3475458b372', '遗传倾向:6b722c07a051f34870e1']],
  ['儿童期晒伤倾向', ['遗传特征:0373ffc4f7cd11737fa8', '遗传倾向:0373ffc4f7cd11737fa8']],
  ['肤色深浅倾向', ['遗传特征:3f0a5be56f6fbb98f6ed', '皮肤特性:3f0a5be56f6fbb98f6ed', '遗传倾向:3f0a5be56f6fbb98f6ed']],
  ['雀斑形成倾向', ['皮肤特性:cb595eb1953546352f3c', '遗传特征:f8908eef7ed9b39b4c02', '遗传倾向:f8908eef7ed9b39b4c02']],
  ['腋下体味倾向', ['遗传特征:726361243fd431381da1', '皮肤特性:726361243fd431381da1', '遗传倾向:726361243fd431381da1']],
  ['饮酒脸红倾向', ['营养代谢:17f27b1ff544553c7d80', '遗传特征:17f27b1ff544553c7d80']],
  ['耳垢类型', ['遗传特征:e046ca658a3abad29be3', '遗传倾向:e046ca658a3abad29be3']],
  ['外向性', ['心理特质:3a478d50d7b858351997', '心理特质:d800050332f2be6ce53f']],
  ['儿童青少年期攻击性反应倾向', ['心理特质:7eb7728c7090d6aece67', '心理特质:2048aa3020ade0a8e811']],
  ['经验开放性', ['心理特质:5560e44cf5a1d6303d53', '心理特质:9ef79fae77d75219d084']],
  ['读眼神识别他人感受的表现', ['心理特质:bbf0ac49c6d3f04132e3', '遗传倾向:bbf0ac49c6d3f04132e3']],
  ['奖赏任务中的尾状核活动强度', ['心理特质:1baeb147525a316eb28c', '心理特质:c5e26d1013e426848247']],
  ['情绪波动倾向', ['心理特质:f1e9a9305690a7d206ae', '心理特质:00682dcb759308d85a0f']],
  ['低落情绪与兴趣减退倾向', ['心理特质:79a46a1d444168346ac6', '心理特质:1b32ff923609bb8b4e3c']],
  ['焦虑感受倾向', ['心理特质:ca96eea972148f83baf0', '心理特质:9e156d90541ff704bb47']],
  ['新问题推理任务表现', ['心理特质:9939a24743e928dafee6', '心理特质:9cf796598832dd17f3dc', '心理特质:af21ba8efbbd558d4465', '遗传倾向:c83f03b84944cdf0b814', '遗传倾向:9b6af79493e2a5b7497b', '遗传倾向:ffe85a9a565ff199f76e', '遗传倾向:335688f8f55018ffdbcb']],
  ['思维灵活调整表现', ['心理特质:bf477909686d8cb0266d', '心理特质:7278b69706a4a7c5b211']],
  ['综合认知任务表现', ['心理特质:065e2b91eb9ccf1ed4e4', '遗传倾向:065e2b91eb9ccf1ed4e4']],
  ['新问题推理任务表现（多基因研究）', ['心理特质:6b74cb44e8d34f7ce6d5', '心理特质:f9cbcc0a71719381f55b', '遗传倾向:b2862d00ca306728d1b1']],
  ['即时回报偏好', ['心理特质:16822f363e1ecd1b706a', '心理特质:f1d0ca66e03a5912436f', '心理特质:bafb8954543ff9360f97']],
  ['冲动反应倾向', ['心理特质:222045f2bf1686acca70', '心理特质:42043cce5ba3e230f5e8']],
  ['尽责性', ['心理特质:c93ca10bbe2e14fc68ef', '心理特质:4721b0531b1406db364c', '心理特质:a6b23cfef07bec724466']],
  ['甜食喜好', ['研究项目:6506e269baff026371e9', '遗传倾向:65ff75ec203454181ac8']],
  ['阅读障碍', ['健康风险:3f7e93b4915655ceeaa6', '研究项目:3f7e93b4915655ceeaa6']],
  ['反应时间', ['运动基因:00b19f331f9f0d8ca3f3', '研究项目:23167a967bef720e6fbe', '遗传倾向:c974b9ceb5884b96f335']],
  ['双眼皮倾向', ['遗传倾向:92c14f4f8c170cafb379', '研究项目:92c14f4f8c170cafb379']],
  ['碳酸饮料偏好', ['饮食偏好:4679b5069def583b7574', '遗传倾向:4679b5069def583b7574']],
  ['日晒后晒伤倾向', ['暴露风险:7aca2f96a42385081a71', '皮肤特性:91c6344dc956ed9019b4', '皮肤特性:0eb2d2a432e563fdaa76']],
  ['尿液中不同形态砷的比例', ['暴露风险:6525e786631741ab333a', '营养代谢:23b78c19e3201f92517f']],
  ['血清镉水平', ['暴露风险:ce963d6219a0c79f9a37', '营养代谢:51f4095ebe198321fab7']],
  ['血铅水平', ['暴露风险:7fdb4f5cdaebba897618', '营养代谢:4464095f7870d54b35be']],
  ['白细胞介素6水平', ['感染抗性:4e5d93ef75020d9b1bd7', '运动基因:b58cc6b218ceb4ec0ce5', '运动基因:30792fc385113c035198']],
  ['容易出汗的倾向', ['皮肤特性:828e241d3f13111f955b', '运动基因:828e241d3f13111f955b']],
  ['线粒体锰超氧化物歧化酶水平', ['皮肤特性:f6e79cba57ce5adac392', '运动基因:4818dd7a7c42c0c04740']],
  ['儿童动作协调表现', ['运动基因:0e62f9aab5c66859e8d4', '遗传倾向:0e62f9aab5c66859e8d4']],
  ['非优势侧膝关节过伸幅度', ['运动基因:ae951120c004b898a55f', '遗传倾向:ae951120c004b898a55f']],
  ['铁蛋白水平', ['体检分析助手:29426d480276168909b0', '运动基因:8a1feb30203ec7759227']],
  ['血浆DHA比例', ['营养代谢:04457786fb1a27d7f5f1', '运动基因:1686cf8acd2e8a700c39']],
  ['估算肾小球滤过率', ['体检分析助手:88491b3ec81612cc9ad2', '遗传倾向:88491b3ec81612cc9ad2']],
  ['过氧化氢酶水平', ['皮肤特性:61fa52bd5c33541e5657', '营养代谢:cb39c406ed1161b163cf', '遗传倾向:5c2a66c52629b9d5b672']],
  ['叶酸补充剂使用倾向', ['营养代谢:544db4500d9665105158', '遗传倾向:82e9e7dafb80048e98ba']],
  ['脂溢性皮炎发生倾向', ['皮肤特性:7879fd20a45da70bb8e4', '皮肤特性:885f2bf95d5a2aa21f47']],
  ['血管内皮生长因子（VEGF）水平', ['皮肤特性:5bdc788b918e8599ac00', '皮肤特性:fa8adeda2d8243f324b6', '皮肤特性:9d6c8d533a4aabd5eca3']],
  ['玫瑰痤疮症状程度', ['皮肤特性:4c43f05b7b2bae6e9865', '皮肤特性:3d3349ece087392eba22']],
  ['痤疮发生倾向', ['皮肤特性:e496592e9e8e26170cde', '皮肤特性:7a914423e59c15c82917']],
  ['面部皮肤含水程度', ['皮肤特性:dc9f3269c55be77a32f6', '遗传倾向:e2b3346dcb5645208068']],
  ['黑色素瘤', ['健康风险:4910cbe677ebebdf2371', '皮肤特性:4910cbe677ebebdf2371']],
  ['老年斑形成倾向', ['皮肤特性:e414e894da50a4666ee6', '皮肤特性:1f3e18de1576cda7cfa7']],
  ['看电视时长', ['遗传倾向:32135e3927cdc25d3856', '遗传倾向:010aabc974799d4f15d8', '遗传倾向:fce2dedade42e316ca82']],
  ['眉毛浓密程度', ['遗传倾向:6d9b0e74be8b94d3bc5c', '遗传倾向:d114789ed1fccf22ffa4']],
]
const repeatBySource = new Map(repeatTitles.flatMap(([title, keys]) =>
  keys.map((key, rank) => [key, { title, rank }] as const)))

function sourceRules(row: BioReportResult) {
  if (!row.indexId) return
  const item = getResearchTemplateCopy(row) ?? getConsolidatedCopy(row)
  if (!item) return
  const group = groupById.get(item.id)
  const repeat = repeatBySource.get(row.reportType + ':' + item.id)
  if (group || repeat) return { group, repeat }
}

export function selectionGroup(row: BioReportResult) {
  const rules = sourceRules(row)
  return rules?.group ?? rules?.repeat?.title
}

type Identity = Pick<BioReportResult, 'userId' | 'relationId' | 'sampleId' | 'id' | 'reportType' | 'indexId' | 'indexName'>
type Source = Identity & { label: string; title: string }
export type SourcePlan = Source[][]
const identity = (row: Identity) => JSON.stringify([row.userId, row.relationId, row.sampleId, row.reportType, row.indexId, row.id])
const priority = (row: Source) => row.label === '中档' ? 0 : row.label === '低档' ? 1 : 2

// Select a real row, never mix a grade, interpretation or evidence from different sources.
export function buildSourcePlan(rows: BioReportResult[]): SourcePlan {
  const groups = new Map<string, Map<string, Source>>()
  const repeats = new Map<string, Map<string, { rank: number; source: Source }>>()
  for (const row of rows) {
    const { userId, relationId, sampleId, id, reportType, indexId, indexName } = row
    if (!sampleId || !(userId > 0 && Number(relationId) > 0 && id > 0)) continue
    const rules = sourceRules(row)
    if (!rules) continue
    const { group, repeat } = rules
    const display = row.finalDisplay ? row : row.rawDataJson ? asFinalReportRow(row) : undefined
    const label = display?.finalDisplay?.label ?? ''
    const source = { userId, relationId, sampleId, id, reportType, indexId, indexName, label, title: display?.displayName || group || repeat?.title || indexName }
    if (group) {
      const key = JSON.stringify([userId, relationId, sampleId, group])
      const byRow = groups.get(key) ?? new Map<string, Source>()
      byRow.set(identity(row), source)
      groups.set(key, byRow)
    }
    if (repeat && label && display?.displayName === repeat.title) {
      const key = JSON.stringify([userId, relationId, sampleId, repeat.title, label])
      const byRank = repeats.get(key) ?? new Map<string, { rank: number; source: Source }>()
      byRank.set(identity(source), { rank: repeat.rank, source })
      repeats.set(key, byRank)
    }
  }
  const result: SourcePlan = []
  for (const group of groups.values()) {
    const sources = [...group.values()]
    if (new Set(sources.map(x => x.label)).size < 2 ||
        sources.some(x => !['低档', '中档', '高档', '无法判断'].includes(x.label))) continue
    sources.sort((a,b) => priority(a) - priority(b) || a.id - b.id)
    if (priority(sources[0]) < 2) result.push(sources)
  }
  // Keep established conflict selections intact and never put a record in two groups.
  const selected = new Set(result.flat().map(identity))
  for (const byRank of repeats.values()) {
    const sources = [...byRank.values()].sort((a, b) => a.rank - b.rank || a.source.id - b.source.id)
      .map(({ source }) => source).filter(source => !selected.has(identity(source)))
    if (sources.length > 1) result.push(sources)
  }
  return result
}

export function sourceChoices(plan: SourcePlan, row: Identity) {
  return plan.find(group => group.some(x => identity(x) === identity(row))) ?? []
}

export function primaryRows(rows: BioReportResult[], plan: SourcePlan) {
  const folded = new Set(plan.flatMap(group => group.slice(1).map(identity)))
  return rows.filter(row => !folded.has(identity(row)))
}

export function primarySummaries(groups: BioReportTypeSummary[], plan: SourcePlan) {
  return groups.map(group => {
    const anchor = group.previewRows?.[0]
    if (!anchor) return group
    const relevant = plan.filter(([s]) => s.userId === anchor.userId && s.relationId === anchor.relationId && s.sampleId === anchor.sampleId)
    const count = relevant.flatMap(s => s.slice(1)).filter(s => s.reportType === group.reportType).length
    return count ? { ...group, resultCount: Math.max(0, group.resultCount - count),
      previewRows: primaryRows(group.previewRows, relevant) } : group
  })
}

// Reuse the category cache (session and member scoped, RAM only). Never cache raw data.
export async function loadSourcePlan(user: { token: string; userInfo?: { userId?: number | string | null } | null },
  userId: number, relationId: number, read: typeof getBioReportResultPublicListApi): Promise<SourcePlan> {
  if (!user.token || Number(user.userInfo?.userId) !== userId || relationId <= 0) return []
  const cache = memberPages.open<Promise<SourcePlan>>(user, relationId, 'category', 'report-sources-endpoints-v2')
  if (!cache) return []
  if (cache.fresh && cache.value) return cache.value
  const task = (async () => {
    const response = await read({ userId, relationId, reportType: '', includeRawData: true }, true)
    if (!cache.valid() || response.code !== 200 || !Array.isArray(response.data) ||
        !response.data.every(r => r.userId === userId && r.relationId === relationId)) throw Error('REPORT_UPDATED')
    return buildSourcePlan(response.data)
  })()
  cache.save(task)
  try { return await task } catch (error) { cache.drop(); throw error }
}
