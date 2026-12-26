import { getGeneVariantEvidence, geneLocusStatus } from './geneAssociationEvidence'
import definition from './geneV4Cyp2c19Definition.json'
import { getConsolidatedCopy } from './geneConsolidatedCopy'

type Json = Record<string, any>
export type SpecificResult = { ruleId: string; label: string; kind: string; meaning: string; plainMeaning?: string; basis: string; sourceUrls: string[] }
export type ModelReview = { preserveIntroduction?: boolean; title?: string; introduction: string; meaning: string; sourceUrl: string }
type Input = { indexId?: string; indexName: string; reportType?: string }
type Observations = Map<string, Json>
const key = (coordinate: string, ref: string) => `${coordinate}\0${ref}`
const callAt = (obs: Observations, coordinate: string, ref: string, alt: string) => {
  const c = obs.get(key(coordinate, ref))
  if (!c || c.qualified !== true || c.reference_allele !== ref || c.coordinate !== coordinate) return null
  const alleles = String(c.genotype).toUpperCase().split(/[/|]/)
  if (alleles.length !== 2 || !alleles.every(a => [ref, alt].includes(a))) return null
  if (c.depth != null && (!Number.isFinite(Number(c.depth)) || Number(c.depth) < 8)) return null
  if (c.genotype_quality != null && (!Number.isFinite(Number(c.genotype_quality)) || Number(c.genotype_quality) < 20)) return null
  return { ...c, genotype: alleles.sort().join('/') }
}
const bindings: Record<string, [string, string, string]> = {
  b1587ccb28ff9cfb0d9e: ['亨廷顿舞蹈症', '遗传性疾病', 'reparsed_ExpansionHunter_JSON_and_VCF'],
  bbf35fed5f3342661662: ['APOE 分型', '遗传特征', 'APOE_E4_HAPLOTYPE_COUNT'],
  f4fa9829b41ed47b587b: ['头发粗细与质地遗传', '皮肤特性', 'PUBLISHED_MARKER_rs3827760'],
  '29ac26b898e615a6a961': ['头发粗细', '遗传特征', 'PUBLISHED_MARKER_rs3827760'],
  e046ca658a3abad29be3: ['耳垢类型', '遗传特征', ''],
  '726361243fd431381da1': ['腋臭（狐臭）倾向', '皮肤特性', 'ABCC11_BODY_ODOR'],
  cd20e529ff5b31d012dd: ['瑞舒伐他汀', '药物指南', 'DRUG_COUNT_cd20e529ff5b'],
  '019bea82e0363858aac8': ['利巴韦林', '药物指南', 'CLINPGX_ffbf9c51aac0'],
  '77070cb3a251252bdaed': ['伏立康唑', '药物指南', 'DRUG_COUNT_77070cb3a251'],
  '08112ad64433e7aeecaa': ['奥美拉唑', '药物指南', 'DRUG_COUNT_08112ad64433'],
  c0bebeaff78c03b8b494: ['艾司奥美拉唑', '药物指南', 'DRUG_COUNT_c0bebeaff78c'],
  e358008ed41a053f8b84: ['泮托拉唑', '药物指南', 'DRUG_COUNT_e358008ed41a'],
  e519f8591104abb1f00d: ['地西泮', '药物指南', 'DRUG_COUNT_e519f8591104'],
  '67d8dd722281e6731c9f': ['酒精耐受度', '遗传特征', 'ALDH2_TOLERANCE_COMPONENT'],
  '1caef37040601ddb72e2': ['乙醛清除', '营养代谢', ''],
  d7578ed65540002f6d1d: ['快肌纤维比例', '运动基因', 'ACTN3_FAST_IIX_COMPONENT'],
  fc678de643a04a32058c: ['爆发力潜力 (ACTN3 "速度基因")', '运动基因', ''],
  '75c7523ecf72f38f1ad6': ['叶酸活性转化', '营养代谢', 'MTHFR_MTRR'],
  '4e48ed52336b44457bb3': ['维A转化', '营养代谢', 'BCO1'],
  '7139a30666fec0dfe26d': ['维K凝血', '营养代谢', 'VKORC1_CYP4F2'],
  fa7c05d86a22eff726e2: ['诺如病毒 感染风险 (FUT2基因相关)', '感染抗性', 'HAN_CHINESE_NOROVIRUS_FUT2_RS1047781_DOMINANT_OR_2024'],
  '2cd0da81dde9ba88614e': ['氯吡格雷', '药物指南', 'GWASV2_GCST004264_588079b2'],
  '055e951034b701316d4a': ['舍曲林', '药物指南', 'DRUG_COUNT_055e951034b7'],
}
/** Projects typed by a published allele definition (CYP2C19 drugs, ACTN3 R577X, FUT2 rs1047781, HTT repeat class); shown outside local review. */
export const PUBLISHED_TYPING_IDS = new Set(['2cd0da81dde9ba88614e', '055e951034b701316d4a', '77070cb3a251252bdaed',
  '08112ad64433e7aeecaa', 'c0bebeaff78c03b8b494', 'e358008ed41a053f8b84', 'e519f8591104abb1f00d',
  'd7578ed65540002f6d1d', 'fc678de643a04a32058c', 'fa7c05d86a22eff726e2', 'b1587ccb28ff9cfb0d9e'])
const matches = (row: Input, raw: Json, binding?: [string, string, string]) => !!binding
  && row.indexName === binding[0] && row.reportType === binding[1] && raw.source_model === binding[2]
const iupac: Record<string, string> = { A: 'A', C: 'C', G: 'G', T: 'T', R: 'AG', Y: 'CT', S: 'GC', W: 'AT', K: 'GT', M: 'AC', N: 'ACGT' }

/** A partial three-row preview cannot establish the four-core *2/*2 definition. */
export const matchCyp2c19Star2 = (obs: Observations): boolean => {
  const measured = definition.variants.map((v, i) => ({ i, v, c: obs.get(key(`chr10:${v.position}`, v.ref)) }))
    .filter(x => x.c && x.c.qualified === true && x.c.reference_allele === x.v.ref
      && /^(?:[ACGT])[/|](?:[ACGT])$/.test(String(x.c.genotype))
      && (x.c.depth == null || (Number.isFinite(Number(x.c.depth)) && Number(x.c.depth) >= 8))
      && (x.c.genotype_quality == null || (Number.isFinite(Number(x.c.genotype_quality)) && Number(x.c.genotype_quality) >= 20)))
  const star = definition.namedAlleles.find(a => a.name === '*2')!
  if (!star.alleles.every((allele, i) => {
    if (allele === null) return true
    const call = measured.find(x => x.i === i)?.c
    return call && String(call.genotype).split(/[/|]/).every(a => (iupac[allele] ?? allele).includes(a))
  })) return false
  const named = definition.namedAlleles.filter(a => !a.structuralVariant), pairs: string[] = []
  for (let i = 0; i < named.length; i++) for (let j = i; j < named.length; j++) {
    if (measured.every(({ i: p, v, c }) => {
      const gt = String(c!.genotype).split(/[/|]/), aa = named[i].alleles[p] ?? v.ref, bb = named[j].alleles[p] ?? v.ref
      const a = iupac[aa] ?? aa, b = iupac[bb] ?? bb
      return (a.includes(gt[0]) && b.includes(gt[1])) || (a.includes(gt[1]) && b.includes(gt[0]))
    })) pairs.push(`${named[i].name}/${named[j].name}`)
  }
  return pairs.length === 1 && pairs[0] === '*2/*2'
}

export const norovirusMeaning = (matched: boolean) =>
  matched ? '从基因看，您对常见诺如病毒的易感性可能偏低。'
    : '从基因看，您对常见诺如病毒的易感性属于一般水平。'

export const getGeneV4SpecificResult = (row: Input, raw: Json, obs: Observations): SpecificResult | null => {
  const binding = bindings[row.indexId ?? '']
  if (!matches(row, raw, binding)) return null
  const make = (ruleId: string, label: string, kind: string, meaning: string, basis: string, ...sourceUrls: string[]): SpecificResult =>
    ({ ruleId, label, kind, meaning, basis, sourceUrls })
  if (row.indexId === 'b1587ccb28ff9cfb0d9e') {
    // Repeat results use their dedicated caller, not an unrelated SNV evidence envelope.
    if (raw.full_variant_evidence) return null
    const calls: Json[] = raw.visual_report?.variant_table ?? []
    const repeats = calls.filter(c => c.gene === 'HTT' && c.coordinate === 'chr4:3074876-3074933'
      && c.qualified === true && c.evidence_status === 'dedicated_repeat_call')
    if (repeats.length !== 1) return null
    const m = /^(\d+)\s*[/|]\s*(\d+)\s*(?:次)?$/.exec(String(repeats[0].genotype).trim())
    if (!m) return null
    const a = Number(m[1]), b = Number(m[2]), longest = Math.max(a, b)
    if (Math.min(a, b) < 6 || longest >= 36) return null
    const uniform = /两条序列的结果均为(\d+)次/.exec(JSON.stringify(raw.visual_report?.variant_summary))
    if (uniform && (a !== Number(uniform[1]) || b !== Number(uniform[1]))) return null
    const label = longest <= 26 ? '正常重复类别' : '中间重复类别'
    return make('HTT_REPEAT_CLASS', label, '专项重复结果', `HTT CAG重复为${a} / ${b}次，属于${label}。`,
      `依据HTT专项重复调用；最长重复为${longest}次，按专项重复区间解释。`, 'https://www.ncbi.nlm.nih.gov/sites/books/NBK1305/')
  }
  if (row.indexId === 'bbf35fed5f3342661662') {
    const a = callAt(obs, 'chr19:44908684', 'T', 'C'), b = callAt(obs, 'chr19:44908822', 'C', 'T')
    if (!a || !b) return null
    // Two heterozygous positions require phase; never guess ε2/ε4 from unphased calls.
    const label = b.genotype === 'C/C' ? ({ 'T/T': 'ε3/ε3', 'C/T': 'ε3/ε4', 'C/C': 'ε4/ε4' } as Record<string, string>)[a.genotype]
      : a.genotype === 'T/T' ? ({ 'C/T': 'ε2/ε3', 'T/T': 'ε2/ε2' } as Record<string, string>)[b.genotype] : null
    if (!label) return null
    const copies = label.split('/').filter(a => a === 'ε4').length
    const meaning = copies ? `您携带${copies}份ε4版本，这与晚发型阿尔茨海默病的遗传风险增加有关，属于风险线索。`
      : '本次未检出APOE的ε4版本。'
    return make('APOE_COMMON_TYPE', label, '常见基因分型', `您的APOE分型为${label}；${meaning}`,
      `实测rs429358为${a.genotype}，rs7412为${b.genotype}；两位点共同确定常见分型。`,
      'https://www.ncbi.nlm.nih.gov/books/NBK605938/table/lecanemab.T.common_apoe_allele_minimum_v/',
      'https://medlineplus.gov/genetics/gene/apoe/')
  }
  if (row.indexId === 'fa7c05d86a22eff726e2') {
    const c = callAt(obs, 'chr19:48703374', 'A', 'T')
    if (!c) return null
    const n = c.genotype.split('/').filter(a => a === 'T').length
    return make('FUT2_RS1047781_COMPONENT', n ? '易感性偏低' : '易感性一般', 'FUT2位点分型',
      norovirusMeaning(n > 0),
      '按GRCh38 chr19:48703374 A>T解释；T对应文献中常称385A>T的弱分泌相关版本。本条报告该位点分型；诺如病毒感染风险另需结合病毒型别、暴露和其他FUT2变异。',
      'https://pubmed.ncbi.nlm.nih.gov/8621666/', 'https://pubmed.ncbi.nlm.nih.gov/33835481/',
      'https://pmc.ncbi.nlm.nih.gov/articles/PMC10000471/')
  }
  if (binding[2] === 'ALDH2_TOLERANCE_COMPONENT' || row.indexId === '1caef37040601ddb72e2') {
    const c = callAt(obs, 'chr12:111803962', 'G', 'A')
    if (!c) return null
    const n = c.genotype.split('/').filter(a => a === 'A').length
    const result = make('ALDH2_RS671_COMPONENT', `ALDH2 rs671 ${c.genotype}型`, '乙醛代谢相关分型',
      n ? '从基因看，您饮酒后乙醛分解可能偏慢。'
        : '从基因看，您没有检出会让乙醛分解变慢的常见基因变化。',
      '本条按rs671的G/A版本解释乙醛代谢相关分型；该分型不换算为个人酒量或饮酒安全量。',
      'https://pubmed.ncbi.nlm.nih.gov/2024727/', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC7530747/')
    if (row.reportType === '营养代谢') result.plainMeaning = n
      ? '本次检出与乙醛分解变慢有关的常见基因变化。'
      : '在本次检查的位置，未检出与乙醛分解变慢有关的常见基因变化。'
    return result
  }
  if (binding[2] === 'ACTN3_FAST_IIX_COMPONENT' || row.indexId === 'fc678de643a04a32058c') {
    const c = callAt(obs, 'chr11:66560624', 'C', 'T')
    if (!c) return null
    const type = ({ 'C/C': 'R/R', 'C/T': 'R/X', 'T/T': 'X/X' } as Record<string, string>)[c.genotype]
    return make('ACTN3_R577X_COMPONENT', `ACTN3 ${type}型`, '肌纤维相关分型',
      type === 'R/R' ? '从基因看，您的爆发力潜力较好：ACTN3为R/R型，两份基因都能制造快肌纤维里的α-辅肌动蛋白-3。'
        : type === 'R/X' ? '从基因看，您的爆发力潜力处于中等水平：ACTN3为R/X型，介于更擅长爆发用力的R/R型和较弱的X/X型之间。'
          : '从基因看，您的爆发力潜力偏弱：ACTN3为X/X型，快肌纤维里缺少α-辅肌动蛋白-3。',
      'rs1815739的C版本对应R，T版本对应终止版本X；本条报告基因分型，不换算为个人快肌纤维百分比或运动成绩。',
      'https://pubmed.ncbi.nlm.nih.gov/12879365/', 'https://pubmed.ncbi.nlm.nih.gov/17848603/')
  }
  if (binding[2] === 'VKORC1_CYP4F2') {
    const vkorc1 = callAt(obs, 'chr16:31096368', 'C', 'T'), cyp4f2 = callAt(obs, 'chr19:15879621', 'C', 'T')
    if (!vkorc1 || !cyp4f2) return null
    // Both common transcript names are reverse complements of these genomic alleles.
    const type = ({ 'C/C': 'G/G', 'C/T': 'A/G', 'T/T': 'A/A' } as Record<string, string>)[vkorc1.genotype]
    const n = cyp4f2.genotype.split('/').filter(a => a === 'T').length
    const relation = type === 'G/G' ? '未检出-1639A版本' : '携带与较低华法林剂量需求相关的-1639A版本'
    const result = make('VKORC1_CYP4F2_COMMON_GENOTYPES', '维K相关双位点分型', '维K循环相关位点分型',
      `您的VKORC1为-1639 ${type}型，${relation}；CYP4F2${n ? `检出${n}份V433M版本` : '未检出V433M版本'}。`,
      `rs9923231实测${vkorc1.genotype}，按常用-1639G>A命名解释；rs2108622实测${cyp4f2.genotype}，基因组T对应V433M版本。该结果不衡量当前维K水平、凝血状态或过敏风险，也不生成华法林剂量；用药需结合CYP2C9等基因、临床资料及INR。`,
      'https://pmc.ncbi.nlm.nih.gov/articles/PMC5546947/',
      'https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/9923231',
      'https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/2108622')
    const vkorPlain = type === 'G/G'
      ? '本次未检出与较低华法林用量有关的这项常见基因变化。'
      : '若您使用华法林，本次检出的基因变化与较低的用量需求有关。'
    result.plainMeaning = vkorPlain + (n ? '另检出一项与华法林用量差异有关的常见变化。' : '') + '具体用量由医生结合凝血检查确定。'
    return result
  }
  if (binding[2] === 'MTHFR_MTRR') {
    const c677 = callAt(obs, 'chr1:11796321', 'G', 'A'), a1298 = callAt(obs, 'chr1:11794419', 'T', 'G')
    const mtrr = callAt(obs, 'chr5:7870860', 'A', 'G')
    if (!c677 || !a1298 || !mtrr) return null
    // Common transcript names use the reverse complement of genomic GRCh38 alleles.
    const type677 = ({ 'G/G': 'CC', 'A/G': 'CT', 'A/A': 'TT' } as Record<string, string>)[c677.genotype]
    const type1298 = ({ 'T/T': 'AA', 'G/T': 'AC', 'G/G': 'CC' } as Record<string, string>)[a1298.genotype]
    const n677 = c677.genotype.split('/').filter(a => a === 'A').length
    const n1298 = a1298.genotype.split('/').filter(a => a === 'G').length
    const variants = n677 + n1298 ? `检出C677T变异${n677}份、A1298C变异${n1298}份`
      : '未检出C677T和A1298C这两个常见变异'
    const result = make('MTHFR_MTRR_COMMON_GENOTYPES', '叶酸相关常见分型', '叶酸相关位点分型',
      `您的MTHFR为677${type677}、1298${type1298}，${variants}；MTRR rs1801394为${mtrr.genotype}。`,
      '三个实测位点分别解释，不据此推算个人叶酸转化率、血液叶酸水平或补剂剂量；常见MTHFR变异不是避免普通叶酸的理由。',
      'https://www.cdc.gov/folic-acid/data-research/mthfr/index.html',
      'https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/1801394')
    result.plainMeaning = (n677 + n1298
      ? '本次检出了常见的叶酸代谢相关基因变化。'
      : '这次检查的两种常见叶酸代谢相关基因变化，均未检出。')
      + (mtrr.genotype.includes('G') ? '另一处检测位置发现了常见差异，具体记录见下方。' : '另一处检测位置也未检出本项关注的常见变化。')
    return result
  }
  if (binding[2] === 'BCO1') {
    const r267s = callAt(obs, 'chr16:81268089', 'A', 'T'), a379v = callAt(obs, 'chr16:81280891', 'C', 'T')
    if (!r267s || !a379v) return null
    const n267 = r267s.genotype.split('/').filter(a => a === 'T').length
    const n379 = a379v.genotype.split('/').filter(a => a === 'T').length
    const describe = (count: number, name: string) => count ? `检出${count}份${name}版本` : `未检出${name}版本`
    const result = make('BCO1_TWO_LOCUS_GENOTYPES', 'BCO1双位点分型', '维A转化相关位点分型',
      `在与β-胡萝卜素转化差异有关的两个BCO1位点中，您${describe(n267, 'R267S')}，${describe(n379, 'A379V')}。`,
      `实测rs12934922为${r267s.genotype}、rs7501331为${a379v.genotype}；分别报告两位点版本份数，不推断相位，不把研究中的转换效率换算为本人百分比或维A缺乏诊断。`,
      'https://pubmed.ncbi.nlm.nih.gov/19103647/',
      'https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/12934922',
      'https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/7501331')
    const kinds = Number(n267 > 0) + Number(n379 > 0)
    result.plainMeaning = (kinds
      ? `本次检出${kinds === 1 ? '一种' : '两种'}与维生素A转化有关的常见基因变化。`
      : '本次未检出这两种与维生素A转化有关的常见基因变化。')
      + '这里的转化指把食物中的β-胡萝卜素变成维生素A。'
    return result
  }
  if (binding[2] === 'PUBLISHED_MARKER_rs3827760') {
    const c = callAt(obs, 'chr2:108897145', 'A', 'G')
    if (!c) return null
    const n = c.genotype.split('/').filter(a => a === 'G').length
    return make('EDAR_HAIR_COMPONENT', '明确性状线索', '发丝粗细相关性状', n
      ? '您的发丝偏粗。'
      : '您的发丝偏细。',
      `依据EDAR实测位点解释发丝粗细相关倾向。`, 'https://pubmed.ncbi.nlm.nih.gov/18065779/')
  }
  if (row.indexId === 'e046ca658a3abad29be3') {
    const c = callAt(obs, 'chr16:48224287', 'C', 'T')
    if (!c) return null
    // GRCh38 NC_000016.10:g.48224287C>T is the reverse complement of c.538G>A.
    const type = c.genotype === 'T/T' ? '偏干型' : '偏湿型'
    return make('ABCC11_EARWAX_COMPONENT', '明确性状线索', '耳垢类型相关性状',
      `您的耳垢类型具有${type}的遗传倾向。`,
      `ABCC11 rs17822931实测为${c.genotype}；基因组C/T与文献编码链G/A互补，T/T对应干型，C/T或C/C对应湿型。`,
      'https://www.nature.com/articles/ng1733', 'https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/17822931')
  }
  if (binding[2] === 'ABCC11_BODY_ODOR') {
    const c = callAt(obs, 'chr16:48224287', 'C', 'T')
    if (!c || c.genotype !== 'T/T') return null
    return make('ABCC11_ODOR_COMPONENT', '明确性状线索', '腋下气味相关性状',
      '您的腋下体味较轻。',
      '依据ABCC11位点解释特定腋下气味成分的遗传差异。', 'https://pubmed.ncbi.nlm.nih.gov/19710689/')
  }
  if (row.indexId === 'cd20e529ff5b31d012dd') {
    const c = callAt(obs, 'chr4:88131171', 'G', 'T')
    if (!c || c.genotype !== 'G/T') return null
    return make('ABCG2_ROSUVASTATIN_COMPONENT', '单基因药代提示', 'ABCG2转运功能',
      '相关基因提示，身体运送瑞舒伐他汀的能力可能较弱，药物在体内的量可能较高。',
      '本条解释ABCG2单基因药代关联；整体用药评估还需结合其他基因和用药资料。',
      'https://pmc.ncbi.nlm.nih.gov/articles/PMC9035072/')
  }
  if (row.indexId === '019bea82e0363858aac8') {
    const a = callAt(obs, 'chr20:3213196', 'C', 'A'), b = callAt(obs, 'chr20:3213247', 'A', 'C')
    if (!a || !b || a.genotype !== 'C/C' || b.genotype !== 'A/A') return null
    return make('ITPA_TWO_LOCUS_COMPONENT', '双位点功能提示', 'ITPA研究型组合',
      '这两个ITPA位置未检出本项关注的功能减弱版本。',
      '按两个实测位点解释ITPA研究型功能组合；该结果是基因组合分类，未测量酶活性或当前贫血情况。',
      'https://pmc.ncbi.nlm.nih.gov/articles/PMC3283113/')
  }
  if (row.indexId === '2cd0da81dde9ba88614e' || row.indexId === '055e951034b701316d4a') {
    if (!matchCyp2c19Star2(obs)) return null
    const clopidogrel = row.indexId === '2cd0da81dde9ba88614e'
    return make(clopidogrel ? 'CYP2C19_CLOPIDOGREL_COMPONENT' : 'CYP2C19_SERTRALINE_COMPONENT', 'CYP2C19慢代谢型', 'CYP2C19药物相关分型',
      clopidogrel
        ? '您的基因结果提示，身体把氯吡格雷变成有效成分的能力可能较弱，预防血栓的作用可能减弱；用药方案由医生评估。'
        : '您的结果提示，舍曲林通过这条代谢途径分解得可能较慢，在体内可能停留更久；用药方案由医生评估。',
      `依据同一样本上下文的rs12769205、rs58973490、rs4244285、rs3758581及已测定义位点，在当前非结构变异定义范围内与CYP2C19 *2/*2匹配。原项目的GWAS/位点计数记录保留，未用于本次药代判定。${clopidogrel ? '本条解释前体药物活化减少；用药方案由医生结合适应证、合并用药及临床资料评估。' : '本条解释CYP2C19部分；舍曲林整体用药评估还需结合CYP2B6分型、合并用药及临床资料。'}`,
      clopidogrel ? 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9287492/' : 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10564324/',
      definition.sourceUrl)
  }
  if (binding[2].startsWith('DRUG_COUNT_') && matchCyp2c19Star2(obs)) {
    const isDiazepam = row.indexName === '地西泮', isEsomeprazole = row.indexName === '艾司奥美拉唑'
    return make('CYP2C19_STAR2_COMPONENT', '慢代谢型', 'CYP2C19药代分型',
      `慢代谢型提示，身体通过CYP2C19分解${row.indexName}可能较慢，药物在体内的量可能较高；用药方案由医生评估。`,
      `依据四个*2核心位点及已测定义位点的非结构等位基因组合核对；药物建议需结合具体处方与临床资料。`,
      isDiazepam || isEsomeprazole ? 'https://www.fda.gov/medical-devices/precision-medicine/table-pharmacogenetic-associations'
        : row.indexName === '伏立康唑' ? 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5474211/' : 'https://pmc.ncbi.nlm.nih.gov/articles/PMC7868475/',
      definition.sourceUrl)
  }
  return null
}

const modelBindings: Record<string, [string, string, string]> = {
  c4a55eb373d17c30ad29: ['维C维持', '营养代谢', 'SLC23'],
  'b68a508f1f8ec2ffd68f': ['辛伐他汀', '药物指南', 'DRUG_COUNT_b68a508f1f8e'],
  'cfb14e81d888e4a4c9de': ['普伐他汀', '药物指南', 'DRUG_COUNT_cfb14e81d888'],
  d3d40a6bfbb101166896: ['氟西汀', '药物指南', 'DRUG_COUNT_d3d40a6bfbb1'],
  '2cd0da81dde9ba88614e': ['氯吡格雷', '药物指南', 'GWASV2_GCST004264_588079b2'],
  '055e951034b701316d4a': ['舍曲林', '药物指南', 'DRUG_COUNT_055e951034b7'],

  '779f0bbf8346d0be37bc': ['超敏C反应蛋白', '体检分析助手', 'PGS002880'],
  d1313415845f5b4e1fca: ['尼古丁代谢', '营养代谢', 'PGS004909'],
  '544db4500d9665105158': ['B9', '营养代谢', 'PGS001045'],
  '82e9e7dafb80048e98ba': ['维生素补充剂偏好', '遗传倾向', 'PGS001045'],
  c6520677bec3df1bb276: ['焦虑感应', '营养代谢', 'GWASV2_GCST001586_cc9b2e9e'],
  '18712d11d4c37d6fa205': ['睡眠干扰度', '营养代谢', 'GWASV2_GCST001586_cc9b2e9e'],
  '5f388987864502b658e4': ['咖啡因敏感性', '运动基因', 'GWASV2_GCST001586_cc9b2e9e'],
}
/** Project naming depends on the source endpoint, never on a person's grade. */
export const getGeneV4ModelTitle = (row: Input, raw?: Json): string | undefined => {
  const binding = modelBindings[row.indexId ?? '']
  if (!matches(row, raw ?? { source_model: binding?.[2] }, binding)) return undefined
  return getConsolidatedCopy(row)?.title
}
export const getGeneV4ModelReview = (row: Input, raw: Json, obs: Observations): ModelReview | null => {
  const binding = modelBindings[row.indexId ?? '']
  if (!matches(row, raw, binding)) return null
  if (row.indexId === '2cd0da81dde9ba88614e' || row.indexId === '055e951034b701316d4a') return {
    preserveIntroduction: true, introduction: '',
    meaning: `${row.indexName}按药物特异的CYP2C19分型规则解释；当前CYP2C19输入尚未形成已核实的对应分型，已保存的计数与位点记录保留作来源记录。`,
    sourceUrl: row.indexId === '2cd0da81dde9ba88614e' ? 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9287492/' : 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10564324/',
  }
  if (['SLC23', 'DRUG_COUNT_d3d40a6bfbb1', 'DRUG_COUNT_b68a508f1f8e', 'DRUG_COUNT_cfb14e81d888'].includes(binding[2])) {
    const evidence = getGeneVariantEvidence(raw)
    const called = evidence.rows.filter(c => c.qualified === true && ['difference', 'reference'].includes(geneLocusStatus(c))).length
    const input = evidence.complete ? `完整附录已接入${evidence.rows.length}个位置，其中${called}个有合格调用。` : '当前展示已保存的位点摘要，完整附录尚待接入。'
    if (binding[2] === 'SLC23') return { preserveIntroduction: true, introduction: '',
      meaning: `${input}现有规则把5个位点按等权计数处理；来源研究关注血浆维生素C浓度。该计数对应的倾向分档规则尚待补齐。`,
      sourceUrl: 'https://pubmed.ncbi.nlm.nih.gov/23737080/' }
    if (binding[2] === 'DRUG_COUNT_d3d40a6bfbb1') return { preserveIntroduction: true, introduction: '',
      meaning: `${input}氟西汀及其活性代谢物需要按药物特异证据解释。CPIC未提供氟西汀的基因指导剂量建议；本项整体分档规则尚待核定。`,
      sourceUrl: 'https://pmc.ncbi.nlm.nih.gov/articles/PMC10564324/' }
    return { preserveIntroduction: true, introduction: '',
      meaning: `${input}${row.indexName}相关解释需要核对SLCO1B1的完整等位基因组合及转运功能。现有记录保留，星号分型与本药物的分档规则尚待核定。`,
      sourceUrl: 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9035072/' }
  }
  if (binding[2] === 'PGS001045') return {
    preserveIntroduction: row.reportType === '营养代谢',
    title: getGeneV4ModelTitle(row, raw), introduction: '研究比较是否使用叶酸补充剂的遗传关联。模型包含序列变异和HLA分型成分，描述的是补充剂使用行为。',
    meaning: '当前按已保存的位点展示记录；完整研究模型还需对应的HLA分型和序列变异输入。血液叶酸水平应通过化验了解。',
    sourceUrl: 'https://www.pgscatalog.org/score/PGS001045/',
  }
  if (binding[2] === 'PGS002880') {
    const known = [callAt(obs, 'chr7:99477415', 'T', 'C'), callAt(obs, 'chr19:47857434', 'T', 'A')].filter(Boolean).length
    return { introduction: '本项研究模型描述C反应蛋白水平的遗传关联，包含两个序列变异；实际C反应蛋白水平来自血液检测。',
      meaning: `两个模型位置中，当前取得${known}个合格输入。${known < 2 ? '其余位置待补齐，已测部分贡献单独保留。' : '模型位点已取得，完整分数及分档仍按对应模型规则核对。'}`,
      sourceUrl: 'https://www.pgscatalog.org/score/PGS002880/' }
  }
  if (binding[2] === 'PGS004909') return {
    preserveIntroduction: row.reportType === '营养代谢',
    introduction: '本项研究测量尼古丁代谢物比值。模型同时使用普通SNP与CYP2A6星号等位基因，其中包括缺失及杂交类型。',
    meaning: '当前展示已测SNP记录。完整模型还需CYP2A6 *2、*9、*4、*12等位基因输入；结构变异和星号分型需按专用结果接入。',
    sourceUrl: 'https://www.pgscatalog.org/score/PGS004909/',
  }
  const mismatch = row.indexName === '焦虑感应'
  return { title: getGeneV4ModelTitle(row, raw),
    preserveIntroduction: row.reportType === '营养代谢',
    introduction: mismatch ? '焦虑是紧张、担忧或不安的感受，可能伴随心跳加快、坐立不安或难以集中注意。本项目关注这类感受的个体差异。'
      : '本项来源研究记录咖啡因相关的睡眠干扰，包括摄入咖啡因后难以入睡的情况。',
    meaning: mismatch ? '当前保留实测位点，焦虑感应的具体结论待接入匹配该表型的规则。'
      : '当前保留与咖啡因相关睡眠干扰研究对应的位点记录；单个位点的记录尚未形成明确个人分型。',
    sourceUrl: 'https://pubmed.ncbi.nlm.nih.gov/22754043/' }
}
