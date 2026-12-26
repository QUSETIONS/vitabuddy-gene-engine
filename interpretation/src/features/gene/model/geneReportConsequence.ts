/** Reader labels for supplied Sequence Ontology annotations, not pathogenicity calls.
 * Definitions: https://useast.ensembl.org/info/genome/variation/prediction/predicted_data.html
 * Never infer a consequence from a gene name, a genotype or a score band.
 */
const meanings: Record<string, string> = {
  synonymous_variant: 'DNA编码发生变化，但对应的氨基酸未改变（同义变异）',
  synonymous: 'DNA编码发生变化，但对应的氨基酸未改变（同义变异）',
  'synonymous snv': 'DNA编码发生变化，但对应的氨基酸未改变（同义变异）',
  同义替换: 'DNA编码发生变化，但对应的氨基酸未改变（同义变异）',
  同义变异: 'DNA编码发生变化，但对应的氨基酸未改变（同义变异）',
  同义突变: 'DNA编码发生变化，但对应的氨基酸未改变（同义变异）',
  missense_variant: '编码变化使对应的氨基酸发生改变（错义变异）',
  错义变异: '编码变化使对应的氨基酸发生改变（错义变异）',
  错义突变: '编码变化使对应的氨基酸发生改变（错义变异）',
  stop_gained: '编码变化产生提前停止蛋白质合成的信号（提前终止）',
  无义突变: '编码变化产生提前停止蛋白质合成的信号（提前终止）',
  frameshift_variant: '插入或缺失改变了后续编码的读取顺序（移码变异）',
  移码变异: '插入或缺失改变了后续编码的读取顺序（移码变异）',
  intron_variant: '变化位于基因的内含子区域（通常在RNA加工时被剪接掉的片段）',
  内含子变异: '变化位于基因的内含子区域（通常在RNA加工时被剪接掉的片段）',
  splice_acceptor_variant: '变化位于RNA剪接片段连接处的受体位置',
  splice_donor_variant: '变化位于RNA剪接片段连接处的供体位置',
  splice_region_variant: '变化位于RNA剪接连接处附近的区域',
  upstream_gene_variant: '变化位于基因起始位置之前的区域（基因上游）',
  downstream_gene_variant: '变化位于基因末端之后的区域（基因下游）',
  intergenic_variant: '变化位于基因之间的区域',
  '5_prime_utr_variant': '变化位于RNA中蛋白质编码部分之前的非翻译区域',
  '3_prime_utr_variant': '变化位于RNA中蛋白质编码部分之后的非翻译区域',
}

export const formatGeneConsequence = (value: unknown): string => {
  if (typeof value !== 'string') return ''
  return [...new Set(value.split(/[&,;]/).map(term => term.trim()).filter(Boolean)
    .map(term => meanings[term.toLowerCase()] ?? term))].join('；')
}
