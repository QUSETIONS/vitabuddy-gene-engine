import registry from './geneConsolidatedCopy.json'

type Identity = { indexId?: string; indexName: string; reportType?: string }
const byId = new Map(registry.items.map(item => [item.id, item]))
const byName = new Map(registry.items.map(item => [`${item.template}\0${item.sourceName}`, item]))

/** The CSV is keyed by stable ID; a supplied but incorrect ID never falls back to a name. */
export const getConsolidatedCopy = (row: Identity) => {
  const item = row.indexId ? byId.get(row.indexId) : byName.get(`${row.reportType}\0${row.indexName}`)
  return item && item.sourceName === row.indexName && item.template === row.reportType ? item : undefined
}

// Resolve against the verified item and its displayed direction, never a generic tier label.
export function projectSentence(row: Identity, band: string): string {
  const copy = getConsolidatedCopy(row)
  if (!copy || !['低档','中档','高档'].includes(band)) return ''
  if (copy.template === '感染抗性' && copy.title.endsWith('抗体阳性')) {
    const tendency = band === '低档' ? '较低' : band === '中档' ? '处于中等水平' : '较高'
    const subject = copy.title.replace('弓形虫IgG抗体', '弓形虫 IgG 抗体')
    return `从基因看，您出现${subject}的倾向${tendency}。`
  }
  return (copy.bodies as Record<string, string>)[band]?.trim() || ''
}
