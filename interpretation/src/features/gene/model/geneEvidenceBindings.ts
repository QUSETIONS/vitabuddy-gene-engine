import catalog from './geneEvidenceBindings.json'
import { getConsolidatedCopy } from './geneConsolidatedCopy'

type Identity = { indexId?: string; indexName: string; reportType?: string; rawDataJson?: string | null }
type Evaluation = {
  findings?: Array<{ ruleId: string; evidenceClass: string; sourceRuleIds?: string[] }>
  specificResult?: { ruleId: string; label: string } | null
}
const byId = new Map(catalog.items.map(item => [item.id, item]))

/** Project evidence is registration metadata, not a new score or a personal finding. */
export const getGeneProjectEvidence = (row: Identity) => {
  const copy = getConsolidatedCopy(row)
  const item = copy && byId.get(copy.id)
  if (!item || item.name !== row.indexName || item.template !== row.reportType) return undefined
  if (row.rawDataJson) {
    try {
      const raw = JSON.parse(row.rawDataJson)
      if ((raw.canonical_item_id ?? raw.trait_id) !== item.id || raw.name_cn !== item.name
        || raw.template_name !== item.template || raw.source_model !== item.sourceModel) return undefined
    } catch { return undefined }
  }
  return item
}

/** Only a verified existing adapter/finding activates its corresponding component. */
export const resolveGeneProjectEvidence = (row: Identity, evaluation: Evaluation) => {
  const item = getGeneProjectEvidence(row)
  if (!item) return undefined
  const matchedComponents = catalog.components.filter(component => item.componentIds.includes(component.id)
    && (component.requiresMatchedFinding
      ? evaluation.findings?.some(f => f.ruleId === component.adapterRuleId && f.evidenceClass === component.evidenceClass)
      : evaluation.specificResult?.ruleId === component.adapterRuleId && component.acceptedLabels.includes(evaluation.specificResult.label)))
  const registeredRules = catalog.executionRules.filter(rule => item.executionRuleIds.includes(rule.id))
  const matchedRules = registeredRules.filter(rule => rule.route === 'finding'
    ? evaluation.findings?.some(f => f.evidenceClass === rule.evidenceClass
      && [f.ruleId, ...f.sourceRuleIds ?? []].some(id => rule.matchRuleIds.includes(id)))
    : !!evaluation.specificResult && rule.matchRuleIds.includes(evaluation.specificResult.ruleId)
      && (!rule.acceptedLabels.length || rule.acceptedLabels.includes(evaluation.specificResult.label)))
  return { projectId: item.id, sourceModel: item.sourceModel, bindingStatus: item.bindingStatus,
    registeredClasses: item.evidenceClasses, sourceUrls: item.sourceUrls,
    registeredRules: registeredRules.map(r => ({ id: r.id, evidenceClass: r.evidenceClass, route: r.route, label: r.label })),
    matchedRules: matchedRules.map(r => ({ id: r.id, evidenceClass: r.evidenceClass, label: r.label, sourceUrls: r.sourceUrls })),
    matchedComponents: matchedComponents.map(c => ({ id: c.id, evidenceClass: c.evidenceClass, label: c.label, scope: c.scope, sourceUrls: c.sourceUrls })) }
}

/** Folded provenance only: neither the conclusion nor original variant records change. */
export const geneProjectEvidenceNote = (row: Identity, evaluation: Evaluation = {}) => {
  const item = getGeneProjectEvidence(row)
  if (!item) return null
  const resolved = resolveGeneProjectEvidence(row, evaluation)
  const matched = resolved?.matchedComponents.map(c => c.label).join('、')
  const scope = item.sourceSupplement ? `来源表型：${item.sourceSupplement.endpoint}。范围说明：${item.sourceSupplement.limits}` : ''
  return { label: '项目证据来源',
    text: `来源模型：${item.sourceModel || '专项位点规则'}；已登记${item.sourceUrls.length}个项目来源、${item.clinicalRuleIds.length}条变异规则${item.adapterId ? '及专项判定模块' : ''}，对应${item.executionRuleIds.length}条执行登记。${matched ? `本次匹配的证据分类：${matched}。` : ''}${scope}`,
    refs: item.sourceUrls.map((url, i) => ({ id: `PROJECT_EVIDENCE_${i}`, title: '已归档的项目证据', url })) }
}
