import type { BioReportResult } from '../api/gene'
import { readResearchResult } from './researchReportResult'
import { readResearchLoci } from './researchLoci'
import { parseBioReportRawData } from './bioReportPage'
import { buildResearchTemplateDetail, getResearchTemplateCopy, researchReadingLabel } from './researchReportTemplate'
import { PAIR_SIDES, isResearchPairIdentity, type PairScope, type PairSide, type Sides } from './researchPairScope'
export type PairProject = { key:string; title:string; category:string; sourceTitle:string; rows:Sides<BioReportResult>; bands:Sides<string>; changed:boolean }
const keyOf = (r: BioReportResult) => JSON.stringify([r.reportType,r.indexId])
const isRow = (r: BioReportResult, scope: PairScope, s: PairSide) =>
  isResearchPairIdentity(r,scope,s) && Boolean(readResearchResult(r,null))
export function indexResearchPair(input: Sides<BioReportResult[]>, scope: PairScope): PairProject[] | null {
  if (!input.C1.length || !input.C2.length) return null
  const maps = {C1:new Map<string,BioReportResult>(),C2:new Map<string,BioReportResult>()}
  for(const s of PAIR_SIDES) {
    const ids=new Set<number>()
    for(const r of input[s]) {
      const key=keyOf(r), id=Number(r.id)
      if (!isRow(r,scope,s) || maps[s].has(key) || ids.has(id)) return null
      ids.add(id); maps[s].set(key,r)
    }
  }
  const out: PairProject[]=[]
  for(const [key,C1] of maps.C1) {
    const C2=maps.C2.get(key)
    if(!C2 || Number(C1.id)===Number(C2.id)) continue
    const left=readSide(C1),right=readSide(C2)
    const a=left.result.htt?.counts ?? left.result.label,b=right.result.htt?.counts ?? right.result.label
    out.push({key,title:left.title || getResearchTemplateCopy(C1)?.title || C1.indexName,sourceTitle:C1.indexName,category:C1.reportType,rows:{C1,C2},bands:{C1:a,C2:b},changed:a!==b})
  }
  return out
}

function readSide(r: BioReportResult) {
  const raw=parseBioReportRawData(r.rawDataJson)
  const source=readResearchResult(r,raw)!
  const view=raw && buildResearchTemplateDetail(r,raw)
  const result=view ? { ...source, label:view.band,
    field:['低档','中档','高档'].includes(view.band)?'报告档位':'报告结果',
    conclusion:view.riskMeaning || view.resultStatus || source.conclusion } : source
  return {result,title:view?.title,bandLabel:view?.bandLabel || researchReadingLabel(r,result.field),
    variants:readResearchLoci(r,raw)?.variants || []}
}
type Variant = ReturnType<typeof readSide>['variants'][number]
const call = (v?:Variant) => /^[ACGT]+(?:[/|][ACGT]+)?$/.test(v?.genotype||'') ? v!.genotype.split(/[/|]/).sort().join('/') : ''
export function buildPairDetail(input: Sides<BioReportResult>,scope: PairScope,project: PairProject) {
  if(PAIR_SIDES.some(s=>!isRow(input[s],scope,s)||keyOf(input[s])!==project.key||Number(input[s].id)!==Number(project.rows[s].id))) return null
  const sides={C1:readSide(input.C1),C2:readSide(input.C2)}
  const union=new Map<string,{C1?:Variant;C2?:Variant}>()
  for(const s of PAIR_SIDES) for(const v of sides[s].variants) {
    const row=union.get(v.coordinate)||{};row[s]=v;union.set(v.coordinate,row)
  }
  const loci=Array.from(union.entries()).map(([coordinate,{C1,C2}])=>{
    const a=call(C1),b=call(C2)
    return {coordinate,name:C1?.locus||C2?.locus||coordinate,
      alternateName:C1&&C2&&C1.locus!==C2.locus?C2.locus:'',
      C1:C1?(a?C1.genotype:'未读出'):'原报告未列出',C2:C2?(b?C2.genotype:'未读出'):'原报告未列出',
      state:!C1||!C2?'仅一边列出':!a||!b?'未能对照':a===b?'基因型一致':'基因型不同'}
  })
  const a=sides.C1.result.htt, b=sides.C2.result.htt
  const repeatSummary = a && b ? (a.counts===b.counts ? 'CAG 重复次数一致' : 'CAG 重复次数不同')
    : a || b ? '仅一份报告有 CAG 重复次数，暂不能对照' : ''
  return {sides,loci,repeatSummary,changed:a || b ? a?.counts!==b?.counts : sides.C1.result.label!==sides.C2.result.label,
    different:loci.filter(v=>v.state==='基因型不同').length,bothCalled:loci.filter(v=>v.state==='基因型一致'||v.state==='基因型不同').length}
}
