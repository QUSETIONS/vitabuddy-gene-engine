export type LocusView = 'all' | 'diff' | 'gap' | 'sources'
type Detail = [string,string,string,string]
export type LocusPage = {
  ids: number[]; page: number; view: LocusView; total: number; unique: number; read: number[]
  sources?: number; listed?: number|null; repeated?:number; unmapped?:number[]
  same?: number; diff?: number; gap?: number; neither?: number
  rows: Array<{pos:string;excluded?:boolean[];line?:number;chrom?:string;position?:string;reference?:string;reason?:'position'|'reference';details:Detail[];calls:string[];records:number;flag?:'same'|'diff'|'gap'|'neither'}>
}
export const pageSize = 10
const count = (x:unknown): x is number => Number.isSafeInteger(x) && Number(x)>=0
const sameIds = (a:number[],b:number[]) => Array.isArray(a) && a.length===b.length && b.every((id,i)=>a[i]===id)
export function validPage(v:LocusPage, ids:number[], page:number, view:LocusView) {
  if (!v || !sameIds(v.ids,ids) || v.page!==page || v.view!==view || !count(v.unique) ||
    !count(v.total) || (view!=='sources' && v.total>v.unique) || !Number.isSafeInteger(page) || page<1 || page>Math.max(1,Math.ceil(v.total/pageSize))) return false
  if (ids.length===1 && view!=='all' && view!=='sources')return false
  if (v.sources!==undefined && (!count(v.sources)||!count(v.repeated)||
    (v.listed===null ? v.unique+v.sources+v.repeated!==0 : v.listed!==v.unique+v.sources+v.repeated)||
    !Array.isArray(v.unmapped)||v.unmapped.length!==ids.length||!v.unmapped.every(count)))return false
  if(view==='sources' && v.total!==v.sources)return false
  if (ids.length===2 && (![v.same,v.gap,v.diff,v.neither].every(count) ||
    v.same!+v.diff!+v.gap!+v.neither! !== v.unique || (view!=='all'&&v.total!==v[view]))) return false
  return (view!=='all'||v.total===v.unique) && v.read.length===ids.length && v.read.every(n=>count(n)&&n<=v.unique) &&
    v.rows.length===Math.min(pageSize,v.total-(page-1)*pageSize) && new Set(v.rows.map(x=>x.pos)).size===v.rows.length &&
    v.rows.every(r=>{
      if(!Array.isArray(r.details)||!r.details.length||!Array.isArray(r.calls))return false
      if(view==='sources')return count(r.line)&&r.line>0&&r.pos==='source:'+r.line&&
        (r.reason==='position'||r.reason==='reference') && !r.calls.length && !r.flag && !r.excluded
      if(r.calls.length!==ids.length||!r.calls.every(x=>typeof x==='string'))return false
      if(v.sources!==undefined && (!Array.isArray(r.excluded)||r.excluded.length!==ids.length||
        !r.excluded.every((x,i)=>typeof x==='boolean'&&(!x||Boolean(r.calls[i])))))return false
      if(ids.length===1)return !r.flag
      const [left,right]=r.calls
      const normalized=(gt:string)=>gt.split(/[/|]/).sort().join('/')
      const status=left&&right?(normalized(left)===normalized(right)?'same':'diff'):(left||right?'gap':'neither')
      return r.flag===status && (view==='all'||r.flag===view)
    })
}
export function zygosity(call:string) {
  if (!call) return '未判定'
  const parts=call.split(/[|/]/)
  return parts.length===1?'单等位记录':parts[0]===parts[1]?'纯合':'杂合'
}

// Gate the UI on an issued item's own evidence. Authorization remains server-side.
export function researchEvidenceId(
  row: { id?: unknown; sampleId?: unknown; indexId?: unknown; reportType?: unknown },
  raw: unknown,
): number | undefined {
  const id = row.id
  if (typeof id !== 'number' || !Number.isSafeInteger(id) || id < 1 ||
      typeof row.sampleId !== 'string' || !/^VB_RESEARCH_(?:20261207_R1_(?:A|B|C1|C2)|COPY_[A-F0-9]{16})$/.test(row.sampleId)) return
  const data = (raw as { research_loci_v1?: Record<string,unknown> } | null)?.research_loci_v1
  if (data?.schema !== 'VB_RESEARCH_LOCI_V1' || data.sample !== row.sampleId ||
      !row.indexId || data.project !== row.indexId || !row.reportType || data.template !== row.reportType ||
      !count(data.listed) || !data.listed || !Array.isArray(data.rows)) return
  return id
}
