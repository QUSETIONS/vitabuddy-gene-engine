import type { BioReportResult } from '../api/gene'
import { cleanGeneName, type LocusTableRow } from './geneTemplateLocusText'
import fill from './geneLocusFill.json'

type RecordRow = [string,string,string,string]
export type ReviewPanel = {
  key:string; sample:string; item:number; category:string; total:number; genes:number; listed:number; used:number;
  hits:number; read:number; evaluated:number; positive:number; other:number; top:RecordRow[]
}
export function validRecord(r:unknown):r is RecordRow {
  return Array.isArray(r) && r.length===4 && r.every(v=>typeof v==='string') && ['命中','未命中','未读出','未判定'].includes(r[3])
}
export function reviewRow(r: RecordRow): LocusTableRow {
  const [raw,locus,change,hit]=r
  const known=(fill as Record<string,string[]>)[locus]
  const gene=cleanGeneName(raw==='—'?'':raw) || known?.[0] || (raw==='—'?'—':raw)
  return {gene,locus,change,hit}
}
export function reviewPanel(row: BioReportResult, raw:unknown) {
  const data=raw as {review_v1?:ReviewPanel; report65?:boolean; singleReading?:boolean}
  const p=data?.review_v1
  const originalAB=data?.report65===true && data.singleReading===true &&
    /^VB_RESEARCH_20261207_R1_[AB]$/.test(row.sampleId)
  if (!p || p.item!==row.id || p.key!==row.indexId || p.category!==row.reportType ||
      (!originalAB && !/^VB_RESEARCH_COPY_[A-F0-9]{16}$/.test(p.sample)) || p.sample!==row.sampleId ||
      p.listed!==(raw as any)?.research_band_v1?.listed || p.used!==(raw as any)?.research_band_v1?.used ||
      p.total!==(raw as any)?.research_loci_v1?.listed || p.key!==(raw as any)?.research_loci_v1?.project ||
      p.sample!==(raw as any)?.research_loci_v1?.sample || p.category!==(raw as any)?.research_loci_v1?.template ||
      ![p.total,p.read,p.hits,p.evaluated,p.positive,p.genes].every(n=>Number.isSafeInteger(n)&&n>=0) ||
      !p.total || p.read>p.total || p.hits>p.read || p.positive>p.evaluated || p.evaluated>p.read ||
      !Array.isArray(p.top) || p.top.length!==Math.min(p.total,5) || !p.top.every(validRecord)) return
  return p
}
export function reviewSections(p:ReviewPanel,title:string) {
  const disease=p.category==='遗传性疾病'
  const lead=disease && p.genes ? title+'与'+p.genes+'个基因有关，目前已有研究在这些基因上发现了'+p.total+'个可能的突变位点。'
    : '本项目共列出'+p.total+'个位点。'
  const detail=disease?'这些位点都已被数据库收录为致病或可能致病的突变。':''
  const more=p.total>5?'下表只列出其中最主要的5个位点。':''
  const second=detail+more
  const summary=[lead,second].filter(Boolean).map(text=>({label:'',text,refs:[]}))
  const table={title:disease?title+'相关位点（可判读 '+p.read+' / '+p.total+'）'
    :p.total===1?'其他位点，这个位点单独不足以决定结果':'关联位点：命中表示检测到与参考碱基不同的碱基。',rows:p.top.map(reviewRow)}
  return {summary,tables:[table]}
}
