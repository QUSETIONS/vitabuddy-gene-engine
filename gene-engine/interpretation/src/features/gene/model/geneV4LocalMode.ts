const key = 'vitabuddy_gene_v4_local_review'
export const isGeneV4LocalHost = () => import.meta.env.DEV && typeof window !== 'undefined'
  && ['localhost', '127.0.0.1', '::1', '[::1]'].includes(window.location.hostname)
export const configureGeneV4LocalReview = (value?: string) => {
  if (!isGeneV4LocalHost() || (value !== '1' && value !== '0')) return
  try { window.sessionStorage.setItem(key, value) } catch { /* Keep the explicit development-server setting when storage is unavailable. */ }
}
export const isGeneV4LocalReviewEnabled = () => {
  if (!isGeneV4LocalHost()) return false
  const configured = import.meta.env.VITE_GENE_V4_LOCAL_REVIEW === '1'
  try { const value = window.sessionStorage.getItem(key); return value === '1' || (value !== '0' && configured) } catch { return configured }
}
export const geneV4RawRequestOptions = () => isGeneV4LocalReviewEnabled() ? { includeRawData: true } : {}

export const geneV4EvidenceHeaders = (): Record<string, string> => isGeneV4LocalReviewEnabled() ? { 'X-VitaBuddy-Local-Evidence': '1' } : {}
