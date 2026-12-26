export type AssessmentText = { headline: string; explanation: string }
const levels = new Set(['低档', '中档', '高档'])

/** Text formatting only. This function does not calculate a level or approve an interpretation. */
export const formatAssessmentText = (name: string, level: string, meaning: string): AssessmentText | null => {
  const title = name.trim()
  const body = meaning.trim()
    .replace(/^这意味着\s*[：:，,]?\s*/, '')
    .replace(/^从基因层面而言\s*[，,：:]?\s*/, '')
    .trim()
  if (!title || !levels.has(level) || !body) return null
  return {
    headline: `${title}的遗传评估等级为${level}。`,
    explanation: `这意味着，从基因层面而言，${body}`,
  }
}

/** Personal output also requires a reviewed phenotype mapping and a source-verified direction. */
export const formatVerifiedAssessment = (
  name: string, level: string, meaning: string,
  phenotypeMapping: boolean | undefined, interpretationState: string,
): AssessmentText | null => {
  if (phenotypeMapping !== true || interpretationState !== 'verified-direction' || /【|】/.test(meaning)) return null
  return formatAssessmentText(name, level, meaning)
}
