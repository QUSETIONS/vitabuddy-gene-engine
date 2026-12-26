import MiniSearch from 'minisearch'

// Deliberately narrow reviewed aliases: related concepts are not clinical synonyms.
const TERM_GROUPS = [
  ['牛奶', '牛乳'],
  ['乙肝', '乙型肝炎'],
  ['丙肝', '丙型肝炎'],
  ['流感', '流行性感冒'],
  ['hpv', '人乳头瘤病毒', '人类乳头瘤病毒'],
]
const EQUIVALENT_TERMS = new Map(TERM_GROUPS.flatMap(group => group.map(term => [term, group.filter(other => other !== term)])))
const normalize = (value) => String(value || '').normalize('NFKC').toLocaleLowerCase()

// CJK overlapping bigrams retain Chinese phrase signal; Latin words remain whole.
export function tokenizeReportText(value) {
  const groups = normalize(value).match(/[\u3400-\u9fff]+|[a-z0-9]+/g) || []
  const terms = []
  for (const group of groups) {
    if (/^[\u3400-\u9fff]+$/.test(group)) {
      if (group.length === 1) terms.push(group)
      else for (let i = 0; i < group.length - 1; i += 1) terms.push(group.slice(i, i + 2))
    } else terms.push(group)
  }
  return terms
}

// Build a normalized string with a source-offset map so highlighted text is original text.
function normalizedWithOffsets(value) {
  let normalized = '', offset = 0
  const starts = [], ends = []
  for (const character of value) {
    const part = normalize(character)
    for (let i = 0; i < part.length; i += 1) { starts.push(offset); ends.push(offset + character.length) }
    normalized += part
    offset += character.length
  }
  return { normalized, starts, ends }
}

/** Return only an actual textual match, not an inferred medical conclusion. */
export function findKeywordMatch(fields, keyword) {
  const needle = normalize(String(keyword || '').trim())
  if (!needle) return null
  for (const field of Array.isArray(fields) ? fields : []) {
    if (!field || typeof field.text !== 'string') continue
    const text = field.text.replace(/\s+/g, ' ').trim()
    const mapped = normalizedWithOffsets(text)
    const at = mapped.normalized.indexOf(needle)
    if (at < 0) continue
    const from = mapped.starts[at], to = mapped.ends[at + needle.length - 1]
    if (from === undefined || to === undefined) continue
    const start = Math.max(0, from - 32), end = Math.min(text.length, to + 48)
    return { label: field.label || '报告内容', before: (start ? '…' : '') + text.slice(start, from),
      match: text.slice(from, to), after: text.slice(to, end) + (end < text.length ? '…' : '') }
  }
  return null
}

/** Build once per member, not once per keystroke. */
export function createReportSearchIndex(input) {
  const entries = Array.isArray(input) ? input : []
  const engine = new MiniSearch({ fields: ['title', 'content'], tokenize: tokenizeReportText,
    processTerm: (term) => normalize(term), searchOptions: { combineWith: 'AND', boost: { title: 4, content: 1 } } })
  engine.addAll(entries.map((entry, id) => ({ id, title: entry.title || '',
    content: (entry.fields || []).map((field) => field?.text || '').join(' ') })))
  return { entries, engine }
}

export function searchReportIndex(input, keyword) {
  const query = normalize(String(keyword || '').trim())
  if (!query) return []
  const index = Array.isArray(input) ? createReportSearchIndex(input) : input
  if (!index || !Array.isArray(index.entries) || !index.engine) return []
  const terms = [query, ...(EQUIVALENT_TERMS.get(query) || [])]
  const results = new Map()
  for (const [termIndex, term] of terms.entries()) {
    const tokens = tokenizeReportText(term)
    const scored = tokens.length ? index.engine.search(term, { prefix: (t) => /^[a-z0-9]+$/.test(t), fuzzy: false }) : []
    const candidateMap = new Map(scored.map((item) => [item.id, item]))
    // Preserve literal substring coverage for single CJK characters, Latin infixes and punctuation.
    // The fallback is bounded by this member's in-memory index and still requires exact evidence below.
    const needsLiteralFallback = !tokens.length || tokens.some((token) => /^[\u3400-\u9fff]$/.test(token) || /^[a-z0-9]+$/.test(token))
    if (needsLiteralFallback) index.entries.forEach((entry, id) => {
      if (candidateMap.has(id)) return
      const words = term.split(/\s+/).filter(Boolean)
      if (findKeywordMatch(entry.fields, term) || (words.length > 1 && words.every((word) => findKeywordMatch(entry.fields, word)))) {
        candidateMap.set(id, { id, score: 0 })
      }
    })
    for (const candidate of candidateMap.values()) {
      const entry = index.entries[candidate.id]
      let match = findKeywordMatch(entry.fields, term)
      let multi = false
      const words = term.split(/\s+/).filter(Boolean)
      if (!match && words.length > 1) {
        const evidence = words.map((word) => findKeywordMatch(entry.fields, word))
        if (evidence.every(Boolean)) { match = evidence[0]; multi = true }
      }
      // Bigrams may occur in different words; only report directly evidenced matches.
      if (!match) continue
      const titleMatch = !!findKeywordMatch([{ text: entry.title || '' }], term)
      const tier = (termIndex === 0 ? 2 : 0) + (titleMatch ? 1 : 0)
      const result = { row: entry.row, title: entry.title,
        match: { ...match, kind: termIndex !== 0 ? 'alias' : multi ? 'multi' : 'exact' }, score: candidate.score, tier, order: candidate.id }
      const existing = results.get(candidate.id)
      if (!existing || tier > existing.tier || (tier === existing.tier && candidate.score > existing.score)) results.set(candidate.id, result)
    }
  }
  return [...results.values()].sort((a,b) => b.tier-a.tier || b.score-a.score || a.order-b.order)
}
