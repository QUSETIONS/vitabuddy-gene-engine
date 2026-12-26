import { androidPageVault } from './androidPageVault.mjs'

const lifetime = 15 * 60_000
const freshFor = { gene: 60_000, category: 300_000, reports: 30_000, history: 60_000, medical: 60_000, profile: 60_000 }
const persisted = new Set(['gene', 'medical', 'history', 'reports'])
const scopeOf = user => user.token && Number(user.userInfo?.userId) > 0
  ? JSON.stringify([user.token, Number(user.userInfo.userId)]) : ''

/** A handle belongs to the login and the revision at read start, even across A → B → A. */
export function createMemberPageCache({ now = Date.now, vault } = {}) {
  let scope = '', generation = 0, timer
  const revisions = new Map()
  const entries = new Map()
  const storage = () => vault === undefined ? androidPageVault() : vault
  const discard = () => { try { storage()?.clear() } catch { /* storage may be disabled */ } }
  function clear() {
    clearTimeout(timer)
    timer = undefined
    generation++
    entries.clear()
    revisions.clear()
    scope = ''
    discard()
  }
  function restore() {
    try {
      const raw = storage()?.read(scope)
      if (!raw) return
      const rows = JSON.parse(raw)
      if (!Array.isArray(rows)) return
      for (const row of rows.slice(-24)) {
        if (persisted.has(row?.group) && typeof row.key === 'string' && row.at <= now() && now() - row.at < lifetime) {
          entries.set(row.key, { ...row, cold: true })
        }
      }
    } catch { discard() }
  }
  function flush() {
    if (!timer) return
    clearTimeout(timer)
    timer = undefined
    try {
      const port = storage()
      if (!scope || !port) return
      let space = 48000
      const rows = []
      for (const entry of [...entries.values()].reverse()) {
        if (!persisted.has(entry.group) || now() - entry.at >= lifetime) continue
        const size = JSON.stringify(entry).length
        if (size > space) continue
        space -= size
        rows.push(entry)
      }
      if (rows.length) port.write(scope, JSON.stringify(rows.reverse()))
      else discard()
    } catch { discard() }
  }
  function schedule() {
    if (!timer && storage()) timer = setTimeout(flush, 250)
  }
  function invalidate(group, member) {
    const bucket = group + ':' + (member ?? '*')
    revisions.set(bucket, (revisions.get(bucket) || 0) + 1)
    for (const [key, row] of entries) {
      if (row.group === group && (member == null || row.member === Number(member))) entries.delete(key)
    }
    // A mutation can happen before the first page is opened, or just before process exit.
    if (persisted.has(group)) { discard(); schedule() }
  }
  function open(user, id, group, variant = '') {
    const session = scopeOf(user)
    const member = Number(id)
    if (!session || !Number.isInteger(member) || member <= 0) return null
    if (scope !== session) {
      if (scope) clear()
      scope = session
      restore()
    }
    const key = JSON.stringify([group, member, variant])
    const revision = () => [generation, revisions.get(group + ':*'), revisions.get(group + ':' + member)].join('/')
    const issued = revision()
    const valid = () => scope === session && scopeOf(user) === session && issued === revision()
    const row = entries.get(key)
    const age = row ? now() - row.at : Infinity
    if (age < 0 || age >= lifetime) entries.delete(key)
    const hit = entries.get(key)
    return {
      value: hit?.value ?? null,
      fresh: !!hit && !hit.cold && age < freshFor[group],
      valid,
      drop() {
        if (valid() && entries.delete(key) && persisted.has(group)) { discard(); schedule() }
      },
      save(value) {
        if (!valid() || value == null) return
        entries.delete(key)
        entries.set(key, { key, group, member, at: now(), value })
        if (group === 'category') {
          const categories = [...entries.values()].filter(item => item.group === group)
          if (categories.length > 4) entries.delete(categories[0].key)
        }
        while (entries.size > 32) entries.delete(entries.keys().next().value)
        if (persisted.has(group)) schedule()
      },
    }
  }
  return { open, clear, invalidate, flush }
}

export const memberPages = createMemberPageCache()
