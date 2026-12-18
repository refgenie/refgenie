// telltale-client: headless, dependency-free client for the telltale API (v1). Mirrors the Python `telltale.client`.
// Use it to build your own admin UI in your own components; the bundled console (console/console.js) is built on it.
// Vendored byte for byte into <frontend>/src/vendor/telltale/; never edit in a host app.
//
//   import { createClient } from './vendor/telltale/telltale-client.js'
//   const tt = createClient({ apiBase: '/api/v1/_telltale', fetch: myAuthedFetch })
//   const { access } = await tt.whoami()          // 'admin' | 'read'
//   const open = await tt.queue({ app: 'myapp' })
//   const p = await tt.proposals.get(open[0].id, 'myapp')

/** Any failure talking to the API. `status` is the HTTP status (0 when no answer came). */
export class TelltaleError extends Error {
  constructor(message, status = 0) { super(message); this.name = 'TelltaleError'; this.status = status }
}

const MAX_URL = 8000
const TRIM_NOTE = '\n\n[Text trimmed to fit the link. See the telltale console for the full draft.]'

/** Prefilled new-issue URL for GitHub. The body always ends with `<!-- telltale:id=<id> -->`; a long body is
 *  trimmed (with a note) so the whole URL stays under `max` characters (default 8000). */
export function githubIssueUrl(repo, title, body, id, max = MAX_URL) {
  body = body == null ? '' : String(body)
  const mk = (n) => {
    const cut = body.slice(0, n) + (n < body.length ? TRIM_NOTE : '') + '\n\n<!-- telltale:id=' + id + ' -->'
    return 'https://github.com/' + repo + '/issues/new?title=' + encodeURIComponent(title) + '&body=' + encodeURIComponent(cut) + '&labels=telltale'
  }
  if (mk(body.length).length <= max) return mk(body.length)
  let lo = 0, hi = body.length
  while (lo < hi) { const mid = (lo + hi + 1) >> 1; if (mk(mid).length <= max) lo = mid; else hi = mid - 1 }
  return mk(lo)
}

const val = (v) => (typeof v === 'function' ? v() : v)

/**
 * createClient({apiBase, fetch, key, credentials})
 *   apiBase      where the API lives (the folder that holds /meta and /whoami); relative is fine
 *   fetch        your own authenticated fetch (url, init) => Promise<Response>; default is the global fetch
 *   key          an API key (sent as a Bearer token), or a function returning one (read on every call)
 *   credentials  fetch `credentials` mode ('include' to send cookies cross-origin), or a function returning it
 * Every method resolves to the decoded JSON and rejects with TelltaleError (`.status`) on any failure.
 * Resources are nested like the URL paths and the Python client: `groups`, `feedback` and `proposals` each have
 *   list(filters), get(id, app) and patch(id, fields, app); `proposals` also has create(proposal, app).
 * List filters: `app`, `since`, `status`, `kind`, `limit`, `offset`.
 */
export function createClient({ apiBase = '', fetch: customFetch, key, credentials } = {}) {
  const base = String(apiBase).replace(/\/+$/, '')

  async function call(method, path, { query, body } = {}) {
    const href = base + path
    const u = typeof location !== 'undefined' ? new URL(href, location.href) : new URL(href)
    for (const [k, v] of Object.entries(query || {})) if (v != null && v !== '') u.searchParams.set(k, v)
    const k = val(key), cred = val(credentials)
    const init = { method, headers: { ...(k ? { Authorization: 'Bearer ' + k } : {}), ...(body ? { 'Content-Type': 'application/json' } : {}) } }
    if (body) init.body = JSON.stringify(body)
    if (cred) init.credentials = cred
    const f = customFetch || ((x, i) => globalThis.fetch(x, i))
    let r
    try { r = await f(u.href, init) } catch (e) { throw new TelltaleError('Cannot reach the API: ' + (e && e.message ? e.message : e), 0) }
    let data = null
    try { data = await r.json() } catch { /* not JSON */ }
    if (!r.ok) {
      const d = data && data.detail
      throw new TelltaleError((d && (typeof d === 'string' ? d : JSON.stringify(d))) || 'Request failed (' + r.status + ')', r.status)
    }
    return data
  }

  const id = encodeURIComponent
  // One resource (groups, feedback, proposals): the same three calls on its path.
  const resource = (path) => ({
    list: (o = {}) => call('GET', path, { query: o }),
    get: (rid, app) => call('GET', path + '/' + id(rid), { query: { app } }),
    /** Admin access. */
    patch: (rid, fields, app) => call('PATCH', path + '/' + id(rid), { query: { app }, body: fields }),
  })
  return {
    apiBase: base,
    whoami: () => call('GET', '/whoami'),
    meta: () => call('GET', '/meta'),
    health: (app) => call('GET', '/health', { query: { app } }),
    summary: ({ app, since } = {}) => call('GET', '/summary', { query: { app, since } }),
    /** Requests over time: {app, since, until, bucket, by, tz, background}, all optional (GET /usage). */
    usage: ({ app, since, until, bucket, by, tz, background } = {}) => call('GET', '/usage', { query: { app, since, until, bucket, by, tz, background } }),
    queue: ({ status = 'open', ...o } = {}) => call('GET', '/queue', { query: { status, ...o } }),
    groups: resource('/groups'),       // keyed by fingerprint
    feedback: resource('/feedback'),
    proposals: {
      ...resource('/proposals'),
      /** Admin access. Upsert by (app, dedupe_key). `proposal` is an object of proposal fields. */
      create: (proposal, app) => call('POST', '/proposals', { query: { app }, body: proposal }),
    },
  }
}
