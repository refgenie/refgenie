// telltale-core: the client side of telltale (SPEC 3.3). Dependency-free ES module that runs on any JavaScript
// platform (browsers, React Native, workers): no window, document, storage or UI. The host app connects its own
// error hooks and builds its own feedback form; see examples/ in the telltale repo.
// Vendored byte for byte into <frontend>/src/vendor/telltale/; never edit in a host app.

const SCRUB_RULES = [
  [/\bBearer\s+[A-Za-z0-9._~+/=-]+/g, '[token]'],
  [/\beyJ[A-Za-z0-9_-]{5,}\.[A-Za-z0-9_-]{5,}(?:\.[A-Za-z0-9_-]*)?/g, '[token]'],
  [/(https?:\/\/[^\s?#]+)[?#][^\s)\]>"']*/g, '$1'],
  [/[A-Za-z0-9._%+-]{1,64}@[A-Za-z0-9-]{1,63}(?:\.[A-Za-z0-9-]{1,63}){1,8}/g, '[email]'],
  [/\b(?:ghp_|gho_|github_pat_|sk-|xox[a-z]-)[A-Za-z0-9_-]{10,}/g, '[token]'],
  [/(?<![\w.:/-])(?:\/(?:home|Users|tmp)\/[^\s'"<>)]*|[A-Za-z]:\\[^\s'"<>)]*)/g, '[path]'],
  [/\b[0-9a-fA-F]{32,}\b/g, '[id]'],
  [/(?<![A-Za-z0-9+_=-])(?=[A-Za-z0-9+_=-]*\d)(?=[A-Za-z0-9+_=-]*[A-Z])(?=[A-Za-z0-9+_=-]*[a-z])[A-Za-z0-9+_=-]{40,}/g, '[token]'],
  [/\b(?:[0-9a-fA-F]{1,4}:){7}[0-9a-fA-F]{1,4}\b/g, '[ip]'],
  [/(?<![\w:])(?:[0-9a-fA-F]{1,4}:){1,7}:(?:[0-9a-fA-F]{1,4}(?::[0-9a-fA-F]{1,4}){0,6})?(?![\w:])/g, '[ip]'],
  [/(?<![\w:])::(?:[0-9a-fA-F]{1,4}:){0,6}[0-9a-fA-F]{1,4}(?![\w:])/g, '[ip]'],
  [/\b(?:\d{1,3}\.){3}\d{1,3}\b/g, '[ip]'],
  // phones (SPEC 5.2; see node/telltale/scrub.js for what is caught and left alone)
  [/(?<![\w.+-])(?:\+(?=(?:[ .()-]*\d){8})\d{1,15}(?:[ .-]?\(\d{1,4}\)[ .-]?\d{1,6})?(?:[ .-]\d{1,6}){0,6}|(?:1[ .-])?(?:\(\d{3}\)[ .-]?\d{3}[ .-]\d{4}|\d{3}([.-])\d{3}\1\d{4}))(?!\w|[.-]\d)/g, '[phone]'],
]

/** SPEC 5.2 scrub; mirrors the Python and Node ports (shared fixtures spec/scrub_cases.json). */
export function scrub(text, opts = {}) {
  if (text === null || text === undefined) return text
  let s = String(text)
  s = s.slice(0, opts.limit ? Math.max(2 * opts.limit, 256) : 4096) // bound the input before any pattern runs
  for (const [re, rep] of SCRUB_RULES) s = s.replace(re, rep)
  for (const x of opts.extra || []) s = s.replace(typeof x === 'string' ? new RegExp(x, 'g') : new RegExp(x.source, x.flags.includes('g') ? x.flags : x.flags + 'g'), '[id]')
  return opts.limit ? s.slice(0, opts.limit) : s
}

const MAX_EVENTS_PER_CALL = 50 // the server's limit per client-events call (SPEC 6)
// what a server that will not take this caller answers: the app's answer for a path it does not have (404, or 405 when
// its catch-all route takes only GET), or 401 from the app's own auth layer
const REFUSED = [404, 405, 401]

// Options are set by init and configure; the rest is the queue and the transport.
const state = {
  inited: false, route: null, session: null, queue: [], timer: null, sent: 0, maxPerSession: 100, recent: new Map(),
  rawFetch: null, authFetch: null, headers: null,
  denied: false, // the server refused our error reports (404 or 405, or 401 from the app's own auth): stop until the sign-in changes
}

// The fetch as it was at init, before a host may replace the global with wrapFetch.
function realFetch() { return state.rawFetch || (typeof fetch === 'function' ? fetch.bind(globalThis) : null) }

// The host's extra headers (configure({headers})): a plain object, or a function returning one. Never throws.
function extraHeaders() {
  try {
    const h = typeof state.headers === 'function' ? state.headers() : state.headers
    if (!h || typeof h !== 'object') return {}
    return typeof Headers !== 'undefined' && h instanceof Headers ? Object.fromEntries(h.entries()) : { ...h }
  } catch { return {} }
}

// One id per init (page load or app run) unless the host passes its own. Kept in memory only, never a cookie.
function sessionId() {
  if (!state.session) {
    const c = globalThis.crypto
    state.session = c && typeof c.randomUUID === 'function' ? c.randomUUID() : `${Date.now().toString(36)}${Math.random().toString(36).slice(2, 12)}`
  }
  return state.session
}

function clientHeader() { return `${state.client}/${state.release}` }

// POST JSON to {endpoint}{path} with the sign-in (authFetch) and the telltale headers. Returns the fetch's promise.
function post(path, payload, keepalive = true) {
  const f = state.authFetch || realFetch()
  if (!f) return Promise.reject(new Error('fetch is not available'))
  const headers = { ...extraHeaders(), 'Content-Type': 'application/json', 'X-Telltale-Client': clientHeader(), 'X-Telltale-Session': sessionId() }
  return Promise.resolve(f(`${state.base}${path}`, { method: 'POST', headers, body: JSON.stringify(payload), keepalive }))
}

/** Change options after init.
 *  reportHttpErrors: also report non-2xx API responses from the client. Off by default: the server-side telltale
 *  already records every 4xx/5xx with the real route template, so browser copies would double-count under a guessed
 *  route. Turn on only for APIs without telltale.
 *  authFetch: the app's own fetch that adds its sign-in (e.g. a Bearer token). Feedback and error reports both go
 *  through it, so the server knows who is signed in (the server takes them only from callers it lets in).
 *  headers: extra headers for feedback and error reports, as an object or a function returning one (e.g. a
 *  capability the server's intake hook checks).
 *  Setting either again starts reports again after a refusal. */
export function configure({ reportHttpErrors, authFetch, headers } = {}) {
  if (reportHttpErrors !== undefined) state.reportHttpErrors = !!reportHttpErrors
  if (authFetch !== undefined) state.authFetch = authFetch
  if (headers !== undefined) state.headers = headers
  if (authFetch !== undefined || headers !== undefined) state.denied = false
}

/** init({endpoint, release}): endpoint is the app's API prefix (e.g. "/api/v1", or a full URL for an app that is
 *  not served from the API's origin); routes are {endpoint}/_telltale/client and {endpoint}/feedback.
 *  client names this client in the X-Telltale-Client header: 'web' (the app's own web UI) or the app's own name
 *  (e.g. 'myapp-mobile', recorded as an own client). session: the host's own session id, else one is made per init.
 *  Call once; later calls do nothing. Installs no listeners: the host reports its errors with report(). */
export function init({ endpoint = '', release = 'dev', client = 'web', session, flushMs = 2000, maxBatch = 20, scrubExtra = [], reportHttpErrors = false, authFetch, headers } = {}) {
  if (state.inited) return
  state.inited = true
  state.rawFetch = typeof fetch === 'function' ? fetch.bind(globalThis) : null
  Object.assign(state, { base: String(endpoint).replace(/\/+$/, ''), release, client, flushMs, maxBatch, scrubExtra })
  configure({ reportHttpErrors, authFetch, headers })
  if (session && /^[A-Za-z0-9._-]{1,64}$/.test(String(session))) state.session = String(session)
  sessionId()
}

/** The `detail` of an error report: {exception_type, top_frame}, each only when known. */
export function errDetail(err) {
  const d = {}
  if (err && err.name) d.exception_type = String(err.name).slice(0, 100)
  const frame = topFrame(err)
  if (frame) d.top_frame = frame
  return d
}

// "file.js:function" of the first stack line, without paths or line numbers (they change with every build).
function topFrame(err) {
  const lines = String((err && err.stack) || '').split('\n')
  for (const l of lines) {
    const m = /^\s*at (?:(.+?) \()?(.*?):\d+:\d+\)?$/.exec(l) || /^(.*?)@(.*?):\d+:\d+$/.exec(l)
    if (!m) continue
    const [fn, file] = [m[1], m[2]]
    const mod = String(file).replace(/^address at /, '').split('?')[0].split('/').pop() || 'unknown' // Hermes: "(address at x.bundle:1:2)"
    return `${mod}:${(fn || '<anonymous>').split('.').pop()}`
  }
  return null
}

export function setRoute(pattern) { state.route = pattern ? String(pattern) : null }
export function getSession() { return sessionId() }

/** Queue a client error. code is a short machine code, e.g. "render_crash". Never throws. */
export function report(code, { message, detail, route } = {}) {
  try {
    if (!state.inited || state.denied) return
    const msg = message ? scrub(message, { limit: 500, extra: state.scrubExtra }) : undefined
    const rt = scrub(route || state.route || '', { limit: 255, extra: state.scrubExtra }) || undefined
    const key = `${code}|${rt}|${msg}`
    const now = Date.now()
    if (state.recent.has(key) && now - state.recent.get(key) < 10000) return // dedupe bursts
    state.recent.set(key, now)
    if (state.recent.size > 200) state.recent.delete(state.recent.keys().next().value)
    if (state.sent >= state.maxPerSession) return
    state.sent++
    state.queue.push({ code: String(code).slice(0, 100), message: msg, detail, route: rt, ts: new Date().toISOString() })
    if (state.queue.length >= state.maxBatch) flush()
    else if (!state.timer) state.timer = setTimeout(() => flush(), state.flushMs)
  } catch { /* reporting must never break the app */ }
}

/** Send queued events now, through authFetch or the plain fetch, with keepalive (a page that is closing still sends;
 *  platforms without it ignore the option). Call it when the app goes to the background or the page is hidden.
 *  After a 404 or 405 (what the server answers a caller it will not take: whatever the app answers for a path it does
 *  not have) or a 401 (an app's own auth layer) the server will not take reports from this client, so they stop. */
export function flush() {
  if (state.timer) { clearTimeout(state.timer); state.timer = null }
  if (!state.queue.length) return
  if (state.denied) { state.queue = []; return }
  const events = state.queue.splice(0, MAX_EVENTS_PER_CALL)
  try {
    post('/_telltale/client', { events, session: sessionId(), release: state.release })
      .then((res) => { if (res && REFUSED.includes(res.status)) { state.denied = true; state.queue = [] } })
      .catch(() => {})
  } catch { /* drop */ }
  if (state.queue.length) flush()
}

// The path of a relative or absolute URL, without scheme, host, query or fragment. No URL object: React Native's
// URL has no pathname or searchParams.
function pathOf(url) { return String(url).replace(/^[a-z][a-z0-9+.-]*:\/\/[^/?#]*/i, '').split(/[?#]/)[0] }

/** Route pattern for an API URL: keeps at most the first 3 path segments when they are lowercase
 *  literals (not id-looking), and replaces every other segment with {v}, so names never leave the client. */
export function routeOf(url) {
  const segs = pathOf(url).split('/').filter(Boolean)
  const lit = (s) => /^[a-z][a-z0-9_-]{0,39}$/.test(s) && !/^[0-9a-f-]{16,}$/.test(s)
  return `/${segs.map((s, i) => (i < 3 && lit(s) ? s : '{v}')).join('/')}`
}

function isOwn(url) { return state.base && String(url).includes(`${state.base}/_telltale/`) }

function originOf(url) { const m = /^[a-z][a-z0-9+.-]*:\/\/[^/?#]*/i.exec(String(url)); return m ? m[0].toLowerCase() : '' }

// A call to the app's own API: a relative URL, or one on the API's (or the page's) origin. Other sites never get
// the telltale headers.
function isApi(url) {
  const u = String(url)
  if (!/^[a-z][a-z0-9+.-]*:/i.test(u) && !u.startsWith('//')) return true
  const own = originOf(state.base) || originOf((globalThis.location && globalThis.location.origin) || '')
  return !!own && originOf(u) === own
}

function paramNames(url) {
  const q = String(url).split('#')[0].split('?')[1]
  if (!q) return []
  const names = []
  for (const part of q.split('&')) {
    const raw = part.split('=')[0].replace(/\+/g, ' ')
    if (!raw) continue
    let name = raw
    try { name = decodeURIComponent(raw) } catch { /* keep it as sent */ }
    names.push(name)
    if (names.length === 20) break
  }
  return names
}

/** Wrap a fetch function: adds X-Telltale-Client and X-Telltale-Session to calls to the app's own API, and reports
 *  network failures of any call (and non-2xx if reportHttpErrors). */
export function wrapFetch(fetchFn = realFetch()) {
  return async function telltaleFetch(input, init = {}) {
    const url = typeof input === 'string' ? input : (input && input.url) || String(input)
    if (isOwn(url)) return fetchFn(input, init)
    let opts = init
    if (isApi(url)) {
      const headers = new Headers(init.headers || (typeof input !== 'string' && input && input.headers) || undefined)
      if (!headers.has('X-Telltale-Client')) headers.set('X-Telltale-Client', clientHeader())
      if (!headers.has('X-Telltale-Session')) headers.set('X-Telltale-Session', sessionId())
      opts = { ...init, headers }
    }
    const method = (init.method || (typeof input !== 'string' && input && input.method) || 'GET').toUpperCase()
    let res
    try {
      res = await fetchFn(input, opts)
    } catch (err) {
      if (err && err.name === 'AbortError') throw err   // navigation or caller cancelled; not a failure
      report('fetch_failed', { message: `${method} request failed: ${err && err.message}`, route: routeOf(url), detail: { param_names: paramNames(url) } })
      throw err
    }
    if (!res.ok && state.reportHttpErrors) report(`http_${res.status}`, { message: `${method} ${res.status} ${res.statusText || ''}`.trim(), route: routeOf(url), detail: { param_names: paramNames(url) } })
    return res
  }
}

/** Send a feedback note. Resolves with {id, message}. On failure rejects with an Error whose `status` is the HTTP
 *  status (0: no answer) and whose message is the server's detail, if any. The host words it for its users: 404 or 405
 *  means the sender may not send here (not signed in; the server answers as the app does for a path it does not have,
 *  and an app's own auth layer may answer 401 instead), 429 that they sent too many notes. */
export async function sendFeedback({ text, category, contact, page, entity_type, entity_id, image } = {}) {
  let res
  try {
    res = await post('/feedback', { text, category: category || undefined, contact: contact || undefined, page: page || state.route || undefined, entity_type, entity_id, image: image || undefined, session: sessionId() }, !image) // image: SPEC 11; browsers refuse keepalive bodies over 64 KB
  } catch (err) {
    throw Object.assign(new Error((err && err.message) || 'no answer'), { status: 0 })
  }
  if (!res.ok) {
    let detail = ''
    try { const j = await res.json(); detail = typeof j.detail === 'string' ? j.detail : typeof j.error === 'string' ? j.error : '' } catch { /* ignore */ }
    throw Object.assign(new Error(detail || `HTTP ${res.status}`), { status: res.status })
  }
  return res.json()
}
