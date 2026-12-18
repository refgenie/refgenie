// telltale console: the words it shows and the DOM helpers every part of it uses. No state: see console.js.

const TIPS = {
  normal: 'Usually normal traffic, not a bug. Open it to see why.',
  new: 'New: nobody has looked at this yet.',
  accepted: 'Kept: someone decided this is worth fixing. It stays in To do until it is filed on GitHub.',
  issued: 'Filed: a GitHub issue exists for this.',
  dismissed: 'Dismissed: not worth acting on.',
  duplicate: 'Duplicate: another suggested fix already covers this.',
  proposed: 'Fix suggested: a suggested fix cites this.',
  resolved: 'Resolved: fixed. It comes back as new if it happens again.',
  ignored: 'Ignored: expected behavior, so it stays out of To do.',
  triaged: 'Read: someone has read this, but nothing is decided yet.',
  high: 'High severity: fix soon.', medium: 'Medium severity.', low: 'Low severity: nice to fix.',
};
// One plain word per status, whatever the record type. Statuses not listed are shown capitalized.
const LABEL = { accepted: 'Kept', issued: 'Filed', triaged: 'Read', proposed: 'Fix suggested' };
const label = (s) => LABEL[s] || (s ? s[0].toUpperCase() + s.slice(1) : '');
// Plain names for a problem's code. The HTTP number is always shown too.
const HTTP_NAMES = { 400: 'Bad request', 401: 'Not signed in', 403: 'Not allowed', 404: 'Not found', 405: 'Method not allowed',
  409: 'Conflict', 413: 'Too large', 422: 'Invalid input', 429: 'Too many requests', 500: 'Server error', 502: 'Bad gateway',
  503: 'Unavailable', 504: 'Timed out' };
const codeName = (code) => {
  const m = /^http_(\d{3})$/.exec(code);
  if (m) return (HTTP_NAMES[m[1]] || 'Error') + ' (' + m[1] + ')';
  return code.startsWith('exception:') ? 'Crash: ' + code.slice(10) : code;
};
export function plainCode(g) {
  const code = String(g.code || '');
  if (g.kind === 'upstream_error') return 'Other service: ' + codeName(code);
  if (g.kind === 'slow_request') return 'Slow';
  if (g.kind === 'dead_end') return 'Dead end: ' + code;
  if (g.kind === 'client_error') return 'App error: ' + code;
  return codeName(code);
}
export const UNMATCHED_TIP = 'No route matched this path, so telltale kept only its first part. telltale never stores full URLs.';
export const plainRoute = (r) => (r === '<unmatched>' ? 'no route' : r || '');
// Problems that are usually normal traffic, with the reason; null for the rest. They get their own section.
const isMcp = (r) => /\/(mcp|sse)$/.test(String(r || ''));
const onlyKey = (o, k) => { const ks = Object.keys(o || {}).filter((x) => Number(o[x])); return ks.length === 1 && ks[0] === k; };
export function expected(g) {
  if (g.kind !== 'request_error') return null;
  if (g.code === 'http_401' && (isMcp(g.route) || onlyKey(g.surfaces, 'mcp')))
    return 'An AI tool\'s first call before it signs in. The 401 tells it where to sign in. Normal, unless its sign-ins then fail.';
  if (g.code === 'http_405' && g.method === 'GET' && isMcp(g.route))
    return 'An AI tool asking for a live event stream, which this server does not keep open. Normal.';
  return null;
}
// A time in the reader's own time zone; the exact UTC time shows on hover.
export const when = (iso) => {
  if (!iso) return '';
  const d = new Date(iso);
  const opts = { month: 'short', day: 'numeric', hour: 'numeric', minute: '2-digit', second: '2-digit' };
  if (d.getFullYear() !== new Date().getFullYear()) opts.year = 'numeric';
  return h('span', { title: iso }, d.toLocaleString(undefined, opts));
};
export const PKINDS = { bug: 'Bug', ux: 'Usability', docs: 'Docs', agent_experience: 'Agent experience', idea: 'Idea', ops: 'Operations' };

// ---------- tiny DOM helper (text only, never innerHTML) ----------
// The chart's SVG tags are made in the SVG namespace; every other tag is HTML.
const SVG_NS = 'http://www.w3.org/2000/svg';
const SVG_TAGS = new Set(['svg', 'g', 'rect', 'line', 'text', 'path']);
export function h(tag, attrs, ...kids) {
  const el = SVG_TAGS.has(tag) ? document.createElementNS(SVG_NS, tag) : document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v == null || v === false) continue;
    if (k.startsWith('on')) el.addEventListener(k.slice(2), v);
    else if (k === 'class') el.setAttribute('class', v);
    else if (v === true) el.setAttribute(k, '');
    else el.setAttribute(k, v);
  }
  for (const c of kids.flat(Infinity)) if (c != null && c !== false) el.append(c.nodeType ? c : document.createTextNode(String(c)));
  return el;
}
export const badge = (s, mod) => h('span', { class: 'tt-badge' + (mod ? ' tt-badge--' + mod : ''), title: TIPS[s] || s, tabindex: 0 }, label(s));
// className helpers (BEM): btn() builds every button, so the look comes from one place
export const C = (el, mod) => 'tt-console__' + el + (mod ? ' tt-console__' + el + '--' + mod : '');
export const btn = ({ primary, ...attrs } = {}, ...kids) => h('button', { type: 'button', ...attrs, class: C('button', primary ? 'primary' : '') }, ...kids);
// Headings are divs with role=heading: host rules for bare h1/h2/h3 (sizes, colors, borders) cannot reach them.
const HEADING = { 2: 'heading', 3: 'subheading', 4: 'minorheading' };
export const heading = (level, text) => h('div', { class: C(HEADING[level]), role: 'heading', 'aria-level': String(level) }, text);
// A definition list from [term, value, tooltip] rows; rows without a value are left out.
export const kv = (pairs) => h('dl', { class: C('kv') }, pairs.filter((p) => p[1] != null && p[1] !== '')
  .flatMap(([k, v, title]) => [h('dt', { class: C('kv-term'), title }, k), h('dd', { class: C('kv-def') }, v)]));
export const ago = (iso) => {
  if (!iso) return '';
  const s = (Date.now() - new Date(iso)) / 1000;
  if (s < 90) return 'just now';
  if (s < 3600) return Math.round(s / 60) + ' min ago';
  if (s < 86400) return Math.round(s / 3600) + ' h ago';
  return Math.round(s / 86400) + ' d ago';
};
export const day = (iso) => (iso ? new Date(iso).toLocaleDateString(undefined, { year: 'numeric', month: 'short', day: 'numeric' }) : '');
export const times = (n) => n + (n === 1 ? ' time' : ' times');
export const count = (n, noun) => n.toLocaleString() + ' ' + noun + (n === 1 ? '' : 's');
export const num = (n) => (typeof n === 'number' ? n.toLocaleString() : n);
export const issueLink = (ref) => (/^https:\/\//.test(ref || '') ? h('a', { class: C('link'), href: ref, target: '_blank', rel: 'noopener' }, ref) : ref);
export const muted = (text, small) => h('p', { class: C('text') + ' ' + C('muted') + (small ? ' ' + C('small') : '') }, text);
