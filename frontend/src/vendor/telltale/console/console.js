// telltale console: reads and writes only the telltale API (v1). No framework, no build step.
// One source of truth: the standalone page (index.html) and any host page or React app use mountConsole().
//
//   import { mountConsole } from './console.js'
//   const c = mountConsole(element, { apiBase: '/api/v1/_telltale', fetch: myAuthedFetch, app: 'myapp' })
//   c.destroy()
//
// opts.apiBase  where the telltale API lives (the folder that holds /meta and /whoami)
// opts.fetch    the host app's own authenticated fetch (it adds the app's token). With it the console never asks for a key.
//               Without it (standalone page) the console first tries the browser's cookies, then asks for a key.
//               A key is kept in memory only, so a reload asks for it again, and it is sent nowhere else.
// opts.app      app to show first (default: the first app the API lists)
// opts.view     tab to show first: "inbox" | "stats" (default "inbox")
// opts.stage    Inbox stage to show first: "todo" | "reported" | "suggested" | "filed" | "closed" (default "todo")
// opts.open     deep link: {type: "proposal"|"group"|"feedback", id} opens that item's detail panel as soon as the console loads
// opts.hash     keep the current view in location.hash, as #inbox/<stage> or #stats[/<split>[/all]] (the standalone page does; embedded consoles do not)
// opts.replies  false hides the Reply to the sender box, for an app that does not show senders their own notes (default true)
// Styles are in console.css (import it, or link it; the standalone page does). Everything sits under .tt-console and reads --tt-* tokens.
// The console talks to the API through ./telltale-client.js (the headless client; build your own UI on it if you prefer).
// This file holds the frame, sign-in and the address hash. The views are in inbox.js, stats.js and panels.js, and what they all use is in ui.js.
//
// The model the console shows: problems (grouped errors) and feedback are *reported*; telltale's AI review, or a person,
// writes a *suggested fix* (a proposal: a draft GitHub issue that cites them); a person *files* it on GitHub.
import { createClient } from './telltale-client.js';
import { STAGE_IDS, inboxView } from './inbox.js';
import { detailPanels } from './panels.js';
import { SPLIT_IDS, statsView } from './stats.js';
import { C, btn, h, heading } from './ui.js';
export { stagesOf } from './inbox.js';
export { addons } from './panels.js';   // console/images.js
export { expected, plainCode } from './ui.js';

const VIEWS = [['inbox', 'Inbox'], ['stats', 'Stats']];
const VIEW_IDS = VIEWS.map((v) => v[0]);

// The telltale mark (logo/telltale_mark_onlight.svg): a speech bubble in the text color with a coral pulse line.
const MARK_SVG = '<svg viewBox="0 0 64 64" aria-hidden="true" focusable="false">'
  + '<path d="M15,6 H49 A11,11 0 0 1 60,17 V35 A11,11 0 0 1 49,46 H27 L13,58 L16,46 H15 A11,11 0 0 1 4,35 V17 A11,11 0 0 1 15,6 Z" fill="currentColor" stroke="currentColor" stroke-width="4.5" stroke-linejoin="round"/>'
  + '<polyline points="11,27 21,27 25,17 31,37 36,20 40,27 53,27" fill="none" stroke="var(--tt-logo-accent)" stroke-width="4" stroke-linecap="round" stroke-linejoin="round"/></svg>';
function logoMark() {
  const el = document.createElement('span');
  el.className = 'tt-console__logo';
  el.innerHTML = MARK_SVG;
  return el;
}

// The frame every view is drawn in. The parts with a data-tt name are filled in later, through $(name).
const shell = () => [
  h('header', { class: 'tt-console__top' }, h('div', { class: 'tt-console__title' }, logoMark(), 'telltale'),
    h('nav', { class: 'tt-console__tabs', 'data-tt': 'tabs', 'aria-label': 'Views', hidden: true }),
    h('div', { class: 'tt-console__tools', 'data-tt': 'tools', hidden: true },
      h('div', { class: 'tt-console__label' }, 'App ', h('select', { class: 'tt-console__select', 'data-tt': 'appSel', 'aria-label': 'App' })),
      h('div', { class: 'tt-console__label', 'data-tt': 'win', title: 'How far back the stats look', hidden: true }, 'Window ', h('select', { class: 'tt-console__select', 'data-tt': 'winSel', 'aria-label': 'Window' },
        h('option', { value: '1' }, '24 hours'), h('option', { value: '7', selected: true }, '7 days'), h('option', { value: '30' }, '30 days'),
        h('option', { value: '90' }, '90 days'), h('option', { value: '365' }, '1 year'), h('option', { value: 'all' }, 'All'))),
      h('span', { class: 'tt-badge', 'data-tt': 'role' }),
      btn({ 'data-tt': 'signout', hidden: true }, 'Sign out'))),
  h('main', { class: 'tt-console__main', 'data-tt': 'main' }, h('p', { class: 'tt-console__text tt-console__muted' }, 'Loading...')),
  h('aside', { class: 'tt-console__panel', 'data-tt': 'panel', 'aria-label': 'Details', hidden: true }),
  h('div', { class: 'tt-console__toast', 'data-tt': 'toast', role: 'status', 'aria-live': 'polite' })];

// These answers mean "no access": see whoami() in signIn.
const noAccess = (e) => e.status === 401 || e.status === 404 || e.status === 405;

// Who is calling, and what to show when they have no access. `ctx`: see mountConsole.
function signIn(ctx) {
  const { S, $, client, BASE, API, standalone, start } = ctx;
  // What may this caller do? GET /whoami. The API answers a caller without access as the app answers a path it does
  // not have: usually 404, 405 on an app whose catch-all route takes only GET, even the app's own page (no access in
  // the answer); an app's own auth layer in front of it may say 401. Each of them means "no access".
  const whoami = async () => {
    const w = await client.whoami();
    if (!w || (w.access !== 'admin' && w.access !== 'read')) throw Object.assign(new Error('no access'), { status: 404 });
    return w;
  };
  // A 404 or 405 from another call is a missing item, or a login that ended: ask /whoami again to tell them apart.
  const lostAccess = async (e) => {
    if (e.status === 401) return true;
    if (e.status !== 404 && e.status !== 405) return false;
    try { await whoami(); return false; } catch (x) { return noAccess(x); }
  };

  const unauth = (msg) => (standalone ? showKeyPrompt(msg) : notSignedIn());
  function notSignedIn() {
    ctx.abandon();
    for (const id of ['tabs', 'tools']) $(id).hidden = true;
    $('main').replaceChildren(h('div', { class: C('card') }, heading(2, 'Not signed in'),
      h('p', { class: C('text') }, 'The telltale API did not accept your login. Sign in to the app and try again.'),
      btn({ onclick: start }, 'Try again')));
  }
  function showKeyPrompt(msg) {
    ctx.abandon();
    S.key = null; S.role = null; S.data = null;
    for (const id of ['tabs', 'tools']) $(id).hidden = true;
    ctx.closePanel();
    const input = h('input', { class: C('input'), type: 'password', autocomplete: 'off', 'aria-label': 'API key', required: true });
    const err = h('p', { class: C('text') + ' ' + C('small') + ' ' + C('error'), role: 'alert' }, msg || '');
    const form = h('form', { class: C('card') + ' ' + C('keybox'), onsubmit: async (e) => {
      e.preventDefault();
      const key = input.value.trim(); if (!key) return;
      err.textContent = 'Checking...';
      S.key = key;
      try { await whoami(); await start(); }
      catch (x) {
        S.key = null;
        err.textContent = noAccess(x) ? 'That key was not accepted.' : 'Could not reach the API at ' + BASE + ' (' + x.message + ').';
      }
    } },
      heading(2, 'Enter your API key'),
      h('p', { class: C('text') + ' ' + C('muted') }, 'A read key lets you look around. An admin key also lets you change things. The key is kept in memory only: reloading the page asks for it again.'),
      h('p', { class: C('text') }, 'The key will be sent to ', h('strong', null, API.host), ' (' + API.href + ').'),
      h('div', { class: C('field') }, h('span', { class: C('field-label') }, 'Key'), input),
      h('button', { class: C('button', 'primary'), type: 'submit' }, 'Continue'), err);
    $('main').replaceChildren(form);
    input.focus();
  }
  return { whoami, lostAccess, unauth, showKeyPrompt };
}

// The current view in location.hash (opts.hash). `ctx`: see mountConsole.
function hashRoutes(ctx) {
  const { S, opts, render, renderTabs } = ctx;
  // #inbox/<stage> -> {view, stage}; #stats[/<split>[/all]] -> {view, by, bg}; anything else -> {}
  const parseHash = () => {
    const [v, a, b] = location.hash.slice(1).split('/');
    if (v === 'stats') return { view: v, by: SPLIT_IDS.includes(a) ? a : 'surface', bg: b === 'all' };
    return VIEW_IDS.includes(v) ? { view: v, stage: STAGE_IDS.includes(a) ? a : undefined } : {};
  };
  const statsHash = () => 'stats' + (S.by !== 'surface' || S.bg ? '/' + S.by + (S.bg ? '/all' : '') : '');
  const writeHash = () => { if (opts.hash) location.hash = S.view === 'inbox' ? 'inbox/' + S.stage : statsHash(); };
  const fromHash = (hv) => { S.view = hv.view; if (hv.stage) S.stage = hv.stage; if (hv.view === 'stats') { S.by = hv.by; S.bg = hv.bg; } };
  const onHash = () => {
    const hv = parseHash();
    const same = hv.view === S.view && (hv.view === 'inbox' ? !hv.stage || hv.stage === S.stage : hv.by === S.by && hv.bg === S.bg);
    if (!S.role || !hv.view || same) return;
    fromHash(hv);
    renderTabs(); render();
  };
  return { parseHash, writeHash, fromHash, onHash };
}

export function mountConsole(root, opts = {}) {
  const hostFetch = typeof opts.fetch === 'function' ? opts.fetch : null;
  const standalone = !hostFetch;   // standalone: cookies first, then a key prompt
  const BASE = String(opts.apiBase || '').replace(/\/+$/, '');
  const API = new URL(BASE, location.href);   // the one place a key is ever sent
  const $ = (name) => root.querySelector('[data-tt=' + name + ']');
  // The key lives in S only, never in browser storage: other scripts on this origin cannot read it, and a reload asks again.
  const S = { key: null, role: null, via: null, meta: null, app: opts.app || null,
    view: 'inbox', stage: 'todo', chip: 'all', data: null, sel: null, opener: null, by: 'surface', bg: false };
  root.classList.add('tt-console');
  root.replaceChildren(...shell());

  let gone = false;   // destroy() ran: whatever is still under way must not touch root, which may hold a new console by now

  function toast(msg, err) {
    if (gone) return;
    const t = $('toast'); t.textContent = msg; t.className = 'tt-console__toast tt-console__toast--show' + (err ? ' tt-console__toast--error' : '');
    clearTimeout(toast.t); toast.t = setTimeout(() => (t.className = 'tt-console__toast'), 3500);
  }

  // The headless client does the fetching. Cookie mode: standalone page with no key yet sends the browser's cookies and no key.
  const client = createClient({ apiBase: BASE, fetch: hostFetch || undefined, key: () => S.key, credentials: () => (standalone && !S.key ? 'include' : undefined) });
  // What an add-on gets: the app, the API base, and a fetch of an API path with the console's own login.
  const addonCtx = (base = API.href.replace(/\/+$/, '')) => ({ app: S.app, apiBase: base,
    fetch: (path, init = {}) => (hostFetch || ((u, i) => globalThis.fetch(u, i)))(base + path, { ...init, headers: S.key ? { Authorization: 'Bearer ' + S.key } : {} }) });
  const isAdmin = () => S.role === 'admin';
  const appMeta = () => (S.meta.apps || []).find((a) => a.app === S.app) || {};

  // What the parts of the console share. Each part is a function that takes ctx and returns what the others need of it, and
  // that is added to ctx too. ctx is complete only after the last part, so a part calls another one as ctx.name(...).
  const ctx = { S, opts, root, $, client, BASE, API, standalone, addonCtx, isAdmin, appMeta, toast, start, render, renderTabs, failed, abandon };
  Object.assign(ctx, signIn(ctx), hashRoutes(ctx), inboxView(ctx), statsView(ctx), detailPanels(ctx));

  let first = true;   // opts.view, opts.stage and the deep link in opts.open are followed once, not on every retry
  async function start() {
    try {
      const w = await ctx.whoami();
      S.role = w.access; S.via = w.via;
      S.meta = await client.meta();
      if (gone) return;
    } catch (e) {
      if (gone) return;
      if (noAccess(e)) return ctx.unauth(S.key ? 'That key was not accepted.' : '');
      return $('main').replaceChildren(h('div', { class: C('card') }, heading(2, 'Cannot load the API'),
        h('p', { class: C('text') }, e.message), h('p', { class: C('text') + ' ' + C('muted') }, 'Tried ' + BASE + '/meta. ' + (standalone ? 'Open this page from {api}/admin/.' : 'Check the apiBase you gave to the console.')),
        btn({ onclick: start }, 'Try again')));
    }
    const apps = S.meta.apps || [];
    const sel = $('appSel');
    sel.replaceChildren(...apps.map((a) => h('option', { value: a.app }, a.app + (a.env ? ' (' + a.env + ')' : ''))));
    if (!S.app || !apps.some((a) => a.app === S.app)) S.app = apps[0] && apps[0].app;
    sel.value = S.app;
    sel.parentElement.hidden = apps.length < 2;
    const r = $('role');
    const how = S.via === 'key' ? 'key' : 'login';
    r.textContent = (isAdmin() ? 'admin ' : 'read-only ') + how;
    r.title = isAdmin() ? 'You can change statuses and write suggested fixes.' : 'This ' + how + ' is view only. Admin access is needed to make changes.';
    r.tabIndex = 0;
    $('signout').hidden = !(standalone && S.key);
    for (const id of ['tabs', 'tools']) $(id).hidden = false;
    const o = opts.open && ctx.READ[opts.open.type] && opts.open.id != null && opts.open.id !== '' ? opts.open : null;
    if (first) {
      if (VIEW_IDS.includes(opts.view)) S.view = opts.view;
      if (STAGE_IDS.includes(opts.stage)) S.stage = opts.stage;
      if (o) S.view = 'inbox';
    }
    const hv = opts.hash ? ctx.parseHash() : {};
    if (hv.view) ctx.fromHash(hv);
    renderTabs();
    if (o && first) { S.sel = { type: o.type, id: String(o.id) }; render(); ctx.openItem(o.type, String(o.id)); }
    else render();
    first = false;
  }

  function renderTabs() {
    if (!VIEW_IDS.includes(S.view)) S.view = 'inbox';
    $('tabs').replaceChildren(...VIEWS.map(([id, text]) => h('button', {
      type: 'button', class: C('tab', id === S.view ? 'current' : ''), 'aria-current': id === S.view ? 'page' : null,
      onclick: () => { S.view = id; ctx.writeHash(); ctx.closePanel(); renderTabs(); loading(); render(); } }, text)));
    $('win').hidden = S.view !== 'stats';
  }
  const loading = () => $('main').replaceChildren(h('p', { class: C('text') + ' ' + C('muted') }, 'Loading...'));
  async function failed(e, wanted = () => !gone) {
    const lost = await ctx.lostAccess(e);
    if (!wanted()) return;
    if (lost) return ctx.unauth(S.key ? 'Your key was rejected. Enter it again.' : 'Your session ended. Enter a key, or sign in to the app again.');
    $('main').replaceChildren(h('div', { class: C('card') }, h('p', { class: C('text') }, 'Something went wrong: ' + e.message), btn({ onclick: render }, 'Try again')));
  }
  // Only the newest render may draw. An answer that comes after a newer render started, the view changed, or the login or
  // the console ended is dropped: a view asks wanted() after it has loaded, before it touches the page or S.
  let newest = 0;
  function abandon() { newest++; }
  async function render() {
    if (gone) return;
    if (!S.data) loading();
    const mine = ++newest, view = S.view;
    const wanted = () => mine === newest && S.view === view;
    try { await (view === 'stats' ? ctx.vStats(wanted) : ctx.vInbox(wanted)); }
    catch (e) { failed(e, wanted); }
  }

  // ---------- wiring ----------
  $('signout').addEventListener('click', () => ctx.showKeyPrompt());
  $('appSel').addEventListener('change', (e) => { S.app = e.target.value; S.data = null; ctx.closePanel(); render(); });
  $('winSel').addEventListener('change', () => { ctx.closePanel(); render(); });
  document.addEventListener('keydown', ctx.onKey);
  if (opts.hash) window.addEventListener('hashchange', ctx.onHash);
  start();
  return {
    reload: start,
    destroy() {
      abandon(); gone = true;
      document.removeEventListener('keydown', ctx.onKey); window.removeEventListener('hashchange', ctx.onHash);
      ctx.stopChart();
      clearTimeout(toast.t); root.replaceChildren(); root.classList.remove('tt-console');
    },
  };
}
