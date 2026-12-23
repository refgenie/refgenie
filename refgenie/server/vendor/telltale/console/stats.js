// The Stats view of the telltale console: usage, errors and recording health, with the requests-over-time chart.
import { problemTitle } from './inbox.js';
import { C, btn, count, day, expected, h, heading, kv, muted, num, times } from './ui.js';

// How the Stats chart splits each bar (GET /usage `by`).
const SPLITS = [['surface', 'Surface'], ['client_type', 'Client'], ['route', 'Route']];
export const SPLIT_IDS = SPLITS.map((x) => x[0]);

const card = (...kids) => h('section', { class: C('card') }, ...kids);
const meter = (n, max) => h('progress', { class: C('meter'), max: 100, value: Math.round((100 * n) / max), 'aria-label': String(n) });
function table(head, rows) {
  return h('table', { class: C('table') }, h('thead', null, h('tr', null, head.map((c, i) => h('th', { class: C('cell', 'head') + (i && c ? ' ' + C('cell', 'num') : '') }, c)))),
    h('tbody', null, rows.map((r) => h('tr', null, r.map((c, i) => h('td', { class: C('cell', i && (typeof c === 'number' || /%$/.test(c)) ? 'num' : '') }, typeof c === 'number' ? num(c) : c))))));
}

// ---------- requests over time (GET /usage): a stacked bar chart in inline SVG ----------
// Colors follow the entity: a surface or client type keeps its slot (--tt-series-N in console.css) whatever its rank.
// Routes have no fixed set, so they take the slots in rank order. `other`, `unknown` and the rest are gray (slot 0).
const SLOTS = { surface: { api: 1, ui: 5, mcp: 4, cli: 6 }, client_type: { script: 1, browser: 5, agent: 4, own_client: 6, crawler: 7 } };
const slotOf = (u, key) => (u.by === 'route' ? (key === 'other' ? 0 : u.keys.indexOf(key) + 1) : SLOTS[u.by][key] || 0);
const series = (u, key) => C('series', String(slotOf(u, key)));
const bucketLabel = (u, b, long) => (u.bucket === 'day'
  ? new Date(b.start + 'T00:00:00Z').toLocaleDateString(undefined, { timeZone: 'UTC', month: 'short', day: 'numeric', ...(long ? { weekday: 'short', year: 'numeric' } : {}) })
  : new Date(b.start).toLocaleString(undefined, { month: 'short', day: 'numeric', hour: 'numeric', ...(long ? { weekday: 'short', minute: '2-digit' } : {}) }));
// 0 and up to 5 round steps (1, 2, 2.5 or 5 times a power of ten, whole numbers only) that reach `max`
function yTicks(max) {
  const p = 10 ** Math.floor(Math.log10(max / 5));
  const step = Math.max(1, [1, 2, 2.5, 5, 10].map((m) => m * p).find((x) => Number.isInteger(x) && Math.ceil(max / x) <= 5));
  return Array.from({ length: Math.ceil(max / step) + 1 }, (_, i) => i * step);
}

// The plot and its tooltip, `width` pixels wide: one stacked bar per bucket, keys bottom-up in `u.keys` order.
// Hover anywhere over a bucket's column, or focus the chart and use the arrow keys, to read the bucket.
function usageChart(u, width) {
  const n = u.buckets.length;
  const ticks = yTicks(Math.max(...u.buckets.map((b) => b.requests)));
  const top = ticks.at(-1);
  const compact = top >= 10000;
  const tick = (v) => (compact ? new Intl.NumberFormat(undefined, { notation: 'compact' }).format(v) : v.toLocaleString());
  const left = 10 + 7 * Math.max(...ticks.map((t) => tick(t).length)), right = 8, pad = 8, plotH = 180, axisH = 22;
  const W = Math.max(280, width), H = pad + plotH + axisH, base = pad + plotH;
  // bars up to 24px with a 2px gap; under 4px a bar fills its band, drawn without anti-aliasing so thin bars keep their color
  const band = (W - left - right) / n, dense = band < 4, barW = dense ? band : Math.min(24, band - 2);
  const y = (v) => base - (plotH * v) / top;
  const labels = u.buckets.map((b) => bucketLabel(u, b));
  const fits = Math.floor((W - left - right) / (16 + 6.5 * Math.max(...labels.map((l) => l.length))));
  const every = Math.ceil(n / Math.max(2, Math.min(8, fits))); // at most 8 labels along the bottom, never touching
  const buckets = u.buckets.map((b, i) => {
    const x = left + band * i + (band - barW) / 2;
    const keys = u.keys.filter((k) => b.by[k]);
    let acc = 0;
    const segs = keys.map((k, j) => {
      const y0 = y(acc); acc += b.by[k].requests;
      const full = y0 - y(acc), last = j === keys.length - 1;
      const hgt = last || full <= 4 ? full : full - 2; // a 2px gap between segments
      const t = y0 - hgt, r = Math.min(4, barW / 2, hgt);
      if (!last || barW < 8) return h('rect', { class: C('chart-seg') + ' ' + series(u, k), x, y: t, width: barW, height: hgt });
      // the top segment ends in a rounded data end; the baseline side stays square
      return h('path', { class: C('chart-seg') + ' ' + series(u, k),
        d: `M${x},${y0}V${t + r}Q${x},${t} ${x + r},${t}H${x + barW - r}Q${x + barW},${t} ${x + barW},${t + r}V${y0}Z` });
    });
    return h('g', { class: C('chart-bucket') }, h('rect', { class: C('chart-band'), x: left + band * i, y: pad, width: band, height: plotH }), segs);
  });
  const svg = h('svg', { class: C('chart-svg'), width: W, height: H, viewBox: `0 0 ${W} ${H}`, tabindex: 0, role: 'img', 'shape-rendering': dense ? 'crispEdges' : null,
    'aria-label': 'Requests over time, one bar per ' + u.bucket + '. Use the left and right arrow keys to read each bar, or open the table below.' },
    ticks.map((t) => [h('line', { class: C('chart-grid'), x1: left, x2: W - right, y1: y(t), y2: y(t) }),
      h('text', { class: C('chart-tick'), x: left - 6, y: y(t), 'text-anchor': 'end', 'dominant-baseline': 'middle' }, tick(t))]),
    buckets,
    h('line', { class: C('chart-base'), x1: left, x2: W - right, y1: base, y2: base }),
    labels.map((l, i) => (i % every ? null : h('text', { class: C('chart-tick'), x: left + band * (i + 0.5), y: base + 16, 'text-anchor': 'middle' }, l))));
  const tip = h('div', { class: C('chart-tip'), role: 'status', hidden: true });
  let active = -1;
  const show = (i) => {
    if (i === active) return;
    if (active >= 0) buckets[active].classList.remove('tt-console__chart-bucket--active');
    active = i;
    if (i < 0) { tip.hidden = true; return; }
    buckets[i].classList.add('tt-console__chart-bucket--active');
    const b = u.buckets[i];
    tip.replaceChildren(...[h('div', { class: C('chart-tip-head') }, bucketLabel(u, b, true)),
      // values lead, names follow; top of the stack first, as the bar reads
      [...u.keys].reverse().filter((k) => b.by[k]).map((k) => h('div', { class: C('chart-tip-row') },
        h('span', { class: C('chart-key') + ' ' + series(u, k) }), h('strong', null, num(b.by[k].requests)),
        h('span', { class: C('muted') }, k + (b.by[k].errors ? ', ' + count(b.by[k].errors, 'error') : '')))),
      h('div', { class: C('chart-tip-foot') }, h('strong', null, num(b.requests)), b.requests === 1 ? ' request, ' : ' requests, ', count(b.errors, 'error')),
      b.requests ? h('div', { class: C('muted') }, 'avg ' + num(b.avg_ms) + ' ms, max ' + num(b.max_ms) + ' ms') : null].flat().filter(Boolean));
    tip.hidden = false;
    // beside the bar, not over it, and inside the chart
    const cx = left + band * (i + 0.5), tw = tip.offsetWidth;
    tip.style.left = (cx + 12 + tw <= W ? cx + 12 : Math.max(0, cx - 12 - tw)) + 'px';
  };
  svg.addEventListener('pointermove', (e) => {
    const i = Math.floor((e.clientX - svg.getBoundingClientRect().left - left) / band);
    show(i >= 0 && i < n ? i : -1);
  });
  svg.addEventListener('pointerleave', () => show(-1));
  svg.addEventListener('focus', () => show(active >= 0 ? active : n - 1));
  svg.addEventListener('blur', () => show(-1));
  svg.addEventListener('keydown', (e) => {
    const to = { ArrowLeft: active - 1, ArrowRight: active + 1, Home: 0, End: n - 1, Escape: -1 }[e.key];
    if (to === undefined) return;
    e.preventDefault();
    show(e.key === 'Escape' ? -1 : Math.max(0, Math.min(n - 1, to)));
  });
  return [svg, tip];
}

// `ctx` is the console's shared context (see mountConsole in console.js).
export function statsView(ctx) {
  const { S, root, $, client, appMeta, renderTabs, failed } = ctx;
  // The start of the Stats window. Only Stats uses it; the Inbox has no window. All starts at the app's oldest hour row.
  const windowStart = () => {
    const v = $('winSel').value;
    if (v === 'all' && appMeta().oldest_hour) return appMeta().oldest_hour;
    return new Date(Date.now() - (v === 'all' ? 30 : Number(v)) * 864e5).toISOString().replace(/\.\d+Z$/, 'Z');
  };

  async function vStats(wanted) {
    const since = windowStart();
    const [s, hl, B, usage] = await Promise.all([client.summary({ app: S.app, since }), client.health(), ctx.loadStages(), usageCard(since)]);
    if (!wanted()) return;
    S.data = B;
    const max = (o) => Math.max(1, ...Object.values(o).map((v) => (typeof v === 'object' ? v.requests : v)));
    const kinds = Object.entries(s.errors_by_kind || {});
    const clients = Object.entries(s.by_client_type || {});
    const pct = (e, r) => (r ? Math.round((1000 * e) / r) / 10 + '%' : '');
    // Errors come from events, which are pruned sooner than the hourly request counts.
    const pruned = s.events_since && new Date(s.events_since) - new Date(s.since) > 36e5;
    $('main').replaceChildren(heading(2, 'Stats'),
      muted('Usage and errors from ' + day(s.since) + ' to ' + day(s.until) + '. Change the window at the top.', true),
      card(heading(3, 'Pipeline'), muted('Every item, whatever the window. Click a stage to see it in the Inbox.', true),
        ctx.stageStrip(B, null, (id) => { S.view = 'inbox'; S.stage = id; ctx.writeHash(); renderTabs(); ctx.drawInbox(); })),
      usage,
      card(heading(3, 'Usage'), h('p', { class: C('lead') }, h('strong', null, num(s.requests)), ' requests'),
        heading(4, 'Requests by client type'),
        clients.length ? table(['Client', 'Requests', 'Errors', 'Error rate', ''], clients.map(([k, v]) => [k, v.requests, v.errors, pct(v.errors, v.requests), meter(v.requests, max(s.by_client_type))]))
          : muted('No requests recorded in this window.')),
      card(heading(3, 'Errors'),
        pruned ? muted('Errors cover the last ' + Math.round((new Date(s.until) - new Date(s.events_since)) / 864e5) + ' days. Older ones are pruned.', true) : null,
        heading(4, 'Errors by kind'),
        kinds.length ? table(['Kind', 'Count', ''], kinds.map(([k, n]) => [k, n, meter(n, max(s.errors_by_kind))])) : muted('No errors in this window.'),
        heading(4, 'Most frequent problems'),
        (s.top_groups || []).length ? h('div', { class: C('list') }, s.top_groups.map((g) => ctx.row('group', g.fingerprint, { title: problemTitle(g), status: g.status, normal: !!expected(g), meta: times(g.count) })))
          : muted('None in this window.')),
      card(heading(3, 'Recording health'),
        h('p', { class: C('text') }, hl.ok ? (hl.dropped > 0 ? 'Working, but some records were lost' : 'Working') : 'Not working: check the app logs'),
        btn({ 'data-tt': 'health', onclick: () => modal('Recording health',
          kv([['Store', String(hl.store)], ['Waiting', hl.buffered, 'Records waiting to be written'], ['Lost', hl.dropped, 'Records lost because the buffer was full'],
            ['Skipped', hl.suppressed ?? 0, 'Repeats skipped by rate limiting']])) }, 'Details')));
    usage.mount();
  }

  let chartWatch = null; // redraws the chart when its box changes width

  // The "Requests over time" card for a window: controls, chart, legend and a table view. card.mount() draws the
  // chart once the card is on the page, since the chart is sized to its box.
  async function usageCard(since) {
    const tz = Intl.DateTimeFormat().resolvedOptions().timeZone || 'UTC';
    // Name the bucket for the fixed windows: left to the server, a "7 days" span lands a few seconds either side of
    // its 7-day line depending on the two clocks, and the chart would switch between hours and days. All is left to it.
    const win = $('winSel').value;
    const bucket = win === '1' || win === '7' ? 'hour' : win === 'all' ? undefined : 'day';
    const { by, bg } = S;   // what this card shows, whatever is picked while it loads
    const u = await client.usage({ app: S.app, since, bucket, by, background: bg ? 'include' : 'exclude', tz });
    let redos = 0;
    const redo = async () => {
      ctx.writeHash();
      const mine = ++redos;
      const wanted = () => mine === redos && el.isConnected;   // no later click, and this card is still on the page
      try {
        const fresh = await usageCard(since);
        if (!wanted()) return;
        el.replaceWith(fresh);
        fresh.mount();
      } catch (e) { if (wanted()) failed(e); }
    };
    const controls = h('div', { class: C('bar') },
      h('div', { class: C('chips'), role: 'group', 'aria-label': 'Split by' }, SPLITS.map(([id, text]) => h('button', {
        type: 'button', class: C('chip', id === by ? 'current' : ''), 'aria-pressed': id === by ? 'true' : 'false',
        onclick: () => { S.by = id; redo(); } }, text))),
      h('label', { class: C('check'), title: 'Background traffic is MCP connections, tool listings and pings, and the polling routes the app names.' },
        h('input', { type: 'checkbox', checked: bg, onchange: (e) => { S.bg = e.target.checked; redo(); } }), 'Include background traffic'));
    const box = h('div', { class: C('chart') });
    const busy = u.buckets.some((b) => b.requests);
    const el = h('section', { class: C('card'), 'data-tt': 'usage' }, heading(3, 'Requests over time'), controls,
      busy ? [box,
        h('ul', { class: C('legend'), 'aria-label': 'Legend' }, u.keys.map((k) => h('li', null, h('span', { class: C('swatch') + ' ' + series(u, k) }), k))),
        bg ? null : muted('Background traffic is left out: MCP connections, tool listings and pings, and the polling routes the app names. The Usage total below counts everything.', true),
        h('details', { class: C('details') }, h('summary', { class: C('small') + ' ' + C('muted') }, 'Show as a table'),
          h('div', { class: C('table-wrap') }, table([u.bucket === 'day' ? 'Day' : 'Hour', ...u.keys, 'Total', 'Errors'],
            u.buckets.map((b) => [bucketLabel(u, b, true), ...u.keys.map((k) => (b.by[k] ? b.by[k].requests : 0)), b.requests, b.errors]))))]
        : muted('No requests recorded in this window.'));
    el.mount = () => {
      if (chartWatch) chartWatch.disconnect();
      if (!busy) return;
      let width = 0;
      const draw = () => {
        const w = Math.round(box.clientWidth) || 640;
        if (w !== width) { width = w; box.replaceChildren(...usageChart(u, w)); }
      };
      draw();
      if (typeof ResizeObserver === 'function') {
        chartWatch = new ResizeObserver(() => (box.isConnected ? draw() : chartWatch.disconnect()));
        chartWatch.observe(box);
      }
    };
    return el;
  }

  // A dialog over the page, so opening it moves nothing. Closed by its button, Esc, or a click outside it.
  function modal(title, ...body) {
    const d = h('dialog', { class: C('modal'), 'aria-label': title },
      h('div', { class: C('panel-head') }, heading(3, title), btn({ onclick: () => d.close(), 'aria-label': 'Close (Esc)' }, 'Close')), ...body);
    d.addEventListener('close', () => d.remove());
    d.addEventListener('click', (e) => { if (e.target === d) d.close(); });
    root.append(d);
    d.showModal();
  }
  return { vStats, stopChart: () => { if (chartWatch) chartWatch.disconnect(); } };
}
