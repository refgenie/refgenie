// The Inbox of the telltale console: sorts problems, feedback and suggested fixes into stages, and draws the rows and the stage strip.
import { C, PKINDS, UNMATCHED_TIP, ago, badge, expected, h, muted, plainCode, plainRoute, times } from './ui.js';

const KIND = { proposal: 'Fix', group: 'Problem', feedback: 'Feedback' };
const EXPLAIN = 'Problems and feedback come in from the app. telltale\'s AI review, a scheduled job, reads them and drafts suggested fixes (or you write one). You file the good ones on GitHub.';

// Inbox stages. Every list is read without a time window, so an old item that still needs a person never disappears.
const STAGES = [['todo', 'To do'], ['reported', 'Reported'], ['suggested', 'Suggested fixes'], ['filed', 'Filed'], ['closed', 'Closed']];
export const STAGE_IDS = STAGES.map((s) => s[0]);
export const ALL_TIME = '1970-01-01T00:00:00Z';
export const LIMIT = 500;   // the API's maximum page; a stage count shows "500+" when a list was cut there
const SEV = { high: 0, medium: 1, low: 2 };
const EMPTY = {
  todo: 'Nothing needs you right now. New problems and feedback show up here as the app is used.',
  reported: 'No open problems or feedback. That is good news.',
  suggested: 'No suggested fixes yet. telltale\'s AI review is a scheduled job (usually daily) that reads new problems and feedback and drafts a GitHub issue for each one worth fixing. Either it has not run for this app yet, or it found nothing. You can also write one yourself: open a problem or feedback item and press Write a suggested fix.',
  filed: 'No issues filed yet. Open a suggested fix and press Open issue on GitHub.',
  closed: 'Nothing closed yet. Items that are dismissed, resolved or ignored end up here.',
};

// Sorts proposals, groups and feedback into the Inbox stages. Each stage is a list of [section label or null, items].
// To do hides a problem or feedback item that an open suggested fix already cites: it shows inside that fix instead.
export function stagesOf(proposals, groups, feedback) {
  const wrap = (type, tsKey) => (x) => ({ type, x, ts: x[tsKey] || '' });
  const ps = proposals.map(wrap('proposal', 'updated')), gs = groups.map(wrap('group', 'last_seen')), fs = feedback.map(wrap('feedback', 'ts'));
  const open = proposals.filter((p) => p.status === 'new' || p.status === 'accepted');
  const citedG = new Set(open.flatMap((p) => (p.evidence || {}).fingerprints || []));
  const citedF = new Set(open.flatMap((p) => (p.evidence || {}).feedback_ids || []));
  const is = (...st) => (i) => st.includes(i.x.status);
  const newest = (a, b) => String(b.ts).localeCompare(String(a.ts));
  const worst = (a, b) => (SEV[a.x.severity] ?? 3) - (SEV[b.x.severity] ?? 3) || newest(a, b);
  const fixes = ps.filter(is('new', 'accepted')).sort(worst);
  const uncovered = [...gs.filter((i) => i.x.status === 'new' && !citedG.has(i.x.fingerprint)),
    ...fs.filter((i) => (i.x.status === 'new' || i.x.status === 'triaged') && !citedF.has(i.x.id))].sort(newest);
  const normal = uncovered.filter((i) => i.type === 'group' && expected(i.x));
  return {
    truncated: [proposals, groups, feedback].some((l) => l.length >= LIMIT),
    todo: [['Suggested fixes', fixes], ['Reported, no suggestion yet', uncovered.filter((i) => !normal.includes(i))],
      ['Probably normal', normal, { quiet: true }]],
    reported: [[null, [...gs.filter(is('new', 'proposed')), ...fs.filter(is('new', 'triaged', 'proposed'))].sort(newest)]],
    suggested: [[null, fixes]],
    filed: [['Suggested fixes', ps.filter(is('issued')).sort(newest)], ['Problems and feedback', [...gs, ...fs].filter(is('issued')).sort(newest)]],
    closed: [['Suggested fixes', ps.filter(is('dismissed', 'duplicate')).sort(newest)],
      ['Problems and feedback', [...gs.filter(is('resolved', 'ignored')), ...fs.filter(is('dismissed'))].sort(newest)]],
  };
}
// A stage's count leaves out quiet sections (Probably normal).
const total = (sections) => sections.reduce((n, [, l, o]) => n + (o && o.quiet ? 0 : l.length), 0);
// A problem's title in a list: error, method and route in aligned columns.
// The spaces between the parts keep the text readable when copied; the grid ignores them.
export const problemTitle = (g) => h('span', { class: C('problem') }, h('span', { class: C('problem-error') }, plainCode(g)), ' ',
  h('span', { class: C('problem-method') }, g.method || ''), ' ',
  h('span', { class: C('problem-route', g.route === '<unmatched>' ? 'none' : null), title: g.route === '<unmatched>' ? UNMATCHED_TIP : null }, plainRoute(g.route)));
const empty = (msg) => h('div', { class: C('empty') }, msg);

// `ctx` is the console's shared context (see mountConsole in console.js).
export function inboxView(ctx) {
  const { S, $, client } = ctx;
  // Every record, whatever its age, sorted into stages.
  async function loadStages() {
    const f = { app: S.app, since: ALL_TIME, limit: LIMIT };
    const [p, g, fb] = await Promise.all([client.proposals.list(f), client.groups.list(f), client.feedback.list(f)]);
    return stagesOf(p, g, fb);
  }
  function row(type, id, { title, status, sev, meta, normal }) {
    const same = S.sel && S.sel.type === type && S.sel.id === id;
    const b = h('button', { class: C('row', same ? 'selected' : ''), type: 'button', 'aria-pressed': same ? 'true' : 'false', onclick: () => ctx.openItem(type, id, b) },
      h('span', { class: C('row-kind') }, KIND[type]), h('span', { class: C('row-title') }, title),
      h('span', { class: C('row-badges') }, sev ? badge(sev, sev) : null, normal ? badge('normal') : null, badge(status)), h('span', { class: C('row-meta') }, meta));
    return b;
  }
  const proposalRow = (p) => row('proposal', p.id, { title: p.title, status: p.status, sev: p.severity,
    meta: [PKINDS[p.kind] || p.kind, p.source === 'human' ? 'drafted by a person' : 'drafted by AI', ago(p.updated),
      p.public_safe ? null : 'check before posting'].filter(Boolean).join(' / ') });
  const groupRow = (g) => row('group', g.fingerprint, { title: problemTitle(g), status: g.status, normal: !!expected(g),
    meta: [times(g.count), 'last ' + ago(g.last_seen)].join(' / ') });
  const feedbackRow = (f) => row('feedback', f.id, { title: (f.text_scrubbed || '(no text)').slice(0, 140), status: f.status,
    meta: [f.contact, f.category, f.client && f.client.type, f.page, ago(f.ts)].filter(Boolean).join(' / ') });
  const itemRow = ({ type, x }) => ({ proposal: proposalRow, group: groupRow, feedback: feedbackRow })[type](x);

  // The pipeline strip: To do | Reported -> Suggested fixes -> Filed | Closed, each with its count.
  // `current` marks one stage (the Inbox); `pick(stage)` runs on a click.
  function stageStrip(B, current, pick) {
    const more = B.truncated ? '+' : '';
    const stage = (id) => {
      const on = id === current;
      return h('button', { type: 'button', class: C('stage', on ? 'current' : ''), 'aria-pressed': current ? (on ? 'true' : 'false') : null, onclick: () => pick(id) },
        STAGES.find((s) => s[0] === id)[1], ' ', h('span', { class: C('stage-count') }, total(B[id]) + more));
    };
    const arrow = () => h('span', { class: C('stage-arrow'), 'aria-hidden': 'true' }, '→');
    const sep = () => h('span', { class: C('stage-sep'), 'aria-hidden': 'true' });
    return h('div', { class: C('stages'), role: 'group', 'aria-label': 'Stages' },
      stage('todo'), sep(), stage('reported'), arrow(), stage('suggested'), arrow(), stage('filed'), sep(), stage('closed'));
  }
  async function vInbox(wanted) {
    const B = await loadStages();
    if (!wanted()) return;
    S.data = B;
    drawInbox();
  }
  function drawInbox() {
    const B = S.data;
    let sections = B[S.stage], chips = null;
    if (S.stage === 'reported') {
      const want = { problems: 'group', feedback: 'feedback' }[S.chip];
      if (want) sections = sections.map(([t, l]) => [t, l.filter((i) => i.type === want)]);
      chips = h('div', { class: C('chips'), role: 'group', 'aria-label': 'Show' },
        [['all', 'All'], ['problems', 'Problems'], ['feedback', 'Feedback']].map(([id, text]) => h('button', {
          type: 'button', class: C('chip', id === S.chip ? 'current' : ''), 'aria-pressed': id === S.chip ? 'true' : 'false',
          onclick: () => { S.chip = id; drawInbox(); } }, text)));
    }
    const shown = sections.filter(([, l]) => l.length);
    $('main').replaceChildren(...[
      stageStrip(B, S.stage, (id) => { S.stage = id; ctx.writeHash(); ctx.closePanel(); drawInbox(); }),
      muted(EXPLAIN, true), chips,
      shown.length ? shown.map(([t, l]) => [t ? h('div', { class: C('section-label'), role: 'heading', 'aria-level': '2' }, t + ' (' + l.length + ')') : null,
        h('div', { class: C('list') }, l.map(itemRow))]) : empty(EMPTY[S.stage])].flat(Infinity).filter(Boolean));
  }
  return { loadStages, row, groupRow, feedbackRow, stageStrip, drawInbox, vInbox };
}
