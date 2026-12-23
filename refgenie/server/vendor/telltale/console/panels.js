// The detail panels of the telltale console: one problem, one feedback item or one suggested fix, with the admin actions on it.
import { ALL_TIME, LIMIT } from './inbox.js';
import { githubIssueUrl } from './telltale-client.js';
import { C, PKINDS, ago, badge, btn, day, expected, h, heading, issueLink, kv, muted, plainCode, plainRoute, times, when } from './ui.js';

// Every client type and surface a problem can have (SPEC 4), in the order the problem panel lists them.
const CLIENT_TYPES = ['browser', 'agent', 'script', 'own_client', 'crawler', 'unknown'];
const SURFACES = ['ui', 'api', 'mcp', 'cli'];
// Add-ons (console/images.js) push {feedback(f, ctx) -> node, issue(p, ctx) -> Promise<text>} here. Their ctx is addonCtx() in console.js.
export const addons = [];

const groupTitle = (g) => plainCode(g) + ' on ' + [g.method, plainRoute(g.route)].filter(Boolean).join(' ');
const counts = (o) => Object.entries(o || {}).map(([k, v]) => k + ': ' + v).join(', ') || 'none';
// Every category, zeros too, always in the same order, so the spread is easy to read. Zeros are dimmed.
const breakdown = (o, keys) => {
  const n = o || {};
  const all = [...keys, ...Object.keys(n).filter((k) => !keys.includes(k))];
  return h('span', { class: C('breakdown') }, all.map((k) => h('span', { class: C('breakdown-item', Number(n[k]) ? null : 'zero') }, k + ': ' + (Number(n[k]) || 0))));
};

// History: what happened to an item, oldest first, from the timestamps the API keeps. Events are [iso, text]; null ones are skipped.
// The API keeps no log of status changes, so when a person resolved or dismissed something is not shown.
function history(events) {
  const ev = events.filter((e) => e && e[0]).sort((a, b) => String(a[0]).localeCompare(String(b[0])));
  if (!ev.length) return null;
  return [heading(3, 'History'), h('ol', { class: C('history') }, ev.map(([ts, text]) => h('li', { class: C('history-item') },
    h('span', { class: C('history-date'), title: ts }, day(ts)), text)))];
}
const by = (p) => (p.source === 'human' ? 'by a person' : 'by AI');
const fixEvents = (p) => (p ? [[p.created, 'Suggested fix drafted ' + by(p) + ': ' + p.title],
  p.status === 'issued' && p.external_ref ? [p.updated, ['Filed on GitHub: ', issueLink(p.external_ref)]] : null] : []);

// Where telltale's knowledge of a problem stops, in plain words.
function trailNotes(g, samples) {
  const d = samples.map((s) => s.detail || {});
  const notes = [];
  if (g.kind === 'server_error' && /^http_5\d\d$/.test(g.code || '')) notes.push('The app sent this error itself and did not pass the error on, '
    + 'so telltale has no error type or code line. The app\'s own log at these times has the details. To record them here next time, '
    + 'have the app pass the error on or report it to telltale (noteError).');
  if (d.some((x) => x.before_route)) notes.push('The request failed before it reached the route\'s own code, for example in a sign-in or permission check.');
  if (g.route === '<unmatched>') {
    const p = d.map((x) => x.prefix).find(Boolean);
    notes.push('No route matched this path, so telltale kept only its first part' + (p ? ' (/' + p + ')' : '') + '.');
  }
  return [...notes.map((t) => muted(t)), muted('telltale never stores full URLs, query values or request bodies.', true)];
}
const took = (n) => (n == null ? '' : n >= 1000 ? Math.round(n / 100) / 10 + ' s' : Math.round(n) + ' ms');
const clientText = (c) => (c ? [c.type, c.name, c.version].filter(Boolean).join(' ') : '');
const CALLER_TIP = 'A nameless id for who sent it: their account, or their address when not signed in. It changes every day.';
// The newest events of a problem, one row each, with a second line for the rest of what was stored.
function examples(samples) {
  if (!samples.length) return muted('No example events were kept.');
  const th = (text, title) => h('th', { class: C('cell', 'head'), title }, text);
  const td = (v) => h('td', { class: C('cell') }, v);
  const rows = samples.map((s) => {
    const more = [s.release ? ['Build', s.release] : null, s.request_id ? ['Request id', s.request_id] : null, s.message ? ['Message', s.message] : null,
      ...Object.entries(s.detail || {}).filter(([k]) => k !== 'before_route').map(([k, v]) => [k, Array.isArray(v) ? v.join(', ') : String(v)])].filter(Boolean);
    return [h('tr', null, td(when(s.ts)), td(s.status ?? ''), td(clientText(s.client)), td(s.authenticated ? 'yes' : 'no'), td(took(s.duration_ms)),
      h('td', { class: C('cell') + ' ' + C('mono') }, s.actor || '')),
    more.length ? h('tr', { class: C('example-more') }, h('td', { colspan: 6 }, more.map(([k, v]) => h('span', { class: C('example-fact') }, k + ': ' + v)))) : null];
  });
  const callers = new Set(samples.map((s) => s.actor).filter(Boolean));
  return [h('div', { class: C('examples-wrap') }, h('table', { class: C('examples') },
    h('thead', null, h('tr', null, th('When'), th('Status'), th('Client'), th('Signed in'), th('Took', 'Time until the answer started'), th('Caller', CALLER_TIP))),
    h('tbody', null, rows))),
  samples.length > 1 && callers.size === 1 ? muted('All from one caller.', true) : null];
}

// `ctx` is the console's shared context (see mountConsole in console.js).
export function detailPanels(ctx) {
  const { S, root, $, opts, client, addonCtx, isAdmin, appMeta, toast, render, failed } = ctx;
  const mark = (b, on) => { b.setAttribute('aria-pressed', on ? 'true' : 'false'); b.classList.toggle('tt-console__row--selected', on); };
  const unselect = () => root.querySelectorAll('.tt-console__row[aria-pressed=true]').forEach((b) => mark(b, false));
  let newest = 0;   // the item opened last: one that finishes loading after another was opened, or after a close, is dropped
  function closePanel() {
    newest++;
    $('panel').hidden = true; $('panel').replaceChildren(); S.sel = null;
    unselect();
    if (S.opener && document.contains(S.opener)) S.opener.focus();
    S.opener = null;
  }
  const onKey = (e) => { if (e.key === 'Escape' && !$('panel').hidden) closePanel(); };

  const READ = { proposal: client.proposals.get, group: client.groups.get, feedback: client.feedback.get };
  async function openItem(type, id, opener) {
    const mine = ++newest;
    S.sel = { type, id }; if (opener) S.opener = opener;
    unselect();
    if (opener) mark(opener, true);
    const p = $('panel'); p.hidden = false; p.replaceChildren(h('p', { class: C('text') + ' ' + C('muted') }, 'Loading...'));
    try {
      const item = await READ[type](id, S.app);
      const body = await ({ proposal: pDetail, group: gDetail, feedback: fDetail })[type](item);
      if (mine !== newest || !p.isConnected) return;
      p.replaceChildren(h('div', { class: C('panel-head') }, heading(2, body.title),
        btn({ 'data-tt': 'closeP', onclick: closePanel, 'aria-label': 'Close details (Esc)' }, 'Close')), h('div', null, body.nodes));
      $('closeP').focus();
    } catch (e) {
      if (await ctx.lostAccess(e)) return failed(e);
      if (mine !== newest || !p.isConnected) return;
      p.replaceChildren(btn({ onclick: closePanel }, 'Close'), h('p', { class: C('text') }, 'Could not load this item: ' + e.message));
    }
  }
  // A button only admins can use. It runs fn; with `ok` it then shows that message and reloads the view, and the panel
  // unless another item was opened meanwhile.
  // An error shows as a toast. The button is off while fn runs.
  function adminButton(text, fn, { primary, ok, title = '' } = {}) {
    return btn({ primary, disabled: !isAdmin(), title: isAdmin() ? title : 'View only: you cannot make changes.',
      onclick: async (e) => {
        e.target.disabled = true;
        try { await fn(); if (ok) { toast(ok); render(); if (e.target.isConnected && S.sel) openItem(S.sel.type, S.sel.id); } }
        catch (x) { toast(x.message, true); }
        e.target.disabled = false;
      } }, text);
  }
  // Sets a status on an item.
  const statusButton = (text, res, id, status, ok, title) => adminButton(text, () => res.patch(id, { status }, S.app), { ok, title });
  // The suggested fix that cites this problem or feedback item (an open one first), or null.
  async function linkedFix(field, id) {
    const props = await client.proposals.list({ app: S.app, since: ALL_TIME, limit: LIMIT }).catch(() => []);
    const cites = props.filter((p) => ((p.evidence || {})[field] || []).includes(id));
    return cites.find((p) => p.status === 'new' || p.status === 'accepted') || cites[0] || null;
  }
  // The last button of a problem or feedback panel: open the suggested fix that cites this item, or write one.
  function fixButton(linked, draft) {
    if (linked) return btn({ onclick: () => openItem('proposal', linked.id) }, 'Open its suggested fix');
    return adminButton('Write a suggested fix', async () => {
      const from = S.sel, made = await draft();
      if (S.sel === from) S.sel = { type: 'proposal', id: made.id };   // the panel shows the new draft next
    },
      { ok: 'Suggested fix created.', title: 'Creates a draft GitHub issue from a template, for you to edit. No user text is copied.' });
  }
  const readOnlyNote = () => isAdmin() ? null : h('p', { class: C('note') + ' ' + C('small') }, 'Your access is read-only, so the buttons below are switched off.' + (S.via === 'key' ? ' Sign out and enter an admin key to make changes.' : ''));

  async function gDetail(g) {
    const linked = await linkedFix('fingerprints', g.fingerprint);
    const samples = g.samples || [];
    const why = expected(g);
    const early = samples.some((s) => s.detail && s.detail.before_route);
    return { title: groupTitle(g), nodes: [readOnlyNote(),
      h('p', { class: C('text') }, badge(g.status), why ? [' ', badge('normal')] : null),
      why ? h('p', { class: C('note') }, 'Probably normal: ' + why) : null,
      kv([['What', [plainCode(g), ' ', h('span', { class: C('muted') + ' ' + C('small') }, g.kind + ' / ' + g.code)]],
        ['Where', [[g.method, plainRoute(g.route)].filter(Boolean).join(' '), early ? h('span', { class: C('muted') }, ' (failed before reaching this route\'s code)') : null]],
        ['Times seen', g.count],
        ['First seen', when(g.first_seen)], ['Last seen', [when(g.last_seen), ' (' + ago(g.last_seen) + ')']],
        ['Client types', breakdown(g.client_types, CLIENT_TYPES)], ['Surfaces', breakdown(g.surfaces, SURFACES)], ['GitHub issue', issueLink(g.external_ref)], ['Note', g.note]]),
      trailNotes(g, samples),
      h('div', { class: C('actions') },
        statusButton('Mark resolved', client.groups, g.fingerprint, 'resolved', 'Marked resolved.', 'Fixed. It comes back as new if it happens again.'),
        statusButton('Ignore', client.groups, g.fingerprint, 'ignored', 'Ignored.', 'Expected behavior. It stays out of To do.'),
        fixButton(linked, () => draftFromGroup(g))),
      g.entities && g.entities.length ? [heading(3, 'Affected things'), h('ul', { class: C('bullets') }, g.entities.map((e) => h('li', null, e.type + ': ' + (e.label || e.id))))] : null,
      heading(3, 'Recent examples'),
      examples(samples),
      history([[g.first_seen, 'First seen'], g.last_seen !== g.first_seen ? [g.last_seen, 'Last seen (' + times(g.count) + ' in all)'] : null, ...fixEvents(linked)])] };
  }
  async function fDetail(f) {
    const linked = await linkedFix('feedback_ids', f.id);
    return { title: 'Feedback: ' + (f.category || 'message'), nodes: [readOnlyNote(), h('p', { class: C('text') }, badge(f.status)),
      heading(3, 'Message'), h('pre', { class: C('pre') }, f.text_scrubbed || '(empty)'),
      muted('Personal details in the text are removed. Only admins signed in to the app itself see who sent it.', true),
      addons.map((a) => a.feedback && a.feedback(f, addonCtx())),
      kv([['Category', f.category], ['Page', f.page], ['Client', f.client && [f.client.type, f.client.name, f.client.version].filter(Boolean).join(' ')], ['Surface', f.surface],
        ['When', when(f.ts)], ['From', f.contact], ['Signed in', f.authenticated ? 'yes' : 'no'], ['Related error', f.last_error], ['GitHub issue', issueLink(f.external_ref)],
        ['Internal note', f.note, 'Only admins see this note.'], ['Last changed', f.updated ? when(f.updated) : null]]),
      replyField(f),
      h('div', { class: C('actions') },
        statusButton('Mark as read', client.feedback, f.id, 'triaged', 'Marked as read.', 'You read it, but nothing is decided yet. It stays in To do.'),
        statusButton('Dismiss', client.feedback, f.id, 'dismissed', 'Dismissed.', 'Not worth acting on. It moves to Closed.'),
        fixButton(linked, () => draftFromFeedback(f))),
      history([[f.ts, 'Sent'], ...fixEvents(linked)])] };
  }

  // A maintainer's answer to the sender. Unlike the internal note, the sender may see it: an app can list a signed-in
  // sender's own notes with their replies. An empty box clears the reply.
  function replyField(f) {
    if (opts.replies === false) return null;
    const r = h('textarea', { class: C('textarea'), rows: 4, maxlength: 1000, 'aria-label': 'Reply to the sender', disabled: !isAdmin() });
    r.value = f.reply || '';
    return [heading(3, 'Reply to the sender'),
      muted('Shown to the sender, in apps that list their own notes for them. The internal note is never shown to them.', true),
      h('div', { class: C('field') }, r),
      h('div', { class: C('actions') }, adminButton('Save reply', () => client.feedback.patch(f.id, { reply: r.value.trim() || null }, S.app),
        { ok: 'Reply saved.', title: 'The sender can read this reply.' }))];
  }

  // Draft templates use only route, counts and client types. Never raw user text.
  async function createHuman(key, title, kind, sev, summary, issueBody, evidence) {
    const m = appMeta(); const safe = !m.private_data;
    return client.proposals.create({ app: S.app, source: 'human', dedupe_key: key, title, kind, severity: sev, summary, suggested_fix: '', evidence,
      issue_title: title, issue_body: issueBody, public_safe: safe, gate_reasons: safe ? [] : ['This app holds private data. A person should read the draft before it goes public.'] }, S.app);
  }
  const draftFromGroup = (g) => createHuman('human:group:' + g.fingerprint, ('Problem on ' + (g.route || g.code)).slice(0, 200), 'bug', 'medium',
    'Drafted from the problem group ' + g.fingerprint + '.',
    ['## What happens', '', '`' + [g.method, g.route].filter(Boolean).join(' ') + '` ends in `' + g.code + '` (' + g.kind + ').', '', '## How often', '',
      g.count + ' times between ' + g.first_seen + ' and ' + g.last_seen + '.', '', '## Who sees it', '', 'Client types: ' + counts(g.client_types), 'Surfaces: ' + counts(g.surfaces), '',
      '## What we expect', '', '(Describe what should happen instead.)'].join('\n'), { fingerprints: [g.fingerprint], feedback_ids: [] });
  const draftFromFeedback = (f) => createHuman('human:feedback:' + f.id, ('Feedback about ' + (f.page || 'the app') + ' (' + (f.category || 'other') + ')').slice(0, 200), f.category === 'idea' ? 'idea' : 'ux', 'low',
    'Drafted from feedback ' + f.id + '.',
    ['## Report', '', 'A ' + ((f.client && f.client.type) || 'user') + ' sent ' + (f.category || 'other') + ' feedback' + (f.page ? ' from `' + f.page + '`' : '') + ' on ' + (f.ts || '').slice(0, 10) + '.', '',
      '## What we want to know', '', '(Describe the problem in your own words after reading the feedback in the console.)'].join('\n'),
    { fingerprints: f.last_error ? [f.last_error] : [], feedback_ids: [f.id] });

  // A suggested fix reads top to bottom: what and why, what it is based on, then the three steps to file it.
  async function pDetail(p) {
    const m = appMeta(), repo = m.repo;
    const needConfirm = !m.repo_private && !p.public_safe;
    const t = h('input', { class: C('input'), type: 'text', value: p.issue_title || '', maxlength: 200, 'aria-label': 'Issue title', disabled: !isAdmin() });
    const b = h('textarea', { class: C('textarea'), rows: 12, maxlength: 8000, 'aria-label': 'Issue text', disabled: !isAdmin() }, p.issue_body || '');
    b.value = p.issue_body || '';
    const extra = (await Promise.all(addons.map((a) => a.issue && a.issue(p, addonCtx())))).filter(Boolean).join('');
    const confirm = h('input', { type: 'checkbox', 'aria-label': 'I read the draft and it contains nothing private' });
    const open = btn({ primary: true, disabled: !repo || needConfirm,
      title: repo ? 'Opens GitHub in a new tab. You review and submit the issue there.' : 'No repository is set for this app.',
      onclick: () => window.open(githubIssueUrl(repo, t.value, b.value + extra, p.id), '_blank', 'noopener') }, 'Open issue on GitHub');
    confirm.addEventListener('change', () => { open.disabled = !repo || !confirm.checked; });
    const url = h('input', { class: C('input'), type: 'url', placeholder: 'https://github.com/owner/repo/issues/123', 'aria-label': 'GitHub issue URL', disabled: !isAdmin(), value: p.external_ref || '' });
    const done = p.status === 'issued';
    const groups = p.groups || [], feedback = p.feedback || [];
    return { title: p.title, nodes: [readOnlyNote(),
      h('p', { class: C('text') }, badge(p.status), ' ', badge(p.severity, p.severity), ' ', h('span', { class: 'tt-badge', title: 'What kind of problem this is' }, PKINDS[p.kind] || p.kind), ' ',
        h('span', { class: 'tt-badge', title: p.source === 'human' ? 'A person wrote this draft.' : 'telltale\'s AI review drafted this.' }, p.source === 'human' ? 'drafted by a person' : 'drafted by AI'), ' ',
        h('span', { class: 'tt-badge tt-badge--' + (p.public_safe ? 'ok' : 'warn'), title: p.public_safe ? 'An automatic check found nothing private in the draft text.' : 'The draft may contain private details. Read it before posting anywhere public.' }, p.public_safe ? 'safe to post' : 'check before posting')),
      done ? h('p', { class: C('note') }, 'Filed on GitHub: ', issueLink(p.external_ref)) : null,
      heading(3, 'Why this matters'), h('p', { class: C('text') }, p.summary || '(none)'),
      p.suggested_fix ? [heading(3, 'Suggested fix'), h('p', { class: C('text') }, p.suggested_fix)] : null,
      heading(3, 'Based on'),
      groups.length || feedback.length ? h('div', { class: C('list') }, groups.map(ctx.groupRow), feedback.map(ctx.feedbackRow)) : muted('No linked problems or feedback.'),
      kv([['Suggested by AI review', p.source !== 'human' && p.seen_count > 1 ? times(p.seen_count) : null, 'How many AI reviews in a row drafted this same fix'], ['Note', p.note]]),
      heading(3, '1. Check the draft'),
      h('div', { class: C('field') }, h('span', { class: C('field-label') }, 'Title'), t), h('div', { class: C('field') }, h('span', { class: C('field-label') }, 'Text'), b),
      h('div', { class: C('actions') }, adminButton('Save draft text', async () => { await client.proposals.patch(p.id, { issue_title: t.value, issue_body: b.value }, S.app); toast('Draft saved.'); })),
      heading(3, '2. Open it on GitHub'),
      muted(repo ? 'Repository: ' + repo + (m.repo_private ? ' (private)' : ' (public)') + '. Nothing is posted for you. A new tab opens with the draft filled in, and you press Submit there.' : 'No repository is set for this app, so the link cannot be built.', true),
      needConfirm ? h('div', { class: C('note', 'bad') }, h('strong', null, 'This repository is public and the draft was not marked safe.'),
        (p.gate_reasons || []).length ? h('ul', { class: C('bullets') }, p.gate_reasons.map((r) => h('li', null, r))) : null,
        h('div', { class: C('text') }, confirm, ' I read the draft and it contains nothing private.')) : null,
      h('div', { class: C('actions') }, open),
      heading(3, '3. Paste the issue link'),
      h('div', { class: C('field') }, h('span', { class: C('field-label') }, done ? 'GitHub issue' : 'After you submit it on GitHub, paste the new issue URL here'), url),
      h('div', { class: C('actions') }, adminButton(done ? 'Update link' : 'Mark as filed', async () => {
        const v = url.value.trim();
        if (!/^https:\/\/github\.com\/[^/]+\/[^/]+\/issues\/\d+/.test(v)) throw new Error('That does not look like a GitHub issue URL.');
        await client.proposals.patch(p.id, { status: 'issued', external_ref: v }, S.app);
      }, { primary: true, ok: 'Marked as filed.', title: 'Also marks the problems and feedback it is based on as filed.' })),
      done ? null : [heading(3, 'Not ready to file?'),
        h('div', { class: C('actions') },
          statusButton('Keep', client.proposals, p.id, 'accepted', 'Kept. It stays in To do until you file it.', 'Worth fixing. It stays in To do until you file it.'),
          statusButton('Dismiss', client.proposals, p.id, 'dismissed', 'Dismissed.', 'Not worth fixing. It moves to Closed.'),
          statusButton('Mark duplicate', client.proposals, p.id, 'duplicate', 'Marked duplicate.', 'Another suggested fix already covers this. It moves to Closed.'))],
      history([
        ...groups.map((g) => [g.first_seen, 'Problem first seen: ' + groupTitle(g)]),
        ...feedback.map((f) => [f.ts, 'Feedback sent' + (f.category ? ' (' + f.category + ')' : '')]),
        [p.created, 'Drafted ' + by(p)],
        p.source !== 'human' && p.seen_count > 1 && !done ? [p.updated, 'Suggested again by the latest AI review (' + times(p.seen_count) + ' in all)'] : null,
        done && p.external_ref ? [p.updated, ['Filed on GitHub: ', issueLink(p.external_ref)]] : null])] };
  }

  return { READ, openItem, closePanel, onKey };
}
