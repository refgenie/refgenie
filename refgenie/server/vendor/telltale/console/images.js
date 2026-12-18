// Optional console add-on: the picture attached to a feedback note (SPEC 11, TELLTALE_IMAGES=true on the server).
// boot.js loads it for the standalone page; a host that embeds the console imports it next to console.js.
// To remove the feature, delete this file and the lines marked for it in panels.js, console.js and boot.js.
import { addons } from './console.js';

const path = (ctx, id) => '/feedback/' + encodeURIComponent(id) + '/image?app=' + encodeURIComponent(ctx.app || '');
const el = (tag, cls, text) => { const e = document.createElement(tag); if (cls) e.className = cls; if (text) e.textContent = text; return e; };

addons.push({
  // Feedback panel: the picture for an admin signed in to the app, a note for a key holder, nothing when there is none.
  feedback(f, ctx) {
    const box = el('div');
    ctx.fetch(path(ctx, f.id)).then(async (r) => {
      if (r.status !== 200 && r.status !== 403) return;
      const head = el('div', 'tt-console__subheading', 'Picture');
      head.setAttribute('role', 'heading'); head.setAttribute('aria-level', '3');
      if (r.status === 403) return box.append(head, el('p', 'tt-console__text tt-console__muted', 'A picture is attached. Only admins signed in to the app itself can see it.'));
      const img = el('img');
      img.alt = 'Picture sent with this note';
      img.style.maxWidth = '100%'; img.style.border = 'var(--tt-border-width) solid var(--tt-border)';
      img.onload = () => URL.revokeObjectURL(img.src);
      img.src = URL.createObjectURL(await r.blob());
      box.append(head, img);
    }).catch(() => {});
    return box;
  },
  // Open issue on GitHub: a link to each cited note's picture, never the picture itself. Only the app's admins can open it.
  async issue(p, ctx) {
    const ids = (p.evidence || {}).feedback_ids || [];
    const has = await Promise.all(ids.map((id) => ctx.fetch(path(ctx, id), { method: 'HEAD' })
      .then((r) => r.status === 200 || r.status === 403, () => false)));
    const links = ids.filter((id, i) => has[i]).map((id) => '- ' + ctx.apiBase + path(ctx, id));
    return links.length ? '\n\n## Pictures\n\nSent with the feedback; only the app\'s admins can open them.\n\n' + links.join('\n') : '';
  },
});
