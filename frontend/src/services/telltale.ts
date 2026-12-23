/**
 * Error reports and feedback notes (telltale) for the public server's web UI.
 *
 * On only when the server says it takes feedback (`capabilities.feedback`): a
 * local `refgenie dash` never does, and nothing is sent from it. Everything here
 * is a no-op until `initTelltale` has turned it on.
 */

import * as tt from '../vendor/telltale/telltale-core.js';
import type { UiConfig } from '../types/ui';

/** Rejects with an Error whose `status` is the HTTP status (0: no answer). */
export { sendFeedback } from '../vendor/telltale/telltale-core.js';

let enabled = false;

/** Start telltale and the page's error listeners (the client core installs none). */
export function initTelltale(config: UiConfig, endpoint: string): void {
  if (
    enabled ||
    !config.capabilities.feedback ||
    import.meta.env.MODE === 'test'
  ) {
    return;
  }
  enabled = true;
  tt.init({ endpoint, release: config.refgenie_version });
  window.addEventListener('error', (e) =>
    tt.report('js_error', {
      message: e.error?.message || e.message,
      detail: tt.errDetail(e.error),
    }),
  );
  window.addEventListener('unhandledrejection', (e) =>
    tt.report('unhandled_rejection', {
      message: e.reason?.message || String(e.reason),
      detail: tt.errDetail(e.reason),
    }),
  );
  // Send what is queued when the tab is hidden or closed.
  document.addEventListener('visibilitychange', () => {
    if (document.visibilityState === 'hidden') tt.flush();
  });
}

export function telltaleEnabled(): boolean {
  return enabled;
}

/** Tell telltale which page the user is on, as a route pattern (never the real URL). */
export function setTelltaleRoute(pattern: string): void {
  if (enabled) tt.setRoute(pattern);
}

/** Report an error the router caught and showed on the error page. */
export function reportRouteError(error: unknown, message: string): void {
  if (enabled) tt.report('render_crash', { message, detail: tt.errDetail(error) });
}
