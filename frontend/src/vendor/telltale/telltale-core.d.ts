/** Extra headers for feedback and error reports: an object, or a function returning one. */
export type ExtraHeaders = Record<string, string> | (() => Record<string, string>)
export interface ConfigureOptions {
  /** Also report non-2xx API responses (default false; the server already records them). */
  reportHttpErrors?: boolean
  /** The app's own fetch that adds its sign-in. Feedback and error reports both go through it. */
  authFetch?: (url: string, init?: RequestInit) => Promise<Response>
  /** Added to feedback and error reports. */
  headers?: ExtraHeaders | null
}
export interface InitOptions extends ConfigureOptions {
  /** The app's API prefix, e.g. "/api/v1", or a full URL. telltale posts to {endpoint}/_telltale/client and {endpoint}/feedback. */
  endpoint?: string
  release?: string
  /** Name sent in X-Telltale-Client: 'web' (default, the app's own web UI) or the app's own name (e.g. 'myapp-mobile'). */
  client?: string
  /** The host's own session id ([A-Za-z0-9._-]{1,64}); default: a new random id per init, kept in memory. */
  session?: string
  flushMs?: number
  maxBatch?: number
  scrubExtra?: Array<RegExp | string>
}
export interface ReportOptions { message?: string; detail?: Record<string, unknown>; route?: string }
export interface FeedbackInput { text: string; category?: 'bug' | 'idea' | 'question' | 'other' | ''; contact?: string; page?: string; entity_type?: string; entity_id?: string; /** A data URL or base64 of one PNG, JPEG or WebP (at most 2 MB), for servers with TELLTALE_IMAGES on (SPEC 11). */ image?: string }
export function init(opts?: InitOptions): void
export function configure(opts: ConfigureOptions): void
export function report(code: string, opts?: ReportOptions): void
/** The `detail` of an error report, built from an Error. */
export function errDetail(err: unknown): { exception_type?: string; top_frame?: string }
export function flush(): void
export function setRoute(pattern: string | null): void
export function getSession(): string
export function routeOf(url: string): string
export function wrapFetch(fetchFn?: typeof fetch): typeof fetch
/** Rejects with an Error whose `status` is the HTTP status (0: no answer; 404 or 405: may not send here, for example not signed in; 429: too many notes)
 *  and whose message is the server's detail, if any. */
export function sendFeedback(input: FeedbackInput): Promise<{ id: string; message: string }>
export function scrub(text: string | null | undefined, opts?: { limit?: number; extra?: Array<RegExp | string> }): string
