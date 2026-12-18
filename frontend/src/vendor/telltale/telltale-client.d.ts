export class TelltaleError extends Error { status: number }

export interface ClientOptions {
  /** Where the API lives (the folder with /meta and /whoami), e.g. '/api/v1/_telltale'. */
  apiBase?: string
  /** Your own authenticated fetch. Default: the global fetch. */
  fetch?: (url: string, init?: RequestInit) => Promise<Response>
  /** An API key, or a function returning one. Sent as `Authorization: Bearer <key>`. */
  key?: string | null | (() => string | null | undefined)
  /** fetch `credentials` mode, or a function returning it (e.g. 'include' to send cookies cross-origin). */
  credentials?: RequestCredentials | (() => RequestCredentials | undefined)
}

export type Json = any
export interface ListFilters { app?: string; since?: string; status?: string; kind?: string; limit?: number; offset?: number }

export interface UsageOptions {
  app?: string
  /** ISO timestamps; default the last 30 days. */
  since?: string
  until?: string
  /** Default: 'hour' for 7 days or less, else 'day'. */
  bucket?: 'hour' | 'day'
  by?: 'surface' | 'client_type' | 'route'
  /** IANA time zone that cuts days, e.g. 'America/New_York'. Default 'UTC'. */
  tz?: string
  background?: 'exclude' | 'include'
}
export interface UsageCount { requests: number; errors: number }
export interface Usage {
  app: string | null; since: string; until: string; bucket: 'hour' | 'day'; by: string; tz: string; background: string
  /** Most requests first; 'other' last. */
  keys: string[]
  buckets: Array<{ start: string; requests: number; errors: number; avg_ms: number | null; max_ms: number | null; by: Record<string, UsageCount> }>
}

/** One resource of the API: the same three calls on its path. */
export interface ResourceClient {
  list(o?: ListFilters): Promise<Json[]>
  get(id: string, app?: string): Promise<Json>
  /** Admin access. */
  patch(id: string, fields: Record<string, unknown>, app?: string): Promise<Json>
}

export interface TelltaleClient {
  apiBase: string
  whoami(): Promise<{ access: 'admin' | 'read'; via: 'app' | 'key' | 'issuer' }>
  meta(): Promise<{ api_version: string; schema_version: number; telltale_version: string; console: boolean; apps: Array<{ app: string; repo?: string; repo_private?: boolean; private_data?: boolean; env?: string | null; oldest_hour?: string | null }> }>
  health(app?: string): Promise<Json>
  summary(o?: { app?: string; since?: string }): Promise<Json>
  /** Requests over time, in hour or day buckets (GET /usage). */
  usage(o?: UsageOptions): Promise<Usage>
  /** status defaults to 'open'. */
  queue(o?: ListFilters): Promise<Json[]>
  /** Keyed by fingerprint. */
  groups: ResourceClient
  feedback: ResourceClient
  proposals: ResourceClient & {
    /** Admin access. Upsert by (app, dedupe_key). */
    create(proposal: Record<string, unknown>, app?: string): Promise<Json>
  }
}

export function createClient(opts?: ClientOptions): TelltaleClient
/** Prefilled GitHub new-issue URL; the body ends with `<!-- telltale:id=<id> -->`; the URL is kept under `max` (default 8000). */
export function githubIssueUrl(repo: string, title: string, body: string, id: string, max?: number): string
