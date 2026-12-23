import type { ComponentType, CSSProperties } from 'react'
export interface TelltaleConsoleProps {
  /** Where the telltale API lives, e.g. '/api/v1/_telltale' (the folder with /meta and /whoami). */
  apiBase: string
  /** The host app's own authenticated fetch (it adds the app's token). With it the console never asks for a key. */
  fetch?: (url: string, init?: RequestInit) => Promise<Response>
  /** App to show first; default is the first app the API lists. */
  app?: string
  /** Tab to show first. Default 'inbox'. */
  view?: 'inbox' | 'stats'
  /** Inbox stage to show first. Default 'todo'. */
  stage?: 'todo' | 'reported' | 'suggested' | 'filed' | 'closed'
  /** Deep link: open this item's detail panel (over the Inbox) as soon as the console loads. */
  open?: { type: 'proposal' | 'group' | 'feedback'; id: string }
  /** False hides the Reply to the sender box, for an app that does not show senders their own notes. Default true. */
  replies?: boolean
  className?: string
  style?: CSSProperties
}
export const TelltaleConsole: ComponentType<TelltaleConsoleProps>
export default TelltaleConsole
