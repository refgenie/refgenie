// telltale admin console inside a React page. All the console code is ./console.js and the modules it imports; they are vendored together.
// Pass the app's own authenticated fetch and the console never asks for a key.
import { useEffect, useRef } from 'react'
import { mountConsole } from './console.js'

export function TelltaleConsole({ apiBase, fetch: hostFetch, app, view, stage, open, replies, className, style }) {
  const el = useRef(null)
  const latest = useRef(hostFetch)
  latest.current = hostFetch   // a new function on every render must not remount the console
  const openType = open && open.type, openId = open && open.id   // compare by value: a fresh {type,id} object each render must not remount
  const hasFetch = typeof hostFetch === 'function'
  useEffect(() => {
    const c = mountConsole(el.current, {
      apiBase, app, view, stage, replies, open: openType ? { type: openType, id: openId } : undefined, ...(hasFetch ? { fetch: (url, init) => latest.current(url, init) } : {}),
    })
    return () => c.destroy()
  }, [apiBase, app, view, stage, replies, openType, openId, hasFetch])
  return <div ref={el} className={className} style={style} />
}

export default TelltaleConsole
