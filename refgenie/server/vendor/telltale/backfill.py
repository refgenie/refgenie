"""Upgrade helper (schema 5): copies minute history into rollup_hour, once per app, and records that in meta.

Delete once every app is past schema 5. SqlStore.init() runs it once per process, before any write. The record, not
the presence of hour rows, says it is done: live writes add hour rows right after a failed copy (a lock timeout, a
killed process), and the next start must still redo it. Rows go in with "do nothing" on conflict, so two processes
starting at once, or a redo, cannot count an hour twice. An hour that live writes reached first keeps only those
counts, so part of the upgrade hour may be lost.
"""

from typing import TYPE_CHECKING

import sqlalchemy as sa

from .records import HOUR_KEY

if TYPE_CHECKING:
    from .stores.sql import SqlStore


def done_key(app: str) -> str:
    """The meta key that records an app's finished copy (k is VARCHAR(64) on MySQL)."""
    return f"backfill_hours:{app}"[:64]


def backfill_hours(store: "SqlStore", app: str) -> int:
    """Copy one app's minute rows into the hour table, summed per hour, unless an earlier copy finished.

    Returns:
        The number of hour rows offered.
    """
    r, h, meta = store.t["rollup"], store.t["rollup_hour"], store.t["meta"]
    if store.mysql:  # DATETIME there, ISO text elsewhere
        hour = sa.func.date_format(r.c.minute, "%Y-%m-%dT%H:00:00Z")
    else:
        hour = sa.func.substr(r.c.minute, 1, 13).concat(":00:00Z")
    sums = [sa.func.sum(r.c[k]).label(k) for k in ("count", "error_count", "total_ms")]
    keys = [r.c[k] for k in HOUR_KEY if k not in ("app", "hour")]
    q = sa.select(
        r.c.app, hour.label("hour"), *keys, *sums, sa.func.max(r.c.max_ms).label("max_ms")
    )
    with store.engine.begin() as c:
        if c.execute(sa.select(meta.c.value).where(meta.c.key == done_key(app))).first():
            return 0
        by = (
            r.c.app,
            sa.literal_column("hour"),
            *keys,
        )  # the label: bound values make two copies differ
        rows = [dict(x._mapping) for x in c.execute(q.where(r.c.app == app).group_by(*by))]
        if rows:
            c.execute(store.ignore(store.insert(h), list(HOUR_KEY)), rows)
        done = store.insert(meta).values(key=done_key(app), value=1 if store.mysql else "1")
        c.execute(store.upsert(done, ["key"], lambda new: {"value": new["value"]}))
    return len(rows)
