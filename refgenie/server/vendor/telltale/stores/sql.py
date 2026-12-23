"""The SQL store: reads and writes telltale's own tables (stores/schema.py) in the host's database.

`SqlStore` holds the engine, the buffered writes (`write_events`, `write_rollups`, `write_feedback`) and the
reads that span record types; `store.groups`, `store.feedback` and `store.proposals` hold the calls for one
type each, built on the store's `conn`, `app_of`, `patch`, `insert`, `ignore` and `upsert`. Writes raise on
failure (the Buffer retries them).
"""

import functools
import logging
import threading
from collections.abc import Callable, Sequence
from contextlib import AbstractContextManager
from typing import Any

import sqlalchemy as sa
from sqlalchemy.dialects.mysql import insert as mysql_insert
from sqlalchemy.dialects.postgresql import insert as pg_insert
from sqlalchemy.dialects.sqlite import insert as sqlite_insert

from ..backfill import backfill_hours
from ..records import (
    FEEDBACK_STATUS,
    GROUP_STATUS,
    HOUR_KEY,
    Event,
    Feedback,
    Group,
    Proposal,
    Rollup,
    Row,
    ago_iso,
    check_fields,
    fold_to_hours,
    hour_of,
    hour_up,
    minute_of,
    norm_ts,
    now_iso,
    usage_of,
)
from .schema import MIGRATIONS, MYSQL_META, SCHEMA_VERSION, sync_url, tables

Rows = list[Row]  # an alias, because the stores below have a method named `list`
log = logging.getLogger("telltale")


class RowError(Exception):
    """A write failed because of the rows themselves (too long, missing, duplicate), not the connection.

    Trying the same rows again cannot help.
    """


def _writes(fn: Callable[["SqlStore", Rows], None]) -> Callable[["SqlStore", Rows], None]:
    """Sort a failed write into RowError (bad rows) or the original error (the database is unreachable)."""

    @functools.wraps(fn)
    def wrapper(self: "SqlStore", rows: Rows) -> None:
        try:
            return fn(self, rows)
        except Exception as exc:
            reachable = isinstance(
                exc, (sa.exc.DataError, sa.exc.IntegrityError)
            ) or not isinstance(exc, (sa.exc.DBAPIError, sa.exc.TimeoutError, OSError))
            if reachable:
                raise RowError(
                    f"{type(exc).__name__}: {getattr(exc, 'orig', None) or exc}"
                ) from exc
            raise

    return wrapper


class SqlStore:
    """Telltale's tables in one Postgres, MySQL or SQLite database.

    Args:
        url: The database URL.
        app: The app this store belongs to: reads default to it and the API serves no other. A
            standalone API passes None and names the app per call.
        schema: The Postgres schema that holds the tables.

    Raises:
        ValueError: If the database is not Postgres, MySQL or SQLite.
    """

    name = "sql"

    def __init__(self, url: str, app: str | None = None, schema: str = "telltale") -> None:
        url = sync_url(url)
        self.app = app
        self.engine = sa.create_engine(
            url,
            pool_pre_ping=True,
            **({} if url.startswith("sqlite") else {"pool_size": 2, "max_overflow": 2}),
        )
        self.dialect = self.engine.dialect.name
        if self.dialect not in ("postgresql", "sqlite", "mysql"):
            raise ValueError(
                f"telltale SqlStore supports postgresql, mysql and sqlite, not {self.dialect}"
            )
        self.mysql = self.dialect == "mysql"
        self.md = sa.MetaData(schema=schema if self.dialect == "postgresql" else None)
        self.t = tables(self.md, "" if self.dialect == "postgresql" else "telltale_", self.mysql)
        self.insert = {"postgresql": pg_insert, "sqlite": sqlite_insert, "mysql": mysql_insert}[
            self.dialect
        ]
        self._schema = schema
        self._ready = False
        self._lock = threading.Lock()
        self.groups, self.feedback, self.proposals = (
            GroupStore(self),
            FeedbackStore(self),
            ProposalStore(self),
        )

    # -- setup --
    def init(self) -> None:
        """Create/upgrade telltale's own tables. Idempotent; safe to call from many workers."""
        with self._lock:
            if self._ready:
                return
            with self.engine.begin() as c:
                if self.dialect == "postgresql":
                    c.execute(sa.text("SELECT pg_advisory_xact_lock(7117001)"))
                    c.execute(sa.text(f'CREATE SCHEMA IF NOT EXISTS "{self._schema}"'))
                if self.mysql:
                    c.execute(sa.text("SELECT GET_LOCK('telltale_init', 30)"))
                try:
                    meta = self.t["meta"]
                    if self.mysql:
                        # MySQL refuses CREATE TABLE IF NOT EXISTS without CREATE even when the table exists
                        if not sa.inspect(c).has_table(meta.name):
                            c.execute(sa.text(MYSQL_META))
                    else:
                        meta.create(c, checkfirst=True)
                    row = c.execute(sa.select(meta.c.value).where(meta.c.key == "version")).first()
                    version = int(row[0]) if row else 0
                    for i in range(version, SCHEMA_VERSION):
                        MIGRATIONS[i](c, self)
                    if version < SCHEMA_VERSION:
                        v = SCHEMA_VERSION if self.mysql else str(SCHEMA_VERSION)
                        c.execute(
                            self.upsert(
                                self.insert(meta).values(key="version", value=v),
                                ["key"],
                                lambda new: {"value": new["value"]},
                            )
                        )
                finally:
                    if self.mysql:
                        c.execute(sa.text("SELECT RELEASE_LOCK('telltale_init')"))
            # upgrade only (backfill.py), and never in the way: on failure new writes still fill the hours
            if self.app:
                try:
                    backfill_hours(self, self.app)
                except Exception as exc:
                    log.warning(
                        "telltale: copying minute history into the hour table failed: %s", exc
                    )
            self._ready = True

    def upsert(self, stmt: Any, keys: list[str], set_fn: Callable[[Any], dict[str, Any]]) -> Any:
        """Turn an INSERT into INSERT ... ON CONFLICT/DUPLICATE KEY UPDATE.

        Args:
            stmt: The insert statement.
            keys: The columns of the unique key.
            set_fn: Given the new row's columns, the {column: expression} to set on a conflict.

        Returns:
            The upsert statement.
        """
        if self.mysql:
            return stmt.on_duplicate_key_update(**set_fn(stmt.inserted))
        return stmt.on_conflict_do_update(index_elements=keys, set_=set_fn(stmt.excluded))

    def ignore(self, stmt: Any, keys: list[str]) -> Any:
        """Turn an INSERT into one that does nothing when the key exists."""
        return (
            stmt.prefix_with("IGNORE")
            if self.mysql
            else stmt.on_conflict_do_nothing(index_elements=keys)
        )

    def app_of(self, app: str | None = None) -> str:
        """The app a call is about: the one named, else the store's own.

        Raises:
            ValueError: If neither names an app.
        """
        a = app or self.app
        if not a:
            raise ValueError("app is required")
        return a

    def conn(self) -> AbstractContextManager[sa.Connection]:
        """A transaction on the database, with the tables created first."""
        self.init()
        return self.engine.begin()

    def patch(
        self,
        table: sa.Table,
        key_col: sa.Column,
        key: str,
        fields: Row,
        statuses: Sequence[str],
        app: str | None,
        allowed: Sequence[str] = ("status", "external_ref", "note"),
        stamp: str | None = None,
    ) -> sa.Row | None:
        """Apply the fields a record type allows (status, external_ref, note, ...) to one row of this app.

        Args:
            table: The table the row is in.
            key_col: The column that identifies the row.
            key: The row's value in that column.
            fields: The fields to change; others are ignored.
            statuses: The statuses this record type allows.
            app: The app the row must belong to.
            allowed: The fields this record type lets a PATCH change.
            stamp: A column set to now whenever something changes (feedback `updated`).

        Returns:
            The row afterwards, or None when this app has no such row.
        """
        fields = check_fields(
            {k: v for k, v in fields.items() if k in allowed}, {"status": statuses}
        )
        a = self.app_of(app)
        with self.conn() as c:
            if fields:
                values = {**fields, stamp: now_iso()} if stamp else fields
                c.execute(table.update().where(key_col == key, table.c.app == a).values(**values))
            return c.execute(sa.select(table).where(key_col == key, table.c.app == a)).first()

    # -- writes (rows as built by the records' to_row(); raise on failure) --
    @_writes
    def write_events(self, events: Rows) -> None:
        """Insert event rows and fold them into their groups, in one transaction."""
        if not events:
            return
        events = sorted(events, key=lambda e: e["ts"])
        with self.conn() as c:
            c.execute(self.t["event"].insert(), events)
            self.groups.fold(c, events)

    def _counts(self, name: str, keys: Sequence[str]) -> Any:
        """An upsert into a rollup table (minute or hour) that adds to the counts."""
        r = self.t[name]

        def changes(new: Any) -> dict[str, Any]:
            return {
                "count": r.c.count + new["count"],
                "error_count": r.c.error_count + new["error_count"],
                "total_ms": r.c.total_ms + new["total_ms"],
                "max_ms": sa.case((new["max_ms"] > r.c.max_ms, new["max_ms"]), else_=r.c.max_ms),
            }

        return self.upsert(self.insert(r), list(keys), changes)

    @_writes
    def write_rollups(self, rollups: Rows) -> None:
        """Add rollup rows to the per-minute counts, and the same counts to their hours (SPEC 2), together."""
        if not rollups:
            return
        with self.conn() as c:
            c.execute(self._counts("rollup", Rollup.KEY), rollups)
            c.execute(self._counts("rollup_hour", HOUR_KEY), fold_to_hours(rollups))

    @_writes
    def write_feedback(self, rows: Rows) -> None:
        """Insert feedback rows."""
        if rows:
            with self.conn() as c:
                c.execute(self.t["feedback"].insert(), rows)

    def prune(self, days: int = 90, app: str | None = None, archive_days: int = 0) -> None:
        """Apply retention to one app's rows older than `days`.

        Deletes events and rollups, and groups nobody touched (status still `new`). Feedback notes and
        their pictures are never deleted, read or not; other groups and proposals are kept. Hour rows go
        only when `archive_days` is set (0 keeps them forever).
        """
        cutoff, a, t = ago_iso(days=days), self.app_of(app), self.t
        e, r, g, rh = t["event"], t["rollup"], t["grp"], t["rollup_hour"]
        with self.conn() as c:
            c.execute(e.delete().where(e.c.app == a, e.c.ts < cutoff))
            c.execute(r.delete().where(r.c.app == a, r.c.minute < minute_of(cutoff)))
            c.execute(g.delete().where(g.c.app == a, g.c.status == "new", g.c.last_seen < cutoff))
            if archive_days > 0:
                archived = hour_of(ago_iso(days=archive_days))
                c.execute(rh.delete().where(rh.c.app == a, rh.c.hour < archived))

    # -- reads across record types --
    def summary(
        self,
        since: str,
        until: str | None = None,
        app: str | None = None,
        retention_days: int = 90,
    ) -> Row:
        """An app's numbers for a time window.

        Args:
            since: The start of the window (ISO timestamp).
            until: The end of the window; now when omitted.
            app: The app; the store's own when omitted.
            retention_days: How long events are kept (0: forever), for `events_since`.

        Returns:
            {app, since, until, events_since, requests, errors_by_kind, by_client_type, top_groups,
            feedback, proposals, dropped_records}. dropped_records is 0 here; the API fills it from the
            buffer. Requests come from the hour table, over the window rounded out to whole hours
            (SPEC 7); error counts come from events, which start at `events_since`.
        """
        since, until = norm_ts(since), norm_ts(until or now_iso())
        t, a = self.t, self.app_of(app)
        ev, ro, fb = t["event"], t["rollup_hour"], t["feedback"]
        rwin = [ro.c.app == a, ro.c.hour >= hour_of(since), ro.c.hour < hour_up(until)]
        with self.conn() as c:
            requests = c.execute(
                sa.select(sa.func.coalesce(sa.func.sum(ro.c.count), 0)).where(*rwin)
            ).scalar()
            kinds = c.execute(
                sa.select(ev.c.kind, sa.func.count())
                .where(ev.c.app == a, ev.c.ts >= since, ev.c.ts <= until)
                .group_by(ev.c.kind)
            ).all()
            clients = c.execute(
                sa.select(ro.c.client_type, sa.func.sum(ro.c.count), sa.func.sum(ro.c.error_count))
                .where(*rwin)
                .group_by(ro.c.client_type)
            ).all()
            fwin = [fb.c.app == a, fb.c.ts >= since, fb.c.ts <= until]
            total = c.execute(sa.select(sa.func.count()).where(*fwin)).scalar()
            new = c.execute(sa.select(sa.func.count()).where(*fwin, fb.c.status == "new")).scalar()
            pr = t["proposal"]
            ptotal = c.execute(sa.select(sa.func.count()).where(pr.c.app == a)).scalar()
            pnew = c.execute(
                sa.select(sa.func.count()).where(pr.c.app == a, pr.c.status == "new")
            ).scalar()
        return {
            "app": a,
            "since": since,
            "until": until,
            "events_since": max(since, ago_iso(days=retention_days))
            if retention_days > 0
            else since,
            "requests": int(requests),
            "errors_by_kind": {k: n for k, n in kinds},
            "by_client_type": {k: {"requests": int(n), "errors": int(e)} for k, n, e in clients},
            "top_groups": self.groups.list(since, limit=10, app=a),
            "feedback": {"new": new, "total": total},
            "proposals": {"new": pnew, "total": ptotal},
            "dropped_records": 0,
        }

    def usage(
        self,
        since: str,
        until: str,
        bucket: str,
        by: str = "surface",
        tz: str = "UTC",
        background: str = "exclude",
        background_routes: Sequence[str] = (),
        app: str | None = None,
    ) -> Row:
        """Requests over time (GET /usage), from the hour table only.

        Args:
            since: The start of the window, a whole hour (ISO).
            until: The end of the window, a whole hour (ISO, exclusive).
            bucket, by, tz, background, background_routes: As records.usage_of takes them.
            app: The app; the store's own when omitted.

        Returns:
            The /usage answer.
        """
        a, h = self.app_of(app), self.t["rollup_hour"]
        group = [h.c.hour, h.c.method, h.c.route, h.c.surface]
        if by == "client_type":
            group.append(h.c.client_type)
        q = (
            sa.select(
                *group,
                sa.func.sum(h.c.count).label("n"),
                sa.func.sum(h.c.error_count).label("e"),
                sa.func.sum(h.c.total_ms).label("ms"),
                sa.func.max(h.c.max_ms).label("mx"),
            )
            .where(h.c.app == a, h.c.hour >= since, h.c.hour < until)
            .group_by(*group)
        )
        with self.conn() as c:
            rows = [
                {**r._mapping, "n": int(r.n), "e": int(r.e), "ms": int(r.ms), "mx": int(r.mx)}
                for r in c.execute(q)
            ]
        return usage_of(
            rows,
            app=a,
            since=since,
            until=until,
            bucket=bucket,
            by=by,
            tz=tz,
            background=background,
            background_routes=background_routes,
        )

    def queue(
        self,
        status: str = "open",
        since: str | None = None,
        limit: int = 50,
        offset: int = 0,
        app: str | None = None,
    ) -> Rows:
        """Items needing attention, newest first.

        Args:
            status: "open" means proposals new/accepted, groups new and feedback new/triaged; any other
                value matches that exact status in every item type.
            since: Only items changed since this ISO timestamp, when given.
            limit: The most items to return.
            offset: How many items to skip.
            app: The app; the store's own when omitted.

        Returns:
            Proposals, groups and feedback as {type, id, app, title, status, ts, ...}.
        """
        a, t, n = self.app_of(app), self.t, limit + offset
        p, g, f = t["proposal"], t["grp"], t["feedback"]
        since = norm_ts(since) if since else None

        def pick(col: sa.Column, open_: Sequence[str]) -> sa.ColumnElement[bool]:
            return col.in_(open_) if status == "open" else col == status

        qp = sa.select(p).where(p.c.app == a, pick(p.c.status, Proposal.OPEN))
        qg = sa.select(g).where(g.c.app == a, pick(g.c.status, ("new",)))
        qf = sa.select(f).where(f.c.app == a, pick(f.c.status, ("new", "triaged")))
        if since:
            qp, qg, qf = (
                qp.where(p.c.updated >= since),
                qg.where(g.c.last_seen >= since),
                qf.where(f.c.ts >= since),
            )
        with self.conn() as c:
            ps = c.execute(qp.order_by(p.c.updated.desc()).limit(n)).all()
            gs = c.execute(qg.order_by(g.c.last_seen.desc()).limit(n)).all()
            fs = c.execute(qf.order_by(f.c.ts.desc()).limit(n)).all()
        items = [
            {
                "type": "proposal",
                "id": r.id,
                "app": a,
                "title": r.title,
                "status": r.status,
                "severity": r.severity,
                "ts": r.updated,
            }
            for r in ps
        ]
        items += [
            {
                "type": "group",
                "id": r.fingerprint,
                "app": a,
                "status": r.status,
                "count": r._mapping["count"],
                "title": " ".join(x for x in (r.kind, r.code, r.method, r.route) if x),
                "ts": r.last_seen,
            }
            for r in gs
        ]
        items += [
            {
                "type": "feedback",
                "id": r.id,
                "app": a,
                "status": r.status,
                "title": " ".join((r.text_scrubbed or "").split())[:100],
                "ts": r.ts,
            }
            for r in fs
        ]
        items.sort(key=lambda i: (i["ts"], i["id"]), reverse=True)
        return items[offset : offset + limit]

    def apps(self) -> list[str]:
        """Every app name that has data in this store."""
        t = self.t
        qs = [
            sa.select(t[n].c.app) for n in ("grp", "feedback", "proposal", "rollup", "rollup_hour")
        ]
        with self.conn() as c:
            return sorted({r[0] for r in c.execute(sa.union(*qs))})

    def meta(self) -> Row:
        """The schema version, the apps with data, and each app's oldest hour row:
        {schema_version, apps, oldest_hours}."""
        m, h = self.t["meta"], self.t["rollup_hour"]
        with self.conn() as c:
            row = c.execute(sa.select(m.c.value).where(m.c.key == "version")).first()
            oldest = dict(
                c.execute(sa.select(h.c.app, sa.func.min(h.c.hour)).group_by(h.c.app)).all()
            )
        return {
            "schema_version": int(row[0]) if row else SCHEMA_VERSION,
            "apps": self.apps(),
            "oldest_hours": oldest,
        }

    def health(self) -> Row:
        """Whether the database answers: {ok, store}."""
        try:
            with self.engine.connect() as c:
                c.execute(sa.text("SELECT 1"))
            return {"ok": True, "store": self.name}
        except Exception:
            return {"ok": False, "store": self.name}


class GroupStore:
    """Groups: one row per fingerprint, updated by every event write."""

    def __init__(self, store: SqlStore) -> None:
        self.s = store

    def fold(self, c: sa.Connection, events: Rows) -> None:
        """Fold event rows (sorted by ts) into their groups, on the connection that inserted them."""
        s, g = self.s, self.s.t["grp"]
        by_fp = {}
        for e in events:
            by_fp.setdefault(e["fingerprint"], []).append(e)
        for fp in sorted(by_fp):  # sorted: same lock order in every worker
            locked = sa.select(g).where(g.c.fingerprint == fp).with_for_update()
            row = c.execute(locked).first()
            if row is None:  # a new group: another worker may insert it at the same moment
                c.execute(
                    s.ignore(
                        s.insert(g).values(**Group.from_event(by_fp[fp][0]).to_row()),
                        ["fingerprint"],
                    )
                )
                row = c.execute(locked).one()
            group = Group.from_row(row)
            for e in by_fp[fp]:
                group.add(e)
            row = group.to_row()
            c.execute(
                g.update()
                .where(g.c.fingerprint == fp)
                .values(
                    {
                        k: row[k]
                        for k in (
                            "first_seen",
                            "last_seen",
                            "count",
                            "client_types",
                            "surfaces",
                            "samples",
                            "status",
                            "note",
                        )
                    }
                )
            )

    def list(
        self,
        since: str,
        status: str | None = None,
        kind: str | None = None,
        limit: int = 50,
        offset: int = 0,
        app: str | None = None,
    ) -> Rows:
        """The groups with events since `since`, busiest first.

        Returns:
            Each group with `window_count` and `error_rate` for the window.
        """
        since = norm_ts(since)
        t, a = self.s.t, self.s.app_of(app)
        ev, g, ro = t["event"], t["grp"], t["rollup"]
        n = sa.func.count().label("n")
        win = (
            sa.select(ev.c.fingerprint, n)
            .where(ev.c.app == a, ev.c.ts >= since)
            .group_by(ev.c.fingerprint)
            .subquery()
        )
        q = (
            sa.select(g, win.c.n)
            .join(win, win.c.fingerprint == g.c.fingerprint)
            .order_by(win.c.n.desc(), g.c.last_seen.desc())
        )
        if status:
            q = q.where(g.c.status == status)
        if kind:
            q = q.where(g.c.kind == kind)
        with self.s.conn() as c:
            rows = c.execute(q.limit(limit).offset(offset)).all()
            reqs = {
                (m, r): int(n)
                for m, r, n in c.execute(
                    sa.select(ro.c.method, ro.c.route, sa.func.sum(ro.c.count))
                    .where(ro.c.app == a, ro.c.minute >= minute_of(since))
                    .group_by(ro.c.method, ro.c.route)
                )
            }
        out = []
        for r in rows:
            d = Group.from_row(r).to_dict()
            d["window_count"] = r.n
            total = reqs.get((d["method"] or "", d["route"] or "")) if d["route"] else None
            d["error_rate"] = round(r.n / total, 4) if total else None
            out.append(d)
        return out

    def get(self, fingerprint: str, app: str | None = None) -> Row | None:
        """One group, with `samples` as events (newest first), or None."""
        g, ev = self.s.t["grp"], self.s.t["event"]
        with self.s.conn() as c:
            row = c.execute(
                sa.select(g).where(g.c.fingerprint == fingerprint, g.c.app == self.s.app_of(app))
            ).first()
            if not row:
                return None
            d = Group.from_row(row).to_dict()
            evs = c.execute(
                sa.select(ev)
                .where(ev.c.id.in_(d["samples"]), ev.c.app == row.app)
                .order_by(ev.c.ts.desc())
            ).all()
        d["samples"] = [Event.from_row(e).to_dict() for e in evs]
        return d

    def update(self, fingerprint: str, fields: Row, app: str | None = None) -> Row | None:
        """Change a group's status, external_ref or note.

        Returns:
            The updated group, or None when this app has no such group.
        """
        g = self.s.t["grp"]
        row = self.s.patch(g, g.c.fingerprint, fingerprint, fields, GROUP_STATUS, app)
        return Group.from_row(row).to_dict() if row else None


class FeedbackStore:
    """Feedback notes. Only the scrubbed text is stored; reads return `contact` only when asked, and
    `sender_key` never."""

    PATCHED = ("status", "external_ref", "note", "reply")

    def __init__(self, store: SqlStore) -> None:
        self.s = store

    def list(
        self,
        since: str,
        status: str | None = None,
        limit: int = 50,
        offset: int = 0,
        app: str | None = None,
        contact: bool = False,
    ) -> Rows:
        """The notes sent since `since`, newest first."""
        f = self.s.t["feedback"]
        q = (
            sa.select(f)
            .where(f.c.app == self.s.app_of(app), f.c.ts >= norm_ts(since))
            .order_by(f.c.ts.desc(), f.c.id)
            .limit(limit)
            .offset(offset)
        )
        if status:
            q = q.where(f.c.status == status)
        with self.s.conn() as c:
            return [Feedback.from_row(r).to_dict(contact) for r in c.execute(q)]

    def get(self, id: str, app: str | None = None, contact: bool = False) -> Row | None:
        """One note, or None."""
        f = self.s.t["feedback"]
        with self.s.conn() as c:
            row = c.execute(sa.select(f).where(f.c.id == id, f.c.app == self.s.app_of(app))).first()
        return Feedback.from_row(row).to_dict(contact) if row else None

    def by_sender(
        self, sender_key: str, limit: int = 50, offset: int = 0, app: str | None = None
    ) -> Rows:
        """One sender's notes, newest first, as the sender sees them (Feedback.to_sender)."""
        f = self.s.t["feedback"]
        q = (
            sa.select(f)
            .where(f.c.app == self.s.app_of(app), f.c.sender_key == sender_key)
            .order_by(f.c.ts.desc(), f.c.id)
            .limit(limit)
            .offset(offset)
        )
        with self.s.conn() as c:
            return [Feedback.from_row(r).to_sender() for r in c.execute(q)]

    def update(
        self, id: str, fields: Row, app: str | None = None, contact: bool = False
    ) -> Row | None:
        """Change a note's status, external_ref, note or reply. Any change sets `updated` to now.

        Returns:
            The updated note, or None when this app has no such note.
        """
        f = self.s.t["feedback"]
        row = self.s.patch(
            f, f.c.id, id, fields, FEEDBACK_STATUS, app, allowed=self.PATCHED, stamp="updated"
        )
        return Feedback.from_row(row).to_dict(contact) if row else None


class ProposalStore:
    """The review queue's proposals. The rules for what a write may change are in records.Proposal."""

    def __init__(self, store: SqlStore) -> None:
        self.s = store

    def list(
        self,
        status: str | None = None,
        kind: str | None = None,
        since: str | None = None,
        limit: int = 50,
        offset: int = 0,
        app: str | None = None,
    ) -> Rows:
        """The proposals, most recently updated first. `since` filters on `updated` when given."""
        p = self.s.t["proposal"]
        q = (
            sa.select(p)
            .where(p.c.app == self.s.app_of(app))
            .order_by(p.c.updated.desc(), p.c.id)
            .limit(limit)
            .offset(offset)
        )
        if status:
            q = q.where(p.c.status == status)
        if kind:
            q = q.where(p.c.kind == kind)
        if since:
            q = q.where(p.c.updated >= norm_ts(since))
        with self.s.conn() as c:
            return [Proposal.from_row(r).to_dict() for r in c.execute(q)]

    def get(self, id: str, app: str | None = None) -> Row | None:
        """One proposal with the groups and feedback of its evidence, or None."""
        t, a = self.s.t, self.s.app_of(app)
        p, g, f = t["proposal"], t["grp"], t["feedback"]
        with self.s.conn() as c:
            row = c.execute(sa.select(p).where(p.c.id == id, p.c.app == a)).first()
            if not row:
                return None
            d = Proposal.from_row(row).to_dict()
            gs = c.execute(
                sa.select(g)
                .where(g.c.app == a, g.c.fingerprint.in_(d["evidence"]["fingerprints"] or [""]))
                .order_by(g.c.last_seen.desc())
            ).all()
            fs = c.execute(
                sa.select(f)
                .where(f.c.app == a, f.c.id.in_(d["evidence"]["feedback_ids"] or [""]))
                .order_by(f.c.ts.desc())
            ).all()
        return {
            **d,
            "groups": [Group.from_row(r).to_dict() for r in gs],
            "feedback": [Feedback.from_row(r).to_dict() for r in fs],
        }

    def upsert(self, data: Row, app: str | None = None) -> tuple[Row, bool]:
        """Insert by (app, dedupe_key), or fold a repeat into the existing one.

        Returns:
            (proposal, created).
        """
        a, p = self.s.app_of(app), self.s.t["proposal"]
        d = Proposal.check(data)
        mine = sa.select(p).where(p.c.app == a, p.c.dedupe_key == d["dedupe_key"])
        for attempt in (0, 1):  # the second try covers two writers inserting the same key at once
            try:
                with self.s.conn() as c:
                    row = c.execute(mine.with_for_update()).first()
                    if row is None:
                        c.execute(p.insert().values(**Proposal.new(a, d).to_row()))
                    else:
                        changes = Proposal.columns(Proposal.from_row(row).fold(d))
                        c.execute(p.update().where(p.c.id == row.id).values(**changes))
                    return Proposal.from_row(c.execute(mine).one()).to_dict(), row is None
            except sa.exc.IntegrityError:
                if attempt:
                    raise

    def update(self, id: str, fields: Row, app: str | None = None) -> Row | None:
        """Change a proposal's status, external_ref, note, issue_title or issue_body.

        status=issued with an external_ref also marks every evidence group and feedback item issued with
        the same ref.

        Returns:
            The updated proposal, or None when this app has no such proposal.
        """
        a, t = self.s.app_of(app), self.s.t
        p, g, f = t["proposal"], t["grp"], t["feedback"]
        fields = Proposal.check_patch(fields)
        with self.s.conn() as c:
            row = c.execute(
                sa.select(p).where(p.c.id == id, p.c.app == a).with_for_update()
            ).first()
            if not row:
                return None
            if fields:
                c.execute(p.update().where(p.c.id == id).values(updated=now_iso(), **fields))
            ref = fields.get("external_ref", row.external_ref)
            if fields.get("status") == "issued" and ref:
                ev = Proposal.from_row(row).evidence
                if ev["fingerprints"]:
                    c.execute(
                        g.update()
                        .where(g.c.app == a, g.c.fingerprint.in_(ev["fingerprints"]))
                        .values(status="issued", external_ref=ref)
                    )
                if ev["feedback_ids"]:
                    c.execute(
                        f.update()
                        .where(f.c.app == a, f.c.id.in_(ev["feedback_ids"]))
                        .values(status="issued", external_ref=ref)
                    )
            return Proposal.from_row(c.execute(sa.select(p).where(p.c.id == id)).one()).to_dict()
