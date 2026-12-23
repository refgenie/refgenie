"""telltale's own tables (Postgres, MySQL or SQLite) and the migrations that create them.

Postgres: schema `telltale` (tables event, rollup, rollup_hour, feedback, grp, proposal, meta).
MySQL, SQLite: tables telltale_event, telltale_rollup, ... in the same database.
Never touches host tables or the host's Alembic; migrations are the versioned list below.
Timestamps are ISO-8601 UTC strings (seconds, trailing Z) in Python and in Postgres/SQLite, so string order is
time order; MySQL stores them as DATETIME (same columns as the Node MySQL store).
"""

import re
from datetime import datetime, timezone
from typing import TYPE_CHECKING, Any

import sqlalchemy as sa

from ..records import HOUR_KEY, Rollup

if TYPE_CHECKING:
    from .sql import SqlStore

S = sa.String


class Ts(sa.types.TypeDecorator):
    """MySQL DATETIME in the database, ISO-8601 'Z' string in Python."""

    impl = sa.DateTime
    cache_ok = True

    def process_bind_param(self, v: Any, dialect: sa.Dialect) -> datetime | None:
        """An ISO string from Python as a naive UTC datetime."""
        if v is None:
            return None
        return (
            datetime.fromisoformat(str(v).replace("Z", "+00:00"))
            .astimezone(timezone.utc)
            .replace(tzinfo=None)
        )

    def process_result_value(self, v: datetime | None, dialect: sa.Dialect) -> str | None:
        """A datetime from the database as an ISO string."""
        return None if v is None else v.strftime("%Y-%m-%dT%H:%M:%SZ")


SENDER_INDEX = "feedback_app_sender_ts"  # finds one sender's notes: (app, sender_key, ts)


def tables(md: sa.MetaData, prefix: str, mysql: bool = False) -> dict[str, sa.Table]:
    """Telltale's tables, as SQLAlchemy reads and writes them.

    Args:
        md: The metadata the tables are added to.
        prefix: Put before each table name ("telltale_" where there is no schema).
        mysql: The MySQL layout: DATETIME timestamps and a k/v meta table.

    Returns:
        The tables by short name: event, rollup, rollup_hour, feedback, grp, proposal, meta.
    """

    def t(name: str, *cols: sa.schema.SchemaItem) -> sa.Table:
        return sa.Table(prefix + name, md, *cols)

    c = sa.Column
    T = Ts if mysql else S  # timestamp columns

    def client() -> list[sa.Column]:
        return [c("client_type", S), c("client_name", S), c("client_version", S)]

    event = t(
        "event",
        c("id", S, primary_key=True),
        c("app", S, nullable=False),
        c("env", S),
        c("ts", T, nullable=False),
        c("kind", S, nullable=False),
        c("code", S),
        c("surface", S),
        c("method", S),
        c("route", S),
        c("status", sa.Integer),
        c("duration_ms", sa.Integer),
        *client(),
        c("actor", S),
        c("authenticated", sa.Boolean),
        c("message", sa.Text),
        c("detail", sa.Text),
        c("entity_type", S),
        c("entity_id", S),
        c("release", S),
        c("request_id", S),
        c("session", S),
        c("fingerprint", S, nullable=False),
    )
    sa.Index(prefix + "event_app_ts", event.c.app, event.c.ts)
    sa.Index(prefix + "event_fp", event.c.fingerprint)

    def counts() -> list[sa.Column]:
        return [
            c("count", sa.Integer, nullable=False),
            c("error_count", sa.Integer, nullable=False),
            c("total_ms", sa.BigInteger, nullable=False),
            c("max_ms", sa.Integer, nullable=False),
        ]

    rollup = t(
        "rollup",
        *[c(k, T if k == "minute" else S, primary_key=True) for k in Rollup.KEY],
        *counts(),
    )
    # schema v5 (_m5): the same counts per hour, kept after the minute rows are pruned
    rollup_hour = t(
        "rollup_hour",
        *[c(k, T if k == "hour" else S, primary_key=True) for k in HOUR_KEY],
        *counts(),
    )
    feedback = t(
        "feedback",
        c("id", S, primary_key=True),
        c("app", S, nullable=False),
        c("env", S),
        c("ts", T, nullable=False),
        c("text_scrubbed", sa.Text),
        c("category", S),
        c("surface", S),
        c("page", S),
        *client(),
        c("actor", S),
        c("authenticated", sa.Boolean),
        c("contact", S),
        c("last_error", S),
        c("release", S),
        c("entity_type", S),
        c("entity_id", S),
        c("status", S, nullable=False),
        c("external_ref", S),
        c("note", sa.Text),
        # schema v4 (_m4): the sender's stable key, a reply to the sender, and when the note last changed
        c("sender_key", S),
        c("reply", sa.Text),
        c("updated", T),
    )
    sa.Index(prefix + "feedback_app_ts", feedback.c.app, feedback.c.ts)
    sa.Index(prefix + SENDER_INDEX, feedback.c.app, feedback.c.sender_key, feedback.c.ts)
    grp = t(
        "grp",
        c("fingerprint", S, primary_key=True),
        c("app", S, nullable=False),
        c("kind", S),
        c("code", S),
        c("method", S),
        c("route", S),
        c("first_seen", T),
        c("last_seen", T),
        c("count", sa.Integer, nullable=False),
        c("client_types", sa.Text),
        c("surfaces", sa.Text),
        c("samples", sa.Text),
        c("status", S, nullable=False),
        c("external_ref", S),
        c("note", sa.Text),
    )
    proposal = t(
        "proposal",
        c("id", S, primary_key=True),
        c("app", S, nullable=False),
        c("created", T, nullable=False),
        c("updated", T, nullable=False),
        c("source", S, nullable=False),
        c("dedupe_key", S, nullable=False),
        c("title", S, nullable=False),
        c("kind", S, nullable=False),
        c("severity", S, nullable=False),
        c("summary", sa.Text),
        c("suggested_fix", sa.Text),
        c("evidence", sa.Text),
        c("issue_title", S),
        c("issue_body", sa.Text),
        c("public_safe", sa.Boolean, nullable=False),
        c("gate_reasons", sa.Text),
        c("status", S, nullable=False),
        c("external_ref", S),
        c("note", sa.Text),
        c("seen_count", sa.Integer, nullable=False),
        c("run_id", S),
        sa.UniqueConstraint("app", "dedupe_key", name=prefix + "proposal_dedupe"),
    )
    sa.Index(prefix + "proposal_app_status", proposal.c.app, proposal.c.status)
    if mysql:  # same table as the Node store: k / v, v numeric
        meta = t("meta", c("k", S, primary_key=True, key="key"), c("v", sa.BigInteger, key="value"))
    else:
        meta = t("meta", c("key", S, primary_key=True), c("value", S))
    return dict(
        event=event,
        rollup=rollup,
        rollup_hour=rollup_hour,
        feedback=feedback,
        grp=grp,
        proposal=proposal,
        meta=meta,
    )


# MySQL DDL: the same tables as the Node store. records.WIDTHS repeats the VARCHAR widths.
MYSQL_META = "CREATE TABLE IF NOT EXISTS telltale_meta (k VARCHAR(64) NOT NULL PRIMARY KEY, v BIGINT NOT NULL DEFAULT 0) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4"
MYSQL_V1 = [
    """CREATE TABLE IF NOT EXISTS telltale_event (
    id CHAR(36) NOT NULL PRIMARY KEY, app VARCHAR(64) NOT NULL, env VARCHAR(16) NOT NULL, ts DATETIME(3) NOT NULL,
    kind VARCHAR(16) NOT NULL, code VARCHAR(100) NOT NULL, surface VARCHAR(8) NOT NULL, method VARCHAR(16) NULL, route VARCHAR(255) NULL,
    status SMALLINT NULL, duration_ms INT NULL, client_type VARCHAR(16) NOT NULL, client_name VARCHAR(100) NULL, client_version VARCHAR(50) NULL,
    actor VARCHAR(16) NULL, authenticated TINYINT(1) NOT NULL DEFAULT 0, message VARCHAR(500) NULL, detail JSON NULL,
    entity_type VARCHAR(64) NULL, entity_id VARCHAR(128) NULL, `release` VARCHAR(100) NULL, request_id VARCHAR(100) NULL,
    session VARCHAR(64) NULL, fingerprint CHAR(16) NOT NULL,
    KEY ix_tt_event_ts (ts), KEY ix_tt_event_fp (fingerprint, ts)
  ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4""",
    """CREATE TABLE IF NOT EXISTS telltale_rollup (
    app VARCHAR(64) NOT NULL, minute DATETIME NOT NULL, method VARCHAR(16) NOT NULL DEFAULT '', route VARCHAR(255) NOT NULL DEFAULT '',
    status_class CHAR(3) NOT NULL, surface VARCHAR(8) NOT NULL, client_type VARCHAR(16) NOT NULL,
    `count` INT UNSIGNED NOT NULL DEFAULT 0, error_count INT UNSIGNED NOT NULL DEFAULT 0, total_ms BIGINT UNSIGNED NOT NULL DEFAULT 0, max_ms INT UNSIGNED NOT NULL DEFAULT 0,
    PRIMARY KEY (app, minute, method, route, status_class, surface, client_type), KEY ix_tt_rollup_minute (minute)
  ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4""",
    """CREATE TABLE IF NOT EXISTS telltale_feedback (
    id CHAR(36) NOT NULL PRIMARY KEY, app VARCHAR(64) NOT NULL, env VARCHAR(16) NOT NULL, ts DATETIME(3) NOT NULL,
    text_scrubbed TEXT NOT NULL, category VARCHAR(16) NULL, surface VARCHAR(8) NOT NULL, page VARCHAR(255) NULL,
    client_type VARCHAR(16) NOT NULL, client_name VARCHAR(100) NULL, client_version VARCHAR(50) NULL, actor VARCHAR(16) NULL,
    authenticated TINYINT(1) NOT NULL DEFAULT 0, contact VARCHAR(255) NULL, last_error CHAR(16) NULL, `release` VARCHAR(100) NULL,
    entity_type VARCHAR(64) NULL, entity_id VARCHAR(128) NULL, status VARCHAR(16) NOT NULL DEFAULT 'new',
    external_ref VARCHAR(500) NULL, note VARCHAR(1000) NULL, KEY ix_tt_fb_ts (ts)
  ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4""",
    """CREATE TABLE IF NOT EXISTS telltale_grp (
    fingerprint CHAR(16) NOT NULL PRIMARY KEY, app VARCHAR(64) NOT NULL, kind VARCHAR(16) NOT NULL, code VARCHAR(100) NOT NULL,
    method VARCHAR(16) NULL, route VARCHAR(255) NULL, first_seen DATETIME(3) NOT NULL, last_seen DATETIME(3) NOT NULL,
    `count` BIGINT UNSIGNED NOT NULL DEFAULT 0, client_types JSON NOT NULL, surfaces JSON NOT NULL, samples JSON NOT NULL,
    status VARCHAR(16) NOT NULL DEFAULT 'new', external_ref VARCHAR(500) NULL, note VARCHAR(1000) NULL, KEY ix_tt_grp_status (status)
  ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4""",
]
MYSQL_V2 = [
    """CREATE TABLE IF NOT EXISTS telltale_proposal (
    id CHAR(36) NOT NULL PRIMARY KEY, app VARCHAR(64) NOT NULL, created DATETIME(3) NOT NULL, updated DATETIME(3) NOT NULL,
    source VARCHAR(16) NOT NULL, dedupe_key VARCHAR(100) NOT NULL, title VARCHAR(200) NOT NULL, kind VARCHAR(24) NOT NULL,
    severity VARCHAR(8) NOT NULL, summary TEXT NULL, suggested_fix TEXT NULL, evidence JSON NOT NULL, issue_title VARCHAR(200) NULL,
    issue_body TEXT NULL, public_safe TINYINT(1) NOT NULL DEFAULT 0, gate_reasons JSON NOT NULL, status VARCHAR(16) NOT NULL DEFAULT 'new',
    external_ref VARCHAR(500) NULL, note VARCHAR(1000) NULL, seen_count INT NOT NULL DEFAULT 1, run_id VARCHAR(100) NULL,
    UNIQUE KEY ux_tt_proposal_dedupe (app, dedupe_key), KEY ix_tt_proposal_status (app, status)
  ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4""",
]


def _m1(conn: sa.Connection, st: "SqlStore") -> None:  # schema v1: event, rollup, feedback, grp
    if st.mysql:
        for ddl in MYSQL_V1:
            _mysql_create(conn, ddl)
        return
    for name, t in st.t.items():
        if name not in ("proposal", "rollup_hour"):
            t.create(conn, checkfirst=True)


def _mysql_create(conn: sa.Connection, ddl: str) -> None:
    """Run a CREATE TABLE IF NOT EXISTS only when the table is missing.

    MySQL refuses it to a login without CREATE even when the table is there (SPEC 2).
    """
    name = re.match(r"CREATE TABLE IF NOT EXISTS (\w+)", ddl.strip()).group(1)
    if not sa.inspect(conn).has_table(name):
        conn.execute(sa.text(ddl))


def _m2(conn: sa.Connection, st: "SqlStore") -> None:  # schema v2: proposal
    if st.mysql:
        for ddl in MYSQL_V2:
            _mysql_create(conn, ddl)
        return
    st.t["proposal"].create(conn, checkfirst=True)


def _m3(
    conn: sa.Connection, st: "SqlStore"
) -> None:  # schema v3: feedback keeps only the scrubbed text
    f = st.t["feedback"]
    if any(col["name"] == "text" for col in sa.inspect(conn).get_columns(f.name, schema=f.schema)):
        name = conn.dialect.identifier_preparer.format_table(f)
        conn.execute(sa.text(f"ALTER TABLE {name} DROP COLUMN text"))


# MySQL DDL of schema v4, the same as the Node store's
MYSQL_V4 = {
    "sender_key": "sender_key VARCHAR(16) NULL",
    "reply": "reply VARCHAR(1000) NULL",
    "updated": "updated DATETIME(3) NULL",
}
MYSQL_SENDER_INDEX = "ix_tt_fb_sender"


def _m4(conn: sa.Connection, st: "SqlStore") -> None:  # schema v4: feedback sender columns
    """Add the three feedback columns and the sender index, each only when it is missing.

    A database made at v4 already has them (v1 creates the tables as they are now), and so may one the Node
    store upgraded.
    """
    f = st.t["feedback"]
    insp = sa.inspect(conn)
    have = {col["name"] for col in insp.get_columns(f.name, schema=f.schema)}
    name = conn.dialect.identifier_preparer.format_table(f)
    for col in f.columns:
        if col.name in MYSQL_V4 and col.name not in have:
            ddl = MYSQL_V4[col.name] if st.mysql else f"{col.name} {col.type.compile(conn.dialect)}"
            conn.execute(sa.text(f"ALTER TABLE {name} ADD COLUMN {ddl}"))
    indexes = {i["name"] for i in insp.get_indexes(f.name, schema=f.schema)}
    if st.mysql:
        if MYSQL_SENDER_INDEX not in indexes:
            conn.execute(
                sa.text(f"ALTER TABLE {name} ADD KEY {MYSQL_SENDER_INDEX} (app, sender_key, ts)")
            )
        return
    ix = next(i for i in f.indexes if i.name.endswith(SENDER_INDEX))
    if ix.name not in indexes:
        ix.create(conn)


# MySQL DDL of schema v5, the same as the Node store's
MYSQL_V5 = """CREATE TABLE IF NOT EXISTS telltale_rollup_hour (
    app VARCHAR(64) NOT NULL, hour DATETIME NOT NULL, method VARCHAR(16) NOT NULL DEFAULT '', route VARCHAR(255) NOT NULL DEFAULT '',
    status_class CHAR(3) NOT NULL, surface VARCHAR(8) NOT NULL, client_type VARCHAR(16) NOT NULL,
    `count` INT UNSIGNED NOT NULL DEFAULT 0, error_count INT UNSIGNED NOT NULL DEFAULT 0, total_ms BIGINT UNSIGNED NOT NULL DEFAULT 0, max_ms INT UNSIGNED NOT NULL DEFAULT 0,
    PRIMARY KEY (app, hour, method, route, status_class, surface, client_type), KEY ix_tt_rollup_hour_hour (hour)
  ) ENGINE=InnoDB DEFAULT CHARSET=utf8mb4"""


def _m5(conn: sa.Connection, st: "SqlStore") -> None:  # schema v5: rollup_hour
    """Create the hour table. Rows already counted per minute are copied in by backfill.py, not here."""
    if st.mysql:
        _mysql_create(conn, MYSQL_V5)
        return
    st.t["rollup_hour"].create(conn, checkfirst=True)


MIGRATIONS = [_m1, _m2, _m3, _m4, _m5]  # append new steps
SCHEMA_VERSION = len(MIGRATIONS)


def sync_url(url: str) -> str:
    """A database URL as SQLAlchemy's synchronous drivers take it.

    Async driver names are dropped. A URL that names no driver gets one: psycopg 3 for `postgresql://`
    and `postgres://`, PyMySQL for `mysql://`.
    """
    for async_part in ("+asyncpg", "+aiosqlite", "+psycopg_async"):
        url = url.replace(async_part, "")
    for scheme, driver in (
        ("postgres://", "postgresql+psycopg://"),
        ("postgresql://", "postgresql+psycopg://"),
        ("mysql://", "mysql+pymysql://"),
    ):
        if url.startswith(scheme):
            return driver + url[len(scheme) :]
    return url
