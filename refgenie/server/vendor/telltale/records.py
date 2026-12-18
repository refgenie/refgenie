"""Record shapes (SPEC 2), their database rows, the limits on what is stored, and small helpers."""

import hashlib
import json
import uuid
from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass, field, fields
from datetime import datetime, timedelta, timezone
from typing import Any, ClassVar

from .classify import ClientInfo

Row = dict[str, Any]  # one record as a plain dict: a database row, or what the API returns

KINDS = (
    "server_error",
    "request_error",
    "dead_end",
    "client_error",
    "slow_request",
    "upstream_error",
)
CATEGORIES = ("bug", "idea", "question", "other")
FEEDBACK_STATUS = ("new", "triaged", "proposed", "issued", "resolved", "dismissed")
GROUP_STATUS = ("new", "proposed", "issued", "resolved", "ignored")
PROPOSAL_STATUS = ("new", "accepted", "issued", "dismissed", "duplicate")
PROPOSAL_KINDS = ("bug", "ux", "docs", "agent_experience", "idea", "ops")
PROPOSAL_SEVERITY = ("high", "medium", "low")
PROPOSAL_SOURCE = ("reviewer", "human")
# detail keys any app may send (SPEC 2.1); apps can register more via Config.extra_detail_keys
DETAIL_KEYS = (
    "exception_type",
    "top_frame",
    "query_len",
    "result_count",
    "param_names",
    "field_names",
    "prefix",
    "before_route",
    "tool",
    "inbound",
    "upstream_calls",
    "upstream_ms",
    "slowest_upstream",
)
METHODS = ("GET", "HEAD", "POST", "PUT", "PATCH", "DELETE", "OPTIONS")

# MySQL column widths (stores/schema.py). Captured strings are cut to these before they are buffered.
WIDTHS = {
    "id": 36,
    "app": 64,
    "env": 16,
    "kind": 16,
    "code": 100,
    "surface": 8,
    "method": 16,
    "route": 255,
    "client_type": 16,
    "client_name": 100,
    "client_version": 50,
    "actor": 16,
    "message": 500,
    "entity_type": 64,
    "entity_id": 128,
    "release": 100,
    "request_id": 100,
    "session": 64,
    "fingerprint": 16,
    "status_class": 3,
    "category": 16,
    "page": 255,
    "contact": 255,
    "last_error": 16,
    "status": 16,
    "external_ref": 500,
    "note": 1000,
    "reply": 1000,
    "sender_key": 16,
    "dedupe_key": 100,
    "title": 200,
    "issue_title": 200,
    "run_id": 100,
}
# What the API accepts for text a caller writes: longer is refused (422), not cut.
LIMITS = {
    **{
        k: WIDTHS[k]
        for k in ("external_ref", "note", "reply", "dedupe_key", "title", "issue_title", "run_id")
    },
    "summary": 4000,
    "suggested_fix": 4000,
    "issue_body": 8000,
}


class EnumError(ValueError):
    """A value outside its enum. The API answers 400 for it; any other bad value is 422."""


def cut(row: Row) -> Row:
    """Cut every string in a row to its column width (in place).

    Returns:
        The same row.
    """
    for k, v in row.items():
        w = WIDTHS.get(k)
        if w and isinstance(v, str) and len(v) > w:
            row[k] = v[:w]
    return row


def check_fields(data: Row, enums: Mapping[str, Sequence[str]]) -> Row:
    """Validate fields a caller wrote: enum values and text lengths.

    Args:
        data: The fields and their values.
        enums: The allowed values of each enum field.

    Returns:
        The same fields.

    Raises:
        EnumError: If a value is outside its enum.
        ValueError: If an enum value is null, or a text is not a string or is too long.
    """
    for k, v in data.items():
        if k in enums:
            if v is None:
                raise ValueError(f"{k} may not be null")
            if v not in enums[k]:
                raise EnumError(f"{k} must be one of {list(enums[k])}")
        if k in LIMITS and v is not None and (not isinstance(v, str) or len(v) > LIMITS[k]):
            raise ValueError(f"{k} must be text of at most {LIMITS[k]} characters")
    return data


def now_iso() -> str:
    """The time now, as a UTC ISO string to the second."""
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def ago_iso(**kw: float) -> str:
    """The time a while ago, as a UTC ISO string.

    Args:
        **kw: How long ago, as `timedelta` takes it (days=7, hours=1, ...).

    Returns:
        The timestamp.
    """
    return (datetime.now(timezone.utc) - timedelta(**kw)).strftime("%Y-%m-%dT%H:%M:%SZ")


def norm_ts(value: Any) -> str:
    """Parse an ISO string (with Z or offset) to canonical UTC seconds form.

    Returns:
        The timestamp as `YYYY-MM-DDTHH:MM:SSZ`.

    Raises:
        ValueError: If the value is not an ISO timestamp.
    """
    d = datetime.fromisoformat(str(value).replace("Z", "+00:00"))
    if d.tzinfo is None:
        d = d.replace(tzinfo=timezone.utc)
    return d.astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def minute_of(ts: str) -> str:
    """The start of the minute a timestamp falls in."""
    return ts[:16] + ":00Z"


def hour_of(ts: str) -> str:
    """The start of the hour a timestamp falls in."""
    return ts[:13] + ":00:00Z"


def hour_up(ts: str) -> str:
    """The first whole hour at or after a timestamp."""
    h = hour_of(ts)
    if h == ts:
        return h
    up = datetime.fromisoformat(h.replace("Z", "+00:00")) + timedelta(hours=1)
    return up.strftime("%Y-%m-%dT%H:%M:%SZ")


def status_class(status: int) -> str:
    """An HTTP status as its class: 404 is "4xx"."""
    return f"{status // 100}xx"


def fingerprint(
    app: str, kind: str, code: str, method: str | None, route: str | None, detail: Row | None
) -> str:
    """The id of the group an event belongs to (SPEC 2.4).

    Events with the same app, kind, code, method, route, exception type and top frame share one.

    Returns:
        16 hex characters.
    """
    d = detail or {}
    parts = [
        app,
        kind,
        code,
        method or "",
        route or "",
        d.get("exception_type") or "",
        d.get("top_frame") or "",
    ]
    return hashlib.sha1("|".join(str(p) for p in parts).encode()).hexdigest()[:16]


def new_id() -> str:
    """A new random record id."""
    return str(uuid.uuid4())


def _json(v: Any, default: Any) -> Any:
    if v is None:
        return default
    return json.loads(v) if isinstance(v, (str, bytes)) else v


def _columns(cls: type, row: Any) -> Row:
    """The columns of a database row that are fields of the record."""
    m = row._mapping
    return {f.name: m[f.name] for f in fields(cls) if f.name in m}


def _unknown_client() -> ClientInfo:
    return ClientInfo("unknown", "unknown")


@dataclass
class Event:
    """Something that went wrong, or went nowhere, for one request (SPEC 2.1)."""

    app: str
    kind: str
    code: str
    fingerprint: str
    surface: str = "api"
    env: str = "local"
    ts: str = field(default_factory=now_iso)
    id: str = field(default_factory=new_id)
    method: str | None = None
    route: str | None = None
    status: int | None = None
    duration_ms: int | None = None
    client: ClientInfo = field(default_factory=_unknown_client)
    actor: str | None = None
    authenticated: bool = False
    message: str | None = None
    detail: dict = field(default_factory=dict)
    entity_type: str | None = None
    entity_id: str | None = None
    release: str | None = None
    request_id: str | None = None
    session: str | None = None

    def to_dict(self) -> Row:
        """The event as the API returns it."""
        return asdict(self)

    def to_row(self) -> Row:
        """The event as a database row, strings cut to their column widths."""
        d = asdict(self)
        del d["client"]
        return cut({**d, **self.client.to_columns(), "detail": json.dumps(self.detail or {})})

    @classmethod
    def from_row(cls, row: Any) -> "Event":
        """The event stored in a database row."""
        return cls(
            **{
                **_columns(cls, row),
                "client": ClientInfo.from_columns(row),
                "authenticated": bool(row.authenticated),
                "detail": _json(row.detail, {}),
            }
        )


@dataclass
class Feedback:
    """A note someone sent to the maintainers (SPEC 2.3). Only the scrubbed text is kept."""

    app: str
    text_scrubbed: str
    surface: str = "api"
    env: str = "local"
    ts: str = field(default_factory=now_iso)
    id: str = field(default_factory=new_id)
    category: str | None = None
    page: str | None = None
    client: ClientInfo = field(default_factory=_unknown_client)
    actor: str | None = None
    authenticated: bool = False
    contact: str | None = None
    last_error: str | None = None
    release: str | None = None
    entity_type: str | None = None
    entity_id: str | None = None
    status: str = "new"
    external_ref: str | None = None
    note: str | None = None  # the maintainers' own note; never shown to the sender
    reply: str | None = None  # a maintainer's answer, meant for the sender
    updated: str | None = None  # when the note was last changed through the API (PATCH)
    sender_key: str | None = None  # who sent it, as a stable pseudonym (SPEC 2); never returned

    # what the sender sees of their own note (to_sender)
    SENDER_VIEW: ClassVar = (
        "id",
        "ts",
        "category",
        "page",
        "text_scrubbed",
        "entity_type",
        "entity_id",
        "status",
        "reply",
        "updated",
    )

    def to_dict(self, contact: bool = False) -> Row:
        """The note as the API returns it. It never has `sender_key`.

        Args:
            contact: Include who sent it. The API asks only for an admin who is a person (app login or
                a trusted issuer), never for a key holder such as the reviewer.

        Returns:
            The note's fields.
        """
        d = asdict(self)
        del d["sender_key"]
        if not contact:
            del d["contact"]
        return d

    def to_sender(self) -> Row:
        """The note as its sender sees it (Telltale.sender_notes).

        Only what the sender wrote and what came of it: never `contact`, `actor`, the internal `note`,
        `external_ref`, `client`, `last_error`, `release` or `sender_key`.
        """
        return {k: getattr(self, k) for k in self.SENDER_VIEW}

    def to_row(self) -> Row:
        """The note as a database row, strings cut to their column widths."""
        d = asdict(self)
        del d["client"]
        return cut({**d, **self.client.to_columns()})

    @classmethod
    def from_row(cls, row: Any) -> "Feedback":
        """The note stored in a database row."""
        return cls(
            **{
                **_columns(cls, row),
                "client": ClientInfo.from_columns(row),
                "authenticated": bool(row.authenticated),
            }
        )


@dataclass
class Rollup:
    """Requests counted per minute and per KEY.

    One request is a rollup with count 1; `merge` adds them up.
    """

    app: str
    minute: str
    method: str
    route: str
    status_class: str
    surface: str
    client_type: str
    count: int = 1
    error_count: int = 0
    total_ms: int = 0
    max_ms: int = 0

    KEY: ClassVar = ("app", "minute", "method", "route", "status_class", "surface", "client_type")

    @classmethod
    def of(
        cls,
        app: str,
        *,
        method: str | None,
        route: str | None,
        status: int,
        surface: str,
        client_type: str,
        ms: float,
        error: bool,
        ts: str | None = None,
    ) -> "Rollup":
        """The rollup of one finished request (or MCP tool call).

        Args:
            app: The app's name.
            method: The request method; stored as "" when absent.
            route: The route template; stored as "" when absent.
            status: The response status.
            surface: The surface the request came through.
            client_type: The type of client that made it.
            ms: How long it took, in milliseconds.
            error: Whether it counts as an error.
            ts: When it happened; now when omitted.

        Returns:
            A rollup with count 1.
        """
        return cls(
            **cut(
                {
                    "app": app,
                    "minute": minute_of(ts or now_iso()),
                    "method": method or "",
                    "route": route or "",
                    "status_class": status_class(status),
                    "surface": surface,
                    "client_type": client_type,
                }
            ),
            error_count=1 if error else 0,
            total_ms=int(ms),
            max_ms=int(ms),
        )

    @property
    def key(self) -> tuple[str, ...]:
        """The values that tell one rollup row from another."""
        return tuple(getattr(self, k) for k in self.KEY)

    def merge(self, other: "Rollup") -> None:
        """Add another rollup with the same key to this one."""
        self.count += other.count
        self.error_count += other.error_count
        self.total_ms += other.total_ms
        self.max_ms = max(self.max_ms, other.max_ms)

    def to_row(self) -> Row:
        """The rollup as a database row."""
        return asdict(self)


HOUR_KEY = tuple("hour" if k == "minute" else k for k in Rollup.KEY)


def fold_to_hours(rows: Sequence[Row]) -> list[Row]:
    """Minute rollup rows added up per hour, as rows of the hour table (`hour` in place of `minute`).

    Sorted by key, so writers that run at once lock the hour rows in the same order.
    """
    out: dict[tuple, Row] = {}
    for r in rows:
        h = {**{k: v for k, v in r.items() if k != "minute"}, "hour": hour_of(r["minute"])}
        key = tuple(h[k] for k in HOUR_KEY)
        cur = out.get(key)
        if cur is None:
            out[key] = h
        else:
            cur["count"] += h["count"]
            cur["error_count"] += h["error_count"]
            cur["total_ms"] += h["total_ms"]
            cur["max_ms"] = max(cur["max_ms"], h["max_ms"])
    return [out[k] for k in sorted(out)]


# -- usage over time (SPEC 7, GET /usage)
USAGE_BY = ("surface", "client_type", "route")
TOP_ROUTES = 8


def local_date(tz: str) -> Callable[[str], str]:
    """A function giving the local date ("YYYY-MM-DD") of an ISO timestamp in time zone `tz`.

    Raises:
        ValueError: If the zone is unknown.
    """
    if tz == "UTC":
        zone = timezone.utc
    else:
        from zoneinfo import ZoneInfo

        try:
            zone = ZoneInfo(tz)
        except Exception as exc:  # ZoneInfoNotFoundError, or a malformed key
            raise ValueError(f"unknown time zone: {tz}") from exc
    return lambda ts: (
        datetime.fromisoformat(ts.replace("Z", "+00:00")).astimezone(zone).date().isoformat()
    )


def is_background(r: Row, routes: frozenset[str] | set[str]) -> bool:
    """Traffic that is not use (SPEC 7): MCP protocol calls, or a route the app named."""
    mcp_protocol = r["surface"] == "mcp" and r["method"] != "TOOL"
    return mcp_protocol or f"{r['method']} {r['route']}" in routes


def usage_of(
    rows: Sequence[Row],
    *,
    app: str | None,
    since: str,
    until: str,
    bucket: str,
    by: str,
    tz: str,
    background: str,
    background_routes: Sequence[str] = (),
) -> Row:
    """The /usage answer from hour rows.

    Args:
        rows: {hour, method, route, surface, client_type?, n, e, ms, mx}, summed per hour and already limited to
            [since, until).
        app: The app.
        since: The start of the window, a whole hour.
        until: The end of the window (exclusive), a whole hour.
        bucket: "hour" (UTC hours) or "day" (local dates in `tz`; an hour belongs to the day its start falls in).
        by: "surface", "client_type" or "route" (the busiest 8 routes; the rest fold into "other").
        tz: The time zone that cuts days.
        background: "exclude" drops background traffic (is_background); "include" keeps it.
        background_routes: The app's background routes, as "METHOD route".

    Returns:
        {app, since, until, bucket, by, tz, background, keys, buckets}, with every bucket of the window.
    """
    bg = set(background_routes)
    kept = [r for r in rows if background == "include" or not is_background(r, bg)]

    def key_of(r: Row) -> str:
        return f"{r['method']} {r['route']}".strip() if by == "route" else r[by]

    totals: dict[str, int] = {}
    for r in kept:
        totals[key_of(r)] = totals.get(key_of(r), 0) + r["n"]
    ranked = [k for k, _ in sorted(totals.items(), key=lambda kv: (-kv[1], kv[0]))]
    keys, top = ranked, None
    if by == "route" and len(ranked) > TOP_ROUTES:
        top = set(ranked[:TOP_ROUTES])
        keys = [*ranked[:TOP_ROUTES], "other"]

    def as_dt(ts: str) -> datetime:
        return datetime.fromisoformat(ts.replace("Z", "+00:00"))

    start, end = as_dt(since), as_dt(until)
    if bucket == "hour":
        label = hour_of
        starts, t = [], start
        while t < end:
            starts.append(t.strftime("%Y-%m-%dT%H:%M:%SZ"))
            t += timedelta(hours=1)
    else:
        local = local_date(tz)
        memo: dict[str, str] = {}

        def label(ts: str) -> str:
            if ts not in memo:
                memo[ts] = local(ts)
            return memo[ts]

        first = datetime.fromisoformat(local(since)).date()
        last = datetime.fromisoformat(
            local((end - timedelta(hours=1)).strftime("%Y-%m-%dT%H:%M:%SZ"))
        ).date()
        starts = [(first + timedelta(days=i)).isoformat() for i in range((last - first).days + 1)]
    buckets = {s: {"requests": 0, "errors": 0, "ms": 0, "max": 0, "by": {}} for s in starts}
    for r in kept:
        b = buckets.get(label(r["hour"]))
        if b is None:
            continue
        b["requests"] += r["n"]
        b["errors"] += r["e"]
        b["ms"] += r["ms"]
        b["max"] = max(b["max"], r["mx"])
        k = key_of(r)
        if top is not None and k not in top:
            k = "other"
        part = b["by"].setdefault(k, {"requests": 0, "errors": 0})
        part["requests"] += r["n"]
        part["errors"] += r["e"]
    out = []
    for s, b in buckets.items():
        n = b["requests"]
        out.append(
            {
                "start": s,
                "requests": n,
                "errors": b["errors"],
                "avg_ms": (2 * b["ms"] + n) // (2 * n) if n else None,  # rounded half up
                "max_ms": b["max"] if n else None,
                "by": {k: b["by"][k] for k in keys if k in b["by"]},
            }
        )
    return {
        "app": app,
        "since": since,
        "until": until,
        "bucket": bucket,
        "by": by,
        "tz": tz,
        "background": background,
        "keys": keys,
        "buckets": out,
    }


@dataclass
class Group:
    """Every event with one fingerprint, counted, with its newest samples and a triage status (SPEC 2.4)."""

    fingerprint: str
    app: str
    kind: str
    code: str
    method: str | None
    route: str | None
    first_seen: str
    last_seen: str
    count: int = 0
    client_types: dict = field(default_factory=dict)
    surfaces: dict = field(default_factory=dict)
    samples: list = field(default_factory=list)
    status: str = "new"
    external_ref: str | None = None
    note: str | None = None

    @classmethod
    def from_event(cls, e: Row) -> "Group":
        """An empty group for an event row."""
        return cls(
            e["fingerprint"],
            e["app"],
            e["kind"],
            e["code"],
            e["method"],
            e["route"],
            e["ts"],
            e["ts"],
        )

    def add(self, e: Row) -> None:
        """Fold one event row (applied in ts order) into the group (SPEC 2.4)."""
        self.count += 1
        self.first_seen = min(self.first_seen, e["ts"])
        self.last_seen = max(self.last_seen, e["ts"])
        t, s = e["client_type"], e["surface"]
        self.client_types[t] = self.client_types.get(t, 0) + 1
        self.surfaces[s] = self.surfaces.get(s, 0) + 1
        self.samples = ([e["id"]] + self.samples)[:5]
        if self.status == "resolved":
            self.status = "new"
            # cut to the column width (MySQL VARCHAR(1000)), as the Node store does
            self.note = ("regressed: " + (self.note or "")).strip()[: WIDTHS["note"]]

    def to_dict(self) -> Row:
        """The group as the API returns it."""
        return asdict(self)

    def to_row(self) -> Row:
        """The group as a database row."""
        d = asdict(self)
        return {**d, **{k: json.dumps(d[k]) for k in ("client_types", "surfaces", "samples")}}

    @classmethod
    def from_row(cls, row: Any) -> "Group":
        """The group stored in a database row."""
        return cls(
            **{
                **_columns(cls, row),
                "client_types": _json(row.client_types, {}),
                "surfaces": _json(row.surfaces, {}),
                "samples": _json(row.samples, []),
            }
        )


# list lengths, and the length of each string
MAX_EVIDENCE, MAX_GATE_REASONS, MAX_LIST_ITEM = 200, 50, 200


def _str_list(v: Any, name: str, most: int) -> list[str]:
    v = [] if v is None else v
    if (
        not isinstance(v, list)
        or len(v) > most
        or any(not isinstance(x, str) or len(x) > MAX_LIST_ITEM for x in v)
    ):
        raise ValueError(f"{name} must be a list of up to {most} short strings")
    return v


@dataclass
class Proposal:
    """An item in the review queue. The rules for writing one (SPEC 7) live here."""

    app: str
    dedupe_key: str
    title: str
    kind: str
    severity: str = "medium"
    source: str = "human"
    summary: str = ""
    suggested_fix: str = ""
    evidence: dict = field(default_factory=lambda: {"fingerprints": [], "feedback_ids": []})
    issue_title: str = ""
    issue_body: str = ""
    public_safe: bool = False
    gate_reasons: list = field(default_factory=list)
    status: str = "new"
    external_ref: str | None = None
    note: str | None = None
    seen_count: int = 1
    run_id: str | None = None
    id: str = field(default_factory=new_id)
    created: str = field(default_factory=now_iso)
    updated: str = field(default_factory=now_iso)

    ENUMS: ClassVar = {
        "kind": PROPOSAL_KINDS,
        "severity": PROPOSAL_SEVERITY,
        "source": PROPOSAL_SOURCE,
        "status": PROPOSAL_STATUS,
    }
    REQUIRED: ClassVar = ("dedupe_key", "title", "kind")
    POSTED: ClassVar = (
        "source",
        "dedupe_key",
        "title",
        "kind",
        "severity",
        "summary",
        "suggested_fix",
        "evidence",
        "issue_title",
        "issue_body",
        "public_safe",
        "gate_reasons",
        "run_id",
        "note",
    )
    REFRESHED: ClassVar = (
        "title",
        "kind",
        "severity",
        "summary",
        "suggested_fix",
        "evidence",
        "issue_title",
        "issue_body",
        "public_safe",
        "gate_reasons",
    )
    PATCHED: ClassVar = ("status", "external_ref", "note", "issue_title", "issue_body")
    OPEN: ClassVar = ("new", "accepted")

    @classmethod
    def check(cls, data: Row) -> Row:
        """Validate the fields a POST sent.

        Nothing is filled in here: the defaults belong to a new proposal (`new`), so a repeat POST
        changes only what it sent.

        Returns:
            The fields a POST may set, validated.

        Raises:
            EnumError: If a value is outside its enum.
            ValueError: If a required field is missing or a value is bad.
        """
        d = {k: v for k, v in data.items() if k in cls.POSTED}
        for need in cls.REQUIRED:
            if not d.get(need):
                raise ValueError(f"{need} is required")
        if d.get("issue_title") is None:
            d.pop("issue_title", None)
        check_fields(d, cls.ENUMS)
        if "evidence" in d:
            ev = d["evidence"] or {}
            if not isinstance(ev, dict):
                raise ValueError("evidence must be an object")
            d["evidence"] = {
                key: _str_list(ev.get(key), f"evidence.{key}", MAX_EVIDENCE)
                for key in ("fingerprints", "feedback_ids")
            }
        if "gate_reasons" in d:
            d["gate_reasons"] = _str_list(d["gate_reasons"], "gate_reasons", MAX_GATE_REASONS)
        if "public_safe" in d:
            d["public_safe"] = bool(d["public_safe"])
        return d

    @classmethod
    def check_patch(cls, data: Row) -> Row:
        """Validate the fields a PATCH sent.

        Returns:
            The fields a PATCH may set, validated.

        Raises:
            EnumError: If a value is outside its enum.
            ValueError: If a value is bad.
        """
        return check_fields({k: v for k, v in data.items() if k in cls.PATCHED}, cls.ENUMS)

    @classmethod
    def new(cls, app: str, d: Row) -> "Proposal":
        """A new proposal from a checked POST.

        The defaults are source human, severity medium and issue_title = title.
        """
        return cls(app=app, **{"issue_title": d["title"], **d})

    def fold(self, d: Row) -> Row:
        """The changes a repeat POST of the same dedupe_key makes.

        The repeat is always counted; the content is refreshed only while the proposal is open, so a
        person's decision is never overwritten.

        Args:
            d: The checked POST (from `check`).

        Returns:
            The fields to change and their new values.
        """
        changes = {"seen_count": self.seen_count + 1, "updated": now_iso()}
        if "run_id" in d:
            changes["run_id"] = d["run_id"]
        if self.status in self.OPEN:
            changes.update({k: d[k] for k in self.REFRESHED if k in d})
        return changes

    def to_dict(self) -> Row:
        """The proposal as the API returns it."""
        return asdict(self)

    @staticmethod
    def columns(d: Row) -> Row:
        """Proposal fields as database values."""
        return {k: json.dumps(v) if k in ("evidence", "gate_reasons") else v for k, v in d.items()}

    def to_row(self) -> Row:
        """The proposal as a database row."""
        return self.columns(asdict(self))

    @classmethod
    def from_row(cls, row: Any) -> "Proposal":
        """The proposal stored in a database row."""
        ev = _json(row.evidence, {})
        return cls(
            **{
                **_columns(cls, row),
                "summary": row.summary or "",
                "suggested_fix": row.suggested_fix or "",
                "issue_title": row.issue_title or "",
                "issue_body": row.issue_body or "",
                "public_safe": bool(row.public_safe),
                "gate_reasons": _json(row.gate_reasons, []),
                "evidence": {
                    "fingerprints": ev.get("fingerprints", []),
                    "feedback_ids": ev.get("feedback_ids", []),
                },
            }
        )
