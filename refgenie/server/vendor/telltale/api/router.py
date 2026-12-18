"""The telltale API v1 (SPEC 7) as a FastAPI router: mount it in an app, or serve it standalone."""

import mimetypes
from collections.abc import Callable, Coroutine, Iterable, Sequence
from datetime import datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any

from fastapi import APIRouter, Depends, HTTPException, Query, Request, Response
from fastapi.responses import FileResponse, RedirectResponse
from pydantic import BaseModel

from .. import __version__
from ..config import MAX_AUTH_FAILS_PER_MIN, AppMeta, Hooks
from ..records import (
    FEEDBACK_STATUS,
    GROUP_STATUS,
    KINDS,
    PROPOSAL_KINDS,
    PROPOSAL_STATUS,
    USAGE_BY,
    EnumError,
    Row,
    ago_iso,
    hour_of,
    hour_up,
    local_date,
    norm_ts,
)
from .auth import Authorizer, QuietRoute, Unmatched

if TYPE_CHECKING:
    from ..limits import RateLimiter
    from ..stores.sql import SqlStore
    from .assertion import AssertionVerifier

_PKG = Path(__file__).resolve().parent.parent
# the console is put at telltale/console/ by scripts/vendor.sh; a repo checkout falls back to its console/ folder
CONSOLE_DIR = _PKG / "console" if (_PKG / "console").is_dir() else _PKG.parent.parent / "console"
# the console runs no inline script and loads nothing from other hosts; other sites cannot frame it
CONSOLE_HEADERS = {
    "X-Content-Type-Options": "nosniff",
    "X-Frame-Options": "SAMEORIGIN",
    "Referrer-Policy": "no-referrer",
    "Content-Security-Policy": "default-src 'self'; img-src 'self' blob:; frame-ancestors 'self'",  # blob: images.py
}
BODY_LIMIT = 256 * 1024  # bytes in the body of a write


def _dt(ts: str) -> datetime:
    return datetime.fromisoformat(ts.replace("Z", "+00:00"))


class _CappedRequest(Request):
    """A request whose body is refused with 413 once it passes BODY_LIMIT, before the rest is read."""

    async def body(self) -> bytes:
        """The whole body, read once.

        Raises:
            HTTPException: 413 when the body is, or says it is, over BODY_LIMIT.
        """
        if not hasattr(self, "_body"):
            declared = self.headers.get("content-length") or "0"
            if not declared.isdigit() or int(declared) > BODY_LIMIT:
                raise HTTPException(413, f"the body is limited to {BODY_LIMIT} bytes")
            chunks, size = [], 0
            async for chunk in self.stream():
                size += len(chunk)
                if size > BODY_LIMIT:
                    raise HTTPException(413, f"the body is limited to {BODY_LIMIT} bytes")
                chunks.append(chunk)
            self._body = b"".join(chunks)
        return self._body


# Request bodies: types only. Lengths and enum values are checked by the records (telltale/records.py).
class Patch(BaseModel):
    """What a PATCH of a group may send, and the fields every PATCH shares."""

    status: str | None = None
    external_ref: str | None = None
    note: str | None = None


class FeedbackPatch(Patch):
    """What a PATCH of a feedback note may send: also a reply, which the sender sees (SPEC 2)."""

    reply: str | None = None


class ProposalPatch(Patch):
    """What a PATCH of a proposal may send."""

    issue_title: str | None = None
    issue_body: str | None = None


class Evidence(BaseModel):
    """The groups and feedback notes a proposal rests on."""

    fingerprints: list[str] = []
    feedback_ids: list[str] = []


class ProposalIn(BaseModel):
    """What a POST of a proposal may send."""

    dedupe_key: str
    title: str
    kind: str
    severity: str = "medium"
    source: str = "human"
    summary: str = ""
    suggested_fix: str = ""
    evidence: Evidence = Evidence()
    issue_title: str | None = None
    issue_body: str = ""
    public_safe: bool = False
    gate_reasons: list[str] = []
    run_id: str | None = None
    note: str | None = None


def label_entities(samples: list[Row], resolver: Callable[[str, str], str | None]) -> list[Row]:
    """The distinct entities in a group's sample events, each with the host's label for it.

    Args:
        samples: The group's sample events.
        resolver: The host's `entity_resolver(type, id) -> label`; a failure gives a null label.

    Returns:
        One {type, id, label} per entity.
    """
    out = []
    for e in samples:
        if e["entity_type"] and not any(
            (x["type"], x["id"]) == (e["entity_type"], e["entity_id"]) for x in out
        ):
            try:
                label = resolver(e["entity_type"], e["entity_id"])
            except Exception:
                label = None
            out.append({"type": e["entity_type"], "id": e["entity_id"], "label": label})
    return out


def create_router(
    store: "SqlStore",
    *,
    read_key: str | None = None,
    admin_key: str | None = None,
    apps: Iterable[AppMeta] = (),
    console: bool = True,
    entity_resolver: Callable[[str, str], str | None] | None = None,
    stats: Callable[[], dict[str, int]] | None = None,
    authorize: Callable[..., Any] | None = None,
    issuer: "AssertionVerifier | None" = None,
    address: Callable[[Request], str] | None = None,
    max_auth_fails_per_min: int = MAX_AUTH_FAILS_PER_MIN,
    hooks: Hooks | None = None,
    failures: "RateLimiter | None" = None,
    images: bool = False,  # images.py
    background_routes: Sequence[str] = (),
    retention_days: int = 90,
) -> APIRouter:
    """The telltale API as a router.

    Keys are checked per request (Bearer): the read key allows GET, the admin key allows everything. A
    bearer that is not a telltale key is not an error: `authorize` then decides, so the host app's own
    login works. The body of a write is limited to 256 KB (413). A store that belongs to one app
    (store.app) serves only that app; otherwise `?app=` picks the app.

    Args:
        store: A SqlStore (for a database URL use create_app, or SqlStore(url)).
        read_key: The read-only key.
        admin_key: The full key.
        apps: What /meta says about each app (repo, repo_private, private_data, env).
        console: Serve the console at /admin/ (Telltale.install passes TELLTALE_CONSOLE, off by default).
        entity_resolver: `(type, id) -> label`; adds `entities` to a group's detail.
        stats: Returns {buffered, dropped, suppressed} for /health.
        authorize: The host's login: `authorize(request)`, sync or async, answers "admin", "read" or
            None.
        issuer: Checks a trusted issuer's signed calls. A valid X-Telltale-Assertion with
            `role: "admin"` is admin access, as a person (via "issuer").
        address: Names the caller of a request (default: the socket peer; behind a proxy pass one that
            reads the forwarded address, see `app.proxy_address`).
        max_auth_fails_per_min: After this many refused calls in a minute from one address, every call
            from it answers 429 for the rest of that minute, right key or not.
        hooks: Holds `authorize` and `entity_resolver`, instead of passing them: Telltale.install passes
            its own, so a hook set on `tt` later is used.
        failures: The count of refused calls per address, to share with the intake routes
            (Telltale.install passes its own); a new one when omitted.
        images: Serve the pictures sent with feedback notes (images.py, SPEC 11).
        background_routes: "METHOD route" of traffic that is not use; /usage leaves it out unless asked.
        retention_days: How long events are kept, for /summary's `events_since` (0: forever).

    Returns:
        The router.

    Raises:
        ValueError: If a key is too short, there is no key, hook or trusted issuer at all, or `hooks`
            comes with `authorize` or `entity_resolver`.
    """
    if hooks and (authorize or entity_resolver):
        raise ValueError(
            "pass authorize and entity_resolver inside hooks, or on their own, not both"
        )
    hooks = hooks or Hooks(authorize=authorize, entity_resolver=entity_resolver)
    auth = Authorizer(read_key, admin_key, issuer, hooks, address, max_auth_fails_per_min, failures)
    meta = {a.app: a for a in apps}
    has_console = bool(console) and (CONSOLE_DIR / "index.html").is_file()
    stats = stats or (lambda: {})

    def app_of(
        app: str | None = Query(None, description="needed only when the store holds several apps"),
    ) -> str:
        if store.app:
            if app and app != store.app:
                raise HTTPException(404, "no such app here")
            return store.app
        if app:
            return app
        known = store.apps() or sorted(meta)
        if len(known) == 1:
            return known[0]
        if not known:
            raise HTTPException(400, "no app named; pass ?app=")
        raise HTTPException(400, "several apps here; pass ?app= (" + ", ".join(known) + ")")

    def since_of(
        since: str | None = Query(None, description="ISO timestamp; default 7 days ago"),
    ) -> str:
        try:
            return norm_ts(since) if since else ago_iso(days=7)
        except (ValueError, TypeError):
            raise HTTPException(422, "since must be an ISO timestamp")

    def paging(
        limit: int = Query(50, ge=1, le=500), offset: int = Query(0, ge=0)
    ) -> dict[str, int]:
        return {"limit": limit, "offset": offset}

    def checked(fn: Callable[..., Any], *a: Any, **kw: Any) -> Any:
        """An unknown enum value is 400; any other bad value is 422."""
        try:
            return fn(*a, **kw)
        except EnumError as exc:
            raise HTTPException(400, str(exc))
        except ValueError as exc:
            raise HTTPException(422, str(exc))

    def one_of(name: str, value: str | None, allowed: Sequence[str]) -> str | None:
        if value is not None and value not in allowed:
            raise HTTPException(400, f"{name} must be one of {list(allowed)}")
        return value

    def found(x: Any, what: str) -> Any:
        if x is None:
            raise HTTPException(404, f"no such {what}")
        return x

    class Route(QuietRoute):
        """A write is authorized first, then its body is read, up to BODY_LIMIT. A method the route does not take,
        and a caller without access, get the host's answer for an unknown path (QuietRoute)."""

        def get_route_handler(self) -> Callable[[Request], Coroutine[Any, Any, Response]]:
            handler = super().get_route_handler()
            if not self.methods & {"POST", "PATCH"}:
                return handler

            async def write(request: Request) -> Response:
                await auth.require_write(request)
                return await handler(_CappedRequest(request.scope, request.receive))

            return write

    # The route functions below carry no return annotation on purpose: FastAPI would take one as the
    # response model and validate every answer against it.
    r = APIRouter(include_in_schema=False, route_class=Route)
    R, W = [Depends(auth.require_read)], [Depends(auth.require_write)]

    @r.get("/whoami")
    async def whoami(who: tuple = Depends(auth.require_read)):
        return {"access": who[0], "via": who[1]}

    @r.get("/meta", dependencies=R)
    def get_meta():
        m = store.meta()
        names = [store.app] if store.app else sorted(set(m["apps"]) | set(meta))
        return {
            "api_version": "3",
            "schema_version": m["schema_version"],
            "telltale_version": __version__,
            "apps": [
                {**(meta.get(a) or AppMeta(a)).to_dict(), "oldest_hour": m["oldest_hours"].get(a)}
                for a in names
            ],
            "console": has_console,
        }

    @r.get("/health", dependencies=R)
    def health():
        s = stats()
        return {
            **store.health(),
            "buffered": s.get("buffered", 0),
            "dropped": s.get("dropped", 0),
            "suppressed": s.get("suppressed", 0),
        }

    @r.get("/summary", dependencies=R)
    def summary(app: str = Depends(app_of), since: str = Depends(since_of)):
        return {
            **checked(store.summary, since, app=app, retention_days=retention_days),
            "dropped_records": stats().get("dropped", 0),
        }

    @r.get("/usage", dependencies=R)
    def usage(
        app: str = Depends(app_of),
        since: str | None = None,
        until: str | None = None,
        bucket: str | None = None,
        by: str = "surface",
        tz: str = "UTC",
        background: str = "exclude",
    ):
        try:
            start = norm_ts(since) if since else ago_iso(days=30)
            end = norm_ts(until) if until else ago_iso(days=0)
        except (ValueError, TypeError):
            raise HTTPException(400, "since and until must be ISO timestamps")
        if start >= end:
            raise HTTPException(400, "since must be before until")
        one_of("bucket", bucket, ("hour", "day")), one_of("by", by, USAGE_BY)
        one_of("background", background, ("exclude", "include"))
        span = (_dt(end) - _dt(start)).total_seconds() / 86400
        bucket = bucket or ("hour" if span <= 7 else "day")
        if bucket == "hour" and span > 31:
            raise HTTPException(400, "bucket=hour covers at most 31 days")
        try:
            local_date(tz)
        except ValueError as exc:
            raise HTTPException(400, str(exc))
        return store.usage(
            hour_of(start),
            hour_up(end),
            bucket,
            by,
            tz,
            background,
            background_routes,
            app=app,
        )

    @r.get("/queue", dependencies=R)
    def queue(
        status: str = "open",
        since: str | None = None,
        app: str = Depends(app_of),
        page: dict = Depends(paging),
    ):
        # like proposals, a queue has no default window: `since` applies only when given
        return checked(store.queue, status, since_of(since) if since else None, app=app, **page)

    @r.get("/groups", dependencies=R)
    def groups(
        app: str = Depends(app_of),
        since: str = Depends(since_of),
        page: dict = Depends(paging),
        status: str | None = None,
        kind: str | None = None,
    ):
        one_of("status", status, GROUP_STATUS), one_of("kind", kind, KINDS)
        return checked(store.groups.list, since, status, kind, app=app, **page)

    @r.get("/groups/{fingerprint}", dependencies=R)
    def group(fingerprint: str, app: str = Depends(app_of)):
        g = found(store.groups.get(fingerprint, app=app), "group")
        if hooks.entity_resolver:
            g["entities"] = label_entities(g["samples"], hooks.entity_resolver)
        return g

    @r.patch("/groups/{fingerprint}", dependencies=W)
    def patch_group(fingerprint: str, body: Patch, app: str = Depends(app_of)):
        return found(
            checked(store.groups.update, fingerprint, body.model_dump(exclude_unset=True), app=app),
            "group",
        )

    @r.get("/feedback", dependencies=R)
    def feedback(
        app: str = Depends(app_of),
        since: str = Depends(since_of),
        page: dict = Depends(paging),
        status: str | None = None,
        contact: bool = Depends(auth.is_signed_in_admin),
    ):
        one_of("status", status, FEEDBACK_STATUS)
        return checked(store.feedback.list, since, status, app=app, contact=contact, **page)

    @r.get("/feedback/{id}", dependencies=R)
    def feedback_item(
        id: str, app: str = Depends(app_of), contact: bool = Depends(auth.is_signed_in_admin)
    ):
        return found(store.feedback.get(id, app=app, contact=contact), "feedback")

    @r.patch("/feedback/{id}", dependencies=W)
    def patch_feedback(
        id: str,
        body: FeedbackPatch,
        app: str = Depends(app_of),
        contact: bool = Depends(auth.is_signed_in_admin),
    ):
        return found(
            checked(
                store.feedback.update,
                id,
                body.model_dump(exclude_unset=True),
                app=app,
                contact=contact,
            ),
            "feedback",
        )

    @r.get("/proposals", dependencies=R)
    def proposals(
        app: str = Depends(app_of),
        page: dict = Depends(paging),
        status: str | None = None,
        kind: str | None = None,
        since: str | None = None,
    ):
        one_of("status", status, PROPOSAL_STATUS), one_of("kind", kind, PROPOSAL_KINDS)
        # a proposal list is a queue, not a time window: `since` applies only when given
        return checked(
            store.proposals.list, status, kind, since_of(since) if since else None, app=app, **page
        )

    @r.get("/proposals/{id}", dependencies=R)
    def proposal(id: str, app: str = Depends(app_of)):
        return found(store.proposals.get(id, app=app), "proposal")

    @r.post("/proposals", dependencies=W)
    def post_proposal(body: ProposalIn, response: Response, app: str = Depends(app_of)):
        p, created = checked(store.proposals.upsert, body.model_dump(exclude_unset=True), app=app)
        response.status_code = 201 if created else 200
        return p

    @r.patch("/proposals/{id}", dependencies=W)
    def patch_proposal(id: str, body: ProposalPatch, app: str = Depends(app_of)):
        return found(
            checked(store.proposals.update, id, body.model_dump(exclude_unset=True), app=app),
            "proposal",
        )

    if images:  # images.py
        from ..images import add_routes

        add_routes(r, store, auth, app_of)

    if has_console:  # static files: no key (the console asks for one before it calls the API); off in an installed app

        @r.get("/admin")
        def admin_redirect() -> RedirectResponse:
            return RedirectResponse("admin/", status_code=307)

        @r.get("/admin/{path:path}")
        def admin_files(path: str = "") -> FileResponse:
            # only a file directly inside the console folder, by its plain name. The name is checked before any
            # link is followed: in a repo checkout telltale-client.js is a link to ../js/.
            name = path or "index.html"
            f = CONSOLE_DIR / name
            if "/" in name or "\\" in name or name.startswith(".") or not f.is_file():
                raise Unmatched()
            return FileResponse(
                f,
                media_type=mimetypes.guess_type(name)[0] or "application/octet-stream",
                headers=CONSOLE_HEADERS,
            )

    return r
