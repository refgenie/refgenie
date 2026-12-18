"""Intake (SPEC 6.1, 7): who may send feedback and error reports, and the routes that take them."""

import inspect
import json
import logging
import re
from datetime import datetime, timezone
from typing import TYPE_CHECKING, Any, Literal

from fastapi import APIRouter, HTTPException, Request
from fastapi.exceptions import RequestValidationError
from pydantic import BaseModel, Field, ValidationError
from starlette.concurrency import run_in_threadpool

from . import images  # images.py
from .api.auth import QuietRoute, Unmatched
from .config import Config, Hooks
from .context import TOO_BIG, client_ip, current
from .limits import (
    FEEDBACK_THANKS,
    FEEDBACK_TOO_MANY,
    FEEDBACK_UNAVAILABLE,
    Every,
    RateLimited,
    RateLimiter,
)
from .records import norm_ts

if TYPE_CHECKING:
    from .capture import Telltale

_ROUTE_RE = re.compile(r"(/([a-z0-9_-]{1,40}|\{[a-z_]{1,30}\}|:[a-z_]{1,30}))*/?")
_TOKEN_RE = re.compile(r"[A-Za-z0-9._-]{1,64}")
log = logging.getLogger("telltale")


class FeedbackIn(
    BaseModel
):  # no docstring: it would become the model's description in the host's OpenAPI
    text: str = Field(min_length=1, max_length=4000, description="What happened, or what you need.")
    category: Literal["bug", "idea", "question", "other"] | None = None
    contact: str | None = Field(None, max_length=200, description="Optional: how to reach you.")
    page: str | None = Field(None, max_length=200)
    # kept only as a short identifier (Telltale.feedback)
    entity_type: str | None = Field(None, max_length=200)
    entity_id: str | None = Field(None, max_length=200)  # scrubbed and cut to 128


class ClientEventIn(BaseModel):
    """One error a browser reports."""

    code: str = ""
    message: str | None = None
    detail: dict | None = None
    route: str | None = None
    ts: str | None = None


class ClientEventsIn(BaseModel):
    """The body of a browser's report: up to 50 events."""

    events: list[ClientEventIn] = Field(max_length=50)
    session: str | None = None
    release: str | None = None


def _route(route: str | None) -> str | None:
    """Browser routes are templates; anything else is replaced (SPEC 7.2)."""
    if not route:
        return None
    if len(route) > 200 or not _ROUTE_RE.fullmatch(route):
        return "<client>"
    return route


def _token(v: Any) -> str | None:
    return v if isinstance(v, str) and _TOKEN_RE.fullmatch(v) else None


class IntakeGate:
    """Who may send feedback and error reports (SPEC 6.1). The intake routes call `admit`; the MCP
    feedback tool asks `may_write`.

    Args:
        cfg: The app's telltale settings: open_intake, and the proxies for the caller's address.
        hooks: The host's hooks: `intake` decides, and without it `actor` (a signed-in caller) does.
        refusals: Refused calls per address, shared with the API's lockout.
    """

    def __init__(self, cfg: Config, hooks: Hooks, refusals: RateLimiter) -> None:
        self.cfg, self.hooks, self.refusals = cfg, hooks, refusals
        self._warn = Every(60)

    def may_write(self, kind: str) -> bool:
        """Whether the caller of the request in flight may send feedback or error reports (SPEC 6.1).

        With open_intake anyone may. Otherwise `intake_hook(request, kind)` decides, and without a hook
        only a signed-in caller (actor_hook returned an id) may. Outside a request nobody may. A hook
        that raises refuses (logged at most once a minute). Never raises.

        Args:
            kind: "feedback" or "client".

        Returns:
            True when the caller may write.
        """
        if self.cfg.open_intake:
            return True
        ctx = current()
        if not ctx.live:
            return False
        fn = self.hooks.intake
        if fn is None:
            return ctx.authenticated
        try:
            ok = fn(ctx.view, kind)
            if inspect.isawaitable(ok):
                if hasattr(ok, "close"):
                    ok.close()
                raise TypeError("intake_hook must be a plain function, not async")
            return bool(ok)
        except Exception as exc:
            if self._warn():
                log.warning(
                    "telltale: intake_hook failed (%s: %s); refusing", type(exc).__name__, exc
                )
            return False

    async def admit(self, request: Request, kind: str) -> None:
        """Let a caller who may write here through, and then refuse a body over the limit.

        Runs before the body is read and before any limit is touched. A caller who may not write, and any
        caller from an address past the lockout, is handed back to the host as if this route were not there, so
        it gets what the host answers for a path it does not have, body and all. Refusals count toward the same
        per-address lockout as the API's refused calls, so the gate cannot be probed at speed.

        Raises:
            Unmatched: For a refused caller.
            HTTPException: 413 for a caller let in whose body is over the limit.
        """
        if not self.cfg.open_intake:
            addr = client_ip(request.scope, request.headers, self.cfg)
            if self.refusals.full(addr):
                raise Unmatched()
            if not await run_in_threadpool(self.may_write, kind):
                self.refusals.allow(addr)
                raise Unmatched()
        limit = request.scope.get(TOO_BIG)
        if limit:
            raise HTTPException(413, f"request body over {limit // 1024} KB")


def _is_json(content_type: str | None) -> bool:
    """application/json or application/*+json. Anything else, or no type, is refused: such a POST needs no CORS
    preflight, so another site could send it with a signed-in user's cookies."""
    if not content_type:
        return False
    main = content_type.split(";")[0].strip().lower()
    return main == "application/json" or (
        main.startswith("application/") and main.endswith("+json")
    )


def _ts(value: Any) -> str | None:
    """A browser timestamp, kept only when it parses and is within a day of now."""
    try:
        ts = norm_ts(value)
        then = datetime.fromisoformat(ts.replace("Z", "+00:00"))
    except (ValueError, OverflowError):
        return None
    return ts if abs((datetime.now(timezone.utc) - then).total_seconds()) <= 86400 else None


def build_intake_router(tt: "Telltale") -> tuple[APIRouter, APIRouter]:
    """The intake routes for one Telltale.

    Returns:
        (feedback router, client-events router): POST /feedback and POST /client.
    """
    # a method these routes do not take gets the host's answer for an unknown path, not telltale's 405, which would
    # say the path is real
    feedback_router, client_router = (
        APIRouter(route_class=QuietRoute),
        APIRouter(route_class=QuietRoute),
    )

    # The route functions carry no return annotation on purpose: FastAPI would take one as the response model.
    @feedback_router.post(
        "/feedback",
        status_code=201,
        tags=["feedback"],
        summary="Send feedback to the maintainers",
        description=(
            "Tell the maintainers of this service about a problem, a missing feature, or a "
            "confusing or empty result. Humans and AI agents may both use it. Use it when "
            "something did not do what you needed. Do not include secrets or personal data."
            + ("" if tt.cfg.open_intake else " Send it signed in, as you call the rest of it.")
        ),
        # the body is read by hand, after the caller is checked, so its schema is given here
        openapi_extra={
            "requestBody": {
                "required": True,
                "content": {"application/json": {"schema": FeedbackIn.model_json_schema()}},
            }
        },
    )
    async def send_feedback(request: Request):
        await tt.gate.admit(request, "feedback")
        if not _is_json(request.headers.get("content-type")):
            raise HTTPException(415, "expected application/json")
        try:
            data = json.loads(await request.body())
        except ValueError:
            raise RequestValidationError(
                [{"type": "json_invalid", "loc": ("body",), "msg": "expected a JSON object"}]
            )
        image = images.take(tt.cfg, data)  # images.py
        try:
            body = FeedbackIn.model_validate(data)
        except ValidationError as exc:
            errors = exc.errors(include_url=False, include_context=False, include_input=False)
            raise RequestValidationError([{**e, "loc": ("body", *e["loc"])} for e in errors])
        entity = (body.entity_type, body.entity_id) if body.entity_type and body.entity_id else None
        try:
            f = await run_in_threadpool(
                tt.feedback,
                body.text,
                category=body.category,
                contact=body.contact,
                page=body.page,
                entity=entity,
            )
        except RateLimited:
            raise HTTPException(429, FEEDBACK_TOO_MANY)
        if f is None:
            raise HTTPException(503, FEEDBACK_UNAVAILABLE)
        await images.save(tt.store, tt.cfg, f.id, image)  # images.py
        return {"id": f.id, "message": FEEDBACK_THANKS}

    @client_router.post("/client", status_code=202, include_in_schema=False)
    async def client_events(request: Request):
        await tt.gate.admit(request, "client")
        if not _is_json(request.headers.get("content-type")):
            raise HTTPException(415, "expected application/json")
        try:
            body = ClientEventsIn.model_validate(json.loads(await request.body()))
        except (ValueError, ValidationError):
            raise HTTPException(422, "expected a JSON body {events: [...]}")
        ctx = current()
        if not tt.limits.allow_client(ctx, len(body.events)):
            raise HTTPException(429, "Too many calls")
        session, release = _token(body.session), _token(body.release)
        who = (ctx.actor, not ctx.authenticated)
        for ev in body.events:
            code = tt.limits.client_code(ev.code, *who)
            route, detail = tt.limits.client_shape(code, _route(ev.route), ev.detail, *who)
            tt.event(
                "client_error",
                code,
                surface="ui",
                message=ev.message,
                detail=detail,
                route=route,
                session=session,
                release=release,
                ts=_ts(ev.ts) if ev.ts else None,
            )
        return {"accepted": len(body.events)}

    return feedback_router, client_router
