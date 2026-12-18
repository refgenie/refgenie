"""Capture (SPEC 3.1): the Telltale object, its middleware, exception recording and the event helpers."""

import asyncio
import inspect
import logging
import re
import time
from collections.abc import AsyncIterator, Callable, Iterator
from contextlib import asynccontextmanager, contextmanager
from types import SimpleNamespace
from typing import TYPE_CHECKING, Any

from starlette.concurrency import run_in_threadpool
from starlette.exceptions import HTTPException as StarletteHTTPException
from starlette.requests import Request
from starlette.responses import Response
from starlette.types import ASGIApp, Message, Receive, Scope, Send

from . import images  # images.py
from .api.auth import remember_routing
from .buffer import Buffer
from .classify import ClientInfo, mcp_client
from .config import Config, Hooks
from .context import TOO_BIG, LastErrors, _Ctx, _current, client_ip, current
from .limits import Every, Limits, RateLimited, RateLimiter
from .mcp import track_tool
from .recorder import RequestRecorder, exception_facts
from .records import DETAIL_KEYS, Event, Feedback, Rollup, fingerprint, norm_ts, now_iso
from .scrub import mask_values, scrub, scrub_detail, sender_key
from .upstream import route_of

if TYPE_CHECKING:
    from fastapi import FastAPI

    from .api.assertion import AssertionVerifier
    from .stores.sql import SqlStore

log = logging.getLogger("telltale")
_ENTITY_TYPE = re.compile(r"[A-Za-z][A-Za-z0-9_.:-]{0,63}")


def _hook(name: str) -> property:
    """A hook attribute of `tt`, kept in `tt.hooks`, so setting it before or after install() works."""
    return property(
        lambda self: getattr(self.hooks, name), lambda self, fn: setattr(self.hooks, name, fn)
    )


class Telltale:
    """Usage and feedback capture for one FastAPI app.

    Build one from a Config, set any hooks, then call `install(app)`.

    Args:
        config: The app's telltale settings.
        store: Where records go; a SqlStore on `config.db_url` when omitted.

    Raises:
        ValueError: If the settings contradict each other (Config.check).
    """

    # the host's hooks, all optional (config.Hooks says what each one is)
    actor_hook, classify_hook, authorize = _hook("actor"), _hook("classify"), _hook("authorize")
    sender_hook, entity_resolver = _hook("sender"), _hook("entity_resolver")
    intake_hook = _hook("intake")

    def __init__(self, config: Config, store: "SqlStore | None" = None) -> None:
        config.check()
        self.cfg = config
        self.hooks = Hooks()
        self.intake_suffixes = ()
        self.api_base = None
        # the router of the app install() was given: a refused call is handed back to it
        self.host_router = None
        self.store = None
        self.buffer = None
        self.mcp_tool = lambda tool: track_tool(self, tool)
        self.allow = set(DETAIL_KEYS) | set(config.extra_detail_keys)
        self.limits = Limits(
            config.max_events_per_fp_min,
            config.max_events_per_day,
            config.max_feedback_per_day,
            config.max_rollup_keys_per_min,
        )
        self.last_errors = LastErrors()
        self.recorder = RequestRecorder(self)
        # refused calls per address, for the API and the intake routes alike (SPEC 6.1, 7)
        self.refusals = RateLimiter(config.max_auth_fails_per_min, 60)
        self._warn_now = Every(60)
        from .intake import IntakeGate  # here, not at the top: intake.py imports this module

        self.gate = IntakeGate(config, self.hooks, self.refusals)
        if not config.enabled:
            return
        try:
            if store is None:
                from .stores.sql import SqlStore

                if not config.db_url:
                    raise ValueError("TELLTALE_DB_URL is required")
                store = SqlStore(config.db_url, config.app, schema=config.schema)
            self.store = store
        except Exception as exc:  # misconfiguration must never take the app down
            log.warning("telltale disabled: %s", exc)
            self.cfg.enabled = False
            return
        self.buffer = Buffer(
            self.store,
            config.flush_seconds,
            config.buffer_max,
            config.retention_days,
            archive_days=config.archive_days,
        )

    # -- install --
    def install(self, app: "FastAPI") -> "Telltale":
        """Add telltale to an app. Call once while building the app, before it starts serving.

        Adds the middleware, exception recording, the intake routes, and the API when a key, a login
        hook or a trusted issuer is set.

        Returns:
            This Telltale.
        """
        if not self.cfg.enabled:
            return self
        from fastapi.exception_handlers import (
            http_exception_handler,
            request_validation_exception_handler,
        )
        from fastapi.exceptions import RequestValidationError

        from .api import create_router
        from .intake import build_intake_router

        cfg = self.cfg
        if cfg.open_intake:
            log.warning(
                "telltale: TELLTALE_OPEN_INTAKE is on: anyone may send feedback and error reports"
            )
        self.host_router = app.router
        app.add_middleware(_Middleware, tt=self)
        self._wrap(
            app, StarletteHTTPException, http_exception_handler, self.recorder.http_exception
        )
        self._wrap(
            app,
            RequestValidationError,
            request_validation_exception_handler,
            self.recorder.validation_error,
        )
        prefix = cfg.api_prefix
        self.intake_suffixes = (prefix + "/feedback", prefix + "/_telltale/client")
        self.api_base = prefix + "/_telltale"
        self.feedback_router, client_router = build_intake_router(self)
        app.include_router(self.feedback_router, prefix=prefix)
        app.include_router(client_router, prefix=prefix + "/_telltale")
        if cfg.read_key or cfg.admin_key or self.authorize or cfg.trusted_issuer:
            try:
                router = create_router(
                    self.store,
                    read_key=cfg.read_key or None,
                    admin_key=cfg.admin_key or None,
                    apps=[cfg.app_meta()],
                    stats=self._stats,
                    issuer=self._issuer(),
                    hooks=self.hooks,
                    address=lambda request: client_ip(request.scope, request.headers, cfg),
                    max_auth_fails_per_min=cfg.max_auth_fails_per_min,
                    failures=self.refusals,
                    console=cfg.console,
                    images=cfg.images,  # images.py
                    background_routes=cfg.background_routes,
                    retention_days=cfg.retention_days,
                )
                app.include_router(router, prefix=prefix + "/_telltale")
            except ValueError as exc:
                log.warning("telltale: API not mounted: %s", exc)
        # flush on shutdown, wrapping whatever lifespan the app already has
        inner = app.router.lifespan_context

        @asynccontextmanager
        async def lifespan(a: "FastAPI") -> AsyncIterator[Any]:
            async with inner(a) as state:
                yield state
            await asyncio.to_thread(self.shutdown)

        app.router.lifespan_context = lifespan
        try:
            self.store.init()
        except Exception as exc:
            log.warning("telltale: store not ready yet (%s); will retry on first write", exc)
        return self

    def _issuer(self) -> "AssertionVerifier | None":
        """A verifier for a trusted issuer's signed calls (TELLTALE_TRUSTED_ISSUER), or None."""
        if not self.cfg.trusted_issuer:
            return None
        from .api.assertion import AssertionVerifier

        return AssertionVerifier(self.cfg.trusted_issuer, self.cfg.app)

    def _wrap(
        self,
        app: "FastAPI",
        exc_class: type[Exception],
        default: Callable[..., Any],
        recorder: Callable[[Any], None],
    ) -> None:
        prev = app.exception_handlers.get(exc_class, default)

        async def handler(request: Request, exc: Exception) -> Response:
            try:
                recorder(exc)
            except Exception:
                log.debug("telltale: recording failed", exc_info=True)
            if inspect.iscoroutinefunction(prev):
                return await prev(request, exc)
            return await run_in_threadpool(prev, request, exc)

        app.add_exception_handler(exc_class, handler)

    def _stats(self) -> dict[str, int]:
        return {
            "buffered": self.buffer.buffered,
            "dropped": self.buffer.dropped,
            "suppressed": self.limits.suppressed,
        }

    def flush(self) -> None:
        """Write everything waiting to the store now."""
        if self.buffer:
            self.buffer.flush()

    def shutdown(self) -> None:
        """Stop the flusher and write what is waiting."""
        if self.buffer:
            self.buffer.stop()

    def _warn(self, what: str, exc: Exception) -> None:
        if self._warn_now():
            log.warning("telltale: %s failed: %s: %s", what, type(exc).__name__, exc)

    def last_error(self) -> str | None:
        """Fingerprint of the most recent error this request/session saw, or None."""
        ctx = current()
        if not ctx.live:
            return None
        return ctx.last_error or self.last_errors.get(ctx.session or ctx.actor)

    # -- recording --
    def event(
        self,
        kind: str,
        code: str,
        *,
        surface: str | None = None,
        method: str | None = None,
        route: str | None = None,
        status: int | None = None,
        duration_ms: float | None = None,
        message: str | None = None,
        detail: dict[str, Any] | None = None,
        entity: tuple[Any, Any] | None = None,
        client: ClientInfo | None = None,
        session: str | None = None,
        release: str | None = None,
        ts: str | None = None,
    ) -> Event | None:
        """Record one event. Never raises.

        Inside a request, whatever is not passed is taken from the request.

        Args:
            kind: One of records.KINDS.
            code: A short code naming what happened.
            surface: "api", "ui", "cli" or "mcp".
            method: The request method.
            route: The route template.
            status: The response status.
            duration_ms: How long the request took.
            message: A message; kept only where SPEC 5.3 allows, and scrubbed.
            detail: Extra facts; only allowlisted keys are kept.
            entity: (type, id) of the thing the event is about.
            client: Who made the request.
            session: The browser session id.
            release: The app's release.
            ts: When it happened (ISO); now when omitted.

        Returns:
            The event, or None when telltale is off or recording failed.
        """
        if not self.cfg.enabled:
            return None
        try:
            ctx, cfg = current(), self.cfg
            detail = scrub_detail(detail, self.allow, cfg.extra_scrub_patterns)
            if kind != "client_error":  # a browser report is not about the request that carried it
                method, route = method or ctx.method, route or ctx.route
            try:
                ts = norm_ts(ts) if ts else now_iso()
            except (ValueError, TypeError, OverflowError):
                ts = now_iso()
            e = Event(
                app=cfg.app,
                env=cfg.env,
                kind=kind,
                code=str(code)[:64],
                surface=surface or ctx.surface,
                ts=ts,
                method=method,
                route=route,
                status=status,
                duration_ms=None if duration_ms is None else int(duration_ms),
                client=client or ctx.client,
                actor=ctx.actor,
                authenticated=ctx.authenticated,
                message=self._message(kind, status, message),
                detail=detail,
                entity_type=str(entity[0]) if entity else None,
                entity_id=str(entity[1]) if entity else None,
                release=release or cfg.release or None,
                request_id=ctx.request_id,
                session=session or ctx.session,
                fingerprint=fingerprint(cfg.app, kind, str(code)[:64], method, route, detail),
            )
            caller, anonymous = (ctx.actor, not ctx.authenticated) if ctx.live else (None, False)
            if self.limits.allow_event(kind, e.fingerprint, caller, anonymous):
                self.buffer.add_event(e.to_row())
            if ctx.live:
                if kind == "dead_end":
                    ctx.dead_ends += 1
                if kind != "slow_request":  # the last error this session saw
                    ctx.last_error = e.fingerprint
                    self.last_errors.remember(ctx.session or ctx.actor, e.fingerprint)
            return e
        except Exception as exc:
            self._warn("event", exc)
            return None

    def _message(self, kind: str, status: int | None, message: str | None) -> str | None:
        """SPEC 5.3: 5xx and server_error never keep a message; 4xx and dead_end only for non-private apps."""
        if not message:
            return None
        if kind == "client_error":
            return mask_values(scrub(message, self.cfg.extra_scrub_patterns, 200))
        if (
            kind in ("request_error", "dead_end")
            and not self.cfg.private_data
            and not (status and status >= 500)
        ):
            return mask_values(scrub(message, self.cfg.extra_scrub_patterns, 500))
        return None

    def dead_end(
        self,
        code: str,
        detail: dict[str, Any] | None = None,
        entity: tuple[Any, Any] | None = None,
        message: str | None = None,
    ) -> Event | None:
        """Record that a request went nowhere (e.g. an empty search), even if its status is 200.

        Never raises. The arguments are `event`'s.

        Returns:
            The event, or None when telltale is off or recording failed.
        """
        return self.event("dead_end", code, detail=detail, entity=entity, message=message)

    def feedback(
        self,
        text: str,
        category: str | None = None,
        contact: str | None = None,
        page: str | None = None,
        entity: tuple[Any, Any] | None = None,
        surface: str | None = None,
        client: ClientInfo | None = None,
    ) -> Feedback | None:
        """Record a feedback note (intake route and MCP tool).

        Rate limits are checked here, so every entry point is covered.

        Args:
            text: What the sender wrote.
            category: One of records.CATEGORIES.
            contact: How to reach the sender; the app's own word for a signed-in user wins.
            page: The page the note was sent from.
            entity: (type, id) of the thing the note is about.
            surface: The surface the note came through.
            client: Who sent it.

        Returns:
            The note, or None when recording failed (the failure is logged).

        Raises:
            RateLimited: If the sender or the app is over a limit.
        """
        ctx, cfg = current(), self.cfg
        if not self.limits.allow_feedback(ctx):
            raise RateLimited("too many feedback notes")
        try:
            sender = self._sender(ctx)
            if sender:
                # the app's word for who is signed in beats anything the browser typed
                contact = sender
            elif not cfg.anon_contact and not ctx.authenticated:
                # TELLTALE_ANON_CONTACT=false: a signed-out sender cannot name anyone
                contact = None
            extra = cfg.extra_scrub_patterns
            entity_type, entity_id = self._feedback_entity(entity)
            f = Feedback(
                app=cfg.app,
                env=cfg.env,
                surface=surface or ctx.surface,
                text_scrubbed=scrub(str(text)[:4000], extra, 4000),
                category=category,
                page=scrub(page, extra, 200) if page else None,
                client=client or ctx.client,
                actor=ctx.actor,
                authenticated=ctx.authenticated,
                contact=str(contact)[:200] if contact else None,
                last_error=self.last_error(),
                release=cfg.release or None,
                entity_type=entity_type,
                entity_id=entity_id,
                # a signed-in sender can read their notes back (sender_notes); a signed-out one cannot
                sender_key=sender_key(cfg.secret, ctx.user_id) if ctx.authenticated else None,
            )
            if cfg.enabled:
                self.buffer.add_feedback(f.to_row())
            return f
        except Exception as exc:
            self._warn("feedback", exc)
            return None

    def sender_notes(self, user_id: str, limit: int = 50, offset: int = 0) -> list[dict] | None:
        """One signed-in sender's own feedback notes, newest first, as the sender sees them.

        Each note has only id, ts, category, page, text_scrubbed, entity_type, entity_id, status, reply and
        updated. The host checks who is asking: telltale trusts the id it is given, as it trusts actor_hook.
        Notes still in the write buffer are not listed yet. Never raises.

        Args:
            user_id: The id actor_hook returns for that user.
            limit: The most notes to return.
            offset: How many notes to skip.

        Returns:
            The notes, or None when telltale is off or the read failed (the failure is logged).
        """
        if not self.cfg.enabled or self.store is None:
            return None
        try:
            key = sender_key(self.cfg.secret, user_id)
            return self.store.feedback.by_sender(key, limit=limit, offset=offset)
        except Exception as exc:
            self._warn("sender_notes", exc)
            return None

    def _feedback_entity(self, entity: tuple[Any, Any] | None) -> tuple[str | None, str | None]:
        """The (type, id) a sender attached to a note.

        The API returns both, so the type must be a short identifier (else both are dropped) and the id
        is scrubbed.
        """
        if not entity or entity[1] in (None, "") or not _ENTITY_TYPE.fullmatch(str(entity[0])):
            return None, None
        return str(entity[0]), scrub(str(entity[1]), self.cfg.extra_scrub_patterns, 128)

    def _sender(self, ctx: _Ctx) -> str | None:
        """The signed-in user's label from sender_hook, or None (no hook, nobody signed in, or the hook failed)."""
        if not (self.hooks.sender and ctx.authenticated):
            return None
        try:
            label = self.hooks.sender(ctx.view)
        except Exception:
            log.debug("telltale: sender_hook failed", exc_info=True)
            return None
        return str(label)[:200] if label else None

    def mcp(
        self,
        tool: str,
        ok: bool,
        code: str | None = None,
        ms: float = 0,
        client_info: dict[str, Any] | None = None,
    ) -> Event | None:
        """Count one MCP tool call. Never raises.

        A failed call is also recorded as an event: a dead_end, or a server_error when the code starts
        with "exception:".

        Args:
            tool: The tool's name.
            ok: Whether the call succeeded.
            code: What went wrong, for a failed call.
            ms: How long the call took.
            client_info: The MCP handshake's `clientInfo`, when known.

        Returns:
            The event of a failed call, else None.
        """
        if not self.cfg.enabled:
            return None
        try:
            ctx = current()
            client = mcp_client(client_info) or (
                ctx.client if ctx.live else ClientInfo("agent", "unknown")
            )
            status = 200 if ok else (500 if str(code or "").startswith("exception:") else 400)
            call = dict(surface="mcp", method="TOOL", route=f"mcp:{tool}")
            self.buffer.add_rollup(
                self.limits.rollup(
                    Rollup.of(
                        self.cfg.app,
                        status=status,
                        client_type=client.type,
                        ms=ms,
                        error=not ok,
                        **call,
                    )
                )
            )
            ev = None
            if not ok:
                ev = self.event(
                    "server_error" if status == 500 else "dead_end",
                    code or "tool_failed",
                    status=status,
                    duration_ms=ms,
                    client=client,
                    detail={"tool": tool},
                    **call,
                )
            if ms >= self.cfg.slow_ms:
                self.event(
                    "slow_request",
                    "slow_request",
                    duration_ms=ms,
                    client=client,
                    detail={"tool": tool},
                    **call,
                )
            return ev
        except Exception as exc:
            self._warn("mcp", exc)
            return None

    # -- calls to other services --
    @contextmanager
    def upstream(self, service: str, method: str, template: str) -> Iterator[SimpleNamespace]:
        """Time a call to another service: `with tt.upstream("billing", "GET", "/invoices/{id}") as call:`.

        Set `call.status` inside the block. An exception inside it is recorded and re-raised.

        Args:
            service: The service's name, chosen by the app (`[a-z0-9][a-z0-9_.-]{0,39}`).
            method: The HTTP method.
            template: The path template (`/invoices/{id}`), never the raw path or a query string.

        Yields:
            An object whose `status` the block sets to the answer's HTTP status.
        """
        call, t0 = SimpleNamespace(status=None), time.perf_counter()
        try:
            yield call
        except Exception as exc:
            self.upstream_call(
                service, method, template, (time.perf_counter() - t0) * 1000, call.status, exc
            )
            raise
        self.upstream_call(
            service, method, template, (time.perf_counter() - t0) * 1000, call.status
        )

    def upstream_call(
        self,
        service: str,
        method: str,
        template: str,
        ms: float,
        status: int | None = None,
        error: Any = None,
    ) -> Event | None:
        """Record one finished call to another service. Never raises.

        Inside a request the call counts toward that request's upstream totals (on its slow_request event).
        A call that raised or got a 5xx answer is an upstream_error event.

        Args:
            service: The service's name, chosen by the app; `<upstream>` is stored when it is not a name.
            method: The HTTP method.
            template: The path template; `<upstream>` is stored when it is not a safe template.
            ms: How long the call took.
            status: The answer's HTTP status, when there was one.
            error: The exception the call raised, when it raised.

        Returns:
            The upstream_error event written, or None.
        """
        if not self.cfg.enabled:
            return None
        try:
            ctx, route, ms = current(), route_of(service, method, template), max(0.0, float(ms))
            if ctx.live:
                ctx.add_upstream(route, ms)
            st = status if isinstance(status, int) and 100 <= status <= 599 else None
            if isinstance(error, BaseException):
                code = f"exception:{type(error).__name__}"
            elif st is not None and st >= 500:
                code = f"http_{st}"
            else:
                return None
            detail = {"inbound": f"{ctx.method} {ctx.route}"} if ctx.live else None
            return self.event(
                "upstream_error",
                code,
                method="CALL",
                route=route,
                status=st,
                duration_ms=ms,
                detail=detail,
            )
        except Exception as exc:
            self._warn("upstream", exc)
            return None

    def note_error(self, exc: BaseException) -> None:
        """Note an exception the app caught and answered itself, so the request's error event names it.

        For a middleware or handler that catches an exception and sends its own answer, so the exception never
        reaches telltale's handlers. A 5xx answer is then recorded with code `exception:<Class>`, and any error
        answer keeps `detail.exception_type` and `detail.top_frame`. Does nothing outside a request. Never raises.

        Args:
            exc: The exception.
        """
        try:
            ctx = current()
            if ctx.live:
                ctx.error = exception_facts(exc)
        except Exception as e:
            self._warn("note_error", e)


MAX_BODY = 32 * 1024


async def _capped_body(receive: Receive, limit: int = MAX_BODY) -> tuple[Receive, bool]:
    """Read the request body, but no more than MAX_BODY of it (SPEC 7.1).

    Returns:
        (a receive that replays what was read and then reads on, whether the body is over the limit).
    """
    chunks, size, over = [], 0, False
    while True:
        msg = await receive()
        chunks.append(msg)
        if msg["type"] != "http.request" or not msg.get("more_body"):
            break
        size += len(msg.get("body", b""))
        if size > limit:
            over = True
            break
    if not over and msg["type"] == "http.request":
        over = size + len(msg.get("body", b"")) > limit
    it = iter(chunks)

    async def replay() -> Message:
        try:
            return next(it)
        except StopIteration:
            return await receive()

    return replay, over


class _Middleware:
    """Pure ASGI (no BaseHTTPMiddleware) so streaming responses and contextvars are untouched."""

    def __init__(self, app: ASGIApp, tt: Telltale) -> None:
        self.app, self.tt = app, tt

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        tt = self.tt
        if scope["type"] != "http" or not tt.cfg.enabled:
            return await self.app(scope, receive, send)
        # so a refused call can be handed back to the host as it arrived (api/auth.py)
        remember_routing(scope, tt.host_router)
        path = scope.get("path", "")
        if (
            tt.api_base
            and path.startswith(tt.api_base + "/")
            and not path.endswith("/_telltale/client")
        ):
            # telltale's own API and console are not app traffic
            return await self.app(scope, receive, send)
        try:
            ctx = _Ctx.from_scope(scope, tt.cfg, tt.hooks)
        except Exception:
            log.debug("telltale: context failed", exc_info=True)
            return await self.app(scope, receive, send)
        token = _current.set(ctx)
        t0 = time.perf_counter()
        answered = None  # when the answer started: the request's clock stops there (SPEC 3.1)

        def since(t: float) -> int:
            return int((t - t0) * 1000)

        if scope.get("method") == "POST" and scope.get("path", "").endswith(tt.intake_suffixes):
            limit = images.body_limit(tt.cfg, path, MAX_BODY)  # images.py
            receive, too_big = await _capped_body(receive, limit)
            if too_big:
                # The route answers 413, after its gate, without reading the body: a refused caller must get the
                # host's answer whatever it sends, and the gate can only be asked there, once the app's own sign-in
                # has run. A refused call is handed back to the host with its whole body.
                scope[TOO_BIG] = limit

        async def _send(message: Message) -> None:
            nonlocal answered
            if message["type"] == "http.response.start":
                ctx.status = message["status"]
                if answered is None:
                    answered = time.perf_counter()
            await send(message)

        try:
            await self.app(scope, receive, _send)
        except Exception as exc:
            ctx.status = ctx.status or 500
            answered = (
                answered or time.perf_counter()
            )  # no answer yet: the clock stops at the exception
            try:
                tt.recorder.unhandled(ctx, exc, since(answered))
            except Exception:
                log.debug("telltale: recording failed", exc_info=True)
            raise
        finally:
            try:
                if ctx.status is not None:
                    tt.recorder.request(ctx, since(answered or time.perf_counter()))
            except Exception:
                log.debug("telltale: recording failed", exc_info=True)
            _current.reset(token)
