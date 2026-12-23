"""Request context (SPEC 3.1): what telltale knows about the request in flight, and the caller's address."""

import contextvars
import functools
import logging
import re
import threading
import time
import urllib.parse
from collections import OrderedDict
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, field
from typing import Any

from starlette.routing import Match, Mount
from starlette.types import Scope

from .classify import ClientInfo, classify
from .classify import surface as surface_of
from .config import Config, Hooks
from .records import METHODS
from .scrub import actor_hash, scrub

log = logging.getLogger("telltale")
_current: contextvars.ContextVar = contextvars.ContextVar("telltale_request", default=None)
LAST_ERROR_TTL = 1800  # a feedback note attaches the session's last error if it is this fresh
# set in the scope of an intake request whose body is over the limit (capture.py); the route answers 413 only after
# its gate lets the caller in (intake.py)
TOO_BIG = "telltale.too_big"
# set in the scope of a request telltale handed back to the host (api/auth.py): telltale's routes decline it
UNMATCHED = "telltale.unmatched"
# the scope's routing keys as the capture middleware saw them, and the host app's router (api/auth.py)
ROUTING = "telltale.routing"
CATCH_ALL = (
    "<unmatched>",
    "/*",
)  # no real route matched: nothing did, or the mount at the root did
# X-Request-ID is a random id, so it is kept as sent; any other shape is dropped, never scrubbed
_REQUEST_ID = re.compile(r"[A-Za-z0-9._:-]{1,100}")


def _mounted_route(app: Any, endpoint: Any) -> str | None:
    """The template of the app's own Route or Mount the router chose (SPEC 3.1): /mcp, /assets/*, /*."""
    if endpoint is None:  # a Mount has no .endpoint: never compare None with None
        return None
    for r in getattr(getattr(app, "router", None), "routes", ()):
        if isinstance(r, Mount) and r.app is endpoint:
            return r.path + "/*"  # Starlette strips the trailing slash: a root mount gives "/*"
        if getattr(r, "endpoint", None) is endpoint:
            return r.path
    return None


def _in_order(routes: Iterable[Any]) -> Iterator[Any]:
    """Routes in matching order. Newer FastAPI keeps an included router as one entry; its routes come out of it."""
    for r in routes:
        contexts = getattr(r, "effective_route_contexts", None)
        if callable(contexts):
            for c in contexts():
                yield getattr(c, "starlette_route", None) or c
        else:
            yield r


def _would_match(routes: Iterable[Any], scope: Scope) -> str | None:
    """The template of the first route that fully matches `scope`, method included (SPEC 3.1).

    A `Mount` is searched inside; when nothing inside matches, or it has no routes (static files, an MCP app),
    it gives its path plus "/*" as `_mounted_route` does.
    """
    handed_back = scope.get(UNMATCHED)
    for r in _in_order(routes):
        if handed_back and getattr(getattr(r, "original_route", r), "telltale_quiet", False):
            continue  # a request telltale handed back is not filed under telltale's route
        match, child = r.matches(scope)
        if match != Match.FULL:
            continue
        if isinstance(r, Mount):
            inner = _would_match(getattr(r, "routes", None) or (), {**scope, **child})
            return r.path + (inner or "/*")
        return getattr(r, "path", None)
    return None


def client_ip(scope: Scope, headers: Mapping[str, str], cfg: Any) -> str:
    """The address a request came from (SPEC 5.4).

    The socket peer by default. proxy_hops=N takes the N-th entry from the right of X-Forwarded-For (the
    address the outermost trusted proxy saw); CF-Connecting-IP only when trust_cf is set.

    Args:
        scope: The request's ASGI scope.
        headers: The request headers, lowercased.
        cfg: Anything with `proxy_hops` and `trust_cf`, such as a Config.

    Returns:
        The address, or "unknown".
    """
    ip = (scope.get("client") or ("unknown",))[0]
    if cfg.trust_cf and headers.get("cf-connecting-ip"):
        return headers["cf-connecting-ip"].strip()[:64]
    n = cfg.proxy_hops
    if n > 0:
        xff = ",".join(v.decode("latin-1") for k, v in scope["headers"] if k == b"x-forwarded-for")
        hops = [x.strip() for x in xff.split(",") if x.strip()]
        if len(hops) >= n:
            ip = hops[-n][:64]
    return ip


class _RequestView:
    """What the hooks receive: a read-only view of the request, without body access.

    It has .headers (lowercased), .method, .path, .scope and .state.
    """

    def __init__(self, scope: Scope) -> None:
        self.scope = scope
        self.headers = {
            k.decode("latin-1").lower(): v.decode("latin-1") for k, v in scope.get("headers", ())
        }
        self.method, self.path = scope.get("method"), scope.get("path")
        self.state = scope.get("state", {})


@dataclass
class _Ctx:
    """What telltale knows about the request in flight.

    `_Ctx.none()` stands for "no request": the same fields with their defaults, and `live` False.
    """

    view: _RequestView | None = None
    cfg: Config | None = None
    hooks: Hooks = field(default_factory=Hooks)
    root0: str = ""
    method: str | None = None
    client: ClientInfo = field(default_factory=lambda: ClientInfo("unknown", "unknown"))
    surface: str = "api"
    ip_actor: str | None = None
    ip_hash: str | None = None
    request_id: str | None = None
    session: str | None = None
    live: bool = True
    dead_ends: int = 0
    recorded: bool = False
    last_error: str | None = None
    app0: Any = None  # the app telltale is installed on
    status: int | None = None  # the answer's status, once it has started
    error: dict[str, Any] | None = (
        None  # an exception the app caught and answered itself (tt.note_error)
    )
    upstream_calls: int = 0  # calls to other services made while this request ran
    upstream_ms: float = 0.0
    slowest: tuple | None = None  # (route, ms) of the longest of them
    _who: tuple | None = None

    @classmethod
    def none(cls) -> "_Ctx":
        return cls(live=False, _who=(None, False, None))

    @classmethod
    def from_scope(cls, scope: Scope, cfg: Config, hooks: Hooks) -> "_Ctx":
        view = _RequestView(scope)
        h, path = view.headers, scope.get("path", "")
        client = None
        if hooks.classify:
            try:
                client = hooks.classify(view)
            except Exception:
                log.debug("telltale: classify_hook failed", exc_info=True)
        client = client or classify(
            h, own_clients=cfg.own_clients, allowed_origins=cfg.allowed_origins
        )
        ip = client_ip(scope, h, cfg)
        method = scope.get("method", "")
        rid = h.get("x-request-id", "")
        return cls(
            view,
            cfg,
            hooks,
            scope.get("root_path", ""),
            method if method in METHODS else "OTHER",
            client,
            surface_of(client, path, cfg.mcp_path),
            actor_hash(cfg.secret, ip),
            actor_hash(cfg.secret, "ip:" + ip),
            rid if _REQUEST_ID.fullmatch(rid) else None,
            scrub(h.get("x-telltale-session"), (), 64) if h.get("x-telltale-session") else None,
            app0=scope.get("app"),
        )

    @property
    def scope(self) -> Scope:
        return self.view.scope

    def _resolve(self) -> tuple[str | None, bool, str | None]:
        """(actor, authenticated, user id). actor_hook runs lazily (first use), so app auth that runs after the
        middleware is visible."""
        if self._who is None:
            uid = None
            if self.hooks.actor:
                try:
                    uid = self.hooks.actor(self.view)
                except Exception:
                    log.debug("telltale: actor_hook failed", exc_info=True)
            # authenticated means the app's own actor_hook identified a user; a header alone proves nothing
            self._who = (
                (actor_hash(self.cfg.secret, f"user:{uid}"), True, str(uid))
                if uid
                else (self.ip_actor, False, None)
            )
        return self._who

    @property
    def actor(self) -> str | None:
        return self._resolve()[0]

    @property
    def authenticated(self) -> bool:
        return self._resolve()[1]

    @property
    def user_id(self) -> str | None:
        """The id actor_hook returned for a signed-in user, else None. Only the feedback sender key uses it."""
        return self._resolve()[2]

    def _route(self) -> tuple[str | None, bool]:
        """(the route template, whether it was looked up because the request failed before routing)."""
        if not self.live:
            return None, False
        # Newer FastAPI (>=0.14x) makes scope["route"].path relative to the included router;
        # the full template lives on scope["fastapi"]["effective_route_context"].path.
        ctx = (self.scope.get("fastapi") or {}).get("effective_route_context")
        path = getattr(ctx, "path", None)
        if path:
            return path, False
        r = self.scope.get("route")
        path = getattr(r, "path", None)
        if path:
            mount = self.scope.get("root_path", "")
            mount = mount[len(self.root0) :] if mount.startswith(self.root0) else ""
            return mount + path, False
        endpoint = self.scope.get("endpoint")
        if endpoint is not None:
            return _mounted_route(self.app0, endpoint) or "<unmatched>", False
        # The router chose nothing: no route matched, or a middleware answered first (a sign-in check).
        # A failed request gets the route it was headed for.
        if self.status is not None and self.status >= 400 and self._would_route:
            return self._would_route, True
        return "<unmatched>", False

    @functools.cached_property
    def _would_route(self) -> str | None:
        """The route this request would have matched, looked up once; never raises."""
        s = self.scope
        method = s.get("method")
        scope = {
            "type": "http",
            "method": "GET" if method == "HEAD" else method,  # HEAD counts as GET
            "path": s.get("path", ""),
            "root_path": self.root0,
            "headers": s.get("headers", []),
            "path_params": {},
            UNMATCHED: s.get(UNMATCHED, False),
        }
        try:
            return _would_match(getattr(getattr(self.app0, "router", None), "routes", ()), scope)
        except Exception:
            log.debug("telltale: route lookup failed", exc_info=True)
            return None

    @property
    def route(self) -> str | None:
        return self._route()[0]

    @property
    def before_route(self) -> bool:
        """Whether the route was looked up because the request failed before it reached one."""
        return self._route()[1]

    def error_detail(self, **extra: Any) -> dict[str, Any]:
        """Detail for an error on this request.

        Adds the query parameter names, the first path segment when no route matched, and `before_route`
        when the request failed before it reached its route.
        """
        d = dict(extra)
        route, before = self._route()
        if route in CATCH_ALL:
            d["prefix"] = self.scope.get("path", "").lstrip("/").split("/")[0]
        if before:
            d["before_route"] = True
        names = [
            k
            for k, _ in urllib.parse.parse_qsl(
                self.scope.get("query_string", b"").decode("latin-1"), keep_blank_values=True
            )
        ]
        if names:
            d["param_names"] = names
        return d

    def cause_detail(self) -> dict[str, Any]:
        """What this request spent on calls to other services, for its slow or server-error event."""
        if not self.upstream_calls:
            return {}
        d = {"upstream_calls": self.upstream_calls, "upstream_ms": int(self.upstream_ms)}
        if self.slowest:
            d["slowest_upstream"] = f"{self.slowest[0]} ({int(self.slowest[1])} ms)"
        return d

    def add_upstream(self, route: str, ms: float) -> None:
        """Count one upstream call against this request."""
        self.upstream_calls += 1
        self.upstream_ms += ms
        if self.slowest is None or ms > self.slowest[1]:
            self.slowest = (route, ms)


_NO_REQUEST = _Ctx.none()


def current() -> _Ctx:
    """The request in flight, or the "no request" context."""
    return _current.get() or _NO_REQUEST


class LastErrors:
    """The fingerprint of the last error each session (or actor) saw, for `ttl` seconds."""

    def __init__(self, ttl: float = LAST_ERROR_TTL, max_keys: int = 2000) -> None:
        self.ttl, self.max_keys = ttl, max_keys
        self._seen = OrderedDict()
        self._lock = threading.Lock()

    def remember(self, key: str | None, fp: str) -> None:
        """Note the fingerprint of the error a session (or actor) just saw."""
        with self._lock:
            self._seen[key] = (fp, time.time())
            self._seen.move_to_end(key)
            while len(self._seen) > self.max_keys:
                self._seen.popitem(last=False)

    def get(self, key: str | None) -> str | None:
        """The fingerprint of the last error a session (or actor) saw, or None once it is stale."""
        with self._lock:
            hit = self._seen.get(key)
        return hit[0] if hit and time.time() - hit[1] < self.ttl else None
