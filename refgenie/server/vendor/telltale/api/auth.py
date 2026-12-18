"""Who may call the API (SPEC 7): telltale keys, a trusted issuer's signed calls, then the host app's own login."""

import hashlib
import inspect
import logging
import secrets
from collections.abc import Callable
from urllib.parse import urlsplit

from fastapi import HTTPException, Request
from fastapi.routing import APIRoute
from starlette.concurrency import run_in_threadpool
from starlette.routing import Match
from starlette.types import ASGIApp, Receive, Scope, Send

from ..config import Hooks
from ..context import ROUTING, UNMATCHED
from ..limits import Every, RateLimiter
from .assertion import HEADER as ASSERTION_HEADER
from .assertion import AssertionVerifier

log = logging.getLogger("telltale")
MIN_KEY = 16
_ROLE = "telltale.role"
# what routing a request changes in its scope: put back as they were before a refused request is handed back
_ROUTING_KEYS = (
    "path",
    "raw_path",
    "root_path",
    "app_root_path",
    "path_params",
    "endpoint",
    "route",
)


def _sha(s: str) -> bytes:
    return hashlib.sha256(s.encode()).digest()


class Unmatched(Exception):
    """Raised for a caller without access. The route hands the request back to the host's router as if no telltale
    route matched (QuietRoute), so the host answers it exactly as it answers a path it does not have."""


def remember_routing(scope: Scope, router: ASGIApp | None) -> None:
    """Note the scope's routing keys before routing changes them, and the router of the app telltale is installed
    on, so a refused request can be handed back to that router as it first arrived. The capture middleware calls this."""
    if ROUTING not in scope:
        scope[ROUTING] = ({k: scope[k] for k in (*_ROUTING_KEYS, "fastapi") if k in scope}, router)


async def hand_back(scope: Scope, receive: Receive, send: Send) -> None:
    """Send a refused request through the host's router again, with telltale's routes switched off for it.

    The scope gets back the routing keys it had when the capture middleware saw it, and is marked so that every
    QuietRoute declines it. So the host's own routes, mounts, catch-alls and default 404 or 405 answer it, and the
    capture middleware records it once, as the host answered it. The body was not read, so the host gets all of it.
    """
    saved, router = scope.get(ROUTING) or (None, None)
    router = router or scope.get("router")
    if router is None:  # no router to ask: telltale's router is being served bare
        raise HTTPException(404)
    if saved is None:  # no capture middleware saw it: undo what this route's match added
        for k in ("endpoint", "route", "path_params", "fastapi"):
            scope.pop(k, None)
    else:
        for k in (*_ROUTING_KEYS, "fastapi"):
            if k in saved:
                v = saved[k]
                scope[k] = dict(v) if isinstance(v, dict) else v
            else:
                scope.pop(k, None)
    scope[UNMATCHED] = True
    await router(scope, receive, send)


class QuietRoute(APIRoute):
    """A route that gives away nothing about itself. A request with a method it does not take gets the host's answer
    for an unknown path instead of a 405, and the path with a slash added or taken away gets it too instead of the
    host's slash redirect: either would say the path is real. A host route on the same path still matches first.

    A caller without access raises `Unmatched` anywhere in the route (a dependency, the endpoint, a wrapper), and the
    route hands the request back to the host (`hand_back`), which then matches it as if this route were not there.
    """

    telltale_quiet = True  # context._would_match skips these routes for a request handed back

    def matches(self, scope: Scope) -> tuple[Match, Scope]:
        if scope.get(UNMATCHED):
            return Match.NONE, {}
        # Starlette asks again with the slash changed in "path" but not in "raw_path" before it redirects
        raw = scope.get("raw_path")
        slash = scope.get("path", "").endswith("/")
        if raw is not None and raw.split(b"?")[0].endswith(b"/") != slash:
            return Match.NONE, {}
        match, child = super().matches(scope)
        return (Match.NONE, {}) if match == Match.PARTIAL else (match, child)

    async def handle(self, scope: Scope, receive: Receive, send: Send) -> None:
        try:
            await super().handle(scope, receive, send)
        except Unmatched:
            await hand_back(scope, receive, send)


class Authorizer:
    """Decides who may call the API.

    `role(request)` answers (access, via): access is "admin", "read" or None; via is "key", "issuer" or
    "app".

    Args:
        read_key: The read-only key, or None.
        admin_key: The full key, or None.
        issuer: Checks a trusted issuer's signed calls, or None.
        hooks: `hooks.authorize` is the host's login hook (sync or async), or None; it is read on each
            call, so it may be set after the router is built.
        address: Names the caller of a request (default: the socket peer).
        max_fails_per_min: After this many refused calls in a minute from one address, every call from
            that address answers 429 until the minute has passed, whatever credential it carries, so
            keys cannot be guessed at speed.
        failures: The count of refused calls per address, when it is shared with something else (the
            intake routes share theirs, SPEC 6.1); a new one when omitted.

    Raises:
        ValueError: If a key is too short, or there is no key, hook or trusted issuer at all.
    """

    def __init__(
        self,
        read_key: str | None,
        admin_key: str | None,
        issuer: AssertionVerifier | None,
        hooks: Hooks,
        address: Callable[[Request], str] | None,
        max_fails_per_min: int,
        failures: RateLimiter | None = None,
    ) -> None:
        self.keys = {"admin": admin_key or "", "read": read_key or ""}
        for name, k in self.keys.items():
            if k and len(k) < MIN_KEY:
                raise ValueError(f"the {name} key is shorter than {MIN_KEY} characters")
        self.issuer, self.hooks = issuer, hooks
        if not (self.keys["read"] or self.keys["admin"] or issuer or hooks.authorize):
            raise ValueError(
                "set a read key or an admin key (or an authorize hook, or a trusted issuer)"
            )
        self.address = address or (
            lambda request: request.client.host if request.client else "unknown"
        )
        self.failures = failures or RateLimiter(max_fails_per_min, 60)
        self._warn_hook, self._warn_refused = Every(60), Every(60)

    async def role(self, request: Request) -> tuple[str | None, str | None]:
        """The caller's (access, via), worked out once per request.

        An issuer's token with a `jti` can only be checked once.
        """
        if _ROLE not in request.scope:
            request.scope[_ROLE] = await self._role(request)
        return request.scope[_ROLE]

    async def _role(self, request: Request) -> tuple[str | None, str | None]:
        """A telltale key wins; then a signed assertion; any other credential goes to the authorize hook."""
        m = request.headers.get("authorization") or ""
        # hashes are compared, so timing tells neither a key's length nor which key was close
        got = _sha((m[7:] if m[:7].lower() == "bearer " else "").strip())
        hit = None
        for name in ("admin", "read"):
            if (
                self.keys[name]
                and secrets.compare_digest(got, _sha(self.keys[name]))
                and hit is None
            ):
                hit = name
        if hit:
            return hit, "key"
        assertion = request.headers.get(ASSERTION_HEADER)
        if self.issuer is not None and assertion:
            claims = await run_in_threadpool(self.issuer.verify, assertion)
            return ("admin", "issuer") if claims and claims.get("role") == "admin" else (None, None)
        fn = self.hooks.authorize
        if not fn:
            return None, None
        try:
            res = (
                await fn(request)
                if inspect.iscoroutinefunction(fn)
                else await run_in_threadpool(fn, request)
            )
        except Exception as exc:  # a broken hook means "not authorized", never a 500
            if self._warn_hook():
                log.warning(
                    "telltale: authorize hook failed (%s: %s); treating as no access",
                    type(exc).__name__,
                    exc,
                )
            return None, None
        return (res, "app") if res in ("admin", "read") else (None, None)

    async def require_read(self, request: Request) -> tuple[str, str]:
        """Let a caller with any access through.

        A caller without access is handed back to the host (`Unmatched`), so it gets what the host answers for
        a path it does not have, and nothing tells it that telltale is here.

        Returns:
            The caller's (access, via).

        Raises:
            Unmatched: Without access, and for an address with too many refused calls (checked before any
                credential is looked at, so a right key is refused too until the minute ends).
        """
        addr = self.address(request)
        if self.failures.full(addr):
            raise Unmatched()
        access, via = await self.role(request)
        if not access:
            self.failures.allow(addr)
            if self._warn_refused():
                # never the credential
                log.warning("telltale: API call without valid credentials (from %s)", addr)
            raise Unmatched()
        return access, via

    async def require_write(self, request: Request) -> None:
        """Let a write through: admin access, a JSON body, and no cross-site request on a browser login.

        Raises:
            Unmatched: As `require_read`.
            HTTPException: 403 without admin access or from another site; 415 when the body is not JSON.
        """
        access, via = await self.require_read(request)
        if access != "admin":
            raise HTTPException(403, "this needs admin access")
        content_type = (request.headers.get("content-type") or "").split(";")[0].strip().lower()
        if content_type != "application/json":
            raise HTTPException(415, "send JSON (Content-Type: application/json)")
        origin = request.headers.get("origin")
        if (
            via != "key"
            and origin
            and urlsplit(origin).netloc.lower() != (request.headers.get("host") or "").lower()
        ):
            raise HTTPException(403, "this request comes from another site")

    async def is_signed_in_admin(self, request: Request) -> bool:
        """True only for an admin who is a person.

        That is someone signed in to the app itself, or an admin whose call a trusted issuer signed. Key
        holders, such as the reviewer or the CLI, never see who sent a note.
        """
        return (await self.role(request)) in (("admin", "app"), ("admin", "issuer"))
