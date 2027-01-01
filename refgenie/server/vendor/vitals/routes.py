"""The two health routes for a FastAPI app.

    from vitals.database import database_check
    from vitals.routes import Health

    health = Health()
    health.add_ready("database", database_check(engine))
    app.include_router(health.router())
    # later, e.g. once a scheduler starts:
    health.add_ready("scheduler", scheduler.is_running)

``GET /health/live``: the process is up. It runs only the live checks, which
must read in-process state and never touch the database, the network or a
lock held across I/O. With none it answers UP. Its handler is ``async`` so a
full thread pool cannot starve it.

``GET /health/ready``: the app can do its work. It runs the ready checks
(the database, and anything else the app cannot run without).

A check is a callable with no arguments returning a truthy value for UP. It
may be ``async``. A check that raises or returns falsy is DOWN, and so is one
that runs past its timeout. The one exception to the timeout is a sync live
check: it is called directly on the event loop, so it must be instant. A sync
ready check runs in this module's own two threads, apart from the app's pool.
Why a check is DOWN goes to the log, never into the reply. Replies carry only
each check's name and status, with no ``data``, and ``Cache-Control:
no-store``.
"""

import asyncio
import inspect
import logging
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Any

from fastapi import APIRouter
from fastapi.responses import JSONResponse

logger: logging.Logger = logging.getLogger("vitals")

UP: str = "UP"
DOWN: str = "DOWN"
_NO_STORE: dict[str, str] = {"Cache-Control": "no-store"}

# Ready checks get their own threads: a busy app pool must not make the app
# look down, and a hung database call ties up at most these two.
_executor: ThreadPoolExecutor = ThreadPoolExecutor(max_workers=2, thread_name_prefix="vitals")


@dataclass(frozen=True)
class _Check:
    name: str
    fn: Callable[[], Any]
    timeout: float


class Health:
    """Holds an app's health checks and builds the router that serves them.

    Checks can be added before or after ``router()`` is called.

    Args:
        timeout: Seconds each check may take unless it sets its own.
    """

    def __init__(self, *, timeout: float = 2.0) -> None:
        self.timeout = timeout
        self.live: list[_Check] = []
        self.ready: list[_Check] = []

    def add_live(self, name: str, fn: Callable[[], Any], *, timeout: float | None = None) -> None:
        """Add a check to ``/health/live``.

        A live check reads only in-process state. A sync one is called on the
        event loop with no timeout, so it must be instant.

        Args:
            name: The check's name in the reply.
            fn: Returns a truthy value when UP; may be ``async``.
            timeout: Seconds an ``async`` check may take, instead of the default.
        """
        self.live.append(self._check(name, fn, timeout))

    def add_ready(self, name: str, fn: Callable[[], Any], *, timeout: float | None = None) -> None:
        """Add a check to ``/health/ready``.

        Args:
            name: The check's name in the reply.
            fn: Returns a truthy value when UP; may be ``async``. A sync one
                runs in this module's own threads.
            timeout: Seconds this check may take, instead of the default.
        """
        self.ready.append(self._check(name, fn, timeout))

    def _check(self, name: str, fn: Callable[[], Any], timeout: float | None) -> _Check:
        return _Check(name, fn, self.timeout if timeout is None else timeout)

    def router(self) -> APIRouter:
        """Build the router for ``/health/live`` and ``/health/ready``.

        Returns:
            A router to pass to ``app.include_router``. The routes stay out of
            the OpenAPI schema.
        """
        router = APIRouter(tags=["health"])

        @router.get("/health/live", include_in_schema=False)
        async def health_live() -> JSONResponse:
            return await _respond(self.live, in_thread=False)

        @router.get("/health/ready", include_in_schema=False)
        async def health_ready() -> JSONResponse:
            return await _respond(self.ready, in_thread=True)

        return router


async def _respond(checks: list[_Check], *, in_thread: bool) -> JSONResponse:
    """Run checks one by one and build the health reply.

    Args:
        checks: The live or the ready checks.
        in_thread: Whether a sync check runs in this module's threads.

    Returns:
        200 when every check is UP, 503 when any is DOWN, and 500 when the
        checks could not be run at all.
    """
    try:
        results = [await _run(c, in_thread) for c in list(checks)]
    except Exception:  # a fault here, not in a check: the answer is unknown
        logger.exception("health: could not run the checks")
        return JSONResponse({"status": DOWN, "checks": []}, status_code=500, headers=_NO_STORE)
    ok = all(status == UP for _, status in results)
    body = {
        "status": UP if ok else DOWN,
        "checks": [{"name": name, "status": status} for name, status in results],
    }
    return JSONResponse(body, status_code=200 if ok else 503, headers=_NO_STORE)


async def _run(check: _Check, in_thread: bool) -> tuple[str, str]:
    """Run one check within its timeout.

    Args:
        check: The check to run.
        in_thread: Whether a sync check runs in this module's threads.

    Returns:
        The check's name and ``UP`` or ``DOWN``. Why it is DOWN goes to the log.
    """
    loop = asyncio.get_running_loop()
    deadline = loop.time() + check.timeout
    try:
        if inspect.iscoroutinefunction(check.fn):
            result = await asyncio.wait_for(check.fn(), check.timeout)
        elif in_thread:
            result = await asyncio.wait_for(
                loop.run_in_executor(_executor, check.fn), check.timeout
            )
        else:
            result = check.fn()
        # A sync callable may return a coroutine (``lambda: ping(db)``): an
        # unawaited coroutine is truthy, so await it, within the same timeout.
        if inspect.isawaitable(result):
            result = await asyncio.wait_for(result, max(deadline - loop.time(), 0))
    except asyncio.TimeoutError:
        logger.warning("health: %s took longer than %ss", check.name, check.timeout)
        return check.name, DOWN
    except Exception as exc:
        logger.warning("health: %s failed: %s: %s", check.name, type(exc).__name__, exc)
        return check.name, DOWN
    if not result:
        logger.warning("health: %s is down", check.name)
    return check.name, UP if result else DOWN


__all__: list[str] = ["DOWN", "UP", "Health"]
