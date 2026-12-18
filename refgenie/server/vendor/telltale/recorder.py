"""Turns a request into records (SPEC 3.1): its rollup row, and an event when it failed or was slow.

Called by the middleware and the exception handlers that `Telltale.install` adds (capture.py).
"""

from typing import TYPE_CHECKING, Any

from starlette.exceptions import HTTPException as StarletteHTTPException

from .classify import PROBE_PATH
from .context import CATCH_ALL, _Ctx, current
from .records import Rollup

if TYPE_CHECKING:
    from fastapi.exceptions import RequestValidationError

    from .capture import Telltale


def exception_facts(exc: BaseException) -> dict[str, Any]:
    """What an error event keeps of an exception: its class and the frame it was raised in, never its message."""
    tb = exc.__traceback__
    while tb and tb.tb_next:
        tb = tb.tb_next
    frame = (
        f"{tb.tb_frame.f_globals.get('__name__', '?')}:{tb.tb_frame.f_code.co_name}" if tb else None
    )
    return {"exception_type": type(exc).__name__, "top_frame": frame}


class RequestRecorder:
    """Records the requests of one Telltale."""

    def __init__(self, tt: "Telltale") -> None:
        self.tt = tt

    def _is_probe(self, ctx: _Ctx, status: int) -> bool:
        """A 4xx from a signed-out caller on a catch-all route, for a path scanners ask for (SPEC 4.1)."""
        return (
            400 <= status < 500
            and ctx.route in CATCH_ALL
            and PROBE_PATH.search(ctx.scope.get("path", "")) is not None
            and not ctx.authenticated  # last: it may call the app's hook
        )

    def http_exception(self, exc: StarletteHTTPException) -> None:
        """Record an HTTPException the app raised, unless it is a probe."""
        ctx = current()
        if not ctx.live or self._is_probe(ctx, exc.status_code):
            return
        s = exc.status_code
        msg = exc.detail if isinstance(exc.detail, str) else None
        self.tt.event(
            "server_error" if s >= 500 else "request_error",
            f"http_{s}",
            status=s,
            message=msg,
            detail=ctx.error_detail(),
        )
        ctx.recorded = True

    def validation_error(self, exc: "RequestValidationError") -> None:
        """Record a request FastAPI refused as invalid (422), with the names of the fields only."""
        ctx = current()
        if not ctx.live:
            return
        names = []
        for err in exc.errors():
            loc = [str(x) for x in err.get("loc", ())][1:] or [str(x) for x in err.get("loc", ())]
            names.append(".".join(loc))
        self.tt.event(
            "request_error",
            "http_422",
            status=422,
            message="validation failed",
            detail=ctx.error_detail(field_names=names),
        )
        ctx.recorded = True

    def unhandled(self, ctx: _Ctx, exc: BaseException, ms: int) -> None:
        """Record an exception the app did not handle.

        Args:
            ctx: The request.
            exc: The exception.
            ms: Time from the request's start to its answer, or to the exception when there was none.
        """
        facts = exception_facts(exc)
        self.tt.event(
            "server_error",
            f"exception:{facts['exception_type']}",
            status=500,
            duration_ms=ms,
            message="Internal Server Error",
            detail=ctx.error_detail(**facts),
        )
        ctx.recorded = True

    def request(self, ctx: _Ctx, ms: int) -> None:
        """Record a finished request (status `ctx.status`): always the rollup; an event when it failed or was slow.

        Args:
            ctx: The request.
            ms: Time from the request's start to the start of its answer (status and headers).
        """
        status = ctx.status
        probe = self._is_probe(ctx, status)
        self.tt.buffer.add_rollup(
            self.tt.limits.rollup(
                Rollup.of(
                    self.tt.cfg.app,
                    method=ctx.method,
                    route="<probe>" if probe else ctx.route,
                    status=status,
                    surface=ctx.surface,
                    client_type=ctx.client.type,
                    ms=ms,
                    error=(status >= 400 and not probe) or ctx.dead_ends > 0,
                )
            )
        )
        if status >= 400 and not ctx.recorded and not probe:
            noted = ctx.error or {}  # tt.note_error
            self.tt.event(
                "server_error" if status >= 500 else "request_error",
                f"exception:{noted['exception_type']}"
                if noted and status >= 500
                else f"http_{status}",
                status=status,
                duration_ms=ms,
                detail=ctx.error_detail(**noted),
            )
        if ms >= self.tt.cfg.slow_ms:
            self.tt.event(
                "slow_request",
                "slow_request",
                status=status,
                duration_ms=ms,
                detail=ctx.error_detail(**ctx.cause_detail()),
            )
