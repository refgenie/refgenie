"""MCP helpers: the send_feedback tool and tool-call timing (SPEC 7)."""

import functools
import inspect
import time
from collections.abc import Callable
from typing import TYPE_CHECKING, Any

from .classify import ClientInfo, mcp_client
from .limits import (
    FEEDBACK_SIGN_IN,
    FEEDBACK_THANKS,
    FEEDBACK_TOO_MANY,
    FEEDBACK_UNAVAILABLE,
    RateLimited,
)
from .records import CATEGORIES

if TYPE_CHECKING:
    from .capture import Telltale

SEND_FEEDBACK_TOOL = {
    "name": "send_feedback",
    "description": (
        "Tell the maintainers about a problem, a missing feature, or a confusing result. "
        "Use this when a tool did not do what you needed."
    ),
    "inputSchema": {
        "type": "object",
        "properties": {
            "text": {
                "type": "string",
                "maxLength": 4000,
                "description": "What happened or what you need.",
            },
            "category": {"type": "string", "enum": list(CATEGORIES)},
            "context": {
                "type": "string",
                "maxLength": 1000,
                "description": "Which tool or query this is about (no secrets or personal data).",
            },
        },
        "required": ["text"],
    },
}


def handle_send_feedback(
    tt: "Telltale", args: dict[str, Any], client_info: dict[str, Any] | None = None
) -> dict[str, str]:
    """Handle a call of the send_feedback tool.

    The caller is checked first, as on the feedback route (SPEC 6.1): inside a request, by intake_hook
    or the sign-in; outside one, only with open_intake.

    Args:
        tt: The app's Telltale.
        args: The tool arguments: text, and optionally category and context.
        client_info: The MCP handshake's `clientInfo`, when known.

    Returns:
        {"id", "message"} for the MCP result, or {"error"} when the note was not taken.
    """
    if not tt.gate.may_write("feedback"):
        return {"error": FEEDBACK_SIGN_IN}
    text = str(args.get("text") or "").strip()
    if not text:
        return {"error": "text is required"}
    ctx = str(args.get("context") or "").strip()
    cat = args.get("category")
    try:
        f = tt.feedback(
            text + (f"\n\n[context] {ctx}" if ctx else ""),
            category=cat if cat in CATEGORIES else None,
            surface="mcp",
            client=mcp_client(client_info) or ClientInfo("agent", "unknown"),
        )
    except RateLimited:
        return {"error": FEEDBACK_TOO_MANY}
    if f is None:
        return {"error": FEEDBACK_UNAVAILABLE}
    return {"id": f.id, "message": FEEDBACK_THANKS}


def track_tool(tt: "Telltale", tool: str) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    """Decorator: time an MCP tool function (sync or async).

    Exceptions are recorded and re-raised. The function may return {"error": ...} dicts; those count as
    failures with code tool_error.

    Args:
        tt: The app's Telltale.
        tool: The tool's name.

    Returns:
        The decorator.
    """

    def deco(fn: Callable[..., Any]) -> Callable[..., Any]:
        def done(t0: float, result: Any = None, exc: Exception | None = None) -> None:
            ms = int((time.perf_counter() - t0) * 1000)
            if exc is not None:
                tt.mcp(tool, False, f"exception:{type(exc).__name__}", ms)
            elif isinstance(result, dict) and result.get("error"):
                tt.mcp(tool, False, "tool_error", ms)
            else:
                tt.mcp(tool, True, None, ms)

        if inspect.iscoroutinefunction(fn):

            @functools.wraps(fn)
            async def wrapper(*a: Any, **kw: Any) -> Any:
                t0 = time.perf_counter()
                try:
                    r = await fn(*a, **kw)
                except Exception as exc:
                    done(t0, exc=exc)
                    raise
                done(t0, r)
                return r
        else:

            @functools.wraps(fn)
            def wrapper(*a: Any, **kw: Any) -> Any:
                t0 = time.perf_counter()
                try:
                    r = fn(*a, **kw)
                except Exception as exc:
                    done(t0, exc=exc)
                    raise
                done(t0, r)
                return r

        return wrapper

    return deco
