"""Usage and feedback capture (telltale) for the refgenie server.

Server mode only. Off unless ``TELLTALE_DB_URL`` is set. Telltale keeps its
own tables, never in refgenie's catalog. Every helper here is a no-op when
telltale is off, so call sites need no guard.

refgenie has no sign-in, so it turns on telltale's open intake: anyone may
send feedback and browser error reports, within telltale's daily budgets.
``TELLTALE_OPEN_INTAKE=false`` closes it.
"""

import os
from contextvars import ContextVar

_tt = None

#: The MCP client behind the tool call being served, set by ``call_tool``.
current_mcp_client: ContextVar[dict | None] = ContextVar("current_mcp_client", default=None)

#: Paths that take a browser POST from another origin (CORS), nothing else.
_INTAKE_PATHS = ("/v4/feedback", "/v4/_telltale/client")
#: User-Agent prefixes of refgenie's own clients (the CLI and Python client send
#: ``refgenie/<version>``), filed as ``own_client``. telltale has no built-in list;
#: ``TELLTALE_OWN_CLIENTS`` replaces this one.
OWN_CLIENTS = ("refgenie/",)
#: Detail keys refgenie sends beyond telltale's own allowlist (others are dropped).
DETAIL_KEYS = ("path_depth", "mode")


def install(app) -> None:
    """Install telltale on a server-mode ``app`` when ``TELLTALE_DB_URL`` is set."""
    global _tt
    _tt = None
    if not os.environ.get("TELLTALE_DB_URL"):
        return
    from refgenie.server.vendor.telltale import Config, Telltale

    cfg = Config.from_env(app="refgenie", api_prefix="/v4")
    if not os.environ.get("TELLTALE_OWN_CLIENTS"):
        cfg.own_clients = OWN_CLIENTS
    if not os.environ.get("TELLTALE_OPEN_INTAKE"):
        cfg.open_intake = True
    cfg.extra_detail_keys = tuple(dict.fromkeys(cfg.extra_detail_keys + DETAIL_KEYS))
    tt = Telltale(cfg)
    if not tt.cfg.enabled:  # TELLTALE_ENABLED=false, or a database it cannot use (logged)
        return
    tt.install(app)
    app.add_middleware(_IntakePreflight)
    _tt = tt


def get():
    """The Telltale instance, or None when it is off."""
    return _tt


def takes_feedback() -> bool:
    """Whether this server takes notes and browser error reports (the ``feedback`` capability)."""
    return _tt is not None and _tt.cfg.open_intake


def dead_end(code: str, detail: dict | None = None, entity: tuple[str, str] | None = None) -> None:
    if _tt is not None:
        _tt.dead_end(code, detail=detail, entity=entity)


def server_error(code: str, detail: dict | None = None, entity: tuple[str, str] | None = None):
    if _tt is not None:
        _tt.event("server_error", code, detail=detail, entity=entity)


def guessed_endpoint(path: str) -> None:
    """An unmatched path asked by something that is not a browser."""
    if _tt is None:
        return
    from refgenie.server.vendor.telltale.context import current

    ctx = current()
    if ctx.live and ctx.client.type != "browser":
        _tt.dead_end("guessed_endpoint", detail={"path_depth": path.count("/")})


def mcp_client_info(context) -> dict | None:
    """``{"name", "version"}`` of the MCP client behind a tool call, if known."""
    try:
        info = context.request_context.session.client_params.client_info
        return {"name": info.name, "version": info.version}
    except Exception:
        return None


def mcp_call(tool: str, ok: bool, code: str | None, ms: int, client_info: dict | None) -> None:
    if _tt is not None:
        _tt.mcp(tool, ok, code, ms, client_info)


def mcp_dead_end(tool: str, code: str, detail: dict | None = None) -> None:
    """A tool call that succeeded but went nowhere (empty search, no assets)."""
    if _tt is not None:
        from refgenie.server.vendor.telltale.classify import mcp_client

        # The MCP client (agent), not the HTTP client that carried the call.
        _tt.event(
            "dead_end",
            code,
            surface="mcp",
            method="TOOL",
            route=f"mcp:{tool}",
            detail=detail,
            client=mcp_client(current_mcp_client.get()),
        )


def register_mcp_feedback(mcp_server, params: dict) -> None:
    """Add the ``send_feedback`` tool to the MCP server when it takes feedback."""
    if not takes_feedback():
        return
    from refgenie.server.vendor.telltale.mcp import SEND_FEEDBACK_TOOL, handle_send_feedback

    def send_feedback(text: str, category: str | None = None, context: str | None = None) -> dict:
        if _tt is None:
            return {"error": "Feedback is not enabled on this server."}
        args = {"text": text, "category": category, "context": context}
        return handle_send_feedback(_tt, args, current_mcp_client.get())

    mcp_server.tool(name="send_feedback", description=SEND_FEEDBACK_TOOL["description"])(
        send_feedback
    )
    params["send_feedback"] = ("text", "category", "context")


class _IntakePreflight:
    """Answer the CORS preflight of a browser POST to the two intake routes.

    The web UI at refgenie.org calls the API on another origin, and the
    app-wide CORS allows only GET, HEAD and OPTIONS, so it refuses the
    preflight of a POST. telltale does no CORS itself. The app-wide CORS still
    adds ``Access-Control-Allow-Origin`` to the POST's answer.
    """

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if (
            scope["type"] != "http"
            or scope["method"] != "OPTIONS"
            or scope["path"] not in _INTAKE_PATHS
            or not any(k == b"origin" for k, _ in scope["headers"])
        ):
            return await self.app(scope, receive, send)
        headers = [
            (b"access-control-allow-origin", b"*"),
            (b"access-control-allow-methods", b"POST, OPTIONS"),
            (b"access-control-allow-headers", b"*"),
            (b"access-control-max-age", b"600"),
        ]
        await send({"type": "http.response.start", "status": 204, "headers": headers})
        await send({"type": "http.response.body", "body": b""})
