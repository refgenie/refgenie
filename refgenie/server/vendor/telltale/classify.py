"""Label each request by who sent it: browser, own client, agent, crawler or script (SPEC 4). First match
wins."""

import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import Any

AI_AGENTS = (
    "Claude-User",
    "claude-code",
    "ChatGPT-User",
    "OAI-SearchBot",
    "Perplexity-User",
    "anthropic-ai",
    "openai",
    "cursor",
    "windsurf",
    "copilot",
)
CRAWLERS = (
    "Googlebot",
    "bingbot",
    "GPTBot",
    "ClaudeBot",
    "CCBot",
    "Bytespider",
    "facebookexternalhit",
)
SCRIPTS = (
    "python-requests",
    "python-httpx",
    "aiohttp",
    "httr",
    "curl",
    "Wget",
    "node-fetch",
    "undici",
    "axios",
    "Go-http-client",
    "libcurl",
)
_VER = r"(?:/(?P<v>[0-9][^\s;)]*))?"


def _token(tok: str, strict: bool = True) -> re.Pattern[str]:
    guard = r"(?<![A-Za-z0-9_-])" if strict else ""
    return re.compile(guard + re.escape(tok.rstrip("/")) + _VER, re.I | re.A)


_AI = [(t.lower(), _token(t, strict=False)) for t in AI_AGENTS]  # substring: GitHubCopilotChat
_CRAWL = [(t.lower(), _token(t)) for t in CRAWLERS]
_GENERIC_BOT = re.compile(
    r"(?P<n>[A-Za-z0-9_.-]*(?:bot|spider|crawl)[A-Za-z0-9_.-]*)" + _VER, re.I | re.A
)
_SCRIPT = [(t.lower(), _token(t)) for t in SCRIPTS]
_R = re.compile(r"(?<![\w-])R \((?P<v>\d[^\s;)]*)", re.A)


@dataclass
class ClientInfo:
    """Who made a request: a type (browser, agent, crawler, script, own_client, unknown), a name, a version."""

    type: str
    name: str
    version: str | None = None

    def to_columns(self) -> dict[str, str | None]:
        """The client as its three database columns."""
        return {"client_type": self.type, "client_name": self.name, "client_version": self.version}

    @classmethod
    def from_columns(cls, row: Any) -> "ClientInfo":
        """The client stored in a database row."""
        return cls(row.client_type, row.client_name, row.client_version)


_SAFE = re.compile(r"[A-Za-z0-9._+-]{1,64}", re.A)


def _safe(value: Any) -> str | None:
    """A client name or version taken from a header, or None when it is not a short plain token."""
    return value if isinstance(value, str) and _SAFE.fullmatch(value) else None


def _split(value: str) -> tuple[str | None, str | None]:
    """'name/version' -> (name, version), each None unless it is a safe token."""
    name, _, ver = value.strip().partition("/")
    return _safe(name.strip().lower()), _safe(ver.strip())


def mcp_client(client_info: dict[str, Any] | None) -> ClientInfo | None:
    """The client named in an MCP initialize handshake as an agent.

    Args:
        client_info: The handshake's `clientInfo` ({name, version}), or None.

    Returns:
        An agent client, or None when the handshake names nobody.
    """
    name = _safe(re.sub(r"\s+", "-", str((client_info or {}).get("name") or "").strip().lower()))
    return ClientInfo("agent", name, _safe(str(client_info.get("version") or ""))) if name else None


def _origin(url: str | None) -> str | None:
    m = re.match(r"^(https?://[^/?#]+)", url or "", re.I)
    return m.group(1).lower() if m else None


def _first(table: list[tuple[str, re.Pattern[str]]], ua: str) -> tuple[str, str | None] | None:
    for name, rx in table:
        m = rx.search(ua)
        if m:
            return name, _safe(m.group("v"))
    return None


def classify(
    headers: Mapping[str, str],
    own_clients: Iterable[str] = (),
    allowed_origins: Iterable[str] = (),
) -> ClientInfo:
    """Work out who is calling from the request headers. First match wins.

    Names and versions that are not short plain tokens are ignored.

    Args:
        headers: The request headers, in any case.
        own_clients: User-agent prefixes of the host's own clients (none by default).
        allowed_origins: Origins of the host's own web pages.

    Returns:
        The client: a named client header, an own client, an AI agent, a crawler, a script, a browser,
        or unknown.
    """
    h = {k.lower(): v for k, v in headers.items()}
    ua = h.get("user-agent", "")
    for header in ("x-telltale-client", "x-client-name"):
        name, ver = _split(h.get(header) or "")
        if name == "web":
            return ClientInfo("browser", "web", ver)
        if name:
            return ClientInfo("agent" if _first(_AI, name) else "own_client", name, ver)
    for prefix in own_clients:
        if ua.startswith(prefix):
            name, ver = _split(ua.split()[0])
            if name:
                return ClientInfo("own_client", name, ver)
    ua = re.sub(r"https?://[^\s;)]*", "", ua)  # a bot's info URL must not make it an agent
    hit = _first(_AI, ua)
    if hit:
        return ClientInfo("agent", *hit)
    hit = _first(_CRAWL, ua)
    if hit:
        return ClientInfo("crawler", *hit)
    m = _GENERIC_BOT.search(ua)
    if m:
        return ClientInfo("crawler", m.group("n").lower()[:64], _safe(m.group("v")))
    hit = _first(_SCRIPT, ua)
    if hit:
        return ClientInfo("script", *hit)
    m = _R.search(ua)
    if m:
        return ClientInfo("script", "r", _safe(m.group("v")))
    if ua.startswith("Mozilla/"):
        allowed = {o.rstrip("/").lower() for o in allowed_origins}
        if allowed & {_origin(h.get("origin")), _origin(h.get("referer"))}:
            return ClientInfo("browser", "web", None)
        return ClientInfo("browser", "unknown-origin", None)
    return ClientInfo("unknown", "unknown", None)


def surface(client: ClientInfo, path: str = "", mcp_path: str = "/mcp") -> str:
    """The surface a request came through: "mcp", "ui", "cli" or "api".

    Args:
        client: The classified client.
        path: The request path.
        mcp_path: Where the host serves MCP; "" when it has none.

    Returns:
        The surface name.
    """
    if mcp_path and (path == mcp_path or path.startswith(mcp_path.rstrip("/") + "/")):
        return "mcp"
    if client.type == "browser":
        return "ui"
    if client.type == "own_client":
        return "cli"
    return "api"


# A probe path (SPEC 4.1; cases in spec/probe_cases.json).
PROBE_PATH = re.compile(
    r"/(robots\.txt|sitemap[\w-]*\.xml|favicon\.ico|apple-touch-icon[\w.-]*\.png|ads\.txt|security\.txt|humans\.txt|browserconfig\.xml)$"
    r"|^/(wp-|wordpress(/|$)|\.(?!well-known(/|$))|(phpmyadmin|pma|adminer|cgi-bin|actuator|solr|owa|autodiscover|hnap1|boaform|_ignition|telescope|server-status)(/|$))"
    r"|\.(php|aspx?|jsp|cgi)$",
    re.IGNORECASE,
)
