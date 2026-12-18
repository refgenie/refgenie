"""Configuration, read from TELLTALE_* environment variables."""

import os
import secrets
from collections.abc import Callable
from dataclasses import asdict, dataclass, field, fields
from typing import Any

# the one default; Config, create_router and `telltale serve` all use it
MAX_AUTH_FAILS_PER_MIN: int = 20


def _bool(v: Any) -> bool:
    return str(v).strip().lower() in ("1", "true", "yes", "on")


def _list(v: str, sep: str = ",") -> tuple[str, ...]:
    return tuple(x.strip() for x in v.split(sep) if x.strip())


@dataclass
class AppMeta:
    """What the API's /meta says about one app."""

    app: str
    repo: str | None = None  # owner/name of the app's GitHub repo
    repo_private: bool = False
    private_data: bool = False
    env: str | None = None

    def to_dict(self) -> dict[str, Any]:
        """The app as /meta returns it."""
        return {
            **asdict(self),
            "repo": self.repo or None,
            "repo_private": bool(self.repo_private),
            "private_data": bool(self.private_data),
        }


@dataclass
class Hooks:
    """The host's hooks, all optional.

    A Telltale owns one and shares it, so a hook set at any time is used.
    """

    actor: Callable | None = None  # request -> user id | None
    classify: Callable | None = None  # request -> ClientInfo | None
    # request -> "admin" | "read" | None, sync or async: the app's own login for the API
    authorize: Callable | None = None
    # request -> "Name <email>" | None: who a signed-in user is, stored with their feedback
    sender: Callable | None = None
    # (entity_type, entity_id) -> label | None, for the API's group detail
    entity_resolver: Callable | None = None
    # (request, kind) -> bool, kind "feedback" or "client": who may send feedback and browser error
    # reports. Without it, only a signed-in caller (actor_hook returned an id) may.
    intake: Callable | None = None


@dataclass
class Config:
    """Every telltale setting. `from_env` reads them from TELLTALE_* environment variables."""

    app: str
    api_prefix: str = ""
    enabled: bool = True
    db_url: str = ""
    schema: str = "telltale"
    read_key: str = ""  # read-only API key (min 16 characters)
    admin_key: str = ""  # full API key (min 16 characters)
    repo: str = ""  # owner/name of the app's GitHub repo (console "Open issue")
    repo_private: bool = False
    secret: str = field(default_factory=lambda: secrets.token_hex(16))
    env: str = "local"
    release: str = ""
    slow_ms: int = 3000
    flush_seconds: float = 5
    buffer_max: int = 10000
    proxy_hops: int = 0  # trusted reverse proxies in front of the app (0 = socket peer)
    trust_cf: bool = False  # honour CF-Connecting-IP (only behind Cloudflare)
    # stored events per fingerprint per minute; the rest are counted
    max_events_per_fp_min: int = 60
    # stored events of each kind per app per day, plus a fifth of it for signed-out callers together; past it
    # only a fingerprint's first of the day (SPEC 3.1)
    max_events_per_day: int = 5000
    # feedback notes per app per day, of which signed-out senders together get a fifth; then 429 (SPEC 6)
    max_feedback_per_day: int = 200
    # distinct rollup rows per app per minute; past it requests are counted in an `<overflow>` row
    max_rollup_keys_per_min: int = 500
    # refused API calls per address per minute; past that the answer is 429
    max_auth_fails_per_min: int = MAX_AUTH_FAILS_PER_MIN
    # daily prune: old events, rollups and untouched groups; feedback notes and their pictures are never deleted
    retention_days: int = 90
    # hour rows (usage over time) are pruned after this many days; 0 keeps them forever
    archive_days: int = 0
    # "METHOD route" of polls and other traffic that is not use; /usage leaves them out unless asked (SPEC 7)
    background_routes: tuple = ()
    private_data: bool = False
    # False: drop the contact a signed-out sender typed
    anon_contact: bool = True
    # True: anyone may send feedback and browser error reports, signed in or not (SPEC 6.1)
    open_intake: bool = False
    # True serves the standalone console at {api}/_telltale/admin/; off, nothing there tells anyone the app runs telltale
    console: bool = False
    images: bool = False  # images.py: True takes one picture with each feedback note (SPEC 11)
    images_max_mb: float = 500  # images.py: past this, an app's oldest pictures are deleted
    # e.g. https://issuer.example.org: accept its signed X-Telltale-Assertion (api/assertion.py)
    trusted_issuer: str = ""
    own_clients: tuple = ()  # User-Agent prefixes of the app's own clients, e.g. "myapp-cli/"
    allowed_origins: tuple = ()
    mcp_path: str = "/mcp"
    extra_scrub_patterns: tuple = ()  # regexes; separate with ';;' in the env var
    extra_detail_keys: tuple = ()  # app-registered detail keys (add to the allowlist)

    def check(self) -> None:
        """Refuse settings that contradict each other.

        Raises:
            ValueError: If archive_days is set but shorter than retention_days.
        """
        if self.archive_days and self.archive_days < self.retention_days:
            raise ValueError(
                "telltale: TELLTALE_ARCHIVE_DAYS must be 0 or at least TELLTALE_RETENTION_DAYS"
            )

    def app_meta(self) -> AppMeta:
        """What the API's /meta says about this app."""
        return AppMeta(self.app, self.repo or None, self.repo_private, self.private_data, self.env)

    @classmethod
    def from_env(cls, app: str, api_prefix: str = "", **overrides: Any) -> "Config":
        """Build the configuration from TELLTALE_* environment variables.

        Args:
            app: The app's telltale name.
            api_prefix: The path the host's API is served under, for example "/api/v1".
            **overrides: Settings that win over the environment.

        Returns:
            The configuration.

        Raises:
            TypeError: If an override names no setting.
        """
        e = os.environ.get
        c = cls(app=app, api_prefix=api_prefix.rstrip("/"))
        casts = {bool: _bool, int: int, float: float, str: str}
        for f in fields(cls):
            if f.name in ("app", "api_prefix"):
                continue
            raw = e("TELLTALE_" + f.name.upper())
            if raw is None or raw == "":
                continue
            if isinstance(getattr(c, f.name), tuple):
                setattr(c, f.name, _list(raw, ";;" if f.name == "extra_scrub_patterns" else ","))
            else:
                setattr(c, f.name, casts[type(getattr(c, f.name))](raw))
        for k, v in overrides.items():
            if not hasattr(c, k):
                raise TypeError(f"unknown telltale option: {k}")
            setattr(c, k, v)
        return c
