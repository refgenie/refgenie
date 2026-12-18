"""Standalone API: `telltale serve --db URL`."""

import argparse
import logging
import os
from collections.abc import Callable, Sequence
from types import SimpleNamespace
from typing import TYPE_CHECKING, Any

from ..config import MAX_AUTH_FAILS_PER_MIN, AppMeta, _bool, _list

if TYPE_CHECKING:
    from fastapi import FastAPI
    from starlette.requests import Request

    from ..stores.sql import SqlStore


def create_app(db_url: "str | SqlStore", *, base: str = "", **options: Any) -> "FastAPI":
    """A FastAPI app serving the telltale API.

    Args:
        db_url: The database URL, or a SqlStore. Built from a URL the app serves every app in the
            database (`?app=` picks one).
        base: The path prefix to serve under ("" = root).
        **options: create_router's: read_key, admin_key, apps (a list of AppMeta), console,
            authorize, ...

    Returns:
        The app.

    Raises:
        ValueError: If no credential is set, or a key is too short.
    """
    from fastapi import FastAPI

    from ..stores.sql import SqlStore
    from .router import create_router

    store = SqlStore(db_url) if isinstance(db_url, str) else db_url
    router = create_router(store, **options)
    app = FastAPI(title="telltale API", docs_url=None, redoc_url=None, openapi_url=None)
    app.include_router(router, prefix=base.rstrip("/"))
    try:
        store.init()
    except Exception as exc:  # the database may come up later; every request tries again
        logging.getLogger("telltale").warning("telltale: store not ready yet (%s)", exc)
    return app


def proxy_address(hops: int) -> Callable[["Request"], str]:
    """An `address` function for create_router, for an API behind reverse proxies.

    Args:
        hops: Trusted reverse proxies in front of the API; 0 means the socket peer.

    Returns:
        A function giving the caller's address as seen through the proxies (X-Forwarded-For, counted
        from the right, as in capture).
    """
    from ..context import client_ip

    cfg = SimpleNamespace(proxy_hops=int(hops), trust_cf=False)
    return lambda request: client_ip(request.scope, request.headers, cfg)


def apps_from_args(args: argparse.Namespace) -> list[AppMeta]:
    """One AppMeta per --app (or TELLTALE_APP), from the flags and their TELLTALE_* variables.

    Raises:
        SystemExit: If several --repo are given but not one per --app.
    """
    names = list(args.app) or (
        [os.environ["TELLTALE_APP"]] if os.environ.get("TELLTALE_APP") else []
    )
    repos = list(args.repo) or (
        [os.environ["TELLTALE_REPO"]] if os.environ.get("TELLTALE_REPO") else []
    )
    private = args.repo_private or _bool(os.environ.get("TELLTALE_REPO_PRIVATE", ""))
    pdata = args.private_data or _bool(os.environ.get("TELLTALE_PRIVATE_DATA", ""))
    if len(repos) > 1 and len(repos) != len(names):
        raise SystemExit("telltale serve: give one --repo per --app")

    def repo(i: int) -> str | None:
        return (repos[i] if len(repos) > 1 else repos[0]) if repos else None

    return [
        AppMeta(name, repo(i), bool(private), bool(pdata), args.env) for i, name in enumerate(names)
    ]


def main(argv: Sequence[str] | None = None) -> None:
    """Run `telltale serve`.

    Args:
        argv: The arguments after `serve` (default: the process's).
    """
    ap = argparse.ArgumentParser(
        prog="telltale serve", description="Serve the telltale API from a database."
    )
    ap.add_argument(
        "--db", default=os.environ.get("TELLTALE_DB_URL"), help="database URL (or TELLTALE_DB_URL)"
    )
    ap.add_argument("--app", action="append", default=[], help="app name (repeat for several)")
    ap.add_argument(
        "--repo", action="append", default=[], help="GitHub owner/name for the matching --app"
    )
    ap.add_argument("--repo-private", action="store_true", help="the repo is private")
    ap.add_argument("--private-data", action="store_true", help="the app holds private data")
    ap.add_argument("--env", help="environment label shown in /meta")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8000)
    ap.add_argument("--base", default="", help="path prefix, for example /telltale")
    ap.add_argument("--no-console", action="store_true", help="do not serve the console at /admin/")
    ap.add_argument(
        "--proxy-hops",
        type=int,
        default=int(os.environ.get("TELLTALE_PROXY_HOPS") or 0),
        help="trusted reverse proxies in front of this server (or TELLTALE_PROXY_HOPS); 0 = none",
    )
    args = ap.parse_args(argv)
    if not args.db:
        ap.error("--db (or TELLTALE_DB_URL) is required")
    read_key, admin_key = os.environ.get("TELLTALE_READ_KEY"), os.environ.get("TELLTALE_ADMIN_KEY")
    try:
        app = create_app(
            args.db,
            read_key=read_key,
            admin_key=admin_key,
            apps=apps_from_args(args),
            console=not args.no_console,
            base=args.base,
            address=proxy_address(args.proxy_hops),
            max_auth_fails_per_min=int(
                os.environ.get("TELLTALE_MAX_AUTH_FAILS_PER_MIN") or MAX_AUTH_FAILS_PER_MIN
            ),
            background_routes=_list(os.environ.get("TELLTALE_BACKGROUND_ROUTES", "")),
            retention_days=int(os.environ.get("TELLTALE_RETENTION_DAYS") or 90),
        )
    except ValueError as exc:
        ap.error(f"{exc} (set TELLTALE_READ_KEY and/or TELLTALE_ADMIN_KEY, 16 characters or more)")
    import uvicorn

    uvicorn.run(app, host=args.host, port=args.port)
