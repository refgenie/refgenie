"""Optional: one picture (a screenshot) attached to a feedback note (SPEC 11). Off unless TELLTALE_IMAGES=true.

The whole feature lives here. The rest of the package calls it at a few places marked `# images.py`
(config.py, intake.py, capture.py, api/router.py); to remove the feature, delete this file and those
lines.

A note carries its picture as `image` in the JSON body of POST {api}/feedback: a data URL or bare base64 of a
PNG, JPEG or WebP of at most 2 MB. It is kept in its own table, which this module creates on first use (it is not
one of the schema migrations). Past TELLTALE_IMAGES_MAX_MB (default 500) per app, the oldest pictures are deleted;
their notes stay. Nothing else deletes a picture: notes are never pruned. Only an admin who is a person (app login
or trusted issuer) may read it back, so the reviewer and the CLI, which use keys, never get it.
"""

import base64
import binascii
import logging
import weakref
from datetime import datetime, timezone
from typing import TYPE_CHECKING, Any

import sqlalchemy as sa
from fastapi import APIRouter, Depends, HTTPException, Request, Response
from sqlalchemy.dialects.mysql import MEDIUMBLOB
from starlette.concurrency import run_in_threadpool

from .limits import Every

if TYPE_CHECKING:
    from .api.auth import Authorizer
    from .config import Config
    from .stores.sql import SqlStore

log = logging.getLogger("telltale")
MAX_BYTES = 2 * 1024 * 1024
BODY_EXTRA = MAX_BYTES * 4 // 3 + 1024  # base64 of a full picture, plus its data: prefix
# the answer is a picture and nothing else: no sniffing, no scripts, kept in no cache
HEADERS = {
    "X-Content-Type-Options": "nosniff",
    "Content-Security-Policy": "default-src 'none'",
    "Cache-Control": "private, no-store",
}
_tables: "weakref.WeakKeyDictionary[SqlStore, sa.Table]" = weakref.WeakKeyDictionary()
_warn = Every(60)


def sniff(data: bytes) -> str | None:
    """The picture's type from its first bytes: image/png, image/jpeg or image/webp; None for anything else."""
    if data.startswith(b"\x89PNG\r\n\x1a\n"):
        return "image/png"
    if data.startswith(b"\xff\xd8\xff"):
        return "image/jpeg"
    if data[:4] == b"RIFF" and data[8:12] == b"WEBP":
        return "image/webp"
    return None


def body_limit(cfg: "Config", path: str, base: int) -> int:
    """The body cap for an intake POST: room for a picture on the feedback route when the feature is on."""
    return base + BODY_EXTRA if cfg.images and path.endswith("/feedback") else base


def take(cfg: "Config", data: Any) -> tuple[bytes, str] | None:
    """Take the picture out of a feedback body.

    Args:
        cfg: The app's settings; with images off the field is dropped and ignored.
        data: The parsed JSON body; its `image` key is removed.

    Returns:
        (bytes, type), or None when there is no picture or the feature is off.

    Raises:
        HTTPException: 413 over 2 MB; 422 when it is not base64 of a PNG, JPEG or WebP.
    """
    raw = data.pop("image", None) if isinstance(data, dict) else None
    if raw is None or raw == "" or not cfg.images:
        return None
    if not isinstance(raw, str):
        raise HTTPException(422, "image must be a data URL or base64 text")
    if raw.startswith("data:"):
        raw = raw.partition(",")[2]
    if len(raw) > BODY_EXTRA:
        raise HTTPException(413, "the image is limited to 2 MB")
    try:
        blob = base64.b64decode(raw, validate=True)
    except (ValueError, binascii.Error):
        raise HTTPException(422, "image must be a data URL or base64 text")
    if len(blob) > MAX_BYTES:
        raise HTTPException(413, "the image is limited to 2 MB")
    mime = sniff(blob)
    if not mime:
        raise HTTPException(422, "image must be a PNG, JPEG or WebP picture")
    return blob, mime


def table(store: "SqlStore") -> sa.Table:
    """The picture table of a store, created the first time it is needed."""
    t = _tables.get(store)
    if t is None:
        md = sa.MetaData(schema=store.md.schema)
        t = sa.Table(
            ("" if store.dialect == "postgresql" else "telltale_") + "feedback_image",
            md,
            sa.Column("feedback_id", sa.String(36), primary_key=True),
            sa.Column("app", sa.String(64), nullable=False),
            sa.Column("ts", sa.String(32), nullable=False),
            sa.Column("mime", sa.String(16), nullable=False),
            sa.Column("size", sa.Integer, nullable=False),
            sa.Column("data", sa.LargeBinary().with_variant(MEDIUMBLOB(), "mysql"), nullable=False),
        )
        with store.conn() as c:
            t.create(c, checkfirst=True)
        _tables[store] = t
    return t


def _write(store: "SqlStore", cfg: "Config", feedback_id: str, image: tuple[bytes, str]) -> None:
    blob, mime = image
    try:
        t = table(store)
        with store.conn() as c:
            c.execute(
                t.insert().values(
                    feedback_id=feedback_id,
                    app=cfg.app,
                    ts=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
                    mime=mime,
                    size=len(blob),
                    data=blob,
                )
            )
            _trim(c, t, cfg.app, feedback_id, cfg.images_max_mb * 1024 * 1024)
    except Exception as exc:  # the note is kept; only its picture is lost
        if _warn():
            log.warning("telltale: feedback image not saved (%s: %s)", type(exc).__name__, exc)


def _trim(c: sa.Connection, t: sa.Table, app: str, keep: str, cap: float) -> None:
    """Delete the app's oldest pictures (never `keep`, the one just saved) until the rest fit under `cap` bytes."""
    rows = c.execute(
        sa.select(t.c.feedback_id, t.c.size)
        .where(t.c.app == app, t.c.feedback_id != keep)
        .order_by(t.c.ts)
    ).all()
    total = c.execute(sa.select(sa.func.sum(t.c.size)).where(t.c.app == app)).scalar() or 0
    drop = []
    for fid, size in rows:
        if total <= cap:
            break
        drop.append(fid)
        total -= size
    if drop:
        c.execute(t.delete().where(t.c.feedback_id.in_(drop)))


async def save(
    store: "SqlStore", cfg: "Config", feedback_id: str, image: tuple[bytes, str] | None
) -> None:
    """Store a note's picture, straight to its table (never through the buffer). Never raises."""
    if image:
        await run_in_threadpool(_write, store, cfg, feedback_id, image)


def _read(store: "SqlStore", feedback_id: str, app: str, with_data: bool) -> sa.Row | None:
    t = table(store)
    cols = [t.c.mime, t.c.size] + ([t.c.data] if with_data else [])
    with store.conn() as c:
        return c.execute(
            sa.select(*cols).where(t.c.feedback_id == feedback_id, t.c.app == app)
        ).first()


def add_routes(r: APIRouter, store: "SqlStore", auth: "Authorizer", app_of: Any) -> None:
    """Add GET and HEAD {api}/_telltale/feedback/{id}/image to the API router (create_router calls this)."""

    # no return annotation on purpose: FastAPI would take one as the response model
    @r.api_route(
        "/feedback/{id}/image",
        methods=["GET", "HEAD"],
        dependencies=[Depends(auth.require_read)],
    )
    async def feedback_image(id: str, request: Request, app: str = Depends(app_of)):
        # Whether a note has a picture is no secret (404 or not). The picture follows the rule for a note's
        # contact: an admin who is a person, never a key holder (the reviewer, the CLI).
        person = await auth.is_signed_in_admin(request)
        get = person and request.method == "GET"
        row = await run_in_threadpool(_read, store, id, app, get)
        if row is None:
            raise HTTPException(404, "no picture for this note")
        if not person:
            raise HTTPException(403, "only an admin signed in to the app may see pictures")
        return Response(row.data if get else b"", media_type=row.mime, headers=HEADERS)
