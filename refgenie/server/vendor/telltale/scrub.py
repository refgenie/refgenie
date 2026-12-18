"""Scrubbing and pseudonyms (SPEC 5, and the feedback sender key of SPEC 2). Patterns are JS-portable."""

import hashlib
import hmac
import json
import re
from collections.abc import Container, Iterable
from datetime import datetime, timezone
from functools import lru_cache
from typing import Any


def _c(pattern: str) -> re.Pattern[str]:
    return re.compile(pattern, re.ASCII)


_ORDER = [
    ("[token]", _c(r"\bBearer\s+[A-Za-z0-9._~+/=-]+")),
    ("[token]", _c(r"\beyJ[A-Za-z0-9_-]{5,}\.[A-Za-z0-9_-]{5,}(?:\.[A-Za-z0-9_-]*)?")),
    ("\\1", _c(r"(https?://[^\s?#]+)[?#][^\s)\]>\"']*")),  # drop query and fragment
    ("[email]", _c(r"[A-Za-z0-9._%+-]{1,64}@[A-Za-z0-9-]{1,63}(?:\.[A-Za-z0-9-]{1,63})+")),
    (
        "[token]",
        _c(r"\b(?:ghp_|gho_|github_pat_|sk-|xox[a-z]-)[A-Za-z0-9_-]{10,}"),
    ),
    ("[path]", _c(r"(?<![\w.:/-])(?:/(?:home|Users|tmp)/[^\s'\"<>)]*|[A-Za-z]:\\[^\s'\"<>)]*)")),
    ("[id]", _c(r"\b[0-9a-fA-F]{32,}\b")),
    # base64-ish: needs a digit, an upper and a lower letter so slugs and paths survive
    (
        "[token]",
        _c(
            r"(?<![A-Za-z0-9+_=-])(?=[A-Za-z0-9+_=-]*\d)(?=[A-Za-z0-9+_=-]*[A-Z])"
            r"(?=[A-Za-z0-9+_=-]*[a-z])[A-Za-z0-9+_=-]{40,}"
        ),
    ),
    ("[ip]", _c(r"\b(?:[0-9a-fA-F]{1,4}:){7}[0-9a-fA-F]{1,4}\b")),
    (
        "[ip]",
        _c(
            r"(?<![\w:])(?:[0-9a-fA-F]{1,4}:){1,7}:(?:[0-9a-fA-F]{1,4}(?::[0-9a-fA-F]{1,4}){0,6})?(?![\w:])"
        ),
    ),
    ("[ip]", _c(r"(?<![\w:])::(?:[0-9a-fA-F]{1,4}:){0,6}[0-9a-fA-F]{1,4}(?![\w:])")),
    ("[ip]", _c(r"\b(?:\d{1,3}\.){3}\d{1,3}\b")),
    # phones, after IPs. Caught: a leading + with 8+ digits (+44 20 7946 0958, +14345551234), or the North
    # American shapes (434) 555-1234, 434-555-1234, 434.555.1234, 1-800-555-0199 (one separator, used twice).
    # Left alone on purpose: bare digit runs (4345551234 could be a Unix time, an id or a count), groups split
    # only by spaces (batch sizes "128 256 1024"), and anything touching letters or dot/dash-joined digits, so
    # dates, times, versions, ranges and hyphenated codes (AB-25-131, 0000-0002-1825-0097) survive.
    (
        "[phone]",
        _c(
            r"(?<![\w.+-])(?:\+(?=(?:[ .()-]*\d){8})\d{1,15}(?:[ .-]?\(\d{1,4}\)[ .-]?\d{1,6})?(?:[ .-]\d{1,6}){0,6}"
            r"|(?:1[ .-])?(?:\(\d{3}\)[ .-]?\d{3}[ .-]\d{4}|\d{3}([.-])\d{3}\1\d{4}))(?!\w|[.-]\d)"
        ),
    ),
]


@lru_cache(maxsize=64)
def _compile(p: str) -> re.Pattern[str]:
    return re.compile(p)


DEFAULT_CAP = 4096


def scrub(
    text: Any, extra: Iterable[str | re.Pattern[str]] = (), limit: int | None = None
) -> str | None:
    """Replace sensitive substrings with placeholders.

    The input is cut to max(2*limit, 256) characters (4096 without a limit) BEFORE any pattern runs
    (SPEC 5.1).

    Args:
        text: The text to scrub; None stays None.
        extra: The host's own patterns; what they match becomes `[id]`.
        limit: Cut the result to this many characters.

    Returns:
        The scrubbed text.
    """
    if text is None:
        return None
    text = str(text)
    text = text[: max(2 * limit, 256) if limit else DEFAULT_CAP]
    for repl, rx in _ORDER:
        text = rx.sub(repl, text)
    for p in extra:
        text = (_compile(p) if isinstance(p, str) else p).sub("[id]", text)
    return text[:limit] if limit else text


_QUOTED = re.compile(r"""(['"`])(?:(?!\1).){1,200}\1""")
_SLASHED = re.compile(r"\b[\w.-]+/[\w.-]+(?::[\w.-]+)?\b", re.ASCII)


def mask_values(text: str | None) -> str | None:
    """Hide user-supplied values inside event messages.

    Quoted strings and ns/name[:tag] tokens become [value]. Error messages often echo what the user
    asked for (e.g. a private project name); the reviewer needs the shape of the message, not the value.
    """
    if not text:
        return text
    return _SLASHED.sub("[value]", _QUOTED.sub("[value]", text))


def scrub_detail(
    detail: Any,
    allow: Container[str],
    extra: Iterable[str | re.Pattern[str]] = (),
    max_bytes: int = 2048,
) -> dict[str, Any]:
    """Keep only the allowlisted keys of a flat dict (first 20 keys looked at).

    Values may be str (cut to 200 before scrubbing), int, float, bool, null, or a list of at most 20
    strings; anything else is dropped.

    Args:
        detail: What the caller sent; anything but a dict gives {}.
        allow: The keys that may be kept.
        extra: The host's own scrub patterns.
        max_bytes: Keys are dropped from the end until the JSON is this small.

    Returns:
        The detail that is safe to store.
    """
    out = {}
    if not isinstance(detail, dict):
        return out
    for k, v in list(detail.items())[:20]:
        if k not in allow:
            continue
        if isinstance(v, str):
            out[k] = scrub(v[:200], extra, 200)
        elif isinstance(v, (bool, int, float)) or v is None:
            out[k] = v
        elif isinstance(v, (list, tuple)):
            out[k] = [scrub(x[:200], extra, 200) for x in list(v)[:20] if isinstance(x, str)]
    while len(json.dumps(out)) > max_bytes and out:
        out.popitem()
    return out


def actor_hash(secret: str, ident: Any, date: str | None = None) -> str:
    """A pseudonym for a caller: hmac_sha256(secret + utc_date, ident)[:12], so it rotates daily.

    Args:
        secret: The app's telltale secret.
        ident: Who the caller is (a user id or an address).
        date: The UTC date (YYYY-MM-DD); today when omitted.

    Returns:
        12 hex characters.
    """
    date = date or datetime.now(timezone.utc).strftime("%Y-%m-%d")
    return hmac.new((secret + date).encode(), str(ident).encode(), hashlib.sha256).hexdigest()[:12]


def sender_key(secret: str, ident: Any) -> str:
    """A feedback sender's stable pseudonym: hmac_sha256(secret, "sender:" + ident)[:16] (SPEC 2).

    Unlike `actor_hash` it does not rotate, so a signed-in sender's notes can be found again on any day.

    Args:
        secret: The app's telltale secret.
        ident: The user id `actor_hook` returned.

    Returns:
        16 hex characters.
    """
    return hmac.new(secret.encode(), f"sender:{ident}".encode(), hashlib.sha256).hexdigest()[:16]
