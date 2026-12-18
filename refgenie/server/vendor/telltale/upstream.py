"""Route names for calls an app makes to other services (SPEC 3.1): the app names the service and the path
template, and a value that could hold data is stored as `<upstream>` instead."""

import re
from typing import Any

from .records import METHODS

BAD = "<upstream>"
_SERVICE = re.compile(r"[a-z0-9][a-z0-9_.-]{0,39}")
# one segment of a template: a parameter ({name}, {name:path}, :name) or a fixed word of the route: lowercase
# letters, words joined by single - or _ (nih-awards, summary_tasks), a version (v1, v12) or .well-known. No
# other digits and no dots, so ids, years, short codes with a digit, hashes, UUIDs, emails and host names are
# refused. A slug of plain words cannot be told from a word: the app must pass a placeholder for any value.
_PARAM = re.compile(r"\{[a-z_][a-z0-9_]{0,29}(:path)?\}|:[a-z_][a-z0-9_]{0,29}")
_LITERAL = re.compile(r"[a-z]+(?:[-_][a-z]+)*|v[0-9]{1,2}|\.well-known")
MAX_LITERAL = 40
MAX_TEMPLATE = 200


def service_name(service: Any) -> str:
    """The service name as stored: itself when it is a short lowercase name, else `<upstream>`."""
    s = service if isinstance(service, str) else ""
    return s if _SERVICE.fullmatch(s) else BAD


def template_of(template: Any) -> str:
    """The path template as stored: itself when every segment is a parameter or a fixed word.

    Anything else (a query string, a full URL, a segment with an id, a digit or a dot in it) is `<upstream>`.
    """
    t = template if isinstance(template, str) else ""
    if not t.startswith("/") or len(t) > MAX_TEMPLATE:
        return BAD
    segments = t.split("/")[1:]
    if segments and segments[-1] == "":
        segments = segments[:-1]  # one trailing slash is allowed
    for s in segments:
        if _PARAM.fullmatch(s):
            continue
        if len(s) > MAX_LITERAL or not _LITERAL.fullmatch(s):
            return BAD
    return t


def route_of(service: Any, method: Any, template: Any) -> str:
    """The route an upstream call is stored under: `<service> <METHOD> <template>`."""
    m = str(method or "").upper()
    return f"{service_name(service)} {m if m in METHODS else 'OTHER'} {template_of(template)}"
