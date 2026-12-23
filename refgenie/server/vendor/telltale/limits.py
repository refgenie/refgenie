"""In-memory limits (SPEC 3.1, 6): a sliding-window rate limiter, a daily counter, and the limits one Telltale applies."""

import re
import threading
import time
from collections import OrderedDict, deque
from dataclasses import replace
from typing import TYPE_CHECKING, Any

from .records import minute_of, now_iso

if TYPE_CHECKING:
    from .context import _Ctx
    from .records import Rollup

MAX_KEYS: int = 10000
# what a feedback sender is told (the intake route and the MCP tool)
FEEDBACK_THANKS: str = "Thanks, we read every note."
FEEDBACK_TOO_MANY: str = "Too many feedback notes; please try again later."
FEEDBACK_UNAVAILABLE: str = "Feedback is unavailable right now."
# what the MCP tool tells a caller who may not send (SPEC 6.1): plain words that name nothing of telltale
FEEDBACK_SIGN_IN: str = "Sign in to send feedback."
MAX_CLIENT_CODES: int = 100  # distinct browser-supplied codes per process day
# distinct (code, route, exception_type, top_frame) from the client route per process day
MAX_CLIENT_SHAPES: int = 200
NEW_CODES_PER_CALLER_DAY: int = 5  # new browser codes one caller may introduce a day
NEW_SHAPES_PER_CALLER_DAY: int = 10  # new browser shapes one caller may introduce a day
# signed-out callers together get a fifth of each per-app budget, and of the day's new codes and shapes
ANON_SHARE: int = 5
_CODE_RE: re.Pattern[str] = re.compile(r"[a-z][a-z0-9_:.-]{0,47}")
CLIENT_EVENTS_PER_CALLER_MIN: int = 60  # browser events one caller may send a minute
EVENTS_PER_CALLER_DAY: int = 500  # stored events of all kinds one caller may cause a day
FEEDBACK_PER_CALLER_DAY: int = 20  # feedback notes one caller may send a day
MAX_SEEN: int = 50000  # fingerprints remembered per process day for the first-of-the-day rule
ROLLUP_OVERFLOW: str = "<overflow>"  # the route of requests past the rollup key cap


class RateLimiter:
    """`limit` hits per `window` seconds per key. At most `max_keys` keys are tracked (oldest evicted)."""

    def __init__(self, limit: int, window: float, max_keys: int = MAX_KEYS) -> None:
        self.limit, self.window, self.max_keys = limit, window, max_keys
        self.hits = OrderedDict()
        self._lock = threading.Lock()

    def allow(self, key: str | None = "*", n: int = 1) -> bool:
        """Take `n` hits for `key`, or none of them when that would pass the limit.

        Returns:
            True when the hits were taken.
        """
        now = time.monotonic()
        with self._lock:
            q = self.hits.get(key)
            if q is None:
                if len(self.hits) >= self.max_keys:
                    for k in [
                        k for k, v in self.hits.items() if not v or now - v[-1] > self.window
                    ]:
                        del self.hits[k]
                    while len(self.hits) >= self.max_keys:
                        self.hits.popitem(last=False)
                q = self.hits[key] = deque()
            else:
                self.hits.move_to_end(key)
            while q and now - q[0] > self.window:
                q.popleft()
            if len(q) + n > self.limit:
                return False
            q.extend([now] * n)
            return True

    def full(self, key: str | None = "*") -> bool:
        """True when `key` has used up its limit for the current window. Takes no hit."""
        now = time.monotonic()
        with self._lock:
            q = self.hits.get(key)
            return q is not None and sum(1 for t in q if now - t <= self.window) >= self.limit


class DailyLimiter:
    """`limit` hits per key per UTC day. At most `max_keys` keys are tracked (oldest evicted)."""

    def __init__(self, limit: int, max_keys: int = MAX_KEYS) -> None:
        self.limit, self.max_keys = limit, max_keys
        self.day, self.counts = "", OrderedDict()
        self._lock = threading.Lock()

    def _today(self) -> None:
        day = now_iso()[:10]
        if day != self.day:
            self.day, self.counts = day, OrderedDict()

    def allow(self, key: str | None = "*", n: int = 1) -> bool:
        """Take `n` hits for `key`, or none of them when that would pass today's limit.

        Returns:
            True when the hits were taken.
        """
        with self._lock:
            self._today()
            got = self.counts.get(key, 0)
            if got + n > self.limit:
                return False
            self.counts[key] = got + n
            self.counts.move_to_end(key)
            while len(self.counts) > self.max_keys:
                self.counts.popitem(last=False)
            return True

    def full(self, key: str | None = "*") -> bool:
        """True when `key` has used up today's limit. Takes no hit."""
        with self._lock:
            self._today()
            return self.counts.get(key, 0) >= self.limit


class RateLimited(Exception):
    """Raised by Telltale.feedback when a limit is hit; the intake route maps it to 429."""


class Every:
    """True at most once per `seconds`: for warnings that must not flood the log."""

    def __init__(self, seconds: float = 60) -> None:
        self.seconds, self._last = seconds, None

    def __call__(self) -> bool:
        """True when `seconds` have passed since the last True."""
        now = time.monotonic()
        if self._last is not None and now - self._last < self.seconds:
            return False
        self._last = now
        return True


def anon_share(budget: int) -> int:
    """The part of a per-app budget that signed-out callers share: a fifth, at least 1."""
    return max(1, budget // ANON_SHARE)


class NewToday:
    """New values of one browser-supplied kind (codes, or shapes) that may be stored today.

    A value known today is always allowed. A new one needs room in the process (`cap`), with its caller
    (`per_caller`) and, for a signed-out caller, in the fifth of `cap` that signed-out callers share. Not
    thread-safe: Limits calls it under its own lock and empties `known` each day.
    """

    def __init__(self, cap: int, per_caller: int) -> None:
        self.cap = cap
        self.known: set[Any] = set()
        self.per_caller = DailyLimiter(per_caller)
        self.anon = DailyLimiter(cap // ANON_SHARE, max_keys=1)

    def allow(self, key: Any, caller: str | None, anonymous: bool) -> bool:
        """Whether `key` is known today or may be added now (then it is added and counted)."""
        if key in self.known:
            return True
        if (
            len(self.known) >= self.cap
            or (caller is not None and self.per_caller.full(caller))
            or (anonymous and self.anon.full())
        ):
            return False
        self.known.add(key)
        if caller is not None:
            self.per_caller.allow(caller)
        if anonymous:
            self.anon.allow()
        return True


class Limits:
    """Every limit on what callers can make telltale store.

    Per-caller limits are checked before the per-app ones, so a refused caller never uses up the app's
    share. Signed-out callers draw on their own share of each per-app budget (a fifth of it), so signed-in
    users always keep theirs. The per-caller limits are fixed; the per-app budgets come from
    the app's Config.
    """

    def __init__(
        self,
        max_events_per_fp_min: int = 60,
        max_events_per_day: int = 5000,
        max_feedback_per_day: int = 200,
        max_rollup_keys_per_min: int = 500,
    ) -> None:
        self.max_events_per_fp_min = max_events_per_fp_min
        self.max_rollup_keys_per_min = max_rollup_keys_per_min
        self.fb_actor, self.fb_ip = RateLimiter(10, 3600), RateLimiter(60, 3600)
        self.fb_actor_day = DailyLimiter(FEEDBACK_PER_CALLER_DAY)
        self.fb_app_day = DailyLimiter(max_feedback_per_day, max_keys=1)
        self.fb_app_day_anon = DailyLimiter(anon_share(max_feedback_per_day), max_keys=1)
        self.client_actor = RateLimiter(CLIENT_EVENTS_PER_CALLER_MIN, 60)
        self.client_app = RateLimiter(2000, 60)
        self.events_caller = DailyLimiter(EVENTS_PER_CALLER_DAY)
        self.events_kind = DailyLimiter(max_events_per_day, max_keys=100)
        self.events_kind_anon = DailyLimiter(anon_share(max_events_per_day), max_keys=100)
        self.codes = NewToday(MAX_CLIENT_CODES, NEW_CODES_PER_CALLER_DAY)
        self.shapes = NewToday(MAX_CLIENT_SHAPES, NEW_SHAPES_PER_CALLER_DAY)
        self.suppressed = 0  # events not stored because of a volume limit
        self._lock = threading.Lock()
        self._fp_minute, self._fp_counts = "", {}
        self._day, self._seen = "", set()
        self._rollup_minute, self._rollup_keys = "", set()

    def allow_feedback(self, ctx: "_Ctx") -> bool:
        """10 notes an hour and 20 a day per actor, 60 an hour per address, then the app's daily budget:
        max_feedback_per_day for signed-in senders, and a fifth of it for every signed-out sender together
        (a note sent outside a request counts as signed out)."""
        if not (
            self.fb_actor.allow(ctx.actor)
            and self.fb_actor_day.allow(ctx.actor)
            and self.fb_ip.allow(ctx.ip_hash)
        ):
            return False
        return (self.fb_app_day if ctx.authenticated else self.fb_app_day_anon).allow()

    def allow_client(self, ctx: "_Ctx", events: int) -> bool:
        """60 browser events per actor a minute, then 2000 calls per app a minute.

        Args:
            ctx: The request in flight.
            events: How many browser events this call carries.

        Returns:
            True when the call is within both limits.
        """
        return self.client_actor.allow(ctx.actor, events) and self.client_app.allow()

    def allow_event(
        self, kind: str, fp: str, caller: str | None = None, anonymous: bool = False
    ) -> bool:
        """Whether an event may be stored (SPEC 3.1).

        At most max_events_per_fp_min per fingerprint a minute. Past that, the first event of a
        fingerprint each day is always stored, so a new problem shows up. Any other is stored only while
        its caller is under 500 a day and its kind under its daily budget: max_events_per_day for signed-in
        callers and events made outside a request, and a fifth of that for every signed-out caller
        together. Nothing is taken from any limit unless the event is stored.

        Args:
            kind: The event's kind; each kind has its own daily budget.
            fp: The event's fingerprint.
            caller: The actor of the request it came from; None outside a request (not counted per caller).
            anonymous: The request's caller is signed out; it draws on the signed-out share only.

        Returns:
            True when the event may be stored; otherwise it is counted in `suppressed`.
        """
        budget = self.events_kind_anon if anonymous else self.events_kind
        minute = minute_of(now_iso())
        with self._lock:
            if minute != self._fp_minute:
                self._fp_minute, self._fp_counts = minute, {}
            n = self._fp_counts.get(fp, 0)
            self._today()
            first = fp not in self._seen and len(self._seen) < MAX_SEEN
            over = (caller is not None and self.events_caller.full(caller)) or budget.full(kind)
            if n >= self.max_events_per_fp_min or (over and not first):
                self.suppressed += 1
                return False
            if len(self._fp_counts) < 50000:
                self._fp_counts[fp] = n + 1
            if first:
                self._seen.add(fp)
            if caller is not None:
                self.events_caller.allow(caller)
            budget.allow(kind)
            return True

    def rollup(self, r: "Rollup") -> "Rollup":
        """The rollup to count a request in: its own, or past max_rollup_keys_per_min keys in its minute,
        one row per status class with route `<overflow>`, so the totals stay exact."""
        with self._lock:
            if r.minute != self._rollup_minute:
                self._rollup_minute, self._rollup_keys = r.minute, set()
            if r.key in self._rollup_keys or len(self._rollup_keys) < self.max_rollup_keys_per_min:
                self._rollup_keys.add(r.key)
                return r
        return replace(r, method="", route=ROLLUP_OVERFLOW, surface="api", client_type="unknown")

    def _today(self) -> None:
        day = now_iso()[:10]
        if day != self._day:
            self._day, self._seen = day, set()
            self.codes.known, self.shapes.known = set(), set()

    def _new_today(self, kind: NewToday, key: Any, caller: str | None, anonymous: bool) -> bool:
        with self._lock:
            self._today()
            return kind.allow(key, caller, anonymous)

    def client_code(self, code: Any, caller: str | None = None, anonymous: bool = False) -> str:
        """A browser-supplied error code, limited to a safe shape and to the codes known today.

        A code already known today is kept. A new one is kept while its caller has introduced fewer than
        5 today, signed-out callers fewer than 20 together, and the process fewer than 100.

        Args:
            code: The code the browser sent.
            caller: The actor of the request; None outside a request (no per-caller count).
            anonymous: The caller is signed out.

        Returns:
            The code, or "client_other" when it is refused.
        """
        if not isinstance(code, str) or not _CODE_RE.fullmatch(code):
            return "client_other"
        return code if self._new_today(self.codes, code, caller, anonymous) else "client_other"

    def client_shape(
        self,
        code: str,
        route: str | None,
        detail: Any,
        caller: str | None = None,
        anonymous: bool = False,
    ) -> tuple[str | None, dict[str, Any]]:
        """The route and detail to store for a browser event.

        The route and two detail keys go into the fingerprint, so an unlimited supply of them would be
        an unlimited supply of groups. A (code, route, exception_type, top_frame) known today is kept. A
        new one is kept while its caller has introduced fewer than 10 today, signed-out callers fewer than
        40 together, and the process fewer than 200. Otherwise the event is filed under route `<client>`
        without exception_type or top_frame.

        Args:
            code: The event's code, as `client_code` returned it.
            route: The browser's route template.
            detail: The detail the browser sent.
            caller: The actor of the request; None outside a request (no per-caller count).
            anonymous: The caller is signed out.

        Returns:
            (route, detail) as they should be stored.
        """
        d = detail if isinstance(detail, dict) else {}
        key = (code, route, str(d.get("exception_type"))[:200], str(d.get("top_frame"))[:200])
        if self._new_today(self.shapes, key, caller, anonymous):
            return route, d
        return "<client>", {k: v for k, v in d.items() if k not in ("exception_type", "top_frame")}
