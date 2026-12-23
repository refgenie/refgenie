"""Bounded in-memory buffer with a background flusher and a retry queue (SPEC 3.1)."""

import atexit
import logging
import os
import threading
import time
from collections import deque
from collections.abc import Callable
from dataclasses import dataclass

from .limits import Every
from .records import Rollup, Row
from .stores.sql import RowError, SqlStore

log = logging.getLogger("telltale")
FLUSH_AT = 200  # flush early once this many records wait
PRUNE_EVERY = 86400
MAX_ATTEMPTS = 20  # with the 60 s cap below: an unreachable store is retried for about 15 minutes
MAX_PENDING = 10000  # records kept for retry; the oldest are dropped on overflow


def backoff(attempts: int, cap: int = 60) -> int:
    """Seconds to wait after a failed attempt: 2, 4, 8, ... up to `cap`.

    Args:
        attempts: The number of the attempt that failed (1-based).
        cap: The longest wait.

    Returns:
        The wait in seconds.
    """
    return min(cap, 2 ** min(attempts, 10))


@dataclass
class Batch:
    """Rows of one kind ("events", "rollups" or "feedback") that the store could not take yet."""

    name: str
    rows: list[Row]
    attempts: int = 0
    next_at: float = 0

    def failed(self, clock: Callable[[], float]) -> "Batch":
        """Count one failed attempt and set when the next one is due."""
        self.attempts += 1
        self.next_at = clock() + backoff(self.attempts)
        return self


class Buffer:
    """Records wait here until the flusher writes them.

    A batch the store cannot take right now is kept and retried with backoff; rows the store rejects are
    dropped. `dropped` counts every record given up on.

    Args:
        store: Where the records are written.
        flush_seconds: How long the flusher waits between rounds.
        max_records: The most records of one kind that wait; past that the oldest are dropped.
        retention_days: Prune rows older than this once a day; 0 never prunes.
        clock: Seconds, monotonic; replaceable for tests.
        archive_days: Prune hour rows older than this in the same pass; 0 keeps them forever.
    """

    def __init__(
        self,
        store: SqlStore,
        flush_seconds: float = 5,
        max_records: int = 10000,
        retention_days: int = 0,
        clock: Callable[[], float] = time.monotonic,
        archive_days: int = 0,
    ) -> None:
        self.store, self.flush_seconds, self.max = store, flush_seconds, max_records
        self.retention_days, self.archive_days, self.clock = retention_days, archive_days, clock
        self.events, self.feedback = deque(), deque()
        self.rollups = {}  # Rollup.key -> Rollup
        self.dropped = 0
        self._pending = []  # failed Batches, oldest first
        self._lock = threading.Lock()
        self._flush_lock = threading.Lock()
        self._wake = threading.Event()
        self._stop = threading.Event()
        self._thread = None
        self._pid = os.getpid()
        self._start_lock = threading.Lock()
        self._warn = Every(60)
        self._pruned_at = None
        self._atexit = False

    # -- adding (never raises, never blocks on the store) --
    def _push(self, name: str, item: Row) -> None:
        self.start()  # first: in a forked child this replaces the queues
        with self._lock:
            dq = getattr(self, name)
            if len(dq) >= self.max:
                dq.popleft()
                self.dropped += 1
            dq.append(item)
            wake = len(self.events) + len(self.feedback) >= FLUSH_AT
        if wake:
            self._wake.set()

    def add_event(self, row: Row) -> None:
        """Queue an event row. Never raises, never waits for the store."""
        self._push("events", row)

    def add_feedback(self, row: Row) -> None:
        """Queue a feedback row. Never raises, never waits for the store."""
        self._push("feedback", row)

    def add_rollup(self, rollup: Rollup) -> None:
        """Count a rollup into the one waiting with the same key."""
        self.start()
        with self._lock:
            cur = self.rollups.get(rollup.key)
            if cur is not None:
                cur.merge(rollup)
            elif len(self.rollups) >= self.max:
                self.dropped += 1
            else:
                self.rollups[rollup.key] = rollup

    @property
    def pending(self) -> int:
        """Records in batches that failed and wait for a retry."""
        return sum(len(b.rows) for b in self._pending)

    @property
    def buffered(self) -> int:
        """Records not written yet: the ones waiting plus the ones waiting for a retry."""
        with self._lock:
            return len(self.events) + len(self.feedback) + len(self.rollups) + self.pending

    # -- flushing --
    def flush(self) -> None:
        """Write everything waiting to the store, oldest first. Never raises."""
        with self._flush_lock:
            with self._lock:
                new = [
                    ("events", list(self.events)),
                    ("rollups", [r.to_row() for r in self.rollups.values()]),
                    ("feedback", list(self.feedback)),
                ]
                self.events.clear(), self.feedback.clear(), self.rollups.clear()
            down = self._retry()
            for name, rows in new:
                if rows and not down:
                    rows = self._write(name, rows)
                    down = bool(rows)
                if rows:  # the store is unreachable: keep the batch behind the ones already waiting
                    self._pending.append(Batch(name, rows).failed(self.clock))
            self._trim()

    def _retry(self) -> bool:
        """Try the waiting batches once their backoff has passed.

        Returns:
            True when the store is still unreachable.
        """
        if not self._pending:
            return False
        if self._pending[0].next_at > self.clock():
            return True
        for batch in list(self._pending):
            batch.rows = self._write(batch.name, batch.rows)
            if batch.rows:  # stop at the first failure: the database is probably still down
                batch.failed(self.clock)
                return True
            self._pending.remove(batch)
        return False

    def _write(self, name: str, rows: list[Row]) -> list[Row]:
        """Write one batch.

        Rows the store rejects must not hold up the rest: the batch is tried once more row by row and
        the bad rows are dropped.

        Returns:
            The rows still unwritten because the store is unreachable ([] when done).
        """
        write = getattr(self.store, "write_" + name)
        try:
            write(rows)
            return []
        except RowError as exc:
            if len(rows) == 1:
                return self._reject(name, 1, exc)
        except Exception as exc:
            if self._warn():
                log.warning(
                    "telltale: store write of %d %s failed (will retry): %s: %s",
                    len(rows),
                    name,
                    type(exc).__name__,
                    exc,
                )
            return rows
        bad, last = 0, None
        for i, row in enumerate(rows):
            try:
                write([row])
            except RowError as exc:
                bad, last = bad + 1, exc
            except Exception:
                self._reject(name, bad, last)
                return rows[i:]
        return self._reject(name, bad, last)

    def _reject(self, name: str, n: int, exc: Exception | None) -> list[Row]:
        if n:
            self.dropped += n
            if self._warn():
                log.warning("telltale: the store rejected %d %s (dropped): %s", n, name, exc)
        return []

    def _trim(self) -> None:
        """Give up on batches that ran out of attempts, and on the oldest ones when too many wait."""
        self.dropped += sum(len(b.rows) for b in self._pending if b.attempts > MAX_ATTEMPTS)
        self._pending = [b for b in self._pending if b.attempts <= MAX_ATTEMPTS]
        queued = self.pending
        while self._pending and queued > MAX_PENDING:
            n = len(self._pending.pop(0).rows)
            queued -= n
            self.dropped += n

    def start(self) -> None:
        """Start the flusher if it is not running; restart it in a forked child (gunicorn --preload)."""
        with self._start_lock:
            pid = os.getpid()
            if self._thread is not None and self._pid == pid and self._thread.is_alive():
                return
            # forked: locks may be held by threads that no longer exist; parent rows are the parent's
            if self._pid != pid:
                self._lock, self._flush_lock = threading.Lock(), threading.Lock()
                self._wake, self._stop = threading.Event(), threading.Event()
                self.events, self.feedback, self.rollups, self._pending = deque(), deque(), {}, []
                self._atexit = False
                self._pid = pid
            self._stop.clear()
            self._thread = threading.Thread(target=self._run, name="telltale-flush", daemon=True)
            self._thread.start()
            if not self._atexit:
                self._atexit = True
                atexit.register(self.stop)

    def _run(self) -> None:
        while not self._stop.is_set():
            self._wake.wait(self.flush_seconds)
            self._wake.clear()
            self.tick()

    def tick(self) -> None:
        """One round of the flusher: flush, then prune if a day has passed since the last prune."""
        self.flush()
        if not self.retention_days:
            return
        now = self.clock()
        if self._pruned_at is not None and now - self._pruned_at < PRUNE_EVERY:
            return
        self._pruned_at = now
        try:
            self.store.prune(self.retention_days, archive_days=self.archive_days)
        except Exception as exc:
            log.warning("telltale: prune failed: %s", exc)

    def stop(self) -> None:
        """Stop the flusher and write what is waiting."""
        self._stop.set()
        self._wake.set()
        self.flush()
