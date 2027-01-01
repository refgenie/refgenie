"""A ready check for a SQLAlchemy database.

    from vitals.database import database_check

    health.add_ready("database", database_check(engine))

Apps without SQLAlchemy never import this module, so `vitals.routes` does
not need SQLAlchemy.
"""

from collections.abc import Callable

from sqlalchemy import text
from sqlalchemy.engine import Engine


def database_check(engine: Engine, *, statement_timeout_ms: int = 2000) -> Callable[[], bool]:
    """Make a ready check that runs ``SELECT 1`` on a SQLAlchemy engine.

    Example:
        >>> health.add_ready("database", database_check(engine))

    Args:
        engine: A synchronous SQLAlchemy engine.
        statement_timeout_ms: On Postgres, the longest the query may run.

    Returns:
        A check for ``Health.add_ready``. It raises, and so reports DOWN,
        when the database cannot run the query.
    """

    def check() -> bool:
        with engine.connect() as conn, conn.begin():
            if conn.dialect.name == "postgresql":
                conn.execute(text(f"SET LOCAL statement_timeout = {int(statement_timeout_ms)}"))
            conn.execute(text("SELECT 1"))
        return True

    return check


__all__: list[str] = ["database_check"]
