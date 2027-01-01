"""vitals: the two health routes, ``/health/live`` and ``/health/ready``.

Copied byte for byte into each app (see the api-vitals README); never edit a
copy. Change it in api-vitals and copy it again.

- ``vitals.routes``: ``Health``, which builds the FastAPI router.
- ``vitals.database``: ``database_check``, a ready check for SQLAlchemy.
- ``vitals.probe``: the container check, standard library only.

Shape: MicroProfile Health 4.0.1. Both routes answer 200 when UP, 503 when
DOWN, 500 when the check itself could not run, with
``{"status": "UP"|"DOWN", "checks": [{"name": ..., "status": ...}]}``.

Import from the modules; this file exports nothing. ``__version__`` lives here
because a copied package has no ``pyproject.toml`` to read it from.
"""

__all__: list[str] = []
__version__: str = "0.2.0"
