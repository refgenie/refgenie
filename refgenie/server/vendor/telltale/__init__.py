"""telltale records what goes wrong in a web app and collects feedback. Capture is imported from here
(Telltale, Config); the API, the client and the reviewer from their own modules (api, client, review)."""

from typing import Any

from .classify import ClientInfo, classify, surface
from .config import AppMeta, Config
from .scrub import actor_hash, scrub, scrub_detail

# written here because apps copy this package, so importlib.metadata cannot see it (scripts/bump-version.sh)
__version__ = "0.1.0"
__all__ = [
    "Telltale",
    "Config",
    "AppMeta",
    "ClientInfo",
    "classify",
    "surface",
    "scrub",
    "scrub_detail",
    "actor_hash",
]


def __getattr__(
    name: str,
) -> Any:  # Telltale needs fastapi; keep scrub/classify importable without it
    if name == "Telltale":
        from .capture import Telltale

        return Telltale
    raise AttributeError(name)
