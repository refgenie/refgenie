"""The telltale API: a router for any FastAPI app, or a standalone service."""

from ..config import AppMeta
from .app import create_app
from .router import create_router

__all__ = ["create_router", "create_app", "AppMeta"]
