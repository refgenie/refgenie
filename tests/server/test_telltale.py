"""telltale on the server: off without ``TELLTALE_DB_URL``, never in local mode,
and when on, notes and dead ends land in its database."""

import asyncio
import sqlite3

import pytest

from tests.support.factories import make_server_rgc
from tests.support.server import make_local_app, make_server_app, requires_dash, requires_server

requires_server()
requires_dash()

from fastapi.testclient import TestClient  # noqa: E402

from refgenie.mcp import tools  # noqa: E402
from refgenie.server import telltale_hooks  # noqa: E402

INTAKE = {"/v4/feedback", "/v4/_telltale/client"}


@pytest.fixture
def rgc(tmp_path, fixtures_path):
    return make_server_rgc(tmp_path, fixtures_path)


@pytest.fixture(autouse=True)
def _telltale_off(monkeypatch):
    """Each test starts with telltale off and leaves it off for the next."""
    monkeypatch.setattr(telltale_hooks, "_tt", None)
    for name in ("TELLTALE_DB_URL", "TELLTALE_OPEN_INTAKE", "TELLTALE_ENABLED"):
        monkeypatch.delenv(name, raising=False)
    yield
    if tools._PARAMS.pop("send_feedback", None):
        tools.mcp.remove_tool("send_feedback")


def _paths(app) -> set:
    return {getattr(route, "path", None) for route in app.routes}


def test_off_without_a_database_url(rgc):
    app = make_server_app(rgc)
    assert telltale_hooks.get() is None
    assert not _paths(app) & INTAKE
    assert app.state.capabilities["feedback"] is False
    # Call sites need no guard: the hooks do nothing.
    telltale_hooks.dead_end("genome_not_found", entity=("genome", "x"))
    telltale_hooks.mcp_call("list_genomes", True, None, 1, None)
    with TestClient(app) as client:
        assert client.post("/v4/feedback", json={"text": "hi"}).status_code == 405


def test_local_mode_never_installs_it(rgc, tmp_path, monkeypatch):
    db = tmp_path / "telltale.db"
    monkeypatch.setenv("TELLTALE_DB_URL", f"sqlite:///{db}")
    app = make_local_app(rgc)
    assert telltale_hooks.get() is None
    assert not _paths(app) & INTAKE
    assert not db.exists()


def test_notes_and_dead_ends_are_stored(rgc, tmp_path, monkeypatch):
    db = tmp_path / "telltale.db"
    monkeypatch.setenv("TELLTALE_DB_URL", f"sqlite:///{db}")
    with TestClient(make_server_app(rgc)) as client:
        info = client.get("/service-info").json()
        assert info["refgenie"]["capabilities"]["feedback"] is True
        # The web UI at refgenie.org posts from another origin.
        preflight = client.options(
            "/v4/feedback",
            headers={"Origin": "https://refgenie.org", "Access-Control-Request-Method": "POST"},
        )
        assert preflight.status_code == 204
        assert preflight.headers["access-control-allow-origin"] == "*"

        # No sign-in: anyone may send a note.
        sent = client.post("/v4/feedback", json={"text": "hg38 needs a bowtie2 index"})
        assert sent.status_code == 201
        asyncio.run(tools.mcp.call_tool("send_feedback", {"text": "from an agent"}))

        assert client.get("/v4/genomes/" + "0" * 32).status_code == 404
        # An unmatched path from a script is a dead end, not a crash.
        assert client.get("/v4/no-such-route").status_code == 404
    # Leaving the client shuts the app down, which writes what telltale buffered.
    with sqlite3.connect(db) as conn:
        notes = conn.execute("select text_scrubbed, surface from telltale_feedback").fetchall()
        codes = {code for (code,) in conn.execute("select code from telltale_event")}
    assert sorted(notes) == [("from an agent", "mcp"), ("hg38 needs a bowtie2 index", "api")]
    assert {"genome_not_found", "guessed_endpoint"} <= codes


def test_closed_intake_offers_no_feedback_but_still_records(rgc, tmp_path, monkeypatch):
    db = tmp_path / "telltale.db"
    monkeypatch.setenv("TELLTALE_DB_URL", f"sqlite:///{db}")
    monkeypatch.setenv("TELLTALE_OPEN_INTAKE", "false")
    with TestClient(make_server_app(rgc)) as client:
        # The web UI hides its Send feedback button on this flag.
        info = client.get("/service-info").json()
        assert info["refgenie"]["capabilities"]["feedback"] is False
        assert "send_feedback" not in tools._PARAMS
        assert client.post("/v4/feedback", json={"text": "hi"}).status_code in (404, 405)
        assert client.get("/v4/genomes/" + "0" * 32).status_code == 404
    with sqlite3.connect(db) as conn:
        assert conn.execute("select count(*) from telltale_feedback").fetchone() == (0,)
        codes = {code for (code,) in conn.execute("select code from telltale_event")}
    assert "genome_not_found" in codes
