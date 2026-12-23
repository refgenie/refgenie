"""What a pull leaves on disk: forced, failed, killed, and onto another drive."""

import os
import shutil

import pytest

from refgenie.exceptions import PullFailedError, StorageOfflineError
from refgenie.models import GenomeAlias
from tests.support.drives import (
    ALIAS,
    DIGEST,
    add_index,
    files_of,
    leftovers,
    link_index,
    open_index_world,
    was_killed,
    write_folder,
)
from tests.support.factories import MOCK_SERVER_URL
from tests.support.server import needs_server, serve_refgenie
from tests.support.snapshots import boom

pytestmark = [pytest.mark.component, needs_server]


def _stage(server, asset):
    server.stage.create(asset, server.genome_folder, server.genome_stage_folder)


@pytest.fixture
def server(tmp_path):
    """Serves ``idx:v1``, and its child ``kids:c1``, which links to its file."""
    server = open_index_world(tmp_path / "server")
    parent = add_index(server, "v1")
    folder = write_folder(server.genome_folder / "child", "child")
    (folder / "parent.bin").symlink_to("../../idx/nowhere")  # the client makes its own
    child = server.asset.content.add(
        "index",
        "child",
        "kids",
        genome_digest=DIGEST,
        asset_name="c1",
        digest="c" * 64,
        colocate=[{"parent_asset_group": "idx", "source_key": "index", "dest": "parent.bin"}],
    )
    server.asset.links.set_parents(
        genome_digest=DIGEST,
        asset_group_name="kids",
        asset_name="c1",
        parent_asset_digests=[parent.digest],
    )
    for asset in (parent, child):
        _stage(server, asset)
    return server


def _pull(client, server, group="idx", name="v1", **kwargs):
    with serve_refgenie(client, server, MOCK_SERVER_URL):
        return client.transfer.pull(
            genome=GenomeAlias(ALIAS),
            asset_group_name=group,
            asset_name=name,
            force_server_urls=[MOCK_SERVER_URL],
            **kwargs,
        )


def _content(r, group="idx", name="v1"):
    return r.genome_folder / r.asset.get(group, name, genome_digest=DIGEST).path


def _break_archives(server):
    for archive in server.genome_stage_folder.rglob("*.tgz"):
        archive.write_bytes(b"not an archive")


def test_a_failed_forced_pull_keeps_the_old_files(tmp_path, server):
    client = open_index_world(tmp_path / "client")
    _pull(client, server)
    before = files_of(_content(client))
    _break_archives(server)

    with pytest.raises(Exception):
        _pull(client, server, force=True)

    assert files_of(_content(client)) == before
    assert leftovers(client.genome_folder) == []


def test_a_forced_pull_repairs_a_parent_and_keeps_its_children(tmp_path, server):
    """It deleted the parent's files, and then failed because of the children."""
    client = open_index_world(tmp_path / "client")
    _pull(client, server, "kids", "c1")
    parent = _content(client)
    before = files_of(parent)
    (parent / "index.bin").write_text("damaged")

    _pull(client, server, force=True)

    assert files_of(_content(client)) == before
    child = client.asset.get("kids", "c1", genome_digest=DIGEST)
    links = client.asset.get_by_digest(child.digest, with_links=True)
    assert [p.digest for p in links.parents] == [parent.name]
    assert (_content(client, "kids", "c1") / "parent.bin").read_text() == "index v1\n"


@pytest.mark.parametrize("why", ["children", "registration", "two names"])
def test_other_files_by_that_name_are_kept_when_the_pull_fails(tmp_path, server, why, monkeypatch):
    client = open_index_world(tmp_path / "client")
    old = add_index(client, "v1", text="mine")
    if why == "children":
        add_index(client, "c1", group="kids")
        client.asset.links.set_parents(
            genome_digest=DIGEST,
            asset_group_name="kids",
            asset_name="c1",
            parent_asset_digests=[old.digest],
        )
    elif why == "registration":
        monkeypatch.setattr("refgenie.managers.asset.content.bind_asset_class_seek_keys", boom)
    else:
        client.asset.rename("idx", "v1", "v0", genome_digest=DIGEST)
        client.asset.content.adopt_name(DIGEST, "idx", "v1", old.digest)
    before = files_of(client.genome_folder / "data")

    with pytest.raises((PullFailedError, RuntimeError)):
        _pull(client, server, force=True)

    assert files_of(client.genome_folder / "data") == before
    assert client.asset.get("idx", "v1", genome_digest=DIGEST).digest == old.digest
    assert leftovers(client.genome_folder) == []


@pytest.mark.parametrize("held", ["same files", "other files"])
def test_a_forced_pull_killed_at_any_step_loses_nothing(tmp_path, server, held):
    """Each kill leaves the old asset or the new one whole, and a rerun the new one."""
    root, saved = tmp_path / "client", tmp_path / "saved"
    client = open_index_world(root)
    if held == "same files":
        _pull(client, server)
    else:
        add_index(client, "v1", text="mine")
        add_index(client, "v2", text="stays")
    old = files_of(_content(client))
    new = files_of(_content(server))
    client.database_engine.dispose()
    shutil.copytree(root, saved, symlinks=True)

    step, killed = 0, True
    while killed:
        step += 1
        shutil.rmtree(root)
        shutil.copytree(saved, root, symlinks=True)

        killed = was_killed(step, lambda: _pull(open_index_world(root), server, force=True))

        client = open_index_world(root)
        with client.asset.storage.use(DIGEST, "idx"):  # any command that uses the group
            pass
        assert leftovers(root) == [], f"left over at step {step}"
        assert files_of(_content(client)) in (old, new), f"lost at step {step}"
        _pull(client, server, force=True)
        assert files_of(_content(client)) == new, f"lost at step {step}"
        if held == "other files":
            assert files_of(_content(client, name="v2"))["index.bin"] == "index stays\n"
        client.database_engine.dispose()
    assert step > 10, "the kills did not reach the pull"


@pytest.mark.parametrize("online", [True, False], ids=["online", "offline"])
def test_a_pull_does_not_write_through_a_link(tmp_path, server, online):
    client = open_index_world(tmp_path / "client")
    theirs = write_folder(tmp_path / "shared" / "theirs", "v1")
    digest = link_index(client, theirs, "v1").digest
    assert digest == server.asset.get("idx", "v1", genome_digest=DIGEST).digest
    (theirs / "index.bin").write_text("edited since")
    before = files_of(theirs)
    away = tmp_path / "away"
    if not online:
        theirs.parent.rename(away)

    with pytest.raises(PullFailedError, match="refgenie remove"):
        _pull(client, server, force=True)

    assert files_of(theirs if online else away / "theirs") == before
    assert client.asset.get("idx", "v1", genome_digest=DIGEST).external


def test_pull_to_another_drive_leaves_parents_at_home(tmp_path, server, other_drive):
    client = open_index_world(tmp_path / "client")
    _pull(client, server, "kids", "c1", to=other_drive)

    storage = client.asset.storage
    kids = other_drive / "data" / DIGEST / "kids"
    assert storage.recorded(DIGEST, "kids") == kids and storage.recorded(DIGEST, "idx") is None
    assert (kids / ("c" * 64) / "parent.bin").read_text() == "index v1\n"
    assert not storage.home(DIGEST, "idx").is_symlink()


def test_a_failed_pull_to_another_drive_leaves_nothing(tmp_path, server, other_drive):
    client = open_index_world(tmp_path / "client")
    _break_archives(server)
    with pytest.raises(Exception):
        _pull(client, server, to=other_drive)
    assert files_of(other_drive) == {}
    assert not os.path.lexists(client.asset.storage.home(DIGEST, "idx"))


def test_pull_writes_nothing_while_the_drive_is_off(tmp_path, server, other_drive):
    client = open_index_world(tmp_path / "client")
    root = other_drive / "root"
    root.mkdir()
    add_index(client, "c0", group="kids")
    client.asset.storage.move(DIGEST, "kids", root)
    root.rename(other_drive / "off")
    before = files_of(client.genome_folder / "data")

    with pytest.raises(StorageOfflineError):
        _pull(client, server, "kids", "c1")  # not even its parent
    with pytest.raises(StorageOfflineError):
        _pull(client, server, to=root)

    assert files_of(client.genome_folder / "data") == before and not root.exists()


def test_pull_to_a_second_place_is_refused(tmp_path, server, other_drive):
    client = open_index_world(tmp_path / "client")
    add_index(client, "v0")
    with pytest.raises(ValueError, match="refgenie move"):
        _pull(client, server, to=other_drive)
    assert files_of(other_drive) == {}
