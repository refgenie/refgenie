"""Folders that users made: what `add` takes, what `add --link` leaves alone."""

import os
import shutil
from pathlib import Path

import pytest

from refgenie.exceptions import StorageOfflineError
from tests.support.drives import (
    ALIAS,
    DIGEST,
    add_index,
    files_of,
    link_index,
    open_index_world,
    write_folder,
)
from tests.support.snapshots import disk_snapshot

pytestmark = pytest.mark.component


@pytest.fixture
def world(tmp_path):
    return open_index_world(tmp_path / "world")


@pytest.fixture
def theirs(tmp_path):
    """A user's own folder, outside the genome folder."""
    return write_folder(tmp_path / "shared" / "theirs", "theirs")


def _add(r, path, name="v1", **kwargs):
    return r.asset.content.add(
        "index", Path(path), "idx", genome_digest=DIGEST, asset_name=name, **kwargs
    )


def _digest_path(r, asset):
    return r.genome_folder / asset.path


# === Plain add ===


@pytest.mark.parametrize("held", [False, True], ids=["new", "already-held"])
def test_an_outside_folder_is_refused_and_kept(world, theirs, held):
    """It was moved away, or deleted if refgenie already had the same files."""
    if held:
        add_index(world, "v0", text="theirs")
    before = files_of(theirs)
    with pytest.raises(ValueError, match="not inside the genome folder"):
        _add(world, theirs)
    with pytest.raises(ValueError, match="not inside the genome folder"):
        _add(world, os.path.relpath(theirs, world.genome_folder))
    assert files_of(theirs) == before


def test_a_folder_with_a_symlink_is_refused(world, theirs):
    """The digest skips links, so two such folders could pass for the same asset."""
    folder = write_folder(world.genome_folder / "mixed", "mine")
    (folder / "linked.bin").symlink_to(theirs / "index.bin")
    before = files_of(folder)
    with pytest.raises(ValueError, match="contains a symlink"):
        _add(world, "mixed")
    assert files_of(folder) == before
    assert list(world.asset.list_assets()) == []


@pytest.mark.parametrize("path", ["data", ".refget_store", "."])
def test_refgenies_own_folders_are_refused(world, path):
    add_index(world, "v0")
    before = disk_snapshot(world)
    with pytest.raises(ValueError):
        _add(world, path)
    assert disk_snapshot(world) == before


def test_a_folder_of_links_with_a_digest_is_registered_in_place(world, theirs):
    """refgenie-upgrade lays out such a folder itself, at its digest path."""
    digest = "d" * 64
    folder = world.genome_folder / "data" / DIGEST / "idx" / digest
    folder.mkdir(parents=True)
    (folder / "index.bin").symlink_to(theirs / "index.bin")

    asset = _add(world, folder.relative_to(world.genome_folder), digest=digest)

    assert asset.digest == digest and not asset.external
    assert files_of(folder) == {"index.bin": f"-> {theirs / 'index.bin'}"}


# === Linked folders ===


@pytest.mark.parametrize("online", [True, False], ids=["online", "offline"])
def test_remove_leaves_a_linked_folder_alone(world, theirs, online):
    add_index(world, "other", group="other")  # or the genome goes with its last asset
    asset = link_index(world, theirs, "v1")
    before = files_of(theirs)
    away = theirs.parent.with_name("away")
    if not online:
        theirs.parent.rename(away)

    world.asset.remove("idx", "v1", genome_digest=DIGEST)

    assert files_of(theirs if online else away / theirs.name) == before
    assert not os.path.lexists(_digest_path(world, asset))
    if not online:
        # A dead link left there made this fail, or sent refgenie back to the drive.
        owned = add_index(world, "v1", text="theirs")
        assert owned.digest == asset.digest and not _digest_path(world, owned).is_symlink()


@pytest.mark.parametrize("online", [True, False], ids=["online", "offline"])
def test_nothing_is_written_through_a_link(world, theirs, online):
    link_index(world, theirs, "v1")
    before = files_of(theirs)
    copy = write_folder(world.genome_folder / "mine", "theirs")
    mine = files_of(copy)
    away = theirs.parent.with_name("away")
    if not online:
        theirs.parent.rename(away)

    with pytest.raises(ValueError, match="refgenie remove"):
        _add(world, "mine", "v2")

    assert files_of(copy) == mine
    assert files_of(theirs if online else away / theirs.name) == before


def test_a_failed_link_leaves_no_link(world, theirs):
    (theirs / "index.bin").unlink()  # the asset class needs it
    before = files_of(theirs)
    with pytest.raises(Exception):
        link_index(world, theirs, "v1")
    assert files_of(theirs) == before
    assert not (world.genome_folder / "data" / DIGEST).exists()
    assert list(world.asset.list_assets()) == []


def test_two_folders_of_file_links_are_two_assets(world, tmp_path):
    made = []
    for name in ("a", "b"):
        real = write_folder(tmp_path / "real" / name, name)
        links = tmp_path / "links" / name
        links.mkdir(parents=True)
        (links / "index.bin").symlink_to(real / "index.bin")
        made.append(link_index(world, links, name))
    assert made[0].digest != made[1].digest
    assert [a.size for a in made] == [len("index a\n")] * 2


@pytest.mark.parametrize("kind", ["folder", "dead", "empty", "inside", "relative"])
def test_a_folder_that_cannot_be_linked_is_refused(world, theirs, kind):
    path = theirs
    if kind == "folder":  # its files would be left out of the digest
        (theirs / "sub").symlink_to(theirs.parent)
    elif kind == "dead":
        (theirs / "gone").symlink_to(theirs / "nothing")
    elif kind == "empty":  # a mount point whose drive is off
        path = theirs.parent / "empty"
        path.mkdir()
    elif kind == "inside":
        path = world.genome_folder / "data"
    else:
        path = Path(os.path.relpath(theirs))
    with pytest.raises(ValueError):
        link_index(world, path, "v1")
    assert list(world.asset.list_assets()) == []


def test_a_lost_link_is_put_back_from_the_row(world, theirs):
    asset = link_index(world, theirs, "v1")
    _digest_path(world, asset).unlink()
    path = world.asset.seek(DIGEST, "idx", "v1", "index", force_exists=True)
    assert Path(path).read_text() == "index theirs\n"
    assert _digest_path(world, asset).resolve() == theirs.resolve()


def test_a_link_changes_only_when_the_old_place_is_gone(world, theirs, tmp_path):
    asset = link_index(world, theirs, "v1")
    copy = tmp_path / "copy"
    shutil.copytree(theirs, copy)

    assert link_index(world, copy, "v1").external_path == str(theirs)
    shutil.rmtree(theirs)
    assert link_index(world, copy, "v1").external_path == str(copy)
    assert os.readlink(_digest_path(world, asset)) == str(copy)


def test_names_are_not_changed_while_the_files_are_away(world, theirs):
    """The new name's links were made from nothing, and stayed broken after that."""
    link_index(world, theirs, "v1")
    away = theirs.parent.with_name("away")
    theirs.parent.rename(away)

    with pytest.raises(StorageOfflineError):
        world.asset.rename("idx", "v1", "v2", genome_digest=DIGEST)
    with pytest.raises(StorageOfflineError):
        world.set_genome_alias("g2", genome_digest=DIGEST)

    away.rename(theirs.parent)
    assert world.asset.exists("idx", "v1", genome_digest=DIGEST)
    assert world.alias.get_for_genome(DIGEST) == [ALIAS]
    assert world.asset.seek(DIGEST, "idx", "v1", "index", force_exists=True)


# === Staging ===


@pytest.mark.parametrize("links", ["folder", "files"])
def test_linked_content_is_not_staged(world, theirs, links):
    """An archive of it holds the links, not the files."""
    if links == "folder":
        asset = link_index(world, theirs, "v1")
    else:
        digest = "d" * 64
        folder = world.genome_folder / "data" / DIGEST / "idx" / digest
        folder.mkdir(parents=True)
        (folder / "index.bin").symlink_to(theirs / "index.bin")
        asset = _add(world, folder.relative_to(world.genome_folder), digest=digest)

    with pytest.raises(ValueError, match="outside the genome folder"):
        world.stage.create(asset, world.genome_folder, world.genome_stage_folder)

    assert list(world.stage.list_all()) == []
    assert files_of(world.genome_stage_folder) == {}


def test_an_asset_with_links_to_a_linked_parent_is_staged(world, theirs):
    parent = link_index(world, theirs, "v1")
    folder = write_folder(world.genome_folder / "child", "child")
    target = world.genome_folder / parent.path / "index.bin"
    at = world.genome_folder / "data" / DIGEST / "children" / ("c" * 64)
    (folder / "parent.bin").symlink_to(os.path.relpath(target, at))
    child = world.asset.content.add(
        "index", "child", "children", genome_digest=DIGEST, asset_name="c1", digest="c" * 64
    )
    assert (world.genome_folder / child.path / "parent.bin").read_text() == "index theirs\n"

    staged = world.stage.create(child, world.genome_folder, world.genome_stage_folder)
    assert {s.mode for s in staged} == {"file", "archive"}
