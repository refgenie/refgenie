"""Asset groups on another drive: moves, kills, drives that are off, and removal."""

import os
import shutil

import pytest

from refgenie.exceptions import AssetGroupBusyError, StorageOfflineError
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

pytestmark = pytest.mark.component


@pytest.fixture
def world(tmp_path):
    return open_index_world(tmp_path / "world")


def _under(root):
    return root / "data" / DIGEST / "idx"


def _home(r):
    return r.asset.storage.home(DIGEST, "idx")


def _move(r, root):
    return r.asset.storage.move(DIGEST, "idx", root)


def _seek(r, name, group="idx"):
    return r.asset.seek(DIGEST, group, name, "index", force_exists=True)


# === Moves killed at every step ===


@pytest.mark.parametrize("trip", ["out", "back", "between"])
def test_a_move_killed_at_any_step_loses_nothing(tmp_path, other_drive, trip):
    """
    Killed before each change it makes, a move leaves the row naming a complete
    copy, and the next run ends with one copy and no leftovers.
    """
    root, saved = tmp_path / "world", tmp_path / "saved"
    drives = [other_drive / "a", other_drive / "b"]
    for drive in drives:
        drive.mkdir()
    r = open_index_world(root)
    add_index(r, "v1")
    external = write_folder(tmp_path / "external", "theirs")
    link_index(r, external, "theirs")
    theirs = files_of(external)
    if trip != "out":
        _move(r, drives[0])
    target = {"out": drives[0], "back": None, "between": drives[1]}[trip]
    original = files_of(_home(r).resolve())
    r.database_engine.dispose()
    shutil.copytree(root, saved / "world", symlinks=True)
    shutil.copytree(other_drive, saved / "drive", symlinks=True)

    step, killed = 0, True
    while killed:
        step += 1
        for folder, copy in ((root, "world"), (other_drive, "drive")):
            shutil.rmtree(folder)
            shutil.copytree(saved / copy, folder, symlinks=True)

        killed = was_killed(step, lambda: _move(open_index_world(root), target))

        r = open_index_world(root)
        named = r.asset.storage.recorded(DIGEST, "idx") or _home(r)
        assert original.items() <= files_of(named.resolve()).items(), f"lost at step {step}"
        if step % 2:  # any command that uses the group puts it right
            with r.asset.storage.use(DIGEST, "idx"):
                pass
            assert files_of(_home(r).resolve()) == original, f"not repaired at step {step}"
            assert leftovers(root, other_drive) == [], f"left over at step {step}"
        else:  # a drive with a leftover copy can be off when the next command runs
            for drive in drives:
                if not named.is_relative_to(drive):
                    off = drive.rename(other_drive / "off")
                    with r.asset.storage.use(DIGEST, "idx"):
                        pass
                    off.rename(drive)
        new = _move(r, target)

        assert files_of(new) == original, f"lost at step {step}"
        assert leftovers(root, other_drive) == [], f"left over at step {step}"
        copies = [p.parent for f in (root, other_drive) for p in f.rglob("index.bin")]
        assert len([c for c in copies if not c.is_relative_to(r.alias_folder)]) == 1, (
            f"not one copy at step {step}: {copies}"
        )
        assert _seek(r, "v1") and files_of(external) == theirs
        r.database_engine.dispose()
    assert step > 10, "the kills did not reach the move"


def test_a_move_is_refused_while_the_group_is_in_use(world, other_drive):
    add_index(world, "v1")
    original = files_of(_home(world))
    with world.asset.storage.use(DIGEST, "idx"):
        with pytest.raises(AssetGroupBusyError):
            _move(world, other_drive)
    assert files_of(_home(world)) == original
    assert not _under(other_drive).exists()


def test_a_copy_that_differs_is_not_used(world, other_drive, monkeypatch):
    add_index(world, "v1")
    original = files_of(_home(world))
    real = shutil.copyfile

    def damage(source, dest, **kwargs):
        real(source, dest, **kwargs)
        with open(dest, "a") as f:
            f.write("bit rot")
        return dest

    monkeypatch.setattr(shutil, "copyfile", damage)
    with pytest.raises(OSError, match="not the same"):
        _move(world, other_drive)

    assert files_of(_home(world)) == original and not _home(world).is_symlink()
    assert leftovers(world.genome_folder, other_drive) == []
    assert not _under(other_drive).exists()


def test_a_folder_with_other_files_is_not_taken(world, other_drive):
    add_index(world, "v1")
    (_under(other_drive)).mkdir(parents=True)
    (_under(other_drive) / "theirs").write_text("keep")

    with pytest.raises(ValueError, match="already holds files"):
        _move(world, other_drive)

    assert files_of(_under(other_drive)) == {"theirs": "keep"}
    assert not _home(world).is_symlink()


# === Links between assets ===


def test_a_link_to_a_parent_opens_after_each_move(world, other_drive):
    """Colocation links are relative at home, and cannot be on another drive."""
    parent = add_index(world, "p1", group="parents")
    child_folder = write_folder(world.genome_folder / "child", "child")
    (child_folder / "parent.bin").symlink_to(
        os.path.relpath(
            world.genome_folder / parent.path / "index.bin",
            # where the link is read from once refgenie has placed the asset
            world.genome_folder / "data" / DIGEST / "idx" / "digest",
        )
    )
    child = world.asset.content.add(
        "index", "child", "idx", genome_digest=DIGEST, asset_name="c1", digest="c" * 64
    )
    link = world.genome_folder / child.path / "parent.bin"
    before = os.readlink(link)
    assert link.read_text() == "index p1\n"

    _move(world, other_drive)
    assert link.read_text() == "index p1\n"
    _move(world, None)
    assert link.read_text() == "index p1\n" and os.readlink(link) == before


# === The drive is off ===


@pytest.fixture
def drive_off(world, other_drive):
    """A moved group with an owned and an external asset, and its drive off."""
    theirs = write_folder(other_drive / "theirs", "theirs")
    root = other_drive / "root"
    root.mkdir()
    add_index(world, "v1")
    link_index(world, theirs, "ext")
    _move(world, root)
    off = other_drive / "off"
    root.rename(off)
    return world, root, off


def test_commands_fail_and_write_nothing_while_the_drive_is_off(drive_off, tmp_path):
    r, root, off = drive_off
    before = sorted(p for p in (r.genome_folder / "data").rglob("*"))
    other = tmp_path / "other"
    other.mkdir()

    with pytest.raises(StorageOfflineError):
        add_index(r, "v2")
    with pytest.raises(StorageOfflineError):
        _move(r, other)
    with pytest.raises(StorageOfflineError):
        _move(r, None)
    with pytest.raises(StorageOfflineError):
        _move(r, root)
    with pytest.raises(StorageOfflineError):
        r.asset.rename("idx", "v1", "v9", genome_digest=DIGEST)
    with pytest.raises(StorageOfflineError):
        r.set_genome_alias("g2", genome_digest=DIGEST)
    with pytest.raises(StorageOfflineError):
        r.asset.remove("idx", "v1", genome_digest=DIGEST)
    with pytest.raises(StorageOfflineError):
        r.genome.remove(DIGEST)
    with pytest.raises(StorageOfflineError):
        _seek(r, "v1")

    assert sorted(p for p in (r.genome_folder / "data").rglob("*")) == before
    assert not root.exists() and list(other.iterdir()) == []
    assert r.alias.get_for_genome(DIGEST) == [ALIAS]
    listing = r.asset.list_all()
    assert listing.offline == {DIGEST: {"idx:v1", "idx:ext"}} and listing.missing == {}

    off.rename(root)
    assert _seek(r, "v1") and _seek(r, "ext")


def test_a_drive_mounted_elsewhere_is_only_pointed_to(drive_off):
    r, root, off = drive_off
    held = files_of(_under(off))

    _move(r, off)

    assert files_of(_under(off)) == held and not root.exists()
    assert _seek(r, "v1") and _seek(r, "ext")


def test_a_group_with_other_files_is_not_pointed_to(drive_off):
    r, root, off = drive_off
    digest = r.asset.get("idx", "v1", genome_digest=DIGEST).digest
    (_under(off) / digest / "part" / "more.bin").unlink()
    with pytest.raises(StorageOfflineError):
        _move(r, off)
    assert r.asset.storage.recorded(DIGEST, "idx") == _under(root)


def test_a_group_linked_by_hand_can_be_moved(world, tmp_path, other_drive):
    """Users did this before ``move`` existed. Refgenie takes the link over."""
    by_hand = tmp_path / "byhand"
    by_hand.mkdir()
    _home(world).parent.mkdir(parents=True)
    _home(world).symlink_to(by_hand)
    add_index(world, "v1")
    assert world.asset.storage.recorded(DIGEST, "idx") == by_hand
    held = files_of(by_hand)

    assert files_of(_move(world, other_drive)) == held and not by_hand.exists()
    assert files_of(_move(world, None)) == held and not _under(other_drive).exists()
    assert leftovers(world.genome_folder, tmp_path, other_drive) == []


def test_drop_offline_leaves_the_files_on_the_drive(drive_off):
    r, root, off = drive_off
    held = files_of(_under(off))

    for name in ("v1", "ext"):
        r.asset.remove("idx", name, genome_digest=DIGEST, drop_offline=True)

    assert not r.asset.group.exists("idx", genome_digest=DIGEST)
    assert not os.path.lexists(_home(r))
    assert files_of(_under(off)) == held


def test_a_lost_group_link_is_put_back(world, other_drive):
    add_index(world, "v1")
    _move(world, other_drive)
    _home(world).unlink()

    assert world.asset.list_all().missing == {}
    assert _home(world).is_symlink() and _seek(world, "v1")


# === Removing ===


@pytest.fixture
def mixed_group(world, other_drive, tmp_path):
    """A moved group with an owned and an external asset, and a stranger's files beside it."""
    theirs = write_folder(tmp_path / "theirs", "theirs")
    add_index(world, "v1")
    link_index(world, theirs, "ext")
    _move(world, other_drive)
    (other_drive / "notes.txt").write_text("keep")
    (other_drive / "data" / "notes.txt").write_text("keep")
    return world, theirs


KEPT = {"notes.txt": "keep", "data/notes.txt": "keep"}


def test_remove_deletes_a_moved_groups_files_and_nothing_else(mixed_group, other_drive):
    r, theirs = mixed_group
    before = files_of(theirs)

    r.asset.remove("idx", "ext", genome_digest=DIGEST)
    assert files_of(theirs) == before and _seek(r, "v1")
    assert len(list(_under(other_drive).iterdir())) == 1

    r.asset.remove("idx", "v1", genome_digest=DIGEST)
    assert files_of(other_drive) == KEPT and not _under(other_drive).exists()
    assert not os.path.lexists(_home(r))


def test_genome_remove_deletes_a_moved_groups_files_and_nothing_else(mixed_group, other_drive):
    r, theirs = mixed_group
    before = files_of(theirs)
    r.genome.remove(DIGEST)
    assert files_of(other_drive) == KEPT and not _under(other_drive).exists()
    assert files_of(theirs) == before


def test_purge_deletes_moved_groups_files_and_nothing_else(mixed_group, other_drive):
    r, theirs = mixed_group
    before = files_of(theirs)
    (_under(other_drive) / "stray.txt").write_text("keep")

    r.database.purge(force=True)

    stray = _under(other_drive).relative_to(other_drive) / "stray.txt"
    assert files_of(other_drive) == {**KEPT, stray.as_posix(): "keep"}
    assert files_of(theirs) == before


def test_a_failed_add_to_a_moved_group_gives_the_folder_back(world, other_drive):
    add_index(world, "v1")
    _move(world, other_drive)
    folder = write_folder(world.genome_folder / "mine", "mine")
    (folder / "index.bin").unlink()  # the asset class needs it
    held, mine = files_of(_under(other_drive)), files_of(folder)

    with pytest.raises(Exception):
        world.asset.content.add("index", "mine", "idx", genome_digest=DIGEST, asset_name="v2")

    assert files_of(folder) == mine and files_of(_under(other_drive)) == held
