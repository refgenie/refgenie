"""
GroupStorage - where an asset group's files are, and the lock on them.

Reached as ``rgc.asset.storage``. A group's home folder is
``data/<genome>/<group>`` in the genome folder. ``move`` can keep the files on
another drive instead, in ``<root>/data/<genome>/<group>``: the home folder is
then one symlink to it, and ``AssetGroup.storage_folder`` records it.

Two rules keep a killed run, or two runs at once, from losing files:

- The row always names a complete copy, and no copy is deleted until the row
  and the home folder both name another one.
- Unfinished work sits in ``.tmp-`` paths beside the files, so on their drive.
  Every command that touches a group's files holds its lock (``use``). Whoever
  gets the lock alone first puts right what a killed run left (``_settle``).

A folder on another drive carries this setup's mark (``refgenie.utils.folder_mark``)
before any group goes in it, and every command checks the mark, so two setups
never keep groups in one folder.
"""

import errno
import fcntl
import os
import shutil
import socket
import time
import uuid
from collections.abc import Callable, Iterator
from contextlib import contextmanager, suppress
from pathlib import Path
from typing import TypeVar

from refgenie.db.cleanup import remove_group_link
from refgenie.db.engine import Engine
from refgenie.db.queries import asset as asset_queries
from refgenie.db.queries import asset_group as queries
from refgenie.db.queries import configuration as configuration_queries
from refgenie.db.tables import AssetGroup
from refgenie.exceptions import (
    AssetGroupBusyError,
    RefgenieError,
    StorageOfflineError,
)
from refgenie.logger import logger
from refgenie.managers.base import ResourceManager
from refgenie.models import GenomeDigest
from refgenie.utils import folder_mark
from refgenie.utils.digest import directory_size, file_digest

T = TypeVar("T")

#: Start of every temporary name, in a group folder or beside it.
TEMP = ".tmp-"
#: In a folder on another drive that a move has not finished with: a file
#: holding the name of that move's note (see ``GroupStorage._copy_group``).
MOVING = f"{TEMP}moving"
#: In a pull's temporary folder: the copy being replaced.
REPLACED = "replaced"

#: What flock raises on a file system that has no locks.
_NO_LOCKS = (errno.ENOLCK, errno.ENOSYS, errno.EOPNOTSUPP)

# To ask whether a drive is on, use ``os.path.isdir``. Before Python 3.14
# ``Path.is_dir`` raises on a stale network mount, instead of returning False.


def _try_flock(fd: int, kind: int) -> bool:
    """Take a lock, or change the one held. False if another holder is in the way."""
    try:
        fcntl.flock(fd, kind | fcntl.LOCK_NB)
    except BlockingIOError:
        return False
    return True


def temp_path(path: Path) -> Path:
    """An unused temporary path beside ``path``, so on the same drive."""
    return path.with_name(f"{TEMP}{path.name}-{uuid.uuid4().hex[:12]}")


def _temps_of(path: Path) -> list[Path]:
    """What ``temp_path(path)`` made and nobody removed."""
    if not os.path.isdir(path.parent):
        return []
    # An exact match: the temporary paths of group "a-b" also start with ".tmp-a-".
    return [p for p in path.parent.iterdir() if p.name[:-13] == f"{TEMP}{path.name}"]


def link_target(link: Path) -> Path | None:
    """Where ``link`` points, as an absolute path. None if it is not a link."""
    if not link.is_symlink():
        return None
    return Path(os.path.normpath(link.parent / os.readlink(link)))


def point_link(link: Path, target: Path | str) -> None:
    """Make ``link`` a symlink to ``target`` in one step. Fails over a real folder."""
    if link.is_symlink() and os.readlink(link) == str(target):
        return
    link.parent.mkdir(parents=True, exist_ok=True)
    temp = temp_path(link)
    temp.symlink_to(target)
    try:
        os.replace(temp, link)
    except OSError:
        temp.unlink()
        raise


def delete(path: Path) -> None:
    """Delete a folder, a file or a link (never what a link points to), if it is there."""
    if path.is_dir() and not path.is_symlink():
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)


def _delete_leftover(path: Path) -> None:
    """Delete what a move or a killed command left. A failure is logged, and stops nothing."""
    logger.debug(f"Removing {path}")
    try:
        delete(path)
    except OSError as e:
        logger.warning(f"Could not delete the leftover {path}: {e}")


def _flush(path: Path) -> None:
    """Write a file or folder through to its disk."""
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    except OSError:
        if not path.is_dir():  # some network drives cannot flush a folder
            raise
    finally:
        os.close(fd)


def _copy_checked(source: Path, dest: Path) -> None:
    """
    Copy a folder, file or link, keeping links as links, then check every file.

    Raises:
        OSError: If the copy fails or a copied file differs. ``dest`` may be left
            half made; ``source`` is untouched.
    """
    if source.is_symlink():
        dest.symlink_to(os.readlink(source))
        return
    if source.is_dir():
        try:
            shutil.copytree(source, dest, symlinks=True)
        except shutil.Error as e:  # holds a list of (source, dest, reason); one is enough
            raise OSError(e.args[0][0][2]) from e
    else:
        shutil.copy2(source, dest)
    for old in [source, *source.rglob("*")]:
        if old.is_symlink():
            continue
        new = dest / old.relative_to(source)
        if old.is_file() and file_digest(old) != file_digest(new):
            raise OSError(f"The copy of {old} is not the same as the original.")
        _flush(new)


def _rebase_links(copy: Path, at: Path, genome_folder: Path, away: bool) -> None:
    """
    Make a copied asset's links to other assets open from its new place.

    ``at`` is the asset's path under the genome folder, which relative links are
    read from. On another drive (``away``) such a link must be absolute; in the
    genome folder it is relative, so the folder stays movable. A link within the
    asset, and an absolute one to somewhere else, stays as it is.
    """
    links = [copy] if copy.is_symlink() else [p for p in copy.rglob("*") if p.is_symlink()]
    for link in links:
        where = at / link.relative_to(copy)
        target = os.readlink(link)
        real = Path(os.path.normpath(where.parent / target))
        if os.path.isabs(target):
            if not real.is_relative_to(genome_folder):
                continue
        elif real.is_relative_to(at):
            continue
        wanted = str(real) if away else os.path.relpath(real, where.parent)
        if wanted != target:
            link.unlink()
            link.symlink_to(wanted)


def place(source: Path, dest: Path) -> None:
    """
    Move ``source`` to ``dest``. Across drives, where a rename fails, it is
    copied beside ``dest`` and checked before the original is deleted.
    """
    try:
        os.rename(source, dest)
        return
    except OSError as e:
        if e.errno != errno.EXDEV:
            raise
    temp = temp_path(dest)
    try:
        _copy_checked(source, temp)
        os.rename(temp, dest)
    except BaseException:
        shutil.rmtree(temp, ignore_errors=True)
        raise
    shutil.rmtree(source, ignore_errors=True)
    if source.exists():
        logger.warning(f"{source} was copied to {dest}, but could not all be deleted.")


class GroupStorage(ResourceManager):
    """The folders of asset groups: locking, repair, and moves between drives."""

    def __init__(self, database_engine: Engine, genome_folder: Path):
        """
        Initialize the GroupStorage.

        Args:
            database_engine: The database engine.
            genome_folder: Path to genome data folder (holds ``data/``).
        """
        super().__init__(database_engine)
        self._genome_folder = genome_folder

    def home(self, genome_digest: GenomeDigest, asset_group_name: str) -> Path:
        """The group's path under the genome folder: a folder, or a link to one."""
        return self._genome_folder / "data" / genome_digest / asset_group_name

    def recorded(self, genome_digest: GenomeDigest, asset_group_name: str) -> Path | None:
        """The folder on another drive the catalog says holds the group, or None."""
        with self._database_session as session:
            group = queries.find(session, genome_digest, asset_group_name)
        return Path(group.storage_folder) if group and group.storage_folder else None

    def _record(
        self, genome_digest: GenomeDigest, asset_group_name: str, folder: Path | None
    ) -> None:
        """Commit where the group's files are, if the group is in the catalog."""
        with self._database_session as session:
            group = queries.find(session, genome_digest, asset_group_name)
            if group is not None:
                group.storage_folder = None if folder is None else str(folder)
                session.add(group)
                session.commit()

    # === The lock ===

    @contextmanager
    def use(
        self,
        genome_digest: GenomeDigest,
        asset_group_name: str,
        *,
        alone: bool = False,
        offline_ok: bool = False,
    ) -> Iterator[Path]:
        """
        Hold a group's lock while working on its files. Yields its home folder.

        Commands share the lock, and a command may nest it (a pull calls
        ``add``). ``move`` takes it alone, and fails if anyone holds it. The
        system releases it when the process ends, however it ends.

        Args:
            genome_digest: The genome digest.
            asset_group_name: The name of the asset group.
            alone: Refuse to share the lock.
            offline_ok: Go on when the group's drive is not reachable.

        Raises:
            AssetGroupBusyError: ``alone``, and another command holds the lock.
            StorageOfflineError: The group's drive is not reachable.
            FolderOwnedError: The group's folder on another drive carries
                another setup's mark.
        """
        locks = self._genome_folder / ".locks"
        locks.mkdir(parents=True, exist_ok=True)
        fd = os.open(locks / f"{genome_digest}-{asset_group_name}", os.O_CREAT | os.O_RDWR, 0o666)
        try:
            self._lock(fd, genome_digest, asset_group_name, alone)
            if not offline_ok:
                self._require_online(genome_digest, asset_group_name)
            folder = self.recorded(genome_digest, asset_group_name)
            if (
                folder is not None
                and (root := folder_mark.storage_root(folder))
                and os.path.isdir(root)
            ):
                self._claim_root(root)
            yield self.home(genome_digest, asset_group_name)
        finally:
            os.close(fd)

    def _lock(
        self, fd: int, genome_digest: GenomeDigest, asset_group_name: str, alone: bool
    ) -> None:
        """
        Take the lock, settling the group first when no one else holds it.

        Polls instead of waiting for a shared lock: if the move being waited for
        is killed, someone has to get the lock alone and settle the group.
        """
        waits = unsettled = 0
        while True:
            try:
                first = _try_flock(fd, fcntl.LOCK_EX)
            except OSError as e:
                if e.errno not in _NO_LOCKS:
                    raise
                if alone:
                    raise RefgenieError(
                        f"{self._genome_folder} is on a file system without file locks, "
                        f"so refgenie cannot safely move '{asset_group_name}'."
                    ) from e
                logger.info(f"No file locks in {self._genome_folder}; going on without one.")
                return
            if first:
                self._settle(genome_digest, asset_group_name)
            if alone:
                if first:
                    return
                raise AssetGroupBusyError(asset_group_name)
            if _try_flock(fd, fcntl.LOCK_SH):
                if self._is_settled(genome_digest, asset_group_name):
                    return
                unsettled += 1
                if unsettled == 50:
                    raise AssetGroupBusyError(asset_group_name)
            waits += 1
            if waits == 20:
                logger.warning(f"Waiting for another refgenie command to move '{asset_group_name}'")
            time.sleep(0.1)

    def _is_settled(self, genome_digest: GenomeDigest, asset_group_name: str) -> bool:
        """Whether the home folder is what the row says (or the drive is off)."""
        folder = self.recorded(genome_digest, asset_group_name)
        if folder is None or not os.path.isdir(folder):
            return True
        home = self.home(genome_digest, asset_group_name)
        return home.is_symlink() and os.readlink(home) == str(folder)

    def _require_online(self, genome_digest: GenomeDigest, asset_group_name: str) -> None:
        """Raise ``StorageOfflineError`` if the group's files cannot be reached."""
        home = self.home(genome_digest, asset_group_name)
        folder = self.recorded(genome_digest, asset_group_name) or link_target(home)
        if folder is not None and not os.path.isdir(folder):
            raise StorageOfflineError(
                f"'{asset_group_name}' is kept in {folder}, which is not reachable. "
                f"Is the drive mounted?"
            )

    def repair(self, genome_digest: GenomeDigest, asset_group_name: str) -> None:
        """
        Put back a lost home link if the folder it should point to is there.

        For commands that only read, so a user who may not write here gets a
        warning, not an error.
        """
        folder = self.recorded(genome_digest, asset_group_name)
        home = self.home(genome_digest, asset_group_name)
        if folder is None or os.path.lexists(home) or not os.path.isdir(folder):
            return
        try:
            with self.use(genome_digest, asset_group_name):
                pass
        except (OSError, RefgenieError) as e:
            logger.warning(f"Could not put back the link {home} -> {folder}: {e}")

    def is_online(self, group: AssetGroup) -> bool:
        """Whether a group's drive is reachable, for a listing. Puts back a lost link."""
        home = self.home(group.genome_digest, group.name)
        if group.storage_folder:
            if not os.path.isdir(group.storage_folder):
                return False
            self.repair(group.genome_digest, group.name)
        return not home.is_symlink() or os.path.isdir(home)

    def require_online(self, genome_digest: GenomeDigest, asset_group_name: str) -> None:
        """
        Check that a group's files can be read, putting back a lost link first.

        Raises:
            StorageOfflineError: The group's drive is not reachable.
        """
        self.repair(genome_digest, asset_group_name)
        self._require_online(genome_digest, asset_group_name)

    # === Putting right what a killed command left ===

    def _settle(self, genome_digest: GenomeDigest, asset_group_name: str) -> None:
        """
        Make the home folder match the row and clear leftovers. Needs the lock alone.

        Does nothing while the group's drive is off.
        """
        home = self.home(genome_digest, asset_group_name)
        folder = self.recorded(genome_digest, asset_group_name)
        if folder is not None:
            if not os.path.isdir(folder):
                return
            self._point_home(home, folder)
        for temp in _temps_of(home):
            is_note = temp.is_file() and not temp.is_symlink()
            if not is_note or self._finish_move(temp, home, folder, self._setup_id()):
                _delete_leftover(temp)
        if not os.path.isdir(home):
            return
        for temp in home.glob(f"{TEMP}*"):
            content = home / temp.name[len(TEMP) : -13]
            replaced = temp / REPLACED
            # Not through a link: that could be a user's own folder.
            if not temp.is_symlink() and replaced.is_dir() and not os.path.lexists(content):
                logger.warning(f"Putting back {content}, which an interrupted pull was replacing.")
                os.rename(replaced, content)
            _delete_leftover(temp)

    @staticmethod
    def _finish_move(note: Path, home: Path, folder: Path | None, setup_id: str) -> bool:
        """
        Delete what a move left on other drives, finished or not. ``note`` names the folders.

        Only a folder that this very move marked is deleted, and never one that
        the row names (``folder``) or ``home`` points to. It gets the note's
        name first, so a delete killed partway is found again. A drive's folder
        that no group is left in loses this setup's mark.

        Returns:
            bool: False if one of the drives is off, so the note is still needed.
        """
        finished = True
        for moved in map(Path, note.read_text().splitlines()):
            # The drive's folder, not ``moved.parent``: a killed tidy-up may have removed that.
            if not os.path.isdir(folder_mark.storage_root(moved) or moved.parent):  # drive off
                finished = False
                continue
            doomed = moved.with_name(note.name)
            marker = moved / MOVING
            in_use = moved in (folder, link_target(home)) or not os.path.isdir(home)
            if not in_use and marker.is_file() and marker.read_text() == note.name:
                os.rename(moved, doomed)
            _delete_leftover(doomed)
            if not in_use and not os.path.lexists(moved):
                folder_mark.release_if_unused(moved, setup_id)
        return finished

    def _point_home(self, home: Path, folder: Path) -> None:
        """Make ``home`` a link to ``folder``, after copying over what only ``home`` has."""
        if home.is_dir() and not home.is_symlink():
            for entry in home.iterdir():
                if not entry.name.startswith(TEMP) and not os.path.lexists(folder / entry.name):
                    self._copy_entry(entry, folder / entry.name, home, away=True)
            os.rename(home, temp_path(home))  # deleted by _settle
        point_link(home, folder)

    def _copy_entry(self, entry: Path, dest: Path, home: Path, *, away: bool) -> None:
        """Copy one asset of a group, a linked one as its link, to a drive ``away`` or back."""
        temp = temp_path(dest)  # so a killed copy is never taken for a whole one
        _copy_checked(entry, temp)
        _rebase_links(temp, home / entry.name, self._genome_folder, away)
        os.rename(temp, dest)

    # === Replacing one asset's content ===

    def swap_in(
        self, content_dir: Path, fetch: Callable[[Path], None], register: Callable[[], T]
    ) -> T:
        """
        Fill ``content_dir`` from a temporary folder beside it, then register it.

        What ``content_dir`` held is kept until ``register`` returns, and put
        back if anything fails. Call it while holding the group (``use``).

        Args:
            content_dir: The digest-addressed content folder to fill or replace.
            fetch: Writes the new content at the path it is given.
            register: Records the content. Runs with it in place.

        Returns:
            What ``register`` returned.
        """
        work = temp_path(content_dir)
        fresh, replaced = work / content_dir.name, work / REPLACED
        work.mkdir(parents=True)
        swapped = False
        try:
            fetch(fresh)
            if os.path.lexists(content_dir):
                os.rename(content_dir, replaced)
            os.rename(fresh, content_dir)
            swapped = True
            result = register()
        except BaseException:
            # Renames, not deletes, so a second failure here loses nothing.
            if swapped and (replaced.exists() or not self._has_row(content_dir.name)):
                os.rename(content_dir, fresh)
            if replaced.exists():
                os.rename(replaced, content_dir)
            shutil.rmtree(work, ignore_errors=True)
            raise
        shutil.rmtree(work, ignore_errors=True)
        return result

    def _has_row(self, digest: str) -> bool:
        with self._database_session as session:
            return asset_queries.find_by_digest(session, digest) is not None

    def drop_empty(
        self, genome_digest: GenomeDigest, asset_group_name: str, *, unlink: bool
    ) -> None:
        """Remove the folders of a group that got no files after all, and the link ``start`` made."""
        home = self.home(genome_digest, asset_group_name)
        if unlink:
            remove_group_link(home, self._setup_id())
        for folder in (home, home.parent):
            with suppress(OSError):  # not empty, or not there
                folder.rmdir()

    # === Which setup owns a folder on another drive ===

    def _setup_id(self) -> str:
        with self._database_session as session:
            return configuration_queries.get_latest(session).setup_id

    def _claim_root(self, root: Path) -> None:
        """Mark ``root`` as this setup's, or check that it is."""
        folder_mark.claim(
            root,
            self._setup_id(),
            kind=folder_mark.STORAGE,
            genome_folder=self._genome_folder,
            hint=_own_folder_hint(root),
        )

    # === Choosing the drive ===

    def _folder_under(self, genome_digest: GenomeDigest, asset_group_name: str, root: Path) -> Path:
        """
        The folder for a group under ``root``, which must be there already.

        Raises:
            StorageOfflineError: ``root`` does not exist: most likely its drive is off.
            ValueError: ``root`` is not absolute, or is in the genome folder.
            FolderOwnedError: ``root`` carries another setup's mark.
        """
        if not root.is_absolute():
            raise ValueError(f"{root} is not an absolute path.")
        if not os.path.isdir(root):
            raise StorageOfflineError(f"{root} is not an existing folder. Is the drive mounted?")
        if root.resolve().is_relative_to(self._genome_folder.resolve()):
            raise ValueError(
                f"{root} is in the genome folder. Give a folder on another drive. To bring files "
                f"back, use: refgenie move <genome>/{asset_group_name} --to genome-folder"
            )
        folder_mark.check(root, self._setup_id(), hint=_own_folder_hint(root))
        return root / "data" / genome_digest / asset_group_name

    @staticmethod
    def _require_empty(folder: Path) -> None:
        """Raise ``ValueError`` if a folder that a group is to be put in already holds files."""
        if folder.is_symlink() or folder.is_file() or (folder.is_dir() and any(folder.iterdir())):
            raise ValueError(
                f"{folder} already holds files, perhaps from another refgenie. Nothing was changed."
            )

    def _warn_if_same_drive(self, root: Path) -> None:
        if os.stat(root).st_dev == os.stat(self._genome_folder).st_dev:
            logger.warning(
                f"{root} is on the same drive as the genome folder. If it should be another "
                f"drive, check that the drive is mounted."
            )

    def check_start(
        self, genome_digest: GenomeDigest, asset_group_name: str, root: Path
    ) -> Path | None:
        """
        The folder ``start`` would use under ``root``, or None if the group is there already.

        Raises:
            StorageOfflineError: ``root``, or the group's own drive, is not reachable.
            ValueError: ``root`` cannot be used, or the group has files somewhere else.
        """
        folder = self._folder_under(genome_digest, asset_group_name, root)
        self._require_online(genome_digest, asset_group_name)
        home = self.home(genome_digest, asset_group_name)
        if link_target(home) == folder:
            return None
        if home.is_dir() and any(not e.name.startswith(TEMP) for e in home.iterdir()):
            raise ValueError(
                f"'{asset_group_name}' already has files in {link_target(home) or home}. "
                f"To move them, use: refgenie move <genome>/{asset_group_name} --to {root}"
            )
        return folder

    def start(self, genome_digest: GenomeDigest, asset_group_name: str, root: Path) -> None:
        """Keep a group that has no files yet under ``root``. See ``check_start``."""
        with self.use(genome_digest, asset_group_name, alone=True) as home:
            folder = self.check_start(genome_digest, asset_group_name, root)
            if folder is None:
                return
            self._require_empty(folder)
            self._warn_if_same_drive(root)
            self._claim_root(root)
            folder.mkdir(parents=True, exist_ok=True)
            # A new group has no row yet: ``add`` records the folder when it makes one.
            self._record(genome_digest, asset_group_name, folder)
            self._point_home(home, folder)
            self._settle(genome_digest, asset_group_name)

    def move(self, genome_digest: GenomeDigest, asset_group_name: str, root: Path | None) -> Path:
        """
        Move a group's files to ``<root>/data/<genome>/<group>``, or back home.

        The copy is made and checked before the catalog names it, and the old
        files are deleted only after that. An external asset's link moves; its
        files are not touched. If the group's own drive is gone and ``root``
        already holds its files (the drive is now mounted somewhere else), only
        the record changes.

        Args:
            genome_digest: The genome digest.
            asset_group_name: The name of the asset group.
            root: An existing folder, or None for the genome folder.

        Returns:
            The folder that holds the files now.

        Raises:
            MissingAssetGroupError: If the asset group does not exist.
            AssetGroupBusyError: If another command is using the group.
            StorageOfflineError: If ``root`` or the group's drive is not reachable.
            ValueError: If ``root`` cannot be used.
        """
        with self._database_session as session:
            queries.get(session, genome_digest, asset_group_name)
        with self.use(genome_digest, asset_group_name, alone=True, offline_ok=True) as home:
            new = home
            if root is not None:
                new = self._folder_under(genome_digest, asset_group_name, root)
            recorded = self.recorded(genome_digest, asset_group_name)
            old = recorded or link_target(home) or home
            if old == new:
                logger.warning(f"'{asset_group_name}' is already in {new}.")
                return new
            if not os.path.isdir(old):
                if not self._holds_group(genome_digest, asset_group_name, new):
                    raise StorageOfflineError(
                        f"'{asset_group_name}' is kept in {old}, which is not reachable, and "
                        f"{new} does not hold the same files. Is the drive mounted?"
                    )
                if root is not None:
                    self._claim_root(root)
                self._record(genome_digest, asset_group_name, None if new == home else new)
                self._settle(genome_digest, asset_group_name)
                return new
            if root is not None:
                self._require_empty(new)
                self._warn_if_same_drive(root)
                self._claim_root(root)
            if recorded is None and old != home:  # a link the user made
                self._record(genome_digest, asset_group_name, old)
            self._copy_group(genome_digest, asset_group_name, old, new)
            return new

    def _holds_group(
        self, genome_digest: GenomeDigest, asset_group_name: str, folder: Path
    ) -> bool:
        """Whether ``folder`` holds the files of every asset in the group, by total size."""
        with self._database_session as session:
            assets = asset_queries.list_all(session, [genome_digest], asset_group_name)
        for asset in assets:
            content = folder / asset.digest
            if not asset.external and not (
                os.path.isdir(content) and directory_size(content) == asset.size
            ):
                return False
        return os.path.isdir(folder) and bool(assets)

    def _copy_group(
        self, genome_digest: GenomeDigest, asset_group_name: str, old: Path, new: Path
    ) -> None:
        """
        Copy a group from ``old`` to ``new``, record it there, and delete ``old``.

        Killed at any point, the row names a complete copy. A note beside the
        home folder lists the other folders used. Each holds a marker with the
        note's name until the move is done with it, and the copy on another drive
        is made under that name, so ``_settle`` can find and delete what is left.
        """
        home = self.home(genome_digest, asset_group_name)
        note = temp_path(home)
        copy = temp_path(home) if new == home else new.with_name(note.name)
        new.parent.mkdir(parents=True, exist_ok=True)
        try:
            note.write_text("\n".join(str(folder) for folder in (old, new) if folder != home))
            copy.mkdir()
            for entry in old.iterdir():
                if not entry.name.startswith(TEMP):
                    self._copy_entry(entry, copy / entry.name, home, away=new != home)
            if old != home:
                (old / MOVING).write_text(note.name)
            if new == home:
                _flush(copy)
                home.unlink()  # a folder cannot replace a link in one step
                os.rename(copy, home)
                _flush(home.parent)
                self._record(genome_digest, asset_group_name, None)
            else:
                (copy / MOVING).write_text(note.name)
                _flush(copy)
                os.rename(copy, new)
                _flush(new.parent)
                self._record(genome_digest, asset_group_name, new)
        except BaseException:
            shutil.rmtree(copy, ignore_errors=True)
            with suppress(OSError):
                self._settle(genome_digest, asset_group_name)
            raise
        # Points the home folder at ``new`` and deletes ``old``.
        self._settle(genome_digest, asset_group_name)


def _own_folder_hint(root: Path) -> str:
    return (
        f"Give each refgenie setup its own folder on the drive, "
        f"such as {root / socket.gethostname()}"
    )
