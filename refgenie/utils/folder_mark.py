"""
The mark refgenie leaves in each folder it keeps files in.

``refgenie-folder.yaml`` sits in the genome folder, and in each folder on
another drive that ``move --to`` or ``pull --to`` uses. It names the refgenie
setup that owns the folder: one database, with the ID in its configuration
row. Machines that share one database are one setup. A setup writes into, and
deletes from, only folders that carry its own mark, so two setups never share
files by mistake.

The mark holds only facts that do not change with normal use. The database
holds everything else.
"""

import errno
import os
import socket
import uuid
from contextlib import suppress
from datetime import datetime, timezone
from pathlib import Path

import yaml

from refgenie.exceptions import FolderMarkError, FolderOwnedError
from refgenie.logger import logger

#: The mark's file name.
MARK = "refgenie-folder.yaml"
#: How refgenie arranges files in its folders. Raise it when that changes, so
#: an older refgenie refuses a folder instead of misreading it.
LAYOUT = 1
#: What a marked folder is.
GENOME_FOLDER = "genome_folder"
STORAGE = "storage"

_HEADER = "# refgenie keeps files in this folder. Do not edit or delete this file.\n"
#: What ``open`` raises when this process may not write the folder.
_READ_ONLY = (errno.EACCES, errno.EPERM, errno.EROFS)
#: What ``os.link`` raises on a file system without hard links.
_NO_HARD_LINKS = (errno.EPERM, errno.EOPNOTSUPP, errno.ENOSYS, errno.EXDEV)


def new_setup_id() -> str:
    """A random ID for a new setup: a UUID, such as ``3f9c2a7e-1b4d-...``."""
    return str(uuid.uuid4())


def short(setup_id: str | None) -> str:
    """The first 8 characters of an ID, as messages show it."""
    return (setup_id or "none")[:8]


def describe(mark: dict) -> str:
    """Who a mark says owns its folder, for a message."""
    parts = [f"ID {short(mark.get('setup_id'))}"]
    if mark.get("created"):
        parts.append(f"set up {str(mark['created'])[:10]}")
    if mark.get("genome_folder"):
        parts.append(f"genome folder {mark['genome_folder']}")
    return f"'{mark.get('name', '?')}' ({', '.join(parts)})"


def read(folder: Path) -> dict | None:
    """
    The mark in ``folder``, or None if it has none.

    Raises:
        FolderMarkError: The mark is there but cannot be read.
    """
    path = Path(folder) / MARK
    try:
        text = path.read_text()
    except FileNotFoundError:
        return None
    except OSError as e:
        raise FolderMarkError(f"Cannot read {path}: {e}. Nothing was changed.") from e
    try:
        mark = yaml.safe_load(text)
    except yaml.YAMLError:
        mark = None
    if not isinstance(mark, dict) or not isinstance(mark.get("setup_id"), str):
        raise FolderMarkError(
            f"{path} is not a refgenie mark that can be read. Nothing was changed. If you "
            f"know which refgenie setup the folder belongs to, put back its mark."
        )
    return mark


def claim(
    folder: Path,
    setup_id: str,
    *,
    kind: str,
    genome_folder: Path | None = None,
    take_over: bool = False,
    hint: str = "",
) -> None:
    """
    Mark ``folder`` as this setup's, or check that it already is.

    The mark is created whole or not at all, so of two setups that claim one
    folder at the same moment, only one succeeds. A folder this process may not
    write is left unmarked: a user who only reads a shared genome folder, say.

    Args:
        folder: An existing folder.
        setup_id: This setup's ID.
        kind: ``GENOME_FOLDER`` or ``STORAGE``.
        genome_folder: For ``STORAGE``, the genome folder it belongs to.
        take_over: Replace another setup's mark, or one that cannot be read.
        hint: Added to the message when another setup owns the folder.

    Raises:
        FolderOwnedError: Another setup's mark is there, and not ``take_over``.
        FolderMarkError: The mark cannot be read, or a newer refgenie made it.
    """
    folder = Path(folder)
    text = _render(setup_id, kind=kind, genome_folder=genome_folder)
    try:
        mark = read(folder)
    except FolderMarkError:
        if not take_over:
            raise
        mark = {"setup_id": None}
    if mark is None:
        try:
            if _create(folder / MARK, text):
                return
        except OSError as e:
            if e.errno not in _READ_ONLY:
                raise
            logger.debug(f"Cannot write {folder / MARK}, so {folder} stays unmarked: {e}")
            return
        mark = read(folder) or {"setup_id": None}  # another setup marked it first
    if mark["setup_id"] == setup_id or not take_over:
        _require_own(folder, mark, setup_id, hint)
        return
    logger.warning(f"Taking over {folder} from refgenie setup {describe(mark)}.")
    _replace(folder / MARK, text)


def check(folder: Path, setup_id: str, *, hint: str = "") -> None:
    """
    Like ``claim``, but never writes: a folder with no mark passes.

    Raises:
        FolderOwnedError: Another setup's mark is there.
        FolderMarkError: The mark cannot be read, or a newer refgenie made it.
    """
    mark = read(folder)
    if mark is not None:
        _require_own(folder, mark, setup_id, hint)


def _require_own(folder: Path, mark: dict, setup_id: str, hint: str) -> None:
    if mark["setup_id"] != setup_id:
        raise FolderOwnedError(
            f"{folder} belongs to another refgenie setup, {describe(mark)}. "
            f"Nothing was changed. {hint}".rstrip()
        )
    _check_layout(folder, mark)


def release(folder: Path, setup_id: str | None) -> None:
    """Delete this setup's mark from ``folder``. Another setup's mark stays."""
    try:
        mark = read(folder)
    except FolderMarkError:
        return
    if mark is not None and mark["setup_id"] == setup_id:
        (Path(folder) / MARK).unlink(missing_ok=True)


def storage_root(folder: Path) -> Path | None:
    """
    The folder on another drive that a group's folder there is in.

    The ``<root>`` of ``<root>/data/<genome>/<group>``, or None for a folder
    not laid out that way (a link a user made by hand).
    """
    folder = Path(folder)
    if len(folder.parents) > 2 and folder.parents[1].name == "data":
        return folder.parents[2]
    return None


def release_if_unused(group_folder: Path, setup_id: str | None) -> None:
    """
    Tidy up after a group left ``group_folder`` on another drive.

    Removes the genome's folder there if it is empty, and then, once ``data``
    holds no folder at all, ``data`` (if empty) and this setup's mark. Files
    that are not refgenie's stay where they are.
    """
    root = storage_root(group_folder)
    if root is None:
        return
    data = root / "data"
    with suppress(OSError):
        Path(group_folder).parent.rmdir()
    try:
        if any(entry.is_dir() for entry in data.iterdir()):
            return
    except FileNotFoundError:
        pass
    except OSError:
        return
    with suppress(OSError):
        data.rmdir()
    release(root, setup_id)


def _check_layout(folder: Path, mark: dict) -> None:
    layout = mark.get("layout")
    if not isinstance(layout, int) or layout > LAYOUT:
        raise FolderMarkError(
            f"{folder} was set up by a newer refgenie ({mark.get('created_by', 'unknown')}), "
            f"which arranges files differently. Upgrade refgenie to use it."
        )


def _render(setup_id: str, *, kind: str, genome_folder: Path | None) -> str:
    from refgenie import __version__

    mark: dict = {
        "setup_id": setup_id,
        "name": socket.gethostname(),
        "kind": kind,
    }
    if genome_folder is not None:
        mark["genome_folder"] = str(genome_folder)
    mark |= {
        "layout": LAYOUT,
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "created_by": f"refgenie {__version__}",
    }
    return _HEADER + yaml.safe_dump(mark, sort_keys=False)


def _write_temp(path: Path, text: str) -> Path:
    """``text`` in a new file beside ``path``, flushed to the drive."""
    temp = path.with_name(f".{path.name}.{uuid.uuid4().hex[:12]}")
    with open(temp, "x") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    return temp


def _create(path: Path, text: str) -> bool:
    """Write ``path`` whole, unless it exists. Returns whether it was written."""
    temp = _write_temp(path, text)
    try:
        try:
            os.link(temp, path)  # fails if ``path`` exists, and never leaves half a file
        except FileExistsError:
            return False
        except OSError as e:
            if e.errno not in _NO_HARD_LINKS:
                raise
            try:
                fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
            except FileExistsError:
                return False
            with os.fdopen(fd, "w") as f:
                f.write(text)
                f.flush()
                os.fsync(f.fileno())
    finally:
        temp.unlink(missing_ok=True)
    return True


def _replace(path: Path, text: str) -> None:
    os.replace(_write_temp(path, text), path)
