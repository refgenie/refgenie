"""Assets with small files, where those files are, and commands killed partway."""

import os
import shutil
import traceback
from pathlib import Path

from refgenie.models import GenomeDigest
from tests.support.factories import TESTS_DATA_DIR

#: The genome of ``open_index_world``, and its alias.
DIGEST = GenomeDigest("kN9XHLKLS_u7ei2GH87H-qpQrkz8moPB")
ALIAS = "g1"

_KILLED = 9
#: Every call that changes a folder, as module and name.
_CHANGES = [
    *((os, name) for name in ("rename", "replace", "unlink", "rmdir", "symlink", "mkdir")),
    (shutil, "copyfile"),
]


def open_index_world(root: Path):
    """The Refgenie kept under ``root``, made on the first call. Its catalog is a file."""
    from sqlmodel import create_engine

    from refgenie import Refgenie

    root = Path(root)
    new = not root.exists()
    root.mkdir(parents=True, exist_ok=True)
    r = Refgenie(
        database_engine=create_engine(f"sqlite:///{root / 'catalog.sqlite'}"),
        suppress_migrations=True,
    )
    if new:
        r.database.init(genome_folder=root / "genomes", genome_stage_folder=root / "stage")
        r.asset_class.add(TESTS_DATA_DIR / "index_asset_class.yaml")
        r.genome.initialize_genome(
            fasta_file_path=TESTS_DATA_DIR / "t7.fa", alias_names=[ALIAS], description="Test genome"
        )
        assert r.alias.resolve(ALIAS) == DIGEST
    return r


def write_folder(folder: Path, text: str) -> Path:
    """Files for one ``index`` asset. ``text`` decides its digest."""
    (folder / "part").mkdir(parents=True)
    (folder / "index.bin").write_text(f"index {text}\n")
    (folder / "part" / "more.bin").write_text(f"more {text}\n")
    return folder


def add_index(r, name: str, group: str = "idx", text: str | None = None, **kwargs):
    """Add an owned ``index`` asset to ``group``."""
    write_folder(r.genome_folder / "incoming", text or name)
    return r.asset.content.add(
        "index", Path("incoming"), group, genome_digest=DIGEST, asset_name=name, **kwargs
    )


def link_index(r, folder: Path, name: str, group: str = "idx"):
    """Register ``folder`` where it is, as ``refgenie add --link`` does."""
    return r.asset.content.add(
        "index", folder, group, genome_digest=DIGEST, asset_name=name, link=True
    )


def files_of(folder: Path) -> dict[str, str]:
    """Every file and link under ``folder``, with what it holds or points to."""
    return {
        p.relative_to(folder).as_posix(): f"-> {os.readlink(p)}"
        if p.is_symlink()
        else p.read_text()
        for p in sorted(folder.rglob("*"))
        if p.is_symlink() or p.is_file()
    }


def leftovers(*folders: Path) -> list[str]:
    """Temporary paths that a command made and did not remove."""
    return [str(p) for folder in folders for p in folder.rglob(".tmp-*")]


def run_forked(action) -> int:
    """
    Run ``action`` in a child process; return the child's pid for ``finish_forked``.

    A child, because a kill runs no ``except`` or ``finally`` block.
    """
    pid = os.fork()
    if pid == 0:
        try:
            action()
        except BaseException:  # the child must never return into pytest
            traceback.print_exc()
            os._exit(1)
        os._exit(0)
    return pid


def finish_forked(pid: int) -> int:
    """The exit code of a ``run_forked`` child. A failure in it fails the test."""
    _, status = os.waitpid(pid, 0)
    code = os.waitstatus_to_exitcode(status)
    assert code in (0, _KILLED), f"the child failed with code {code}"
    return code


def was_killed(step: int, action) -> bool:
    """
    Run ``action`` in a child that dies just before its ``step``-th change.

    A change is one to a folder on disk or a catalog commit. False if
    ``action`` ended before that many.
    """

    def child():
        from sqlalchemy.orm import Session

        left = step

        def dying(real):
            def call(*args, **kwargs):
                nonlocal left
                left -= 1
                if left == 0:
                    os._exit(_KILLED)
                return real(*args, **kwargs)

            return call

        for owner, name in [*_CHANGES, (Session, "commit")]:
            setattr(owner, name, dying(getattr(owner, name)))
        action()

    return finish_forked(run_forked(child)) == _KILLED
