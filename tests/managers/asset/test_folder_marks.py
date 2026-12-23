"""Folders that two refgenie setups (two databases) must never share."""

import os
import threading

import pytest
from sqlmodel import Session, create_engine, select

from refgenie import Refgenie
from refgenie.db.tables import Configuration
from refgenie.exceptions import FolderMarkError, FolderOwnedError
from refgenie.utils import folder_mark
from tests.support.drives import DIGEST, add_index, files_of, open_index_world

pytestmark = pytest.mark.component


@pytest.fixture
def two(tmp_path):
    """Two setups, each with the same asset in group ``idx``."""
    a, b = open_index_world(tmp_path / "a"), open_index_world(tmp_path / "b")
    add_index(a, "v1")
    add_index(b, "v1")
    return a, b


def _setup_id(r) -> str:
    return r.configuration.get_latest().setup_id


def test_two_setups_cannot_keep_groups_in_one_drive_folder(two, other_drive):
    a, b = two
    a.asset.storage.move(DIGEST, "idx", other_drive)
    before = files_of(other_drive)

    with pytest.raises(FolderOwnedError):
        b.asset.storage.move(DIGEST, "idx", other_drive)
    add_index(b, "v2", group="other")
    with pytest.raises(FolderOwnedError):
        b.asset.storage.move(DIGEST, "other", other_drive)

    assert files_of(other_drive) == before
    assert b.asset.storage.recorded(DIGEST, "idx") is None


def test_a_drive_back_at_a_new_path_is_not_taken_from_another_setup(two, tmp_path, other_drive):
    """The files of the right size there are another setup's, so they are not adopted."""
    a, b = two
    mine = tmp_path / "mine"
    mine.mkdir()
    b.asset.storage.move(DIGEST, "idx", other_drive)
    a.asset.storage.move(DIGEST, "idx", mine)
    mine.rename(tmp_path / "unplugged")

    with pytest.raises(FolderOwnedError):
        a.asset.storage.move(DIGEST, "idx", other_drive)
    assert a.asset.storage.recorded(DIGEST, "idx").is_relative_to(mine)


def test_of_two_setups_claiming_one_folder_at_once_one_wins(tmp_path):
    for round in range(20):
        folder = tmp_path / str(round)
        folder.mkdir()
        start, won = threading.Barrier(2), []

        def claim(setup_id):
            start.wait()
            try:
                folder_mark.claim(folder, setup_id, kind=folder_mark.STORAGE)
                won.append(setup_id)
            except FolderOwnedError:
                pass

        threads = [threading.Thread(target=claim, args=(i,)) for i in ("one", "two")]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        assert len(won) == 1 and folder_mark.read(folder)["setup_id"] == won[0]


def test_the_last_group_to_leave_a_drive_folder_frees_it(two, other_drive):
    a, b = two
    a.asset.storage.move(DIGEST, "idx", other_drive)
    a.asset.storage.move(DIGEST, "idx", None)
    assert folder_mark.read(other_drive) is None

    b.asset.storage.move(DIGEST, "idx", other_drive)
    assert folder_mark.read(other_drive)["setup_id"] == _setup_id(b)


def test_init_refuses_another_setups_genome_folder_unless_taking_over(tmp_path):
    a = open_index_world(tmp_path / "a")
    add_index(a, "v1")
    genomes = a.genome_folder
    before = files_of(genomes / "data")
    engine = create_engine(f"sqlite:///{tmp_path / 'new.sqlite'}")
    b = Refgenie(database_engine=engine, suppress_migrations=True)

    with pytest.raises(FolderOwnedError):
        b.database.init(genome_folder=genomes)
    with Session(engine) as session:
        assert session.exec(select(Configuration)).first() is None  # nothing written
    assert files_of(genomes / "data") == before

    assert b.database.init(genome_folder=genomes, take_over=True)
    assert folder_mark.read(genomes)["setup_id"] == _setup_id(b)
    with pytest.raises(FolderOwnedError):  # a's database no longer owns the folder
        Refgenie(database_engine=a.database_engine).asset.seek(DIGEST, "idx", "v1", "index")


def test_a_database_and_another_setups_genome_folder_are_refused(two):
    a, b = two
    with Session(b.database_engine) as session:
        row = session.exec(select(Configuration)).one()
        row.genome_folder = str(a.genome_folder)
        session.add(row)
        session.commit()
    before = files_of(a.genome_folder / "data")

    with pytest.raises(FolderOwnedError):
        Refgenie(database_engine=b.database_engine).asset.seek(DIGEST, "idx", "v1", "index")
    with pytest.raises(FolderOwnedError):
        b.database.purge(force=True)
    assert files_of(a.genome_folder / "data") == before
    assert b.asset.get("idx", "v1", genome_digest=DIGEST)  # b's catalog is still there


def test_a_reader_who_cannot_write_the_genome_folder_needs_no_mark(tmp_path):
    a = open_index_world(tmp_path / "a")
    add_index(a, "v1")
    (a.genome_folder / folder_mark.MARK).unlink()  # as before this version
    os.chmod(a.genome_folder, 0o555)
    try:
        if os.access(a.genome_folder, os.W_OK):
            pytest.skip("this user can write any folder")
        fresh = Refgenie(database_engine=a.database_engine)
        assert fresh.genome_folder == a.genome_folder  # no error
        assert folder_mark.read(a.genome_folder) is None
    finally:
        os.chmod(a.genome_folder, 0o755)


def test_a_folder_set_up_by_a_newer_refgenie_is_refused(tmp_path):
    folder_mark.claim(tmp_path, "mine", kind=folder_mark.GENOME_FOLDER)
    path = tmp_path / folder_mark.MARK
    path.write_text(path.read_text().replace("layout: 1", "layout: 2"))
    with pytest.raises(FolderMarkError):
        folder_mark.claim(tmp_path, "mine", kind=folder_mark.GENOME_FOLDER)
