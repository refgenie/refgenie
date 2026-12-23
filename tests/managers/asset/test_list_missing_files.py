"""`list` flags assets whose folder is gone from disk, and keeps listing them."""

import shutil

import pytest

from refgenie import Refgenie
from tests.support.factories import ASSET, GENOME, GROUP, stage_copy
from tests.support.snapshots import fasta_asset

pytestmark = pytest.mark.component


def _add_copy(r, name, mutate=b""):
    """Register a copy of the built asset: the same content row as a second
    name, or (with ``mutate``) a content row of its own."""
    _, rel = stage_copy(r, fasta_asset(r), f"staging_{name}", mutate=mutate)
    return r.asset.content.add(
        asset_class_name="fasta",
        path=rel,
        asset_group_name=GROUP,
        genome_digest=r.alias.resolve(GENOME),
        asset_name=name,
    )


def test_deleted_folder_is_listed_as_missing_for_every_name(refgenie_built):
    r = refgenie_built
    _add_copy(r, "peer")  # identical bytes: a second name on the same content row
    _add_copy(r, "other", mutate=b">x\nACGT\n")  # its own content row
    digest = r.alias.resolve(GENOME)

    assert r.asset.list_all(genome_digests=[digest]).missing == {}

    shutil.rmtree(r.genome_folder / fasta_asset(r).path)
    listing = r.asset.list_all(genome_digests=[digest])
    gone = {f"{GROUP}:{ASSET}", f"{GROUP}:peer"}
    assert gone | {f"{GROUP}:other"} <= set(listing.assets[digest])
    assert listing.missing == {digest: gone}


def test_seek_key_rows_of_a_missing_asset_are_flagged(refgenie_built):
    r = refgenie_built
    digest = r.alias.resolve(GENOME)
    shutil.rmtree(r.genome_folder / fasta_asset(r).path)
    listing = r.asset.list_all(genome_digests=[digest], include_seek_keys=True)
    assert f"{GROUP}.fasta:{ASSET}" in listing.missing[digest]
    assert listing.missing[digest] == set(listing.assets[digest])


def test_server_mode_never_flags(refgenie_built):
    """A server's asset rows have no local files on purpose."""
    shutil.rmtree(refgenie_built.genome_folder / fasta_asset(refgenie_built).path)
    server = Refgenie(
        database_engine=refgenie_built.database_engine,
        suppress_migrations=True,
        server_mode=True,
    )
    listing = server.asset.list_all()
    assert f"{GROUP}:{ASSET}" in listing.assets[refgenie_built.alias.resolve(GENOME)]
    assert listing.missing == {}
