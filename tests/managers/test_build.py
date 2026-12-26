"""The folder a build writes in: emptied before each build.

Pypiper is replaced by a function that writes the asset's files, so no command
runs and these stay in the unit tier.
"""

import os

import pytest

from tests.support.factories import ASSET, GENOME, GROUP, build_rcrsd


def _build_folder(r, name):
    return r.genome_folder / "data" / r.alias.resolve(GENOME) / GROUP / name


def _build(r, monkeypatch, name, *, fail=False):
    """Build fasta asset ``name``. A failing build leaves a file and a link behind."""
    folder = _build_folder(r, name)
    genome = r.alias.resolve(GENOME)

    class Pipeline:
        def __init__(self, **kwargs):
            pass

        def run(self, commands, target, shell=None):
            folder.mkdir(parents=True, exist_ok=True)
            if fail:
                (folder / "half_written.idx").write_text("partial")
                (folder / "genome.fa").symlink_to("../gone/genome.fa")
                return 1
            for suffix in ("fa", "fa.fai", "chrom.sizes"):
                (folder / f"{genome}.{suffix}").write_text(suffix)
            return 0

        def stop_pipeline(self, status=None):
            pass

    monkeypatch.setattr("refgenie.managers.build.PipelineManager", Pipeline)
    return build_rcrsd(r, asset_name=name)


def _files(folder):
    return {p.name: p.read_text() for p in folder.iterdir()}


def test_rebuild_after_a_failed_build_has_only_its_own_files(refgenie_fs, monkeypatch):
    r = refgenie_fs
    assert _build(r, monkeypatch, ASSET, fail=True) is None
    left = _build_folder(r, ASSET)
    assert os.path.lexists(left / "genome.fa") and (left / "half_written.idx").exists()

    asset = _build(r, monkeypatch, ASSET)

    genome = r.alias.resolve(GENOME)
    assert set(_files(r.genome_folder / asset.path)) == {
        f"{genome}.fa",
        f"{genome}.fa.fai",
        f"{genome}.chrom.sizes",
    }
    assert not os.path.lexists(left), "the build folder outlived the recorded build"


def test_build_refuses_a_name_that_is_not_a_folder_name(refgenie_fs, monkeypatch):
    """The API skips the registry path parser, and ".." would empty the genome's folder."""
    with pytest.raises(ValueError):
        _build(refgenie_fs, monkeypatch, "..")
