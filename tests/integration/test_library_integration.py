"""
Library Integration Tests -- All tests using library API (no CLI subprocesses).

This file covers library API scenarios: read-only operations, mutations,
genome comparison, and bowtie2 child asset operations.

Run via: ./tests/scripts/test-integration.sh
"""

import os
import re
import shutil
from pathlib import Path

import pytest

from tests.support.factories import register_fasta

from refgenie import Refgenie
from refgenie.managers.build_inputs import resolve_default_asset
from refgenie.models import BuildCommandValues, BuildParams, GenomeAlias
from refgenie.utils.seqcol import compare_level2

# Skip all tests unless explicitly enabled
pytestmark = pytest.mark.skipif(
    os.getenv("RUN_INTEGRATION_TESTS") != "true",
    reason="Integration tests disabled. Run ./tests/scripts/test-integration.sh",
)


def bowtie2_available() -> bool:
    """Check if bowtie2-build is available."""
    return shutil.which("bowtie2-build") is not None


requires_bowtie2 = pytest.mark.skipif(
    not bowtie2_available(), reason="bowtie2-build not available in PATH"
)


def docker_image_available(image: str) -> bool:
    """Check that docker is usable and the given image is present locally."""
    if shutil.which("docker") is None:
        return False
    import subprocess

    if subprocess.run(["docker", "info"], capture_output=True).returncode != 0:
        return False
    return (
        subprocess.run(["docker", "image", "inspect", image], capture_output=True).returncode == 0
    )


requires_bwa_docker = pytest.mark.skipif(
    not docker_image_available("databio/refgenie"),
    reason="docker or databio/refgenie image not available",
)


def build_rcrsd_asset(rg, fixtures_path) -> None:
    """Initialize genome and build the standard rCRSd test asset."""
    register_fasta(rg, fixtures_path)
    rg.genome.initialize_genome(
        fasta_file_path=fixtures_path / "rCRSd.fa",
        alias_names=["rCRSd"],
        description="rCRSd genome",
    )
    rg.build.run(
        recipe_name="fasta",
        genome_alias="rCRSd",
        asset_group_name="fasta",
        asset_name="test",
    )


# =============================================================================
# Scenario 7: Library Read-Only Operations
# =============================================================================


@pytest.mark.shared_state
class TestLibraryReadOnlyOperations:
    """Scenario 7: All read-only library operations in a single class.

    Uses the session-scoped shared_rcrsd_instance to build once. Includes
    self-cleaning mutation tests (alias add/remove, rename/rename-back)
    and server endpoint tests that only read data.
    """

    def test_read_only_operations(self, shared_rcrsd_instance):
        """Scenario 7a: All read-only operations on the built asset."""
        rg = shared_rcrsd_instance

        digest = rg.alias.resolve(GenomeAlias("rCRSd"))

        # -- Seek the asset by registry path (the genome there is an alias) --
        path = rg.asset.seek_components(
            rg.parse_asset_registry_path("rCRSd/fasta:test"), force_exists=True
        )
        assert Path(path).exists()

        # -- Seek again by digest --
        asset_path = rg.asset.seek(
            genome_digest=digest,
            asset_group_name="fasta",
            asset_name="test",
            force_exists=True,
        )
        assert Path(asset_path).exists(), f"FASTA asset file not found: {asset_path}"

        # -- Getseq basic (0-based, half-open) --
        seq = rg.sequence.get(digest, "rCRSd", 0, 100)
        assert len(seq) == 100

        # -- Getseq short --
        seq10 = rg.sequence.get(genome_digest=digest, name="rCRSd", start=0, end=10)
        assert isinstance(seq10, str)
        assert len(seq10) == 10
        assert seq10.upper() == seq10

        # -- Genome listing and lookup --
        genomes = list(rg.genome.list_all())
        assert len(genomes) >= 1

        digest = rg.alias.resolve("rCRSd")
        genome = rg.genome.get(digest)
        assert genome.digest == digest
        assert len(digest) == 32

        # -- Asset listing --
        assets = list(rg.asset.list_assets())
        assert len(assets) >= 1

        # -- Asset class and recipe checks --
        assert rg.asset_class.get("fasta") is not None
        assert rg.recipe.get("fasta") is not None

    @pytest.mark.parametrize("name, end", [("chr1", 10), ("blah", None)])
    def test_getseq_raise_errors(self, shared_rcrsd_instance, name, end):
        """Scenario 7b: getseq raises errors for an unknown sequence name."""
        from refgenie.exceptions import MissingSequenceError

        rg = shared_rcrsd_instance
        with pytest.raises(MissingSequenceError):
            rg.sequence.get(genome_digest=rg.alias.resolve("rCRSd"), name=name, start=0, end=end)

    def test_self_cleaning_asset_rename(self, shared_rcrsd_instance):
        """Scenario 7d: Asset rename and rename-back (self-cleaning)."""
        rg = shared_rcrsd_instance
        genome_digest = rg.alias.resolve("rCRSd")

        # Get the original asset
        original_asset = rg.asset.get(
            genome_digest=genome_digest, asset_group_name="fasta", asset_name="test"
        )
        assert original_asset is not None
        assert original_asset.name == "test"

        # Check the group default before rename (it lives on the AssetName flag)
        original_default_asset = rg.asset.group.get_default("fasta", genome_digest=genome_digest)

        # Rename the asset
        new_name = "test_renamed"
        renamed_asset = rg.asset.rename(
            genome_digest=genome_digest,
            asset_group_name="fasta",
            asset_name="test",
            new_asset_name=new_name,
        )

        # Verify the asset was renamed
        assert renamed_asset is not None
        assert renamed_asset.name == new_name
        assert renamed_asset.digest == original_asset.digest

        # Verify the original asset name no longer exists
        assert not rg.asset.exists("fasta", "test", genome_digest=rg.alias.resolve("rCRSd"))

        # Verify the new asset name exists
        assert rg.asset.exists("fasta", new_name, genome_digest=rg.alias.resolve("rCRSd"))

        # Renaming the default name carries the default flag with the row.
        if original_default_asset == "test":
            assert rg.asset.group.get_default("fasta", genome_digest=genome_digest) == new_name

        # Rename back to original name for cleanup
        rg.asset.rename(
            genome_digest=genome_digest,
            asset_group_name="fasta",
            asset_name=new_name,
            new_asset_name="test",
        )

        # Verify it was renamed back
        assert rg.asset.exists("fasta", "test", genome_digest=rg.alias.resolve("rCRSd"))
        assert not rg.asset.exists("fasta", new_name, genome_digest=rg.alias.resolve("rCRSd"))

    def test_server_endpoints_with_built_asset(self, shared_client, shared_rcrsd_instance):
        """Scenario 7e: Server endpoints that read from a built asset.

        Uses shared_client (backed by same SQLite DB as shared_rcrsd_instance).
        """
        # -- Genome --
        digest = shared_rcrsd_instance.alias.resolve("rCRSd")
        response = shared_client.get(f"/v4/genomes/{digest}")
        assert response.status_code == 200

        # -- Summary --
        response = shared_client.get("/v4/summary")
        assert response.status_code == 200
        data = response.json()
        assert data["genomes"] >= 1
        assert data["assets"] >= 1


# =============================================================================
# Scenario 8: Library Mutation Operations
# =============================================================================


class TestLibraryMutationOperations:
    """Scenario 8: Library mutation operations that need fresh DB state.

    Each test gets a fresh database via the clean_database autouse fixture.
    """

    def test_genome_reinit_and_asset_removal(self, test_engine, fixtures_path, tmp_path):
        """Scenario 8: Genome reinit rejection + asset removal."""
        rg = Refgenie(database_engine=test_engine, suppress_migrations=True)
        rg.database.init(genome_folder=tmp_path / "genomes")
        register_fasta(rg, fixtures_path)

        fasta_path = fixtures_path / "rCRSd.fa"

        # -- Reinit rejection --
        rg.genome.initialize_genome(
            fasta_file_path=fasta_path,
            alias_names=["rCRSd"],
            description="rCRSd genome",
        )

        with pytest.raises(ValueError):
            rg.genome.initialize_genome(
                fasta_file_path=fasta_path,
                alias_names=["genome2"],
                description="rCRSd genome",
            )

        # -- Asset build and removal --
        rg.build.run(
            recipe_name="fasta",
            genome_alias="rCRSd",
            asset_group_name="fasta",
            asset_name="default",
        )

        digest = rg.alias.resolve("rCRSd")

        assert rg.asset.exists(
            genome_digest=rg.alias.resolve("rCRSd"),
            asset_group_name="fasta",
            asset_name="default",
        )

        rg.asset.remove(
            genome_digest=rg.alias.resolve("rCRSd"),
            asset_group_name="fasta",
            asset_name="default",
        )

        # Asset should no longer exist. Removing a genome's last asset cascades:
        # the empty group is removed, and with no groups left the genome (and its
        # aliases) go too -- so the alias no longer resolves and we query by the
        # digest captured before removal.
        assert not rg.asset.exists(
            genome_digest=digest,
            asset_group_name="fasta",
            asset_name="default",
        )

        # Removing the last asset removes the now-empty genome as well.
        assert not rg.genome.exists(digest)

        # Verify list_assets returns empty
        assert not rg.asset.list_assets()


# =============================================================================
# Scenario: Two Genomes Compare
# =============================================================================


@pytest.mark.shared_state
class TestTwoGenomesCompare:
    """Test genome comparison using class-scoped fixture with two genomes.

    Uses its own SQLite database to avoid conflicting with the shared
    session-scoped engine used by read-only tests.
    """

    @pytest.fixture(autouse=True, scope="class")
    @classmethod
    def two_genome_instance(cls, fixtures_path, tmp_path_factory):
        """Build two genomes for comparison tests with isolated SQLite DB."""
        from sqlmodel import create_engine, SQLModel

        db_dir = tmp_path_factory.mktemp("two_genome_db")
        db_path = db_dir / "two_genome.db"
        engine = create_engine(f"sqlite:///{db_path}")
        SQLModel.metadata.create_all(engine)

        tmp_dir = tmp_path_factory.mktemp("two_genome_compare")
        rg = Refgenie(database_engine=engine, suppress_migrations=True)
        rg.database.init(genome_folder=tmp_dir / "genomes")
        register_fasta(rg, fixtures_path)

        rg.genome.initialize_genome(
            fasta_file_path=fixtures_path / "rCRSd.fa",
            alias_names=["rCRSd"],
            description="rCRSd mitochondrial reference",
        )
        rg.build.run(
            recipe_name="fasta",
            genome_alias="rCRSd",
            asset_group_name="fasta",
            asset_name="v1",
        )

        rg.genome.initialize_genome(
            fasta_file_path=fixtures_path / "t7.fa",
            alias_names=["t7"],
            description="T7 phage genome",
        )
        rg.build.run(
            recipe_name="fasta",
            genome_alias="t7",
            asset_group_name="fasta",
            asset_name="v1",
        )

        yield rg
        engine.dispose()

    def test_two_genomes_and_compare(self, two_genome_instance):
        """Compare two pre-built genomes."""
        rg = two_genome_instance

        genomes = list(rg.genome.list_all())
        assert len(genomes) == 2

        digest_a = rg.alias.resolve("rCRSd")
        digest_b = rg.alias.resolve("t7")
        result = compare_level2(*rg.genome.compare_sides(digest_a, digest_b), digest_a, digest_b)

        assert result is not None
        assert isinstance(result, dict)


# =============================================================================
# Scenario: Bowtie2 Operations
# =============================================================================


@requires_bowtie2
@pytest.mark.shared_state
class TestBowtie2Operations:
    """Bowtie2 child asset operations with shared class fixture.

    Builds fasta + bowtie2 once for the class.
    """

    @pytest.fixture(autouse=True, scope="class")
    @classmethod
    def bowtie2_setup(cls, fixtures_path, tmp_path_factory):
        """Build fasta + bowtie2 once for the class with isolated SQLite DB."""
        from sqlmodel import create_engine, SQLModel

        db_dir = tmp_path_factory.mktemp("bowtie2_db")
        db_path = db_dir / "bowtie2.db"
        engine = create_engine(f"sqlite:///{db_path}")
        SQLModel.metadata.create_all(engine)

        tmp_dir = tmp_path_factory.mktemp("bowtie2_genomes")
        rg = Refgenie(database_engine=engine, suppress_migrations=True)
        rg.database.init(genome_folder=tmp_dir / "genomes")
        build_rcrsd_asset(rg, fixtures_path)

        rg.asset_class.add(fixtures_path / "bowtie2_index_asset_class.yaml")
        rg.recipe.add(fixtures_path / "bowtie2_index_asset_recipe.yaml")
        rg.build.run(
            recipe_name="bowtie2_index",
            genome_alias="rCRSd",
            asset_group_name="bowtie2_index",
            asset_name="test",
            params=BuildParams(params={"threads": 2}),
        )

        yield rg
        engine.dispose()

    def test_bowtie2_parent_child_operations(self, bowtie2_setup):
        """Bowtie2 child asset: build, verify parent/child, can't remove parent."""
        rg = bowtie2_setup

        # -- Verify bowtie2 asset exists --
        assert rg.asset.exists(
            asset_group_name="bowtie2_index",
            asset_name="test",
            genome_digest=rg.alias.resolve("rCRSd"),
        )

        d = rg.alias.resolve("rCRSd")

        # -- Parent/child relationships --
        assert rg.asset.links.parents(
            genome_digest=d, asset_group_name="bowtie2_index", asset_name="test"
        )
        assert rg.asset.links.children(asset_group_name="fasta", asset_name="test", genome_digest=d)

        # -- Can't remove parent with children --
        with pytest.raises(ValueError):
            rg.asset.remove(
                genome_digest=rg.alias.resolve("rCRSd"), asset_group_name="fasta", asset_name="test"
            )


# =============================================================================
# Scenario: Docker build of a colocation-dependent child asset
# =============================================================================


@requires_bwa_docker
class TestDockerColocationBuild:
    """Build bwa_index (which colocates the parent fasta) inside a docker container.

    Regression test for the docker colocation-mount bug: the builder created a
    *relative* colocation symlink (e.g. bwa_index/default/<digest>.fa ->
    ../../fasta/default/<digest>.fa) but mounted ONLY the child output folder
    into the container, so the symlink target dangled inside the container and
    `bwa index <digest>.fa` failed with "No such file or directory".

    The fix is to also mount the genome folder (which contains both the child
    output and the parent fasta asset) so relative symlinks resolve in-container.
    """

    BWA_INDEX_FILES = (".amb", ".ann", ".bwt", ".pac", ".sa")

    @pytest.fixture(scope="class")
    @classmethod
    def bwa_docker_setup(cls, fixtures_path, tmp_path_factory):
        """Init genome, build fasta natively, then build bwa_index with container=True."""
        from sqlmodel import create_engine, SQLModel

        db_dir = tmp_path_factory.mktemp("bwa_docker_db")
        db_path = db_dir / "bwa_docker.db"
        engine = create_engine(f"sqlite:///{db_path}")
        SQLModel.metadata.create_all(engine)

        tmp_dir = tmp_path_factory.mktemp("bwa_docker_genomes")
        rg = Refgenie(database_engine=engine, suppress_migrations=True)
        rg.database.init(genome_folder=tmp_dir / "genomes")

        # Build the parent fasta asset (native; no docker needed).
        build_rcrsd_asset(rg, fixtures_path)

        # Register the bwa_index asset class + recipe (recipe colocates the fasta).
        rg.asset_class.add(fixtures_path / "bwa_index_asset_class.yaml")
        rg.recipe.add(fixtures_path / "bwa_index_asset_recipe.yaml")

        # Build the colocation-dependent child asset INSIDE docker (the
        # regression path: a dangling colocation symlink).
        asset = rg.build.run(
            recipe_name="bwa_index",
            genome_alias="rCRSd",
            asset_group_name="bwa_index",
            asset_name="test",
            container=True,
        )

        yield rg, asset
        engine.dispose()

    def test_docker_colocation_build_produces_index(self, bwa_docker_setup):
        """The docker bwa_index build must succeed and record the asset + outputs."""
        rg, asset = bwa_docker_setup

        # Build must not have failed/skipped (None means failure).
        assert asset is not None, (
            "Docker build of colocation-dependent bwa_index returned None "
            "(build failed -- likely dangling colocation symlink in container)."
        )

        # Asset must be recorded in the database.
        assert rg.asset.exists(
            asset_group_name="bwa_index", asset_name="test", genome_digest=rg.alias.resolve("rCRSd")
        )

        # The bwa index output files must exist on disk. The data folder keys an
        # asset's output directory by its content digest, not the asset name.
        digest = rg.alias.resolve("rCRSd")
        output_folder = rg.data_folder / digest / "bwa_index" / asset.digest
        fa_base = output_folder / f"{digest}.fa"
        missing = [
            ext
            for ext in self.BWA_INDEX_FILES
            if not (output_folder / f"{digest}.fa{ext}").exists()
        ]
        assert not missing, (
            f"Missing bwa index output files {missing} in {output_folder}. "
            f"Existing: {sorted(p.name for p in output_folder.iterdir())}"
        )

        # The colocation symlink itself should resolve to the parent fasta.
        assert fa_base.exists(), f"Colocation symlink does not resolve: {fa_base}"


# =============================================================================
# Scenario: naming a container-based recipe without building it
# =============================================================================


@requires_bwa_docker
class TestCustomSeekKeyProbeInARealContainer:
    """Resolve a recipe's asset name from a real container, no build involved.

    `bowtie2_index` names its asset after `bowtie2-build --version`, and keeps
    bowtie2 in `databio/refgenie` rather than on the host. Reading that version
    is what the web build form's preflight and the snakefile template do before
    anything is built, and until this test existed nothing covered the case
    that matters most: a host that does NOT have the tool.

    Everything below the root is real -- a container is started -- so this is
    the integration tier, not a mocked unit test.
    """

    VERSION_PATTERN = re.compile(r"^\d+(\.\d+)+")

    @pytest.fixture(scope="class")
    @classmethod
    def recipe_instance(cls, fixtures_path, tmp_path_factory):
        """A Refgenie with the bowtie2_index recipe registered. Nothing built."""
        from sqlmodel import create_engine, SQLModel

        db_dir = tmp_path_factory.mktemp("seek_key_probe_db")
        engine = create_engine(f"sqlite:///{db_dir / 'probe.db'}")
        SQLModel.metadata.create_all(engine)

        rg = Refgenie(database_engine=engine, suppress_migrations=True)
        rg.database.init(
            genome_folder=tmp_path_factory.mktemp("seek_key_probe_genomes") / "genomes"
        )
        register_fasta(rg, fixtures_path)
        rg.asset_class.add(fixtures_path / "bowtie2_index_asset_class.yaml")
        rg.recipe.add(fixtures_path / "bowtie2_index_asset_recipe.yaml")

        yield rg
        engine.dispose()

    def test_version_comes_back_from_the_image(self, recipe_instance):
        """The probe must produce a real version even though bowtie2-build is
        not on this host, and the name must not collapse to 'default'."""
        recipe = recipe_instance.recipe.get("bowtie2_index")
        assert recipe.docker_image, "fixture recipe is supposed to declare an image"

        resolved = recipe_instance.build.resolve_custom_seek_keys(recipe)

        version = resolved["version"]
        assert self.VERSION_PATTERN.match(version), (
            f"probe returned {version!r}; an empty or malformed version is how a "
            f"mis-named asset gets published"
        )
        assert (
            resolve_default_asset(
                recipe.default_asset,
                BuildCommandValues(
                    custom_seek_keys=resolved,
                    asset_group_name="bowtie2_index",
                    genome_digest="",
                    genome_folder=Path(""),
                ),
            )
            == version
        )
        assert recipe_instance.build.default_asset_name(recipe) == version

    def test_the_probe_leaves_no_container_running(self, recipe_instance):
        """A probe leaves no container behind. `docker run -itd --rm` would leak
        one per probe: --rm fires when the entrypoint exits, and a detached
        shell never exits."""
        import subprocess

        def running() -> set[str]:
            out = subprocess.run(
                ["docker", "ps", "--quiet"], capture_output=True, text=True, check=True
            )
            return set(out.stdout.split())

        before = running()
        recipe = recipe_instance.recipe.get("bowtie2_index")
        # Bypass the process cache: the point is what one real probe leaves behind.
        recipe_instance.build._custom_seek_key_cache.clear()
        recipe_instance.build.resolve_custom_seek_keys(recipe)
        assert running() - before == set()


class TestSpeciesNameSearch:
    """Species name matching on Postgres (ILIKE folds non-ASCII case; SQLite does not)."""

    @pytest.mark.parametrize(
        "term, operator, expected",
        [
            ("brown", "contains", [10116]),
            ("Norway", "starts_with", [10116]),
            ("orn", "ends_with", [4577]),
            ("brown rat", "eq", [10116]),
            ("père", "contains", [59904]),
        ],
    )
    def test_matching_taxon_ids(self, refgenie_instance, term, operator, expected):
        from refgenie.utils.search import SearchOperator
        from refgenie.utils.species_file import SpeciesEntry

        refgenie_instance.species.replace(
            [
                SpeciesEntry(
                    taxon_id=10116,
                    scientific_name="Rattus norvegicus",
                    common_name="Norway rat",
                    synonyms=["brown rat", "rat"],
                ),
                SpeciesEntry(
                    taxon_id=4577,
                    scientific_name="Zea mays",
                    common_name="maize",
                    synonyms=["corn"],
                ),
                SpeciesEntry(
                    taxon_id=59904,
                    scientific_name="Elaphurus davidianus",
                    common_name="Père David's deer",
                ),
            ]
        )
        assert (
            refgenie_instance.species.matching_taxon_ids(term, SearchOperator(operator)) == expected
        )


class TestCatalogImportPostgres:
    def test_import_ignores_lagging_id_sequence(self, refgenie_instance, fixtures_path, tmp_path):
        """A new asset name must not take its id from a sequence behind the rows."""
        from sqlalchemy import select, text

        from tests.support.factories import make_engine
        from tests.test_publish_catalog import CATALOG_STORE, _add_group, artifact_engine
        from refgenie.db.tables import AssetName
        from refgenie.publish_catalog import export_publish_catalog, import_publish_catalog

        node = Refgenie(database_engine=make_engine(), suppress_migrations=True)
        node.database.init(genome_folder=tmp_path / "node_genomes")
        digest, _ = node.genome.initialize_genome(
            fasta_file_path=fixtures_path / "rCRSd.fa", alias_names=["rCRSd"], description="rCRSd"
        )
        server = refgenie_instance.database_engine
        first = tmp_path / "first.sqlite"
        export_publish_catalog(node, first, "https://example.org/assets", **CATALOG_STORE)
        _add_group(first, digest, 129, "a" * 64)
        import_publish_catalog(server, str(first))
        with server.begin() as conn:
            conn.execute(text("ALTER SEQUENCE assetname_id_seq RESTART WITH 1"))

        second = tmp_path / "second.sqlite"
        export_publish_catalog(node, second, "https://example.org/assets", **CATALOG_STORE)
        _add_group(second, digest, 129, "a" * 64)
        with artifact_engine(second).begin() as conn:
            conn.execute(
                AssetName.__table__.insert().values(
                    name="second", asset_group_id=129, asset_digest="a" * 64
                )
            )
        import_publish_catalog(server, str(second))

        with server.connect() as conn:
            names = {n.name for n in conn.execute(select(AssetName.__table__))}
        assert names == {"default", "second"}

    @staticmethod
    def _node_with_store_genome(tmp_path, fixtures_path):
        """A build node with one genome of its own and one in store 'igenomes'."""
        from refgenie.db.tables import StoreType
        from tests.support.factories import make_engine

        node = Refgenie(database_engine=make_engine(), suppress_migrations=True)
        node.database.init(genome_folder=tmp_path / "node_genomes")
        node.genome.initialize_genome(
            fasta_file_path=fixtures_path / "rCRSd.fa", alias_names=["rCRSd"], description="rCRSd"
        )
        node.store.add("igenomes", "https://example.org/igenomes/", StoreType.remote, priority=40)
        node.genome.add("I" * 32, "an igenomes genome", [], store_name="igenomes")
        return node

    def test_import_brings_the_stores_its_genomes_name(
        self, refgenie_instance, fixtures_path, tmp_path
    ):
        """Genomes in a store the server lacks import: the store row comes with them."""
        from refgenie.db.tables import Configuration
        from refgenie.publish_catalog import export_publish_catalog, import_publish_catalog

        node = self._node_with_store_genome(tmp_path, fixtures_path)
        server = refgenie_instance
        own_folder = str(server.genome_folder)
        server.store.add("retired", "https://example.org/retired/", priority=90)
        artifact = tmp_path / "publish.sqlite"
        export_publish_catalog(
            node,
            artifact,
            "https://example.org/assets",
            catalog_store_name="refgenie-main",
            catalog_store_url="https://example.org/refgenie-main/",
        )

        import_publish_catalog(server.database_engine, str(artifact))
        # The import names the build node's genome folder, which is on this machine
        # only here, and another setup's. Give the server its own back.
        with server.database_engine.begin() as conn:
            conn.execute(Configuration.__table__.update().values(genome_folder=own_folder))

        assert [s.name for s in server.store.enabled_stores()] == ["refgenie-main", "igenomes"]
        assert "retired" not in [s.name for s in server.store.list_all()]  # empty, so pruned
        assert server.genome.get("I" * 32).store_name == "igenomes"
        assert server.genome.get(server.alias.resolve("rCRSd")).store_name == "refgenie-main"

    def test_import_without_the_store_row_fails_and_rolls_back(
        self, refgenie_instance, fixtures_path, tmp_path
    ):
        """Without its store row, the genome's store check fails the whole import."""
        from refgenie.db.tables import Genome, Store
        from refgenie.publish_catalog import export_publish_catalog, import_publish_catalog
        from tests.test_publish_catalog import artifact_engine

        node = self._node_with_store_genome(tmp_path, fixtures_path)
        artifact = tmp_path / "publish.sqlite"
        export_publish_catalog(node, artifact, "https://example.org/assets")
        with artifact_engine(artifact).begin() as conn:
            conn.execute(Store.__table__.delete())

        with pytest.raises(ValueError, match="stores it does not list"):
            import_publish_catalog(refgenie_instance.database_engine, str(artifact))
        with refgenie_instance.database_engine.connect() as conn:
            assert conn.execute(Genome.__table__.select()).first() is None
