"""
AssetContentManager - the content write path, plus its stateless helpers.

Reached as ``rgc.asset.content``. It turns produced content (a build output, a
pulled archive, a folder the user registers) into catalog rows: content
addressing, placement under ``data/``, and the name rows. Its reads go straight
to ``refgenie.db.queries``, so it holds no reference to ``AssetManager``.

The module functions run inside a caller's open session or use no manager
state at all.
"""

import os
import shutil
from pathlib import Path
from typing import TYPE_CHECKING, Any

from refgenie.db.engine import Engine
from refgenie.db.queries import asset as queries
from refgenie.db.queries import asset_group as group_queries
from refgenie.db.session import Session, commit_or_conflict
from refgenie.db.tables import Asset, AssetGroup, AssetName, Recipe, SeekKeyType
from refgenie.exceptions import CatalogConflictError
from refgenie.logger import logger
from refgenie.managers.asset.seek_key import bind_asset_class_seek_keys
from refgenie.managers.asset.storage import delete, link_target, place, point_link
from refgenie.managers.base import ResourceManager
from refgenie.models import GenomeDigest, validate_asset_name
from refgenie.plugins.events import NULL_EVENTS, EventSink, update_scope
from refgenie.plugins.hooks import Change
from refgenie.utils.digest import BuildProvenance, directory_size, get_dir_digest

if TYPE_CHECKING:
    from refgenie.managers.asset.alias_tree import AliasTree
    from refgenie.managers.asset.group import AssetGroupManager
    from refgenie.managers.asset.storage import GroupStorage
    from refgenie.managers.asset_class import AssetClassManager
    from refgenie.managers.genome import GenomeManager

#: Top-level names in the genome folder that are refgenie's own.
_MANAGED = {"data", "alias", "builds", ".refget_store", ".refget_store_cache", ".locks"}


def content_rel_path(genome_digest: GenomeDigest, asset_group_name: str, digest: str) -> Path:
    """The content-addressed data path, relative to the genome folder."""
    return Path("data") / genome_digest / asset_group_name / digest


def _check_user_folder(path: Path, genome_folder: Path) -> None:
    """
    Refuse a hand-made folder that refgenie must not take, or cannot identify.

    Raises:
        ValueError: ``path`` is outside the genome folder, is one of refgenie's
            own folders, or holds a symlink, which the content digest skips.
    """
    root = genome_folder.resolve()
    real = path.parent.resolve() / path.name
    if root not in real.parents or real.name == "..":
        raise ValueError(
            f"{path} is not inside the genome folder ({genome_folder}). Refgenie moves the "
            f"folder into its own storage, so copy it there first. To leave the files where "
            f"they are, use --link."
        )
    if real.relative_to(root).parts[0] in _MANAGED:
        raise ValueError(f"{path} is one of refgenie's own folders.")
    if link := next((p for p in path.rglob("*") if p.is_symlink()), None):
        raise ValueError(
            f"{path} contains a symlink ({link}), which refgenie cannot identify by content. "
            f"Use real files (cp -rL copies them), or a folder outside the genome folder with --link."
        )


def _check_external_folder(path: Path, genome_folder: Path) -> None:
    """
    Refuse a folder that cannot be registered where it is (``add --link``).

    Raises:
        ValueError: ``path`` is not an absolute path to a folder apart from the
            genome folder, holds no files, or holds a link that does not lead to a file.
    """
    if not path.is_absolute():
        raise ValueError(f"--link needs an absolute path, not {path}.")
    if not path.is_dir():
        raise ValueError(f"{path} is not a folder.")
    root, real = genome_folder.resolve(), path.resolve()
    if real.is_relative_to(root) or root.is_relative_to(real):
        raise ValueError(
            f"--link is for a folder outside the genome folder ({genome_folder}), not {path}."
        )
    has_files = False
    for p in path.rglob("*"):
        if p.is_symlink() and not p.is_file():
            raise ValueError(
                f"{p} is a link to a folder, or to nothing. Only links to files can be registered."
            )
        has_files = has_files or p.is_file()
    if not has_files:
        raise ValueError(f"{path} holds no files. Is the drive mounted?")


def check_not_linked(content_abs: Path, existing: Asset | None) -> None:
    """
    Refuse to write content where a linked asset is: that would write through the link.

    Raises:
        ValueError: ``existing``, the row at this digest path, is a linked asset.
    """
    if existing is not None and (existing.external or content_abs.is_symlink()):
        raise ValueError(
            f"'{existing.registry_path}' has the same content and is linked to "
            f"{existing.external_path or link_target(content_abs)}. Remove it first with "
            f"`refgenie remove`, which leaves those files alone."
        )


def place_content(source: Path, content_abs: Path) -> bool:
    """
    Move freshly-produced content into its digest-addressed location.

    If the destination already exists, it holds identical content, so
    ``source`` is discarded. Works across drives (see ``storage.place``).

    Returns:
        bool: Whether content was moved, and can therefore be moved back.
    """
    if source.resolve() == content_abs.resolve():
        return False
    if content_abs.exists():
        if source.is_dir():
            shutil.rmtree(source)
        return False
    content_abs.parent.mkdir(parents=True, exist_ok=True)
    place(source, content_abs)
    return True


def is_same_asset_group(asset: Asset, genome_digest: GenomeDigest, asset_group_name: str) -> bool:
    """Whether an asset belongs to the given genome's named asset group."""
    group = asset.asset_group
    if group is None:
        return False
    return group.name == asset_group_name and group.genome.digest == genome_digest


def _add_name(
    session: Session, asset: Asset, name: str, build_provenance: "BuildProvenance | None"
) -> None:
    """Insert the ``AssetName`` row giving ``asset`` the name ``name``."""
    session.add(
        AssetName(
            name=name,
            asset_group_id=asset.asset_group_id,
            asset_digest=asset.digest,
            **(build_provenance.as_columns() if build_provenance else {}),
        )
    )


def _name_taken(genome_digest: GenomeDigest, asset_group_name: str, asset_name: str) -> ValueError:
    return ValueError(
        f"Asset name '{genome_digest}/{asset_group_name}:{asset_name}' already exists "
        f"and maps to different content."
    )


class AssetContentManager(ResourceManager):
    """
    The content write path: from produced content to catalog rows.

    ``add`` registers content (a build output, an extracted archive, a folder
    already under the genome folder, or with ``link`` a folder that stays where
    it is), and ``adopt_name`` gives content that is already here one more name.

    Invariant: every name ``add`` or ``adopt_name`` commits has its alias tree
    rendered before the call returns; nothing renders before the commit.
    """

    def __init__(
        self,
        database_engine: Engine,
        genome_folder: Path,
        asset_class_manager: "AssetClassManager",
        genome_manager: "GenomeManager",
        groups: "AssetGroupManager",
        tree: "AliasTree",
        storage: "GroupStorage",
        events: EventSink | None = None,
    ):
        """
        Initialize the AssetContentManager.

        Args:
            database_engine: The database engine.
            genome_folder: Path to genome data folder; content lands under its
                ``data/``.
            asset_class_manager: The AssetClassManager, for the class of added content.
            genome_manager: The GenomeManager, for the genome of a new group.
            groups: The AssetGroupManager, for group defaults.
            tree: The AliasTree that renders a newly named asset. ``add`` and
                ``adopt_name`` each render through it once, after their commit.
            storage: The GroupStorage, for the lock on the group being written.
            events: Where committed asset changes are recorded for plugins.
        """
        super().__init__(database_engine)
        self._genome_folder = genome_folder
        self._asset_classes = asset_class_manager
        self._genomes = genome_manager
        self._groups = groups
        self._tree = tree
        self._storage = storage
        self._events = events or NULL_EVENTS

    def _named_asset(
        self, genome_digest: GenomeDigest, asset_group_name: str, asset_name: str
    ) -> Asset:
        """The named asset, read in a session of its own."""
        with self._database_session as session:
            return queries.get_by_name(session, genome_digest, asset_group_name, asset_name)

    @update_scope
    def add(
        self,
        asset_class_name: str,
        path: Path,
        asset_group_name: str,
        *,
        genome_digest: GenomeDigest,
        asset_name: str | None = None,
        description: str | None = None,
        recipe: Recipe | None = None,
        custom_seek_keys: dict[str, "str | tuple[str, SeekKeyType]"] | None = None,
        colocate: list[dict[str, str]] | None = None,
        digest: str | None = None,
        set_default: bool | None = None,
        build_provenance: "BuildProvenance | None" = None,
        link: bool = False,
        replaces: Asset | None = None,
    ) -> Asset | None:
        """
        Add an asset from a path.

        Args:
            asset_class_name: The name of the asset class.
            path: The path to the asset: a folder in the genome folder, which is
                moved into refgenie's storage, or with ``link`` a folder outside it.
            asset_group_name: The name of the asset group.
            genome_digest: The genome digest.
            asset_name: The name of the asset.
            description: The description of the asset.
            recipe: The recipe used to build the asset.
            custom_seek_keys: Dict mapping seek key names to values. Values can be
                a plain string (defaults to SeekKeyType.string) or a
                (value, SeekKeyType) tuple for explicit type control.
            digest: The content digest, when already known (pull passes the
                server's, which the client cannot recompute). Omit to compute it.
            set_default: Whether to make this asset the group default. True:
                always (build). False: never. None: only for a new group (pull).
            build_provenance: The producing build's record, stored on the
                ``AssetName`` row. Omit when nothing was built.
            link: Leave the files where they are, and link to them. Refgenie
                never changes, moves or deletes them.
            replaces: An asset to remove in the same commit, to free its name.

        Returns:
            Asset: The added asset.

        Raises:
            StorageOfflineError: The group is on a drive that is not reachable.
            ValueError: The folder or the name cannot be used.
        """
        asset_class = self._asset_classes.get(asset_class_name)
        absolute_path = self._genome_folder / path
        if link:
            absolute_path = Path(path)  # recorded as typed: mount names are often links
            _check_external_folder(absolute_path, self._genome_folder)
        elif not absolute_path.exists():
            raise FileNotFoundError(
                f"Provided path does not exist: {absolute_path}. "
                f"The path must be relative to the genome folder: {self._genome_folder}"
            )
        elif absolute_path.is_symlink():
            raise ValueError(
                f"{absolute_path} is a symlink. To register files that stay where they are, "
                f"give their own absolute path with --link."
            )
        elif recipe is None and digest is None:
            # A build gives a recipe, and a pull or refgenie-upgrade a digest. Their
            # folders are refgenie's own, and may hold links on purpose.
            _check_user_folder(absolute_path, self._genome_folder)
        asset_name = validate_asset_name(
            asset_name or self._groups.get_default(asset_group_name, genome_digest=genome_digest)
        )
        with self._storage.use(genome_digest, asset_group_name):
            digest, content_rel, existing = self._resolve_target(
                absolute_path=absolute_path,
                genome_digest=genome_digest,
                asset_group_name=asset_group_name,
                asset_name=asset_name,
                recipe=recipe,
                digest=digest,
                link=link,
                replaces=replaces,
            )
            content_abs = self._genome_folder / content_rel
            if not link:
                check_not_linked(content_abs, existing)
            in_place = (
                not content_abs.is_symlink() and absolute_path.resolve() == content_abs.resolve()
            )
            if existing is None and not in_place and os.path.lexists(content_abs):
                # What a killed command left: perhaps half a copy, or a dead link. The
                # folder being added is whole.
                logger.warning(f"Replacing content with no catalog entry: {content_abs}")
                delete(content_abs)

            # The catalog write can still fail, so the placement is undone on error:
            # orphaned content at a digest path would satisfy the next placement.
            if not link:
                placed = place_content(absolute_path, content_abs)
            elif placed := existing is None:
                point_link(content_abs, absolute_path)
            try:
                if existing is not None:
                    asset = self._reconcile_existing_content(
                        existing=existing,
                        asset_name=asset_name,
                        genome_digest=genome_digest,
                        asset_group_name=asset_group_name,
                        set_default=set_default,
                        build_provenance=build_provenance,
                        replaces=replaces,
                    )
                    if link:
                        self._relink(existing, absolute_path)
                        asset = self._named_asset(genome_digest, asset_group_name, asset_name)
                else:
                    asset = self._commit_new_content(
                        digest=digest,
                        content_rel=content_rel,
                        asset_class=asset_class,
                        custom_seek_keys=custom_seek_keys,
                        genome_digest=genome_digest,
                        asset_group_name=asset_group_name,
                        asset_name=asset_name,
                        recipe=recipe,
                        description=description,
                        colocate=colocate,
                        set_default=set_default,
                        # Measured outside the insert flush so the walk does not hold the write lock.
                        content_size=directory_size(content_abs),
                        build_provenance=build_provenance,
                        external_path=str(absolute_path) if link else None,
                        replaces=replaces,
                    )
            except Exception:
                if placed:
                    self._unplace_content(content_abs, absolute_path)
                raise
            if link and asset is not None and asset.external_path == str(absolute_path):
                logger.warning(
                    f"Linked '{asset.registry_path}' to {absolute_path}. Refgenie does not control "
                    f"those files: editing, moving or deleting them breaks this asset."
                )
            # Outside the try: a render failure must not unplace committed content.
            if replaces is not None:
                self._tree.purge_names(
                    genome_digest, asset_group_name, [n.name for n in replaces.asset_names]
                )
            self._tree.render(genome_digest, asset_group_name, asset_name)
            return asset

    def _relink(self, existing: Asset, path: Path) -> None:
        """Point a linked asset at ``path``, if the files are not where it says any more."""
        if not existing.external:
            logger.warning(
                f"Refgenie already has these files, as '{existing.registry_path}'. "
                f"Nothing was linked to {path}."
            )
        elif existing.external_path != str(path) and os.path.isdir(existing.external_path):
            logger.warning(
                f"'{existing.registry_path}' is already linked to {existing.external_path}, "
                f"which is still there. Nothing was linked to {path}."
            )
        else:
            with self._database_session as session:
                asset = queries.get_by_digest(session, existing.digest)
                asset.external_path = str(path)
                session.add(asset)
                session.commit()
            point_link(self._genome_folder / existing.path, path)

    def _resolve_target(
        self,
        absolute_path: Path,
        genome_digest: GenomeDigest,
        asset_group_name: str,
        asset_name: str,
        recipe: Recipe | None = None,
        digest: str | None = None,
        link: bool = False,
        replaces: Asset | None = None,
    ) -> tuple[str, Path, Asset | None]:
        """
        Identify the content and decide whether the catalog will accept it.

        The digest covers only the recipe's ``inherent`` files (all files if it
        declares none), and the content belongs at
        ``data/<genome_digest>/<asset_group>/<digest>/``. Every rejection the
        catalog alone can decide is made here, before anything moves on disk.

        Returns:
            tuple: (digest, content path relative to the genome folder, the
            catalog row already holding that digest or None).

        Raises:
            ValueError: If the digest belongs to another group, or the requested
                name in this group already maps to different content.
        """
        if digest is None:
            digest = get_dir_digest(
                absolute_path, inherent=getattr(recipe, "inherent", None), follow_links=link
            )
        content_rel = content_rel_path(genome_digest, asset_group_name, digest)

        with self._database_session as session:
            existing = queries.find_by_digest(session, digest)
            named = queries.find_name(session, genome_digest, asset_group_name, asset_name)
        if existing is not None:
            self._reject_cross_group(existing, genome_digest, asset_group_name)
        elif named is not None and (replaces is None or named.asset_digest != replaces.digest):
            raise _name_taken(genome_digest, asset_group_name, asset_name)
        return digest, content_rel, existing

    def _commit_new_content(
        self,
        digest: str,
        content_rel: Path,
        asset_class: Any,
        custom_seek_keys: dict[str, "str | tuple[str, SeekKeyType]"] | None,
        *,
        genome_digest: GenomeDigest,
        asset_group_name: str,
        asset_name: str,
        recipe: Recipe | None = None,
        description: str | None = None,
        colocate: list[dict[str, str]] | None = None,
        set_default: bool | None = None,
        content_size: int | None = None,
        build_provenance: "BuildProvenance | None" = None,
        external_path: str | None = None,
        replaces: Asset | None = None,
    ) -> Asset | None:
        """
        Insert a catalog row for content that is not yet known, and name it.

        All rows are written in one session, so a failure (often a missing
        seek-key file) leaves no partial catalog state, and ``replaces`` is
        still there.
        """
        is_new_group = not self._groups.exists(asset_group_name, genome_digest=genome_digest)
        should_set_default = set_default if set_default is not None else is_new_group
        content_abs = self._genome_folder / content_rel

        # Read before the session opens: _database_session must not be re-entered.
        if is_new_group:
            storage_folder = link_target(content_abs.parent)
            asset_group = AssetGroup(
                name=asset_group_name,
                genome=self._genomes.get(genome_digest),
                asset_class_id=asset_class.id,
                description=asset_class.description,
                storage_folder=str(storage_folder) if storage_folder else None,
            )

        with self._database_session as session:
            if replaces is not None:
                self._delete_replaced(session, replaces)
            if is_new_group:
                session.add(asset_group)
            else:
                asset_group = group_queries.get(session, genome_digest, asset_group_name)
            asset = Asset(
                name=asset_name,
                asset_group=asset_group,
                path=content_rel.as_posix(),
                digest=digest,
                description=description,
                recipe_id=recipe.id if recipe else None,
                colocate=colocate,
                size=content_size,
                external_path=external_path,
            )
            session.add(asset)
            bind_asset_class_seek_keys(
                asset=asset,
                asset_class=asset_class,
                directory_path=content_abs,
                custom_seek_keys=custom_seek_keys,
                session=session,
            )
            session.flush()
            _add_name(session, asset, asset_name, build_provenance)
            try:
                commit_or_conflict(session)
            except CatalogConflictError:
                # Two concurrent writers of identical content: the loser re-reads the winner.
                logger.info(
                    f"Concurrent insert for '{genome_digest}/{asset_group_name}:{asset_name}'; "
                    f"returning the existing row."
                )
                return queries.get_by_name(session, genome_digest, asset_group_name, asset_name)
            session.refresh(asset)
            if replaces is not None:
                self._record_replaced(genome_digest, asset_group_name, replaces)
            self._record_added(genome_digest, asset_group_name, asset_name, asset.digest)
            asset = queries.get_by_digest(session, asset.digest)
        logger.info(f"Added: '{genome_digest}/{asset_group_name}:{asset_name}'")
        if should_set_default:
            self._groups.set_default(
                genome_digest=genome_digest,
                asset_group_name=asset_group_name,
                asset_name=asset_name,
            )
        return asset

    def _unplace_content(self, content_abs: Path, source: Path) -> None:
        """
        Undo the placement of new content after the catalog write failed.

        Also prunes the now-empty directories the placement created. A failure
        to restore is logged, not raised, so it does not mask the original error.
        """
        try:
            if content_abs.is_symlink():  # ``add --link`` put it there
                content_abs.unlink()
            else:
                place(content_abs, source)
        except OSError as e:
            logger.error(
                f"Could not restore {content_abs} to {source} after a failed add: {e}. "
                f"The content is orphaned at its digest path with no catalog row."
            )
            return
        parent = content_abs.parent
        data_folder = self._genome_folder / "data"
        while parent != data_folder and parent.is_relative_to(data_folder):
            try:
                parent.rmdir()
            except OSError:
                break
            parent = parent.parent

    def _reconcile_existing_content(
        self,
        existing: Asset,
        asset_name: str,
        *,
        genome_digest: GenomeDigest,
        asset_group_name: str,
        set_default: bool | None = None,
        build_provenance: "BuildProvenance | None" = None,
        replaces: Asset | None = None,
    ) -> Asset:
        """Give content already in the catalog this name, unless it has it already."""
        with self._database_session as session:
            if replaces is not None:
                self._delete_replaced(session, replaces)
            asset = queries.get_by_digest(session, existing.digest)
            if any(n.name == asset_name for n in asset.asset_names):
                logger.info(
                    f"Asset '{genome_digest}/{asset_group_name}:{asset_name}' already exists with "
                    f"identical content (digest {asset.digest}); nothing to do."
                )
            else:
                if queries.exists_name(session, genome_digest, asset_group_name, asset_name):
                    raise _name_taken(genome_digest, asset_group_name, asset_name)
                _add_name(session, asset, asset_name, build_provenance)
                session.commit()
                if replaces is not None:
                    self._record_replaced(genome_digest, asset_group_name, replaces)
                logger.info(
                    f"Added name '{genome_digest}/{asset_group_name}:{asset_name}' -> "
                    f"existing content {asset.digest}"
                )
                self._record_added(genome_digest, asset_group_name, asset_name, asset.digest)
        if set_default is True:
            self._groups.set_default(
                genome_digest=genome_digest,
                asset_group_name=asset_group_name,
                asset_name=asset_name,
            )
        return self._named_asset(genome_digest, asset_group_name, asset_name)

    @update_scope
    def adopt_name(
        self,
        genome_digest: GenomeDigest,
        asset_group_name: str,
        asset_name: str,
        asset_digest: str,
        build_provenance: "BuildProvenance | None" = None,
    ) -> None:
        """
        Attach an additional name to content already present locally.

        Pull uses this to record every name a server reports for a digest, with
        its build provenance. A name taken by different content is skipped with
        a warning, so a clash never fails a pull.
        """
        try:
            validate_asset_name(asset_name)
        except ValueError as e:
            logger.warning(f"{e} Not adopting it.")
            return
        with self._database_session as session:
            existing = queries.find_name(session, genome_digest, asset_group_name, asset_name)
            if existing is not None:
                if existing.asset_digest != asset_digest:
                    logger.warning(
                        f"Name '{genome_digest}/{asset_group_name}:{asset_name}' already maps to "
                        f"different content ({existing.asset_digest}); not adopting."
                    )
                return
            asset = queries.find_by_digest(session, asset_digest)
            if asset is None:
                logger.warning(f"Cannot adopt name for missing content {asset_digest}")
                return
            _add_name(session, asset, asset_name, build_provenance)
            session.commit()
        self._record_added(genome_digest, asset_group_name, asset_name, asset_digest)
        self._tree.render(genome_digest, asset_group_name, asset_name)

    def _record_added(
        self,
        genome_digest: GenomeDigest,
        asset_group_name: str,
        asset_name: str,
        digest: str,
    ) -> None:
        """Record that ``asset_name`` now resolves to committed content."""
        self._events.record(
            Change(
                action="asset_added",
                genome=genome_digest,
                asset_group=asset_group_name,
                asset=asset_name,
                digest=digest,
            )
        )

    @staticmethod
    def _delete_replaced(session: Session, replaces: Asset) -> None:
        """Delete the asset new content takes the place of, in the new content's transaction."""
        session.delete(queries.get_by_digest(session, replaces.digest, with_links=True))
        session.flush()

    def _record_replaced(
        self, genome_digest: GenomeDigest, asset_group_name: str, replaces: Asset
    ) -> None:
        """Record that ``replaces`` is gone."""
        self._events.record(
            Change(
                action="asset_removed",
                genome=genome_digest,
                asset_group=asset_group_name,
                asset=replaces.name,
                digest=replaces.digest,
            )
        )

    def _reject_cross_group(
        self,
        existing: Asset,
        genome_digest: GenomeDigest,
        asset_group_name: str,
    ) -> None:
        """Raise if content already in the catalog belongs to a different group."""
        if not is_same_asset_group(existing, genome_digest, asset_group_name):
            raise ValueError(
                f"Asset digest {existing.digest} is already used by '{existing.registry_path}', "
                f"which is not in '{genome_digest}/{asset_group_name}'. Cross-group content "
                f"collisions are not representable while asset.digest is a global primary key."
            )
