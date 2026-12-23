"""
The SQL half of the publish catalog: reading a build node's publishable rows,
writing them to a fresh SQLite file, and upserting such a file into a server.

These copy raw tables between databases. Normal code reads and writes remotes
and their links through ``RemoteManager`` (``rgc.remote``). What to publish,
and how rows are rewritten on the way, is ``refgenie.publish_catalog``.
"""

from collections.abc import Callable
from pathlib import Path

from sqlalchemy import create_engine, func, select
from sqlalchemy.engine import Engine
from sqlmodel import SQLModel

from refgenie.const import TARGET_ALEMBIC_VERSION
from refgenie.db.tables import (
    AlembicVersion,
    Alias,
    Asset,
    AssetClass,
    AssetClassLink,
    AssetClassSeekKey,
    AssetGroup,
    AssetLink,
    AssetName,
    Configuration,
    Genome,
    Recipe,
    RecipeAssetClassesInputs,
    Remote,
    RemoteAssetLink,
    SeekKey,
    Species,
    SpeciesName,
    StagedAsset,
    Store,
)

# FK-safe order for both export inserts and import upserts.
ORDERED_MODELS = [
    Configuration,
    Remote,
    Store,
    Genome,
    Alias,
    Species,
    SpeciesName,
    AssetClass,
    AssetClassSeekKey,
    AssetClassLink,
    Recipe,
    RecipeAssetClassesInputs,
    AssetGroup,
    Asset,
    AssetName,
    AssetLink,
    SeekKey,
    StagedAsset,
    RemoteAssetLink,
]

# Tables whose surrogate id nothing references: match rows by natural key and
# never import the artifact's id, which a rebuilt build node may have renumbered.
_NATURAL_KEYS = {
    "stagedasset": ("asset_digest", "mode"),
    "assetname": ("asset_group_id", "name"),
}
# Tables whose id other tables DO reference, matched by natural key too. The
# server keeps its own id, and artifact rows pointing at the table are
# translated to it (_REMAP_FKS).
_REMAPPED_KEYS = {
    "assetgroup": ("genome_digest", "name"),
}
# {table: {column: referenced table}} for columns holding a _REMAPPED_KEYS id.
_REMAP_FKS = {
    "asset": {"asset_group_id": "assetgroup"},
    "assetname": {"asset_group_id": "assetgroup"},
}
# Server-owned columns an import must never overwrite on an existing row.
_PRESERVE = {
    "stagedasset": ("download_count",),
    "configuration": ("plugin_settings", "setup_id"),
}


#: Tables the import rewrites instead of upserting, so a name removed upstream
#: leaves the server too: species per taxon, aliases per carried genome.
_REWRITTEN = ("species", "speciesname", "alias")


def _rows(conn, table, where=None) -> list[dict]:
    """All rows of a table as plain dicts, optionally filtered."""
    stmt = select(table)
    if where is not None:
        stmt = stmt.where(where)
    return [dict(r._mapping) for r in conn.execute(stmt)]


def _replace_species(src, dest) -> dict[str, int]:
    """Rewrite, in ``dest``, every taxon the artifact ``src`` carries. Other taxa stay."""
    species, names = Species.__table__, SpeciesName.__table__
    species_rows, name_rows = _rows(src, species), _rows(src, names)
    ids = [r["taxon_id"] for r in species_rows]
    if ids:
        dest.execute(names.delete().where(names.c.taxon_id.in_(ids)))
        dest.execute(species.delete().where(species.c.taxon_id.in_(ids)))
        dest.execute(species.insert(), species_rows)
        if name_rows:
            dest.execute(names.insert(), name_rows)
    return {"species": len(species_rows), "speciesname": len(name_rows)}


def _replace_aliases(src, dest, valid_alias: Callable[[str], bool]) -> dict[str, int]:
    """Rewrite, in ``dest``, the alias set of every genome the artifact ``src`` carries.

    Names ``valid_alias`` rejects are dropped. The server's rows for a carried
    genome, and rows holding a name the artifact assigns, are deleted before the
    artifact's rows go in. Other genomes keep their aliases.

    Raises:
        ValueError: If fewer rows remain than half the server's valid rows for
            the carried genomes, so a short artifact cannot strip the catalog.
    """
    alias = Alias.__table__
    carried = [r.digest for r in src.execute(select(Genome.__table__.c.digest))]
    rows = _rows(src, alias)
    kept = [r for r in rows if valid_alias(r["name"])]
    held = sum(
        valid_alias(r.name)
        for r in dest.execute(select(alias.c.name).where(alias.c.genome_digest.in_(carried)))
    )
    if 2 * len(kept) < held:
        raise ValueError(
            f"Publish catalog has {len(kept)} aliases for its genomes, down from {held} "
            f"on this server; refusing to import"
        )
    names = [r["name"] for r in kept]
    dest.execute(alias.delete().where(alias.c.genome_digest.in_(carried) | alias.c.name.in_(names)))
    if kept:
        dest.execute(alias.insert(), kept)
    return {"alias": len(kept), "alias_skipped": len(rows) - len(kept)}


def _disable_absent_stores(dest, store_rows: list[dict]) -> list[str]:
    """Set ``enabled=False`` on ``dest`` stores the artifact does not carry.

    An artifact with no store rows leaves the server's stores alone rather
    than disabling every one.

    Returns:
        The names of the stores disabled.
    """
    if not store_rows:
        return []
    store = Store.__table__
    kept = [r["name"] for r in store_rows]
    disabled = [
        r.name
        for r in dest.execute(
            select(store.c.name).where(store.c.enabled == True, store.c.name.not_in(kept))  # noqa: E712
        )
    ]
    if disabled:
        dest.execute(store.update().where(store.c.name.in_(disabled)).values(enabled=False))
    return disabled


def read_publishable(engine: Engine) -> tuple[set[tuple[str, str]], dict[str, list[dict]]]:
    """
    The rows a publish catalog is built from, as plain dicts.

    Assets, their names and seek keys are restricted to the published ones
    (at least one pushed link); asset groups to the groups of those assets.
    Every other table is read whole. The ``alias`` rows are the SQL half of
    the alias space only.

    Returns:
        The pushed ``(asset_digest, mode)`` pairs, and rows by table name.
    """
    t = {m.__tablename__: m.__table__ for m in ORDERED_MODELS}
    with engine.connect() as src:
        pushed_pairs = {
            (r.asset_digest, r.mode)
            for r in src.execute(
                select(t["remoteassetlink"].c.asset_digest, t["remoteassetlink"].c.mode).where(
                    t["remoteassetlink"].c.pushed == True  # noqa: E712
                )
            )
        }
        published = {digest for digest, _ in pushed_pairs}
        published_group_ids = {
            r.asset_group_id
            for r in src.execute(
                select(t["asset"].c.asset_group_id).where(t["asset"].c.digest.in_(published))
            )
        }
        rows = {
            name: _rows(src, t[name])
            for name in (
                "configuration",
                "store",
                "genome",
                "alias",
                "species",
                "speciesname",
                "assetclass",
                "assetclassseekkey",
                "assetclasslink",
                "recipe",
                "recipeassetclassesinputs",
                "assetlink",
                "stagedasset",
            )
        }
        rows["assetgroup"] = _rows(
            src, t["assetgroup"], t["assetgroup"].c.id.in_(published_group_ids)
        )
        for name in ("asset", "seekkey"):
            column = t[name].c.digest if name == "asset" else t[name].c.asset_digest
            rows[name] = _rows(src, t[name], column.in_(published))
        rows["assetname"] = _rows(src, t["assetname"], t["assetname"].c.asset_digest.in_(published))
    return pushed_pairs, rows


def write_catalog(dest_path: Path, table_rows: dict[str, list[dict]]) -> dict[str, int]:
    """
    Write ``table_rows`` to a fresh SQLite file at ``dest_path``, stamped at the head.

    Every table in :data:`ORDERED_MODELS` must have an entry, possibly empty.

    Returns:
        A table -> row-count summary.
    """
    dest_engine = create_engine(f"sqlite:///{dest_path}")
    SQLModel.metadata.create_all(dest_engine)
    summary: dict[str, int] = {}
    try:
        with dest_engine.begin() as dest:
            for model in ORDERED_MODELS:
                name = model.__tablename__
                rows = table_rows[name]
                if rows:
                    dest.execute(model.__table__.insert(), rows)
                summary[name] = len(rows)
            dest.execute(
                AlembicVersion.__table__.insert(), [{"version_num": TARGET_ALEMBIC_VERSION}]
            )
    finally:
        dest_engine.dispose()
    return summary


def _free_id(dest, table, wanted: int) -> int:
    """``wanted`` if no row of ``table`` has that id yet, else one past the highest.

    Not left to the database: rows written with explicit ids leave a Postgres id
    sequence behind the rows it numbers, so ``nextval`` can hand out a taken id.
    """
    if dest.execute(select(table.c.id).where(table.c.id == wanted)).first() is None:
        return wanted
    return (dest.execute(select(func.max(table.c.id))).scalar() or 0) + 1


def _check_stamp(src, action: str) -> None:
    """Raise ValueError unless the artifact ``src`` is stamped at this code's schema."""
    stamp = src.execute(select(AlembicVersion.__table__.c.version_num)).scalar()
    if stamp != TARGET_ALEMBIC_VERSION:
        raise ValueError(
            f"Publish catalog schema {stamp!r} does not match this "
            f"server's schema {TARGET_ALEMBIC_VERSION!r}; refusing to {action}"
        )


def _check_genome_stores(src) -> None:
    """Refuse an artifact with a genome that names no store, or one it does not list.

    A server reads each genome from the store its ``store_name`` names, so a
    genome without one could never be served.

    Raises:
        ValueError: If any genome's store is missing from the artifact.
    """
    known = {r.name for r in src.execute(select(Store.__table__.c.name))}
    named = {r.store_name for r in src.execute(select(Genome.__table__.c.store_name))}
    if named - known:
        raise ValueError("Refusing to import a catalog with genomes in stores it does not list")


def import_catalog(
    engine: Engine, local_path: str, *, valid_alias: Callable[[str], bool]
) -> dict[str, int]:
    """
    Upsert the publish catalog SQLite file at ``local_path`` into ``engine``.

    Insert-or-update, in one transaction. Nothing is deleted, except that each
    species taxon in the artifact has its row and names rewritten, and each
    genome the artifact carries has its alias set rewritten (names
    ``valid_alias`` rejects are skipped). Genomes and stores are never deleted;
    ``prune_catalog`` removes those the catalog no longer carries. Stores are
    matched by name, and a server store the artifact does not carry is disabled.
    Every genome must name a store the artifact lists; otherwise nothing is
    imported.

    Returns:
        A table -> row-count summary.

    Raises:
        ValueError: If the file's schema stamp is not this code's, a genome
            names no store or one the artifact does not list, or the artifact
            would remove more than half the carried genomes' aliases.
    """
    src_engine = create_engine(f"sqlite:///{local_path}")
    summary: dict[str, int] = {}
    try:
        with src_engine.connect() as src:
            _check_stamp(src, "import")
            _check_genome_stores(src)
            with engine.begin() as dest:
                # {table: {artifact id: server id}} for _REMAPPED_KEYS tables.
                id_maps: dict[str, dict[int, int]] = {t: {} for t in _REMAPPED_KEYS}
                for model in ORDERED_MODELS:
                    table = model.__table__
                    name = model.__tablename__
                    if name in _REWRITTEN:
                        continue
                    natural = _NATURAL_KEYS.get(name) or _REMAPPED_KEYS.get(name)
                    key_cols = natural or tuple(c.name for c in table.primary_key.columns)
                    preserve = _PRESERVE.get(name, ())
                    drop_id = natural is not None
                    remapped = name in _REMAPPED_KEYS
                    fks = _REMAP_FKS.get(name, {})

                    rows = _rows(src, table)
                    for row in rows:
                        for col, ref in fks.items():
                            if row.get(col) is not None:
                                row[col] = id_maps[ref].get(row[col], row[col])
                        key = {k: row[k] for k in key_cols}
                        existing = dest.execute(select(table).filter_by(**key)).first()
                        if remapped:
                            id_maps[name][row["id"]] = (
                                existing.id if existing else _free_id(dest, table, row["id"])
                            )
                        if existing:
                            update = {
                                k: v
                                for k, v in row.items()
                                if k not in key_cols
                                and k not in preserve
                                and not (drop_id and k == "id")
                            }
                            if update:
                                dest.execute(table.update().filter_by(**key).values(**update))
                        else:
                            insert_row = dict(row)
                            if remapped:
                                insert_row["id"] = id_maps[name][row["id"]]
                            elif drop_id:
                                insert_row["id"] = _free_id(dest, table, row["id"])
                            dest.execute(table.insert().values(**insert_row))
                    summary[name] = len(rows)
                    if name == "store":
                        summary["store_disabled"] = len(_disable_absent_stores(dest, rows))
                summary.update(_replace_species(src, dest))
                summary.update(_replace_aliases(src, dest, valid_alias))
    finally:
        src_engine.dispose()
    return summary


def _prune_absent_genomes(dest, carried: set[str], dry_run: bool) -> dict[str, list[str]]:
    """Delete server genomes the artifact no longer carries, with their aliases.

    A genome that still has asset groups is kept and listed under
    ``kept_genome``. Then disabled stores left with no genome and no alias go.
    An artifact with no genomes deletes nothing, so an empty file cannot wipe
    the catalog.
    """
    genome, alias, store = Genome.__table__, Alias.__table__, Store.__table__
    absent = set()
    if carried:
        absent = {r.digest for r in dest.execute(select(genome.c.digest))} - carried
    grouped = {r.genome_digest for r in dest.execute(select(AssetGroup.__table__.c.genome_digest))}
    stale = sorted(absent - grouped)
    aliases = dest.execute(select(alias.c.name, alias.c.genome_digest, alias.c.store_name)).all()
    stale_aliases = sorted(a.name for a in aliases if a.genome_digest in stale)
    in_use = {a.store_name for a in aliases if a.genome_digest not in stale} | {
        r.store_name
        for r in dest.execute(select(genome.c.store_name, genome.c.digest))
        if r.digest not in stale
    }
    stale_stores = sorted(
        r.name
        for r in dest.execute(select(store.c.name).where(store.c.enabled == False))  # noqa: E712
        if r.name not in in_use
    )
    if not dry_run:
        dest.execute(alias.delete().where(alias.c.name.in_(stale_aliases)))
        dest.execute(genome.delete().where(genome.c.digest.in_(stale)))
        dest.execute(store.delete().where(store.c.name.in_(stale_stores)))
    return {
        "genome": stale,
        "alias": stale_aliases,
        "store": stale_stores,
        "kept_genome": sorted(absent & grouped),
    }


def _refuse_large_prune(dest, stale_assets: list[str], stale_genomes: list[str], max_share: float):
    """Raise if the prune would delete more than ``max_share`` of ``dest``'s genomes or assets."""
    for kind, table, stale in (
        ("genome", Genome.__table__, stale_genomes),
        ("asset", Asset.__table__, stale_assets),
    ):
        held = dest.execute(select(func.count()).select_from(table)).scalar_one()
        if len(stale) > max_share * held:
            raise ValueError(
                f"Prune would delete {len(stale)} of this server's {held} {kind}s; refusing"
            )


def prune_catalog(
    engine: Engine, local_path: str, dry_run: bool = False, max_share: float | None = None
) -> dict[str, list[str]]:
    """
    Delete, from ``engine``, what the publish catalog at ``local_path`` no longer has.

    :func:`import_catalog` never deletes genomes, stores or assets, so this
    removes assets of genomes the artifact carries whose digests it lacks, with
    their dependent rows and any asset group left empty. It also removes genomes
    the artifact no longer carries that have no asset groups, with their
    aliases, and then disabled stores left empty (:func:`_prune_absent_genomes`).
    Uses Core deletes, so no files are removed. Run it after importing the same
    artifact: an older one would retract newer assets.

    Args:
        max_share: If given, refuse a prune that would delete more than this
            share of the server's genomes or of its assets, so a short artifact
            cannot empty a server.

    Raises:
        ValueError: If the file's schema stamp is not this code's, or the prune
            exceeds ``max_share`` (then nothing is deleted).

    Returns:
        What was (or, with ``dry_run``, would be) deleted: ``asset`` digests,
        ``assetgroup`` names (``genome_digest/group``), ``genome`` digests,
        ``alias`` names and ``store`` names; plus ``kept_genome``, the absent
        genomes kept because they still have assets.
    """
    asset, group = Asset.__table__, AssetGroup.__table__
    src_engine = create_engine(f"sqlite:///{local_path}")
    try:
        with src_engine.connect() as src:
            _check_stamp(src, "prune")
            genomes = {r.digest for r in src.execute(select(Genome.__table__.c.digest))}
            kept_assets = {r.digest for r in src.execute(select(asset.c.digest))}
            kept_groups = {
                (r.genome_digest, r.name)
                for r in src.execute(select(group.c.genome_digest, group.c.name))
            }
    finally:
        src_engine.dispose()

    with engine.begin() as dest:
        stale_assets = [
            r.digest
            for r in dest.execute(
                select(asset.c.digest)
                .join(group, asset.c.asset_group_id == group.c.id)
                .where(group.c.genome_digest.in_(genomes))
            )
            if r.digest not in kept_assets
        ]
        live_group_ids = {
            r.asset_group_id
            for r in dest.execute(
                select(asset.c.asset_group_id).where(asset.c.digest.not_in(stale_assets))
            )
        }
        stale_groups = [
            r
            for r in dest.execute(
                select(group.c.id, group.c.genome_digest, group.c.name).where(
                    group.c.genome_digest.in_(genomes)
                )
            )
            if (r.genome_digest, r.name) not in kept_groups and r.id not in live_group_ids
        ]
        absent = _prune_absent_genomes(dest, genomes, dry_run=True)
        if max_share is not None:
            _refuse_large_prune(dest, stale_assets, absent["genome"], max_share)
        if not dry_run and stale_assets:
            links, names = AssetLink.__table__, AssetName.__table__
            seeks, staged = SeekKey.__table__, StagedAsset.__table__
            remote_links = RemoteAssetLink.__table__
            dest.execute(remote_links.delete().where(remote_links.c.asset_digest.in_(stale_assets)))
            dest.execute(staged.delete().where(staged.c.asset_digest.in_(stale_assets)))
            dest.execute(seeks.delete().where(seeks.c.asset_digest.in_(stale_assets)))
            dest.execute(names.delete().where(names.c.asset_digest.in_(stale_assets)))
            dest.execute(
                links.delete().where(
                    links.c.parent_digest.in_(stale_assets) | links.c.child_digest.in_(stale_assets)
                )
            )
            dest.execute(asset.delete().where(asset.c.digest.in_(stale_assets)))
        if not dry_run and stale_groups:
            dest.execute(group.delete().where(group.c.id.in_([g.id for g in stale_groups])))
        if not dry_run:
            absent = _prune_absent_genomes(dest, genomes, dry_run=False)
    return {
        "asset": stale_assets,
        "assetgroup": [f"{g.genome_digest}/{g.name}" for g in stale_groups],
        **absent,
    }
