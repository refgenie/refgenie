"""The `list` and `listr` commands: models and handlers."""

import json

from pydantic import AliasChoices, BaseModel, Field

from refgenie.cli.commands.helpers import (
    print_table,
    _APPEND_SERVER_DESCRIPTION,
    _GENOME_DESCRIPTION,
    _GENOME_SERVER_TRANSIENT_DESCRIPTION,
    genome_digests_from,
    genome_ref,
    locate_genome,
    note,
    resolve_transient_servers,
)
from refgenie.cli.framework import CliList
from refgenie.managers.asset.tables import asset_table


class ListModel(BaseModel):
    genome: CliList | None = Field(
        default=None,
        description=_GENOME_DESCRIPTION,
        validation_alias=AliasChoices("g", "genome"),
    )
    genome_digest: CliList | None = Field(
        default=None,
        description="Genome digests, used in place of aliases.",
        validation_alias=AliasChoices("genome-digest"),
    )
    as_json: bool = Field(
        default=False,
        description="Print JSON instead of a table.",
        validation_alias=AliasChoices("json"),
    )


class ListrModel(BaseModel):
    genome: CliList | None = Field(
        default=None,
        description="Genome alias, e.g. hg38. A name not registered here is looked up on the servers.",
        validation_alias=AliasChoices("g", "genome"),
    )
    genome_digest: CliList | None = Field(
        default=None,
        description="Genome digests, used in place of aliases. The genomes need not exist locally.",
        validation_alias=AliasChoices("genome-digest"),
    )
    genome_server: CliList | None = Field(
        default=None,
        description=_GENOME_SERVER_TRANSIENT_DESCRIPTION,
        validation_alias=AliasChoices("s", "genome-server"),
    )
    append_server: bool = Field(
        default=False,
        description=_APPEND_SERVER_DESCRIPTION,
        validation_alias=AliasChoices("p", "append-server"),
    )
    as_json: bool = Field(
        default=False,
        description="Print JSON instead of a table.",
        validation_alias=AliasChoices("json"),
    )


def _listing_json(
    source: str,
    asset_data: dict[str, list[str]],
    aliases_data: dict[str, list[str]],
    local=None,
) -> dict:
    """One source's listing. With ``local`` (the local ``AssetListing``), each asset
    says where its files are and if they are gone; a remote listing makes no such claim."""

    def entry(digest: str, asset: str) -> dict:
        if local is None:
            return {"asset": asset}
        return {
            "asset": asset,
            "missing": asset in local.missing.get(digest, ()),
            "offline": asset in local.offline.get(digest, ()),
            "external_path": local.external.get(digest, {}).get(asset),
            "storage_folder": local.storage.get(digest, {}).get(asset),
        }

    return {
        "source": source,
        "genomes": [
            {
                "digest": d,
                "aliases": aliases_data.get(d, []),
                "assets": [entry(d, a) for a in assets],
            }
            for d, assets in asset_data.items()
        ],
    }


def _missing_hint(missing: dict[str, set[str]]) -> str:
    count = sum(len(assets) for assets in missing.values())
    if count == 1:
        listed, its, it = "1 asset is", "its", "it"
    else:
        listed, its, it = f"{count} assets are", "their", "them"
    return (
        f"{listed} listed but {its} files are gone (marked missing). Remove {it} with "
        f"`refgenie remove <genome>/<asset>`, then build or pull {it} again if needed."
    )


def handle_list(cmd, refgenie) -> None:
    genome_digests = genome_digests_from(refgenie, cmd.genome, cmd.genome_digest)
    listing = refgenie.asset.list_all(genome_digests=genome_digests)
    if cmd.as_json:
        print(
            json.dumps([_listing_json("local", listing.assets, listing.aliases, listing)], indent=2)
        )
        return
    if not listing.assets:
        note(
            "No assets here yet. `refgenie listr` shows what the server has; "
            "`refgenie pull <genome>/<asset>` gets one."
        )
        return
    print_table(asset_table(listing.assets, "local", listing.aliases, marks=listing.marks()))
    if listing.missing:
        note(_missing_hint(listing.missing))
    if listing.offline:
        note("Assets marked offline are on a drive that is not reachable now. Is it mounted?")


def handle_listr(cmd, refgenie) -> None:
    server_urls = resolve_transient_servers(cmd, refgenie)
    genome_digests = None
    if cmd.genome or cmd.genome_digest:
        genome_digests = [
            locate_genome(refgenie, genome_ref(a, None), server_urls)[0] for a in cmd.genome or []
        ] + [genome_ref(None, d) for d in cmd.genome_digest or []]
    if cmd.as_json:
        assets, aliases = refgenie.servers.list_assets(
            genome_digests=genome_digests, server_urls=server_urls
        )
        listings = [_listing_json(url, data, aliases.get(url, {})) for url, data in assets.items()]
        print(json.dumps(listings, indent=2))
        return
    for table in refgenie.servers.assets_table(
        genome_digests=genome_digests, server_urls=server_urls
    ):
        print_table(table)
