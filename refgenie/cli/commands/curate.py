"""The commands that change the local asset catalog -- `add`, `remove`,
`rename`, `move`: models and handlers.
"""

import os
import sys
from pathlib import Path

from pydantic import AliasChoices, BaseModel, Field
from pydantic_settings import CliPositionalArg

from refgenie.cli.commands.helpers import (
    _ASSET_REGISTRY_PATHS_DESCRIPTION,
    _GENOME_DIGEST_DESCRIPTION,
    _validate_registry_paths,
    genome_digest_from,
    note,
)
from refgenie.cli.errors import EXIT_INVALID_INPUT, fail
from refgenie.cli.framework import CliList
from refgenie.logger import logger


class InsertModel(BaseModel):
    asset_registry_paths: CliPositionalArg[list[str]] = Field(
        description=_ASSET_REGISTRY_PATHS_DESCRIPTION,
    )
    path: str = Field(
        description="Folder to add: a path relative to the genome folder, which it must be "
        "in. It is moved into refgenie's storage. With --link, an absolute path outside it.",
        validation_alias=AliasChoices("p", "path"),
    )
    link: bool = Field(
        default=False,
        description="Leave the files where they are and link to them. Refgenie never changes "
        "or deletes them, and they must stay at this path.",
        validation_alias=AliasChoices("link"),
    )
    asset_class: str = Field(
        description="Name of the asset class of the asset.",
        validation_alias=AliasChoices("c", "asset-class"),
    )
    description: str | None = Field(
        default=None,
        description="Description of the asset.",
        validation_alias=AliasChoices("d", "description"),
    )
    seek_keys: CliList | None = Field(
        default=None,
        description="Non-path seek key values to attach to the asset. "
        "Format: name=value. Repeat for multiple keys.",
        validation_alias=AliasChoices("k", "seek-keys"),
    )
    genome_digest: str | None = Field(
        default=None,
        description=_GENOME_DIGEST_DESCRIPTION,
        validation_alias=AliasChoices("genome-digest"),
    )


class RemoveModel(BaseModel):
    asset_registry_paths: CliPositionalArg[list[str]] = Field(
        description=_ASSET_REGISTRY_PATHS_DESCRIPTION,
    )
    force: bool = Field(
        default=False,
        description="Do not prompt before action, approve upfront.",
        validation_alias=AliasChoices("f", "force"),
    )
    drop_offline: bool = Field(
        default=False,
        description="Remove the asset from the catalog even if its drive is not reachable. "
        "Its files stay on that drive.",
        validation_alias=AliasChoices("drop-offline"),
    )
    aliases: bool = Field(
        default=False,
        description="Remove the genome alias if last asset for that genome is removed.",
        validation_alias=AliasChoices("a", "aliases"),
    )
    genome_digest: str | None = Field(
        default=None,
        description=_GENOME_DIGEST_DESCRIPTION,
        validation_alias=AliasChoices("genome-digest"),
    )


class RenameModel(BaseModel):
    asset_registry_paths: CliPositionalArg[list[str]] = Field(
        description=_ASSET_REGISTRY_PATHS_DESCRIPTION,
    )
    new_asset_name: str = Field(
        description="New name for the asset.",
        validation_alias=AliasChoices("n", "new-asset-name"),
    )
    genome_digest: str | None = Field(
        default=None,
        description=_GENOME_DIGEST_DESCRIPTION,
        validation_alias=AliasChoices("genome-digest"),
    )


#: The ``--to`` value that brings a group back from another drive.
GENOME_FOLDER = "genome-folder"


class MoveModel(BaseModel):
    asset_registry_paths: CliPositionalArg[list[str]] = Field(
        description="One or more asset groups, as genome/asset_group (e.g. hg38/bowtie2_index). "
        "A group moves with all its assets.",
    )
    to: str = Field(
        description="An existing folder on another drive to keep the files in, "
        f"or '{GENOME_FOLDER}' to bring them back.",
        validation_alias=AliasChoices("to"),
    )
    genome_digest: str | None = Field(
        default=None,
        description=_GENOME_DIGEST_DESCRIPTION,
        validation_alias=AliasChoices("genome-digest"),
    )


def handle_add(cmd, refgenie) -> None:
    # Parse --seek-key name=value pairs
    custom_seek_keys = None
    if cmd.seek_keys:
        custom_seek_keys = {}
        for pair in cmd.seek_keys:
            name, _, value = pair.partition("=")
            if not name or not _:
                raise ValueError(f"Invalid seek key format: '{pair}'. Expected 'name=value'.")
            custom_seek_keys[name] = value

    parsed_asset_registry_paths = [
        refgenie.parse_asset_registry_path(p) for p in cmd.asset_registry_paths
    ]
    _validate_registry_paths(
        parsed_asset_registry_paths, cmd.asset_registry_paths, cmd.genome_digest
    )
    for parsed_asset_registry_path in parsed_asset_registry_paths:
        if parsed_asset_registry_path.asset is None:
            logger.error(
                "Asset name is required. "
                "Provide it like 'genome/asset_group:asset' (e.g. rCRSd/fasta:default)"
            )
            sys.exit(1)
        refgenie.asset.content.add(
            genome_digest=genome_digest_from(
                refgenie, parsed_asset_registry_path.genome, cmd.genome_digest
            ),
            asset_group_name=parsed_asset_registry_path.asset_group,
            asset_name=parsed_asset_registry_path.asset,
            path=Path(cmd.path),
            asset_class_name=cmd.asset_class,
            description=cmd.description,
            custom_seek_keys=custom_seek_keys,
            link=cmd.link,
        )


def handle_move(cmd, refgenie) -> None:
    parsed_asset_registry_paths = [
        refgenie.parse_asset_registry_path(p) for p in cmd.asset_registry_paths
    ]
    _validate_registry_paths(
        parsed_asset_registry_paths, cmd.asset_registry_paths, cmd.genome_digest
    )
    for parsed, raw in zip(parsed_asset_registry_paths, cmd.asset_registry_paths):
        if parsed.asset or parsed.seek_key:
            group = "/".join(part for part in (parsed.genome, parsed.asset_group) if part)
            fail(
                f"'{raw}' names one asset, but a whole asset group moves. Use {group}.",
                EXIT_INVALID_INPUT,
            )
    root = None if cmd.to == GENOME_FOLDER else Path(os.path.abspath(cmd.to))
    for parsed, raw in zip(parsed_asset_registry_paths, cmd.asset_registry_paths):
        genome_digest = genome_digest_from(refgenie, parsed.genome, cmd.genome_digest)
        folder = refgenie.asset.storage.move(genome_digest, parsed.asset_group, root)
        note(f"{raw} is in {folder}")


def handle_remove(cmd, refgenie) -> None:
    from rich.prompt import Confirm

    parsed_asset_registry_paths = [
        refgenie.parse_asset_registry_path(p) for p in cmd.asset_registry_paths
    ]
    _validate_registry_paths(
        parsed_asset_registry_paths, cmd.asset_registry_paths, cmd.genome_digest
    )
    touched_genomes = []
    for parsed_asset_registry_path in parsed_asset_registry_paths:
        genome_digest = genome_digest_from(
            refgenie, parsed_asset_registry_path.genome, cmd.genome_digest
        )
        asset_name = parsed_asset_registry_path.asset or refgenie.asset.group.get_default(
            genome_digest=genome_digest,
            asset_group_name=parsed_asset_registry_path.asset_group,
        )
        if not cmd.force and not Confirm.ask(
            f"Are you sure you want to remove the '{genome_digest}/{parsed_asset_registry_path.asset_group}:{asset_name}' asset?"
        ):
            note("Aborted by a user. Asset not removed")
            continue
        refgenie.asset.remove(
            genome_digest=genome_digest,
            asset_group_name=parsed_asset_registry_path.asset_group,
            asset_name=asset_name,
            drop_offline=cmd.drop_offline,
        )
        touched_genomes.append(genome_digest)

    if not cmd.aliases:
        return
    # Done after the whole loop, not per-iteration, so removing two assets of
    # the same genome in one invocation still triggers the cleanup.
    for genome_digest in dict.fromkeys(touched_genomes):
        # Removing a genome's last group removes the genome row too.
        if refgenie.genome.exists(genome_digest) and any(
            refgenie.asset.list_assets(genome_digests=[genome_digest])
        ):
            continue
        for alias in refgenie.alias.get_for_genome(genome_digest=genome_digest):
            refgenie.alias.remove(alias)
            note(f"Removed alias '{alias}': no assets left for {genome_digest}")


def handle_rename(cmd, refgenie) -> None:
    parsed_asset_registry_paths = [
        refgenie.parse_asset_registry_path(p) for p in cmd.asset_registry_paths
    ]
    _validate_registry_paths(
        parsed_asset_registry_paths, cmd.asset_registry_paths, cmd.genome_digest
    )
    for parsed_asset_registry_path in parsed_asset_registry_paths:
        genome_digest = genome_digest_from(
            refgenie, parsed_asset_registry_path.genome, cmd.genome_digest
        )
        asset_name = parsed_asset_registry_path.asset or refgenie.asset.group.get_default(
            genome_digest=genome_digest,
            asset_group_name=parsed_asset_registry_path.asset_group,
        )
        refgenie.asset.rename(
            genome_digest=genome_digest,
            asset_group_name=parsed_asset_registry_path.asset_group,
            asset_name=asset_name,
            new_asset_name=cmd.new_asset_name,
        )
