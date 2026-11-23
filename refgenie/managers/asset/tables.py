"""
The asset listing table, shared by the local listing and the remote one.

``rgc.asset.table`` (this node's catalog) and ``rgc.servers.assets_table`` (a
subscribed server's catalog) shape their data the same way, so one function
renders both.
"""

from rich.table import Table
from rich.text import Text

from refgenie.models import AssetRegistryPathComponents, display_alias
from refgenie.utils.tables import SECTION, build_table


def asset_table(
    asset_data: dict[str, list[str]],
    source: str,
    aliases_data: dict[str, list[str]] | None = None,
    include_seek_keys: bool = False,
    missing: dict[str, set[str]] | None = None,
) -> Table:
    """
    Create a rich Table from asset data.

    Args:
        asset_data: Genome digest -> registry path strings (``group:asset`` or
            ``group.seek_key:asset``).
        source: Where the data came from ("local" or a server URL), for the title.
        aliases_data: Genome digest -> alias names.
        include_seek_keys: Whether to add a seek key column.
        missing: Genome digest -> the asset strings whose files are gone.
            Those rows are marked ``(missing)``. Remote listings pass none.

    Returns:
        Table: A Rich table.
    """
    aliases_data = aliases_data or {}
    missing = missing or {}
    title = f"Refgenie assets. Source: {source}"
    if not asset_data:
        return build_table(title, [], [])

    columns = ["Genome", "Asset group", "Asset"]
    if include_seek_keys:
        columns.append("Seek key")

    rows = []
    for genome_digest, asset_strings in asset_data.items():
        # One section per genome, named once by its shortest plain alias, so a
        # long listing stays readable in a normal terminal.
        if rows:
            rows.append(SECTION)
        genome = display_alias(aliases_data.get(genome_digest, [])) or genome_digest
        gone = missing.get(genome_digest, set())
        for i, asset_string in enumerate(asset_strings):
            components = AssetRegistryPathComponents.parse_registry_path(asset_string)
            asset = Text(components.asset)
            if asset_string in gone:
                asset.append(" (missing)", style="red")
            row = [genome if i == 0 else "", components.asset_group, asset]
            if include_seek_keys:
                row.append(components.seek_key)
            rows.append(row)
    return build_table(title, columns, rows)
