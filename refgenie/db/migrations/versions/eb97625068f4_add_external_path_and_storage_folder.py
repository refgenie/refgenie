"""Add asset.external_path, assetgroup.storage_folder and configuration.setup_id

``external_path`` is the user's own folder behind an asset registered with
``add --link``. ``storage_folder`` is where a group moved to another drive
keeps its files. Both are NULL for everything already in the catalog.
``setup_id`` is the random ID the marks in the setup's folders carry; every
configuration row of one database gets the same new one.

Revision ID: eb97625068f4
Revises: 05b8e0386023
Create Date: 2026-12-16 20:20:00

"""

import uuid
from typing import Sequence, Union

import sqlalchemy as sa
import sqlmodel
from alembic import op

# revision identifiers, used by Alembic.
revision: str = "eb97625068f4"
down_revision: Union[str, None] = "05b8e0386023"
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


def upgrade() -> None:
    op.add_column(
        "asset", sa.Column("external_path", sqlmodel.sql.sqltypes.AutoString(), nullable=True)
    )
    op.add_column(
        "assetgroup",
        sa.Column("storage_folder", sqlmodel.sql.sqltypes.AutoString(), nullable=True),
    )
    op.add_column(
        "configuration",
        sa.Column(
            "setup_id", sqlmodel.sql.sqltypes.AutoString(), nullable=False, server_default=""
        ),
    )
    configuration = sa.table("configuration", sa.column("setup_id", sa.String))
    op.execute(configuration.update().values(setup_id=str(uuid.uuid4())))


def downgrade() -> None:
    op.drop_column("configuration", "setup_id")
    op.drop_column("assetgroup", "storage_folder")
    op.drop_column("asset", "external_path")
