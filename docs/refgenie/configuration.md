# Configure refgenie

Refgenie keeps its settings in a database (SQLite or PostgreSQL) and reads a few environment variables for paths and behavior. The settings include the genome folder, the stage folder, subscribed servers, data channels, and remotes.

## Initialize

```bash
refgenie init
```

This creates `~/.refgenie/` with a SQLite database, a `genomes/` folder, and a database config file. It also marks the genome folder as belonging to this setup (see [One folder, one setup](#one-folder-one-setup)), and subscribes to the default server, `https://api.refgenie.org`, so `refgenie pull` works right away. To start with no subscriptions, run `refgenie init --no-default-server` or set `REFGENIE_SUBSCRIBE_DEFAULT_SERVER=false`. Running `refgenie init` again leaves existing subscriptions as they are.

## Environment variables

| Variable | Default | Purpose |
|---|---|---|
| `REFGENIE_HOME_PATH` | `~/.refgenie` | Base directory for all refgenie files |
| `REFGENIE_LOG_LEVEL` | `WARNING` | Logging verbosity |
| `REFGENIE_GENOME_FOLDER` | `$REFGENIE_HOME_PATH/genomes` | Directory for genome assets |
| `REFGENIE_GENOME_STAGE_FOLDER` | `$REFGENIE_HOME_PATH/archives` | Directory for staged assets |
| `REFGENIE_DB_CONFIG_PATH` | `$REFGENIE_HOME_PATH/refgenie_db_config.yaml` | Path to the database config file |
| `REFGENIE_SUBSCRIBE_DEFAULT_SERVER` | `true` | Subscribe a new configuration to `https://api.refgenie.org` |
| `REFGENIE_CONTAINER_ENGINE` | `auto` | What runs a recipe's container image: `docker`, `apptainer`, or `auto` (Docker when its daemon answers, else Apptainer) |
| `REFGENIE_APPTAINER_CACHEDIR` | unset | Passed to Apptainer as `APPTAINER_CACHEDIR`, so image pulls land there instead of under `$HOME` |

For example:

```bash
export REFGENIE_GENOME_FOLDER=~/my_genomes
export REFGENIE_DB_CONFIG_PATH=~/my_refgenie_db_config.yaml
```

Coming from refgenie 0.x? The `$REFGENIE` variable that pointed to the 0.x config file is ignored in 1.x, which uses `REFGENIE_HOME_PATH` and `REFGENIE_DB_CONFIG_PATH` instead. To move an existing setup, see [Upgrade from legacy](upgrade.md).

The [README](https://github.com/refgenie/refgenie#environment-variables) lists the variables for the server, dashboard, and plugins too.

## Keep assets on another drive

Assets live in the genome folder. You can keep some of them on another drive, such as a large index on a NAS:

```bash
refgenie move hg38/bowtie2_index --to /mnt/nas/refgenie
```

The folder after `--to` must exist already. Refgenie copies the files to `/mnt/nas/refgenie/data/...`, checks the copy, and only then deletes the first one. It puts a link in the genome folder, so `refgenie seek` gives the same paths as before. A whole asset group moves, with all its versions, and later pulls and builds of that group go to the same place.

| To do this | Run |
|---|---|
| Pull a new asset straight to the drive | `refgenie pull hg38/bowtie2_index --to /mnt/nas/refgenie` |
| Bring the files back | `refgenie move hg38/bowtie2_index --to genome-folder` |
| See what is where | `refgenie list` |

**When the drive is off**, `refgenie list` marks the assets `offline`. Commands that need the files stop with an error, and write nothing in their place. Turn the drive on and everything works again.

- **The drive is now mounted somewhere else.** Run `refgenie move` with the new folder. Refgenie sees that the files are there already, and only changes its record.
- **The drive is gone for good.** Run `refgenie remove --drop-offline` for each asset, then pull or build it again.

If several machines share one refgenie database, each must mount the drive at the same path. If you have several separate refgenie setups, give each one its own folder on the drive, such as `/mnt/nas/refgenie/lab-a` and `/mnt/nas/refgenie/lab-b`. Refgenie refuses a folder that another setup already uses; see the next section.

Refgenie owns these files, so `refgenie remove` and `refgenie purge` delete them. To use files that refgenie must never change, [link them](custom_assets.md#link-files-that-must-stay-where-they-are) instead.

## One folder, one setup

A refgenie setup is one database. Machines that share a database are one setup. Each setup gets a random ID when it is created, such as `3f9c2a7e-1b4d-4c8a-9e21-6d0f5b7a8c13`; messages show its first 8 characters.

Refgenie writes a small file, `refgenie-folder.yaml`, in the genome folder and in each folder on another drive that it keeps assets in. The file names the setup that owns the folder, and how refgenie arranges files there:

```yaml
# refgenie keeps files in this folder. Do not edit or delete this file.
setup_id: 3f9c2a7e-1b4d-4c8a-9e21-6d0f5b7a8c13
name: lab-server
kind: genome_folder
layout: 1
created: '2026-12-17T15:04:05+00:00'
created_by: refgenie 1.0.0a4
```

Before refgenie writes to or deletes from a folder, it checks this file. If another setup owns the folder, the command stops and changes nothing. Two setups would otherwise share asset files without knowing it, and removing an asset in one would delete it from the other. The usual cause is a database and a genome folder from different setups, for example a `REFGENIE_DB_CONFIG_PATH` left over from another project.

- **A folder on another drive** loses the file when the last of its asset groups leaves, so another setup can use it then.
- **A genome folder whose database is gone for good** can be claimed by a new setup: `refgenie init --take-over`.
- **A user who cannot write the genome folder** still reads it; refgenie checks the file only if it can.

## Database

The database config file selects SQLite or PostgreSQL. See [Database backends](database.md) for the file format and when to use each.

## Servers

Subscribe to servers to pull assets and look up remote paths. You can also manage subscriptions on the **Servers** page of `refgenie dash`.

```bash
refgenie subscribe -s https://my-lab-server.example.org
refgenie unsubscribe -s https://my-lab-server.example.org
```

## Inspect the configuration

```bash
refgenie config get
```

This prints YAML in two blocks. `configuration` holds the settings stored in the database (genome folder, stage folder, subscribed servers, plugin settings). `environment` holds the settings that come from environment variables, or their defaults:

```yaml
configuration:
  version: 1
  genome_folder: /home/user/.refgenie/genomes
  servers:
  - https://api.refgenie.org
  genome_stage_folder: /home/user/.refgenie/archives
  plugin_settings: {}
environment:
  log_level: WARNING
  genome_folder: /home/user/.refgenie/genomes
  genome_stage_folder: /home/user/.refgenie/archives
  database_config_path: /home/user/.refgenie/refgenie_db_config.yaml
  disable_plugins: ''
  server_plugins: false
  subscribe_default_server: true
  container_engine: auto
  apptainer_cachedir: null
```

## Configure from Python

The `Refgenie` constructor takes these options:

- `database_config_path`: path to a database config file, instead of `REFGENIE_DB_CONFIG_PATH`.
- `database_engine`: a SQLAlchemy engine you already have, such as a pooled connection or a test database. If you pass both, the engine wins.
- `server_clients_mapping`: a dict of server URL to client object, for custom or mock server clients. Each client is a `RefgenieserverClient` from `refgenie.managers.sources.client`.

A `postgresql+psycopg://` engine needs the `postgres` extra (`pip install "refgenie[postgres]>=1.0.0a4"`), which adds the driver:

```python
from sqlalchemy import create_engine
from refgenie import Refgenie

engine = create_engine("postgresql+psycopg://user:password@host:5432/dbname")
rgc = Refgenie(database_engine=engine)
```
