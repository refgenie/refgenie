# Changelog

All notable changes to this project are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- The server's health checks are now `GET /health/live` (the server is up)
  and `GET /health/ready` (it can reach its database), answering 200 when up
  and 503 when not. `GET /v4/healthcheck` is gone.

### Fixed

- A build no longer picks up files that an earlier failed or interrupted build
  of the same asset left behind.
- An asset name can no longer be empty, start with `.`, or look like a content
  digest, so `refgenie build hg38/fasta:..` is refused. The name checks now
  raise errors instead of using `assert`, which `python -O` skips.

## [1.0.0a4] - 2026-12-23

### Added

- `refgenie add --link` registers a folder that stays where it is, such as on a
  shared drive. Refgenie never changes or deletes its files, and `refgenie list`
  and the dashboard mark it as external.
- `refgenie move hg38/bowtie2_index --to /mnt/nas/refgenie` keeps an asset
  group's files on another drive, and `--to genome-folder` brings them back.
  `refgenie pull --to` puts a new asset group there directly. Paths from `seek`
  do not change.
- `refgenie list` marks assets `offline` while their drive cannot be reached.
  `refgenie remove --drop-offline` removes such an asset for a drive that is
  gone for good.
- Each refgenie setup (one database) has a random ID, and marks the genome
  folder and its folders on other drives with a `refgenie-folder.yaml` file. A
  setup refuses a folder that another one marked, so two setups never share
  files by mistake. `refgenie init --take-over` claims the genome folder of a
  setup whose database is gone.
- A server with `TELLTALE_DB_URL` set takes feedback notes (the web UI's Send
  feedback button, `refgenie feedback`, and an MCP `send_feedback` tool) and
  records errors, dead ends and slow requests. See the server reference.

### Changed

- Requires gtars 0.12.0 or later.

- A plain install no longer includes the PostgreSQL driver or refget. Install
  `refgenie[postgres]` for a PostgreSQL catalog; `refgenie[server]` includes
  both.

- `refgenie list --json` (and `listr --json`) now gives each asset as an
  object, such as `{"asset": "fasta:default", "missing": false}`, not a bare
  string. Local assets also have `offline`, `external_path` and
  `storage_folder`. `rgc.asset.list_all()` returns an `AssetListing` with named
  fields, such as `assets`, `aliases` and `missing` (the assets whose files are
  gone). Read them by name.

- The database gets three new columns. The first command after the update adds
  them. If several machines share a database, update refgenie on all of them
  together: an older refgenie cannot open it after that. A server imports only a
  catalog exported by the same version.

- `refgenie stage add` refuses an asset whose files are links to a place outside
  the genome folder. It used to make an archive without the files.

### Fixed

- `refgenie add` no longer moves or deletes a folder outside the genome folder.
  It refuses the folder and says what to do. It also refuses a folder that holds
  symlinks (two such folders could pass for the same asset) and refgenie's own
  folders.
- `refgenie pull` downloads and unpacks to a temporary folder first. A
  `pull --force` that fails or is stopped keeps the old files, and one on an
  asset that others were built from repairs it. It used to delete the files and
  then fail.
- Renaming an asset or adding a genome alias while the files cannot be reached
  now fails. It used to leave the new name broken.
- `refgenie init -c genome_config.yaml` from the 0.x docs now says that there is
  no config file, and to set `REFGENIE_HOME_PATH`
  ([#309](https://github.com/refgenie/refgenie/issues/309)).
- `refgenie build` with an unknown recipe now says to sync a data channel
  when no recipes are registered, even after a pull or an upgrade has added
  asset classes.
- Passing a genome digest where an alias goes (`refgenie seek <digest>/fasta`,
  `refgenie list -g <digest>`) now says to use `--genome-digest`.
- `refgenie list` and the `refgenie dash` asset tables no longer show an asset
  whose folder was deleted by hand as if it were usable. It stays listed,
  marked missing, with a hint to remove it, then build or pull it again.
- Importing refgenie no longer changes Python's logging setup. Looper, which
  imports the refgenie hook, stopped printing its own progress after the first
  sample. Only the `refgenie` and `refgenie-mcp` commands and the server set up
  logging now.
- A database config path that is empty, or still names an unset variable, now
  counts as unset. The looper hook no longer creates a file named
  `$REFGENIE_DB_CONFIG_PATH` in the working folder when the pipeline interface
  sets `refgenie_db_config: "${REFGENIE_DB_CONFIG_PATH}"` (as PEPATAC does) and
  that variable is unset.

## [1.0.0a3] - 2026-11-17

### Added

- A docs guide to using refgenie genomes in R: BiocRefgetStore turns any
  refgenie genome into a Bioconductor BSgenome package.
- `refgenie catalog-export --catalog-store-priority` sets the catalog store's
  priority.

### Changed

- A server's catalog import also prunes: genomes, assets and stores the catalog
  dropped leave on the next import, with no `refgenie catalog-prune` run. An
  import refuses a prune that would delete more than half the server's genomes
  or assets.
- refgenie installs next to current Snakemake 9.x: the sqlmodel minimum is
  0.0.37 again, and the `snakemake` extra takes any 9.x release. The `dash`
  extra needs fastapi 0.162.4 or later.
- A genome is named by the registry's name for it (`hg38_initial`), not a
  shorter synonym (`hg38-ddbj`), on the website, in compare results and in MCP
  pull targets.
- Website: a genome page with no assets opens on its Sequences tab; the Compare
  box picks a genome on Enter and says when none is chosen; comparing your own
  FASTA lists odd renames such as `chrM` to `Mito` first.
- Website: hg38, mm39 and yeast searches and genome pages link the docs guide
  on which one to use; the alpha notice shows the exact version to pin; the
  no-JavaScript text gives the install command.
- Website: the asset page breadcrumb names the genome, and small asset files
  download under the genome's name (`hg38.chrom.sizes`).
- Website: plainer words, with menu hover hints, no "asset groups" count and a
  simpler About intro.
- Docs: the install page says plain `pip install refgenie` gives the old 0.13,
  a table maps 0.x commands to 1.0, and the sidebar is shorter.

### Fixed

- `refgenie populater` fills `refgenie://genome/asset` with the default asset,
  like `populate`.
- `populate` and `populater` exit nonzero when a `refgenie://` path is left
  unfilled.
- An empty `$REFGENIE` no longer triggers the legacy-variable warning.
- `seek` errors name the genome as you typed it, not its digest. Python
  `asset.seek` says when it was given an alias instead of a digest.
- Old 0.x commands such as `refgenie seek -g hg38 -a fasta` print a hint with
  the 1.0 form, `refgenie seek hg38/fasta`.
- The `compare` sentence lists renames that break the pattern (such as
  `chrM->Mito`), warns when a name holds different sequences in the two
  genomes, and says "1 sequence", not "1 sequences".
- CLI hints on stderr print after the result they describe, even when output is
  piped.

## [1.0.0a2] - 2026-11-14

### Added

- Genome pages have Sequences, Extract, Download and Compare tabs: browse the
  sequences (with alphabet charts), extract regions or a BED file of regions,
  download all or chosen sequences as FASTA in the browser (large files in
  Firefox and Safari too), and compare with another genome or your own FASTA
  file. The Details tab finds other genomes that share each digest, and the
  Download and Extract tabs show the same steps in Python, R, Rust and JavaScript.
- Collection pages (`REFGENIE_COLLECTIONS`) show a branded slice of the catalog,
  such as the VGP assemblies, with a species tree and a genome summary pop-up.
- Genome search ranks exact alias matches first, then word starts, then the rest.
- `refgenie compare`, `GET /v4/genomes/{digest}/compare/{other}` and the MCP
  `compare_genomes` tool give one sentence on how two genomes differ and a map of
  renamed sequences; `compare --json` adds the GA4GH comparison.
- `GET /v4/genomes/{digest}/sequences`; MCP `get_sequence`; `refgenie-mcp --help`.
- `list --json`, `listr --json`, `getseq --fasta` and `getseq --zero-based`.
- `init` says what it set up; an empty `list` says what to run next; `seek`
  suggests close matches or the `pull` command.
- A server picks up stores added to its publish catalog without a restart.

### Changed

- `getseq` reads a text region as 1-based and inclusive, like samtools and the
  website (commas are fine), says on stderr how it read it, reads byte ranges
  instead of whole sequences, and registers an unregistered genome first.
  Start/end numbers (HTTP API, MCP, Python) stay 0-based.
- `refgenie pull` brings a parent asset only when the asset colocates its files:
  `refgenie pull hg38/fasta_index` downloads 12 KB, not the FASTA.
- Output is quiet by default (log level WARNING; HTTP requests show only at
  DEBUG); results and hints go to stderr. `config get` prints YAML.
- `list` and `listr` name each genome once, by its shortest plain alias.
- `listr -g` and `compare` find genomes on the subscribed servers;
  `pull --init` accepts `--genome-digest`; `genome init --server` takes only
  server URLs (use `--store` for stores).
- MCP `get_asset` lists each file and gives a `seek_command` over stdio or a
  `pull_command` on a server; `get_genome_sequences` is paged.
- Servers read each genome only from the store its catalog row names, and keep
  catalog and store-sync aliases in step, refusing changes that would drop more
  than half of them; `refgenie catalog-prune` also removes emptied genomes and
  stores.
- refgenie uses httpx2, the maintained successor of httpx.

### Fixed

- Pulling a child asset of hg38 and other genomes whose server aliases contain
  '/' no longer fails and deletes the genome.
- Pulling a genome by a second alias links all its assets under that alias, so
  `seek` no longer prints a path that does not exist.
- `genome init --server`, `alias set` and `id --remote` find genomes in every
  store, not only the first.
- `pull --init` fails clearly when a genome's sequence collection is not on the
  server (#299).
- Slow `getseq` output, whole-chromosome downloads for a few bases, truncated
  tables off a terminal, and `build` exiting silently on an unknown alias.
- `SKILL.md` is served as `text/markdown` on macOS and Python before 3.13.

### Removed

- `REFGENIE_STORES`: a server reads its stores from the publish catalog.
- `refgenie config set`, which was never implemented.
- `refgenie pull --asset-registry-paths`; pass registry paths as arguments.
- MCP `get_genome_metadata` and `get_asset`'s `downloads` and `local_path`.

## [1.0.0a1] - 2026-11-06

First public alpha of refgenie 1.0, a rewrite that replaces the `refgenie` 0.x,
`refgenconf`, and `refgenieserver` packages with one package. Install it with
`pip install "refgenie>=1.0.0a1"`. It does not read 0.x configuration files or genome
folders; the [upgrade guide](./docs/refgenie/upgrade.md) migrates an existing
install, and [migration details](./docs/refgenie/migration-from-legacy.md) lists
what changed for pipelines and Python code.

### Added

- A database (SQLite by default, or PostgreSQL) holds genomes, assets, aliases,
  and settings.
- Genomes are identified by GA4GH sequence collection (seqcol) digests, with
  human-readable aliases such as `hg38` on top. Sequences live in a refget
  store, and `refgenie getseq` reads a sequence or region straight from it.
- Assets are stored by content digest. `refgenie seek` returns a readable path
  under `alias/`; `refgenie seek --abs` returns the digest path.
- Data channels: asset classes and recipes come from channels you subscribe to,
  and you can publish your own (`refgenie data-channel`, `recipe`,
  `asset-class`).
- Recipes can run in a container image under Docker or Apptainer
  (`refgenie build --container`, `REFGENIE_CONTAINER_ENGINE`).
- Asset classes choose how they are served: individual files, a `.tgz`
  archive, or metadata only. `refgenie stage`, `push`, and `remote` copy built
  assets to cloud storage for serving.
- A built-in server (`refgenie serve`) with a JSON API at `/v4` and GA4GH DRS
  and seqcol endpoints. One server can serve several refget stores
  (`refgenie store`). The web UI for the public server is
  at https://refgenie.org.
- `refgenie dash`: a local web dashboard for your genomes and assets, which
  runs pulls and builds as background jobs.
- An MCP server for AI assistants: `refgenie-mcp` over stdio, and `/mcp` on the
  HTTP server.
- Plugins: packages can hook into pull, build, and update events
  (`refgenie plugins`).
- Integrations for looper (`refgenie.integrations.looper.populate`) and
  Snakemake (`refgenie.integrations.snakemake`, `snakemake` extra).
- Optional extras: `dash`, `server`, `mcp`, and `snakemake`.

### Changed

- The default server is https://api.refgenie.org.
- `$REFGENIE` is no longer read. Point `$REFGENIE_DB_CONFIG_PATH` at the
  database settings file instead; see the README for every environment
  variable.
- Asset classes declare typed seek keys (`file`, `directory`, `prefix`,
  `string`, `json`). Aligner indexes return their prefix directly, so
  `hg38/bowtie2_index` replaces `hg38/bowtie2_index.dir` plus a hand-built
  suffix.
- The looper pre-submit hook is `refgenie.integrations.looper.populate`
  (was `refgenconf.looper_refgenie_populate`).
- In Python, use the `Refgenie` class in place of refgenconf's `RGC`.
  `seek` returns a `str`.
- Logs and errors go to stderr; stdout carries only command output.

### Removed

- The `genome_config.yaml` file. Settings live in the database.
- The implicit `.dir` seek key on every asset.
- The separate `refgenconf` and `refgenieserver` packages.

[Unreleased]: https://github.com/refgenie/refgenie/compare/v1.0.0a3...HEAD
[1.0.0a3]: https://github.com/refgenie/refgenie/compare/v1.0.0a2...v1.0.0a3
[1.0.0a2]: https://github.com/refgenie/refgenie/compare/v1.0.0a1...v1.0.0a2
[1.0.0a1]: https://github.com/refgenie/refgenie/releases/tag/v1.0.0a1
