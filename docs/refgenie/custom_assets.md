# Use custom assets

Refgenie records every asset you pull or build. You can also have it manage files you made yourself, so they are found the same way as every other asset.

## Build a custom asset

The best option is to script the build as a [recipe](recipe_specification.md), with an [asset class](asset_class_specification.md) for its output. Refgenie then builds the asset and records how it was made. To share the recipe, publish it in a [data channel](set_up_data_channel.md).

## Add an existing folder

If the asset cannot be scripted, add it with `refgenie add`. Say you made an hg38 annotation by hand. Copy its folder into your genome folder (`refgenie config get` shows where that is), then give the registry path (with an asset name), the folder's path *relative to the genome folder*, and an asset class:

```console
refgenie add hg38/manual_anno:v1 --path manual_anno_folder --asset-class manual_anno
```

The asset class must already be registered (`refgenie asset-class add --source manual_anno.yaml`), and each of its path seek keys must match a file in the folder. Refgenie moves the folder into its own storage. It refuses a folder that is not in the genome folder, so it never moves or deletes your originals. It also refuses a folder that holds symlinks; copy the real files with `cp -rL`.

Now the asset works like any other: `refgenie list` shows it, `refgenie seek hg38/manual_anno` returns its path, and so does `r.asset.seek(...)` in Python.

Use `-k`/`--seek-keys name=value` to attach non-path seek key values, and `-d`/`--description` to describe the asset.

## Link files that must stay where they are

Files on a shared drive can stay there. Add `--link`, and give the folder's absolute path:

```console
refgenie add hg38/manual_anno:v1 --link --path /mnt/nas/manual_anno --asset-class manual_anno
```

This is an *external* asset. `refgenie seek` and builds use it like any other asset, and `refgenie list` marks it `(external)`. Refgenie does not control its files:

- Refgenie never changes, moves or deletes them. `refgenie remove` and `refgenie purge` remove only refgenie's link.
- They must stay at that path. If you edit, move or delete them, the asset breaks, and refgenie does not notice. If they have moved, run `refgenie add --link` again with the new path.
- When the drive is off, `refgenie list` still shows the asset, and `refgenie seek -e` says that the location is unavailable.
- Every machine that shares this refgenie setup needs the files at the same path.
- The asset cannot be staged or served.

One folder is one asset, and each seek key must match exactly one file in it. If your shared folder holds several assets, make a folder of links for each one, and link that folder:

```console
mkdir -p ~/links/hg38_anno
ln -s /mnt/nas/everything/hg38.gtf.gz ~/links/hg38_anno/
refgenie add hg38/manual_anno:v1 --link --path ~/links/hg38_anno --asset-class manual_anno
```

Links to files are fine in a linked folder. Links to folders are not.

Linking saves a copy of the files, not of the genome's sequences. `refgenie genome init` still stores those in refgenie's own sequence store.

To have refgenie manage files on another drive itself, see [Keep assets on another drive](configuration.md#keep-assets-on-another-drive).
