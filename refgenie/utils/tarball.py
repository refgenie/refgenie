import os
import shutil
from pathlib import Path
from subprocess import PIPE, CalledProcessError, Popen, run

from refgenie.logger import logger
from refgenie.utils.console import CONSOLE


def tar(path: Path, output: Path, exclude_files: list[str] | None = None) -> None:
    """
    Tar the asset directory.

    Args:
        path: Path to the asset directory to tar.
        output: Path to the output tarball.
        exclude_files: Optional list of filenames to exclude (e.g. colocation symlinks).
    """
    pth, dir_name = os.path.split(path)
    if not path.exists():
        raise FileNotFoundError(f"Entity '{path}' does not exist")
    excludes = [f"--exclude={f}" for f in exclude_files or []]
    compressor = "pigz" if shutil.which("pigz") else "gzip"
    tar_cmd = ["tar", *excludes, "-C", pth, "-cvf", "-", dir_name]
    logger.info(f"Running: {' '.join(tar_cmd)} | {compressor} > {output}")
    with CONSOLE.status(f"[green]Creating tarball in {output}..."):
        # Check both exit codes; a shell pipeline reports only the compressor's.
        with open(output, "wb") as out:
            tar_proc = Popen(tar_cmd, stdout=PIPE)
            compressor_rc = run([compressor], stdin=tar_proc.stdout, stdout=out).returncode
            tar_proc.stdout.close()
            tar_rc = tar_proc.wait()
        if tar_rc != 0:
            raise CalledProcessError(tar_rc, tar_cmd)
        if compressor_rc != 0:
            raise CalledProcessError(compressor_rc, [compressor])


def read_build_commands(build_dir: Path) -> list[str]:
    """
    Read build commands from the build bookkeeping directory.

    Args:
        build_dir: Path to the build directory (see ``utils.paths.get_build_dir``).

    Returns:
        List of build commands. Empty if the asset was pulled rather than built,
        in which case no build directory exists.
    """
    if not build_dir.is_dir():
        logger.debug(f"No build directory found at {build_dir}. No build commands to read.")
        return []
    cmds_paths = list(build_dir.glob("*_commands.sh"))
    if not len(cmds_paths) == 1:
        logger.warning(f"Expected one build commands, got {len(cmds_paths)}")
        return []
    with open(cmds_paths[0], "r") as f:
        build_commands_list = f.read().split("\n")
        return [cmd for cmd in build_commands_list if cmd and not cmd.startswith("#")]


def get_external_symlinks(asset_dir: Path) -> list[str]:
    """Find symlinks in asset_dir that point outside the asset directory.

    These are colocation symlinks, excluded from archives and recreated after pull.

    Args:
        asset_dir: Path to the asset directory.

    Returns:
        List of filenames (relative to asset_dir) that are external symlinks.
    """
    external = []
    for root, _dirs, files in os.walk(asset_dir):
        for f in files:
            file_path = Path(root) / f
            if not file_path.is_symlink():
                continue
            target = (file_path.parent / os.readlink(file_path)).resolve()
            try:
                target.relative_to(asset_dir.resolve())
            except ValueError:
                external.append(os.path.relpath(file_path, asset_dir))
    return external


def find_outside_link(asset_dir: Path, genome_folder: Path) -> Path | None:
    """
    A link from an asset to files outside the genome folder, or None.

    That is ``asset_dir`` itself, or a link inside it. Only where a link points
    directly counts: a colocation link to an external parent points inside the
    genome folder.
    """
    if asset_dir.is_symlink():
        return asset_dir
    inside = (genome_folder, genome_folder.resolve())
    for path in asset_dir.rglob("*"):
        if path.is_symlink():
            target = Path(os.path.normpath(path.parent / os.readlink(path)))
            if not any(target.is_relative_to(folder) for folder in inside):
                return path
    return None


def read_asset_dir_contents(target_path: Path, exclude_files: set[str] | None = None) -> list[str]:
    """
    Create a file tree with contents of the asset directory.

    Args:
        target_path: Path to the asset directory (if a directory) or a file
            whose parent directory will be scanned.
        exclude_files: Optional set of filenames to exclude from the listing
            (e.g., the tarball name).

    Returns:
        Sorted list of relative file paths in the asset directory.
    """
    if target_path.is_dir():
        asset_dir = target_path
    else:
        asset_dir = target_path.parent

    exclude = exclude_files or set()
    file_set = set()
    for dp, _dirs, fn in os.walk(asset_dir):
        for f in fn:
            file_set.add(os.path.relpath(os.path.join(dp, f), asset_dir))
    file_set -= exclude
    return sorted(list(file_set))
