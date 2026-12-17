"""CLI parsing machinery: the ``CliList`` workaround and the help rendering."""

import argparse
import json
from typing import Annotated

from pydantic import BeforeValidator
from pydantic_settings import CliSettingsSource

from refgenie.cli.messages import COMMAND_GROUPS

# --- CliList workaround ---
#
# pydantic-settings binds a repeated CLI option to a list, but not a single
# comma-separated token. CliList adds a BeforeValidator so `-g a,b` and a JSON
# array both deserialize to a list.


def deserialize_cli_list(v):
    if isinstance(v, list):
        return v
    if isinstance(v, str):
        try:
            parsed = json.loads(v)
            if isinstance(parsed, list):
                return parsed
        except json.JSONDecodeError:
            pass
        return [x.strip() for x in v.split(",") if x.strip()]
    return v


CliList = Annotated[list, BeforeValidator(deserialize_cli_list)]


# --- CleanHelpCliSource ---
#
# Overrides help rendering: groups the root parser's subcommands (see
# COMMAND_GROUPS) and hides the auto-generated `--no-*` negation flags that
# cli_implicit_flags=True creates for every boolean field. Also adds a hint to
# argparse's "unrecognized arguments" error when it names a 0.x flag.


def grouped_format_help(parser) -> str:
    """Render grouped help output for the root parser."""
    subparsers_action = None
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            subparsers_action = action
            break

    cmd_help: dict[str, str] = {}
    if subparsers_action is not None:
        for choice_action in subparsers_action._choices_actions:
            cmd_help[choice_action.metavar] = choice_action.help or ""

    lines = []

    lines.append(parser.format_usage().rstrip())

    if parser.description:
        lines.append("")
        lines.append(parser.description)

    lines.append("")
    lines.append("options:")
    for action in parser._actions:
        if not isinstance(action, argparse._SubParsersAction) and action.option_strings:
            opts = ", ".join(action.option_strings)
            help_text = action.help or ""
            lines.append(f"  {opts:<20s}{help_text}")

    for group_name, commands in COMMAND_GROUPS.items():
        lines.append("")
        lines.append(f"{group_name}:")
        for cmd in commands:
            help_text = cmd_help.get(cmd, "")
            lines.append(f"    {cmd:<20s}{help_text}")

    lines.append("")
    return "\n".join(lines)


# Old 0.x commands (`refgenie seek -g hg38 -a fasta`) are still what web search finds.
LEGACY_FLAGS_HINT = (
    "refgenie 1.0 takes genome/asset paths, not -g/-a flags: refgenie seek hg38/fasta\n"
    "See https://docs.refgenie.org/refgenie/migration-from-legacy/#commands"
)
# So is `refgenie init -c genome_config.yaml`.
LEGACY_CONFIG_HINT = (
    "refgenie 1.0 has no genome config file. Set REFGENIE_HOME_PATH to choose where it keeps "
    "its files, then run: refgenie init\n"
    "See https://docs.refgenie.org/refgenie/configuration/"
)


class CleanHelpCliSource(CliSettingsSource):
    def _connect_root_parser(self, *args, **kwargs):
        super()._connect_root_parser(*args, **kwargs)
        self._hide_negation_flags(self._root_parser)
        self._root_parser.format_help = lambda: grouped_format_help(self._root_parser)
        argparse_error = self._root_parser.error

        def error(message):
            if message.startswith("unrecognized arguments"):
                # `--genome-config=x` is one word, so compare what is before the "=".
                flags = {word.split("=")[0] for word in message.split()}
                if {"-c", "--genome-config"} & flags:
                    message += "\n" + LEGACY_CONFIG_HINT
                if {"-g", "-a"} & flags:
                    message += "\n" + LEGACY_FLAGS_HINT
            argparse_error(message)

        self._root_parser.error = error

    # Booleans whose `--no-<leaf>` negation is a documented flag (`--no-build`).
    _KEEP_NEGATION_LEAVES = frozenset({"build", "default-server"})

    def _hide_negation_flags(self, parser):
        # Hide the `--no-<leaf>` flags cli_implicit_flags adds to every boolean.
        for action in parser._actions:
            dest = getattr(action, "dest", "") or ""
            leaf = dest.rsplit(".", 1)[-1].replace("_", "-")
            if leaf in self._KEEP_NEGATION_LEAVES:
                continue
            auto_negation = f"--no-{leaf}"
            kept = tuple(opt for opt in action.option_strings if opt != auto_negation)
            if kept and len(kept) != len(action.option_strings):
                action.option_strings = kept
        for action in parser._actions:
            if isinstance(action, argparse._SubParsersAction):
                for subparser in action.choices.values():
                    self._hide_negation_flags(subparser)
