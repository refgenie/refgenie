"""The `feedback` command: send a note to the maintainers of a refgenie server."""

from pydantic import AliasChoices, BaseModel, Field
from pydantic_settings import CliPositionalArg

from refgenie.cli.commands.helpers import note
from refgenie.cli.errors import EXIT_GENERAL_ERROR, fail
from refgenie.const import DEFAULT_SERVER_URL


class FeedbackModel(BaseModel):
    text: CliPositionalArg[str] = Field(description="What happened, or what you need.")
    server: str = Field(
        default=DEFAULT_SERVER_URL,
        description="The refgenie server to send the note to.",
        validation_alias=AliasChoices("s", "server"),
    )
    category: str | None = Field(
        default=None,
        description="One of: bug, idea, question, other.",
        validation_alias=AliasChoices("c", "category"),
    )


def handle_feedback(cmd, refgenie) -> None:
    """POST the note to the server's ``/v4/feedback``. Nothing is sent without this command."""
    from refgenie.utils.http import make_client

    body = {"text": cmd.text, "category": cmd.category, "page": "cli"}
    url = cmd.server.rstrip("/") + "/v4/feedback"
    try:
        with make_client() as client:
            response = client.post(url, json={k: v for k, v in body.items() if v})
    except Exception as e:
        fail(f"Could not reach {cmd.server}: {e}", EXIT_GENERAL_ERROR)
    # A server that does not take feedback answers as for a path it does not have.
    if response.status_code in (404, 405):
        fail(f"{cmd.server} does not take feedback.", EXIT_GENERAL_ERROR)
    if response.status_code == 429:
        fail("Too many notes for now. Please try again tomorrow.", EXIT_GENERAL_ERROR)
    if response.status_code >= 400:
        fail(f"{cmd.server} did not take the note ({response.status_code}).", EXIT_GENERAL_ERROR)
    note("Thanks, your note was sent.")
