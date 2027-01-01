"""Check from inside a container that the app answers UP on its health route.

Docker's HEALTHCHECK and other container platforms run it like this:

    python -m vitals.probe http://127.0.0.1:8138/health/live

Exit codes: 0 when the URL answers 200 with a JSON body whose ``status`` is
``"UP"``; 1 otherwise, with the reason on stderr; 2 unless called with one
http or https URL. Checking the body matters: many apps answer 200 with
their web page for any path they do not serve, and that must not pass. Point
it at ``/health/live``, never ``/health/ready``: a database outage must not
get a working container restarted.

Standard library only, so it starts fast and runs in any image without
importing the app.
"""

import http.client
import json
import sys
import urllib.error
import urllib.parse
import urllib.request

_USAGE: str = """Check an app's health route from inside its container.

usage: python -m vitals.probe URL

example: python -m vitals.probe http://127.0.0.1:8138/health/live

exit codes:
  0  the URL answered 200 with {"status": "UP"}
  1  it did not; the reason is printed
  2  it was not called with one http or https URL"""

# No proxy: the target is always this container, whatever HTTP_PROXY says.
_opener: urllib.request.OpenerDirector = urllib.request.build_opener(
    urllib.request.ProxyHandler({})
)


def _why_down(url: str, timeout: float) -> str | None:
    """Ask a health route whether the app is UP.

    Args:
        url: The health route.
        timeout: Seconds to wait for the answer.

    Returns:
        ``None`` when the route answers 200 with ``{"status": "UP"}``, else
        why it did not, for the log.
    """
    try:
        with _opener.open(url, timeout=timeout) as resp:
            if resp.status != 200:
                return f"{url} answered {resp.status}"
            body = json.loads(resp.read(65536))
    except urllib.error.HTTPError as e:
        return f"{url} answered {e.code}"
    except urllib.error.URLError as e:
        return f"could not reach {url}: {e.reason}"
    except (OSError, http.client.HTTPException) as e:
        return f"could not reach {url}: {e}"
    except ValueError:
        return f"{url} did not answer JSON"
    if not isinstance(body, dict) or body.get("status") != "UP":
        status = body.get("status") if isinstance(body, dict) else None
        return f"{url} answered status {status!r} where UP was needed"
    return None


def is_up(url: str, timeout: float = 4.0) -> bool:
    """Say whether a health route answers UP.

    Args:
        url: The health route, such as ``http://127.0.0.1:8138/health/live``.
        timeout: Seconds to wait for the answer.

    Returns:
        True only for a 200 with a JSON body whose ``status`` is ``"UP"``.
    """
    return _why_down(url, timeout) is None


def _wrong_use(args: list[str]) -> str | None:
    """Check that the probe was given one http or https URL.

    Args:
        args: The command-line arguments.

    Returns:
        ``None`` when they are right, else what is wrong with them.
    """
    if len(args) != 1:
        return f"expected one URL, got {len(args)} arguments"
    try:
        parsed = urllib.parse.urlparse(args[0])
        _ = parsed.port  # raises ValueError for a port that is not a number
    except ValueError as e:
        return f"{args[0]!r} is not a valid URL: {e}"
    if parsed.scheme not in ("http", "https") or not parsed.hostname:
        return f"{args[0]!r} is not an http or https URL"
    return None


def main(argv: list[str] | None = None) -> int:
    """Run the check, as ``python -m vitals.probe URL`` does.

    Args:
        argv: The arguments after the program name; ``sys.argv[1:]`` if None.

    Returns:
        The exit code: 0 UP, 1 not UP, 2 wrong use.
    """
    args = sys.argv[1:] if argv is None else argv
    if args in (["-h"], ["--help"]):
        print(_USAGE)
        return 0
    problem = _wrong_use(args)
    if problem:
        print(f"{problem}\n\n{_USAGE}", file=sys.stderr)
        return 2
    reason = _why_down(args[0], 4.0)
    if reason:
        print(
            f"DOWN: {reason}; check that the app is running and the URL is its live route",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
