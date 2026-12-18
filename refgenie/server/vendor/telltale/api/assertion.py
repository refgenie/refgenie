"""Signed assertions: a short-lived token a trusted issuer signs, checked against its published keys.

A trusted issuer is a service that signs short-lived tokens saying who is calling, for example a central
admin site that shows several apps' telltale data. The contract is telltale's own (SPEC 7.1); any issuer
can implement it.

The issuer (TELLTALE_TRUSTED_ISSUER, e.g. https://issuer.example.org) sends `X-Telltale-Assertion: <JWT>`
on each call it makes to an app's telltale API. The token is RS256 with a `kid` header; claims `iss` (the
issuer), `aud` (this app's telltale name), `use` (always `telltale`), `role`, `iat`, `exp` and `jti`. Its
public keys are at `{issuer}/.well-known/assertion-jwks.json`. An issuer may change its keys at any time, so
an unknown `kid` triggers a refetch (at most once a minute). No app stores a secret for it.

Checks: signature, `iss`, `aud`, `use`, `iat` and `exp` both present and finite numbers, a lifetime of at most
120 seconds, 10 seconds of clock leeway, and a `jti` that was not used before. `use` keeps out a token the
issuer signed with the same key for another service. The issuer must be `https` unless it is on localhost.

Accepted limits. The seen-`jti` set lives in this process's memory: with several workers a token can be
replayed once per worker, so run an API that trusts an issuer with one worker. A token is not tied to one deployment, method or path (`aud` is the app name
only); binding those would need new claims and was judged not worth the code for a token that lives at
most 120 seconds.

Needs the `cryptography` package (only imported when the setting is on).
"""

import base64
import json
import logging
import math
import threading
import time
import urllib.parse
import urllib.request
from collections.abc import Callable
from typing import Any

from .. import __version__

log = logging.getLogger("telltale")
HEADER = "x-telltale-assertion"
USE = "telltale"  # the `use` claim every token must carry
JWKS_PATH = "/.well-known/assertion-jwks.json"
MAX_LIFETIME = 120  # seconds between iat and exp


def _b64(s: str) -> bytes:
    return base64.urlsafe_b64decode(s + "=" * (-len(s) % 4))


def _rsa_key(jwk: dict[str, Any]) -> Any:
    from cryptography.hazmat.primitives.asymmetric.rsa import RSAPublicNumbers

    n, e = (int.from_bytes(_b64(jwk[k]), "big") for k in ("n", "e"))
    return RSAPublicNumbers(e, n).public_key()


# Some CDNs answer 403 to Python's default "Python-urllib" user agent.
USER_AGENT = f"telltale/{__version__} (+https://github.com/databio/telltale)"


def _fetch_json(url: str, timeout: float = 5) -> dict[str, Any]:
    req = urllib.request.Request(
        url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"}
    )
    with urllib.request.urlopen(req, timeout=timeout) as res:  # noqa: S310 (an https URL from config)
        return json.loads(res.read(65536))


class AssertionVerifier:
    """Checks a trusted issuer's tokens for one app.

    Args:
        issuer: The issuer's URL; https unless it is on localhost.
        audience: This app's telltale name.
        fetch: Reads the issuer's keys from a URL; replaceable for tests.
        refetch_s: The least time between two fetches of the keys, in seconds.
        leeway_s: Clock difference that is forgiven, in seconds.

    Raises:
        ValueError: If the issuer is not an https URL.
    """

    def __init__(
        self,
        issuer: str,
        audience: str,
        fetch: Callable[[str], dict[str, Any]] = _fetch_json,
        refetch_s: float = 60,
        leeway_s: float = 10,
    ) -> None:
        self.issuer = issuer.rstrip("/")
        u = urllib.parse.urlsplit(self.issuer)
        if u.scheme != "https" and u.hostname not in ("localhost", "127.0.0.1"):
            raise ValueError("the trusted issuer must be an https URL")
        self.audience = audience
        self.url = self.issuer + JWKS_PATH
        self.fetch, self.refetch_s, self.leeway_s = fetch, refetch_s, leeway_s
        self._keys, self._fetched, self._lock = {}, 0.0, threading.Lock()
        self._seen = {}  # jti -> exp, for tokens still inside their lifetime

    def _key(self, kid: str | None) -> Any:
        with self._lock:
            if kid not in self._keys and time.monotonic() - self._fetched >= self.refetch_s:
                self._fetched = time.monotonic()
                try:
                    jwks = self.fetch(self.url)
                    self._keys = {
                        k["kid"]: _rsa_key(k)
                        for k in jwks.get("keys", [])
                        if k.get("kty") == "RSA" and k.get("kid")
                    }
                except Exception as exc:
                    log.warning(
                        "telltale: could not fetch the issuer keys from %s (%s)",
                        self.url,
                        type(exc).__name__,
                    )
            return self._keys.get(kid)

    def _first_use(self, jti: str, exp: float, now: float) -> bool:
        with self._lock:
            self._seen = {j: e for j, e in self._seen.items() if e + self.leeway_s > now}
            if jti in self._seen:
                return False
            self._seen[jti] = exp
            return True

    def verify(self, token: Any) -> dict[str, Any] | None:
        """Check a token. Never raises.

        Returns:
            The claims of a valid token for this app, else None.
        """
        try:
            from cryptography.exceptions import InvalidSignature
            from cryptography.hazmat.primitives import hashes
            from cryptography.hazmat.primitives.asymmetric import padding

            h64, p64, s64 = str(token).split(".")
            header = json.loads(_b64(h64))
            if header.get("alg") != "RS256":
                return None
            key = self._key(header.get("kid"))
            if key is None:
                return None
            try:
                key.verify(_b64(s64), f"{h64}.{p64}".encode(), padding.PKCS1v15(), hashes.SHA256())
            except InvalidSignature:
                return None
            claims = json.loads(_b64(p64))
            aud = claims.get("aud")
            now = time.time()
            if claims.get("iss", "").rstrip("/") != self.issuer:
                return None
            if self.audience not in (aud if isinstance(aud, list) else [aud]):
                return None
            if claims.get("use") != USE:
                return None
            iat, exp = claims["iat"], claims["exp"]
            if not all(type(x) in (int, float) and math.isfinite(x) for x in (iat, exp)):
                return None
            if exp - iat > MAX_LIFETIME or exp <= now - self.leeway_s or iat > now + self.leeway_s:
                return None
            jti = claims.get("jti")
            if not (isinstance(jti, str) and jti) or not self._first_use(jti, exp, now):
                return None
            return claims
        except Exception:
            return None
