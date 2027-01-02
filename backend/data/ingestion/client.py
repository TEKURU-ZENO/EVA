"""The one HTTP client both sources use.

Deliberately small: it fetches bytes and parses JSON, retries a failed
request with widening backoff, and does nothing else. No source-specific
knowledge lives here, and no parsing of a source's payload shape -- that is
`preprocessing`'s job, so that a change in either can be read on its own.

**The user agent is generic on purpose.** It names the client and nothing
about whoever is running it: a contact address in a header would publish a
personal detail to an external service on every request.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Mapping, Sequence
from typing import Any

__all__ = ["SERVER_ERROR", "TOO_MANY_REQUESTS", "USER_AGENT", "fetch_json"]

USER_AGENT = "EVA-research-client/1.0"

#: The one 4xx worth waiting out, and the floor of the retryable range.
TOO_MANY_REQUESTS = 429
SERVER_ERROR = 500


def fetch_json(
    endpoint: str,
    query: Mapping[str, str | int | Sequence[str]],
    *,
    attempts: int = 4,
    timeout: int = 90,
) -> Any:
    """GET one JSON document, retrying with widening backoff.

    Both sources here return an HTTP 200 with an empty result set rather than
    an error when a query matches nothing, so a caller cannot treat a
    successful request as a successful lookup. That check belongs to the
    caller and is not silently applied here.
    """
    # doseq, so that a list value becomes a repeated parameter rather than
    # a urlencoded list literal. GTEx batches that way -- geneId=A&geneId=B
    # -- and without it every gene costs a request of its own. A plain
    # string is a sequence too, and urlencode is careful not to split one.
    url = f"{endpoint}?{urllib.parse.urlencode(query, doseq=True)}"
    last: Exception | None = None
    for attempt in range(attempts):
        request = urllib.request.Request(
            url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"}
        )
        if not url.startswith("https://"):
            raise ValueError(f"refusing a non-https endpoint: {endpoint}")
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return json.loads(response.read().decode("utf-8"))
        except urllib.error.HTTPError as problem:
            # A 4xx is the server's considered answer, not a hiccup: retrying
            # it four times with widening backoff only waits to be told the
            # same thing. 429 is the exception worth waiting out, and a 5xx
            # may well be transient.
            if problem.code != TOO_MANY_REQUESTS and problem.code < SERVER_ERROR:
                raise
            last = problem
            if attempt < attempts - 1:
                time.sleep(2.0 * (attempt + 1))
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as problem:
            last = problem
            if attempt < attempts - 1:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"{endpoint} failed after {attempts} attempts: {last}")
