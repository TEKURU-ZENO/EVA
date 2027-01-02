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
from typing import Any

__all__ = ["USER_AGENT", "fetch_json"]

USER_AGENT = "EVA-research-client/1.0"


def fetch_json(
    endpoint: str, query: dict[str, str | int], *, attempts: int = 4, timeout: int = 90
) -> Any:
    """GET one JSON document, retrying with widening backoff.

    Both sources here return an HTTP 200 with an empty result set rather than
    an error when a query matches nothing, so a caller cannot treat a
    successful request as a successful lookup. That check belongs to the
    caller and is not silently applied here.
    """
    url = f"{endpoint}?{urllib.parse.urlencode(query)}"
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
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as problem:
            last = problem
            if attempt < attempts - 1:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"{endpoint} failed after {attempts} attempts: {last}")
