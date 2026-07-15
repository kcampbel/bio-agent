"""Minimal, dependency-free HTTP helper (stdlib only).

Returns a uniform ``(status, json, error)`` tuple so callers can distinguish
'valid query with no result' (e.g. HTTP 404) from 'the upstream service or
network failed'. That distinction is the whole point of the guardrail layer.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Optional, Tuple

DEFAULT_TIMEOUT = 15
DEFAULT_HEADERS = {
    # UniProt/NCBI ask that automated clients identify themselves.
    "User-Agent": "bio-agent/0.1 (research tool; contact: katiecampbell@mednet.ucla.edu)",
    "Accept": "application/json",
}

Result = Tuple[Optional[int], Optional[Any], Optional[str]]


def http_get(url: str, params: Optional[dict] = None,
             timeout: int = DEFAULT_TIMEOUT,
             headers: Optional[dict] = None) -> Result:
    """GET ``url`` and parse JSON.

    Returns:
        (status_code, parsed_json, error_message). Exactly one of
        ``parsed_json`` / ``error_message`` is meaningful. A 404 is returned as
        ``(404, None, None)`` — a *successful* lookup that found nothing — not
        as an error, so the caller can report 'not_found' rather than crash.
    """
    if params:
        url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={**DEFAULT_HEADERS, **(headers or {})})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = resp.read().decode("utf-8")
            status = resp.status
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return 404, None, None
        return exc.code, None, f"HTTP {exc.code}: {exc.reason}"
    except urllib.error.URLError as exc:
        return None, None, f"network error: {exc.reason}"
    except Exception as exc:  # pragma: no cover - defensive
        return None, None, f"unexpected error: {exc}"

    try:
        return status, json.loads(body), None
    except json.JSONDecodeError:
        return status, None, "response was not valid JSON"


def http_post_json(url: str, payload: dict, timeout: int = DEFAULT_TIMEOUT,
                   headers: Optional[dict] = None) -> Result:
    """POST ``payload`` as JSON and parse the JSON response.

    Used for GraphQL endpoints (e.g. DGIdb). Same ``(status, json, error)``
    contract as :func:`http_get`.
    """
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url, data=data, method="POST",
        headers={**DEFAULT_HEADERS, "Content-Type": "application/json",
                 **(headers or {})},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = resp.read().decode("utf-8")
            status = resp.status
    except urllib.error.HTTPError as exc:
        return exc.code, None, f"HTTP {exc.code}: {exc.reason}"
    except urllib.error.URLError as exc:
        return None, None, f"network error: {exc.reason}"
    except Exception as exc:  # pragma: no cover - defensive
        return None, None, f"unexpected error: {exc}"

    try:
        return status, json.loads(body), None
    except json.JSONDecodeError:
        return status, None, "response was not valid JSON"
