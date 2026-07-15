"""Offline eval: does the guardrail layer correctly accept well-formed queries
and reject malformed ones?

Runs every case in ``cases.jsonl`` through :func:`bio_agent.guardrails.precheck`
(no network), scores against the expected outcome, prints a table, and exits
non-zero on any failure so it can gate CI.

Usage:
    python evals/run_evals.py
"""

from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from bio_agent import guardrails as g  # noqa: E402

CASES = os.path.join(os.path.dirname(__file__), "cases.jsonl")


def main() -> int:
    cases = [json.loads(line) for line in open(CASES) if line.strip()]
    passed = 0
    print(f"{'case':<32}{'expected':<16}{'got':<16}result")
    print("-" * 72)
    for c in cases:
        status, _ = g.precheck(c["tool"], c["input"])
        ok = status == c["expect"]
        passed += ok
        print(f"{c['id']:<32}{c['expect']:<16}{status:<16}{'PASS' if ok else 'FAIL'}")
    print("-" * 72)
    print(f"{passed}/{len(cases)} passed ({100 * passed // len(cases)}%)")
    return 0 if passed == len(cases) else 1


if __name__ == "__main__":
    raise SystemExit(main())
