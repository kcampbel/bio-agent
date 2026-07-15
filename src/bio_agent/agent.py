"""A minimal tool-calling agent that answers biology questions by querying
UniProt, Ensembl, and NCBI through the guarded tools in :mod:`bio_agent.tools`.

The agent never fabricates database facts: it can only report what the tools
return, and the tools return structured failures the model must account for.

Requires the ``anthropic`` package and an ``ANTHROPIC_API_KEY`` environment
variable. Import stays lazy so tests and the eval harness run without either.
"""

from __future__ import annotations

import json
import os
from typing import List

from .tools import TOOL_SCHEMAS, dispatch

DEFAULT_MODEL = os.environ.get("BIO_AGENT_MODEL", "claude-sonnet-5")

SYSTEM = (
    "You are a careful computational-biology assistant. Answer questions ONLY "
    "using the provided tools for any factual claim about a gene, protein, "
    "sequence, structure, expression, or drug. If a tool returns status "
    "'not_found' or 'malformed_input', say so plainly and, if useful, suggest a "
    "corrected query. If it returns status 'planned', tell the user that "
    "capability is not available yet. Never invent accessions, IDs, "
    "coordinates, structures, or drug names."
)


def run(query: str, model: str = DEFAULT_MODEL, max_steps: int = 6,
        verbose: bool = False) -> str:
    """Run the agent loop on ``query`` and return the final text answer."""
    try:
        import anthropic
    except ImportError as exc:  # pragma: no cover
        raise RuntimeError(
            "The agent needs the 'anthropic' package: pip install anthropic"
        ) from exc

    client = anthropic.Anthropic()  # reads ANTHROPIC_API_KEY
    messages: List[dict] = [{"role": "user", "content": query}]

    for _ in range(max_steps):
        resp = client.messages.create(
            model=model, max_tokens=1024, system=SYSTEM,
            tools=TOOL_SCHEMAS, messages=messages,
        )
        messages.append({"role": "assistant", "content": resp.content})

        if resp.stop_reason != "tool_use":
            return "".join(b.text for b in resp.content if b.type == "text")

        tool_results = []
        for block in resp.content:
            if block.type == "tool_use":
                result = dispatch(block.name, dict(block.input))
                if verbose:
                    print(f"  → {block.name}({block.input}) => {result['status']}")
                tool_results.append({
                    "type": "tool_result",
                    "tool_use_id": block.id,
                    "content": json.dumps(result),
                })
        messages.append({"role": "user", "content": tool_results})

    return "[stopped: reached max_steps without a final answer]"


if __name__ == "__main__":  # pragma: no cover
    import sys
    q = " ".join(sys.argv[1:]) or "What is the UniProt accession P04637, and where is BRCA1 in the human genome?"
    print(run(q, verbose=True))
