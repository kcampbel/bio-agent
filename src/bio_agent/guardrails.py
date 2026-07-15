"""Input guardrails.

Biological database queries fail in predictable, *silent* ways: a gene symbol
is passed where an accession is expected, a common name ("human") is passed
where a species slug ("homo_sapiens") is expected, or free text carries
injection-like characters. Left unchecked, these produce empty results that a
naive agent will happily rationalize.

The functions here validate inputs *before* any network call and raise
``ValidationError`` with an actionable message. ``precheck`` gives the eval
harness a deterministic, offline way to score whether malformed queries are
caught.
"""

from __future__ import annotations

import re
from typing import Dict, Tuple

# Official UniProt accession syntax (6 or 10 chars).
UNIPROT_ACCESSION = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)
# Gene symbols: letters, digits, hyphen, dot; no whitespace or punctuation.
GENE_SYMBOL = re.compile(r"^[A-Za-z0-9][A-Za-z0-9\-.]{0,19}$")
# Ensembl / NCBI species slug, e.g. homo_sapiens, mus_musculus.
SPECIES_SLUG = re.compile(r"^[a-z]+_[a-z]+$")


class ValidationError(ValueError):
    """Raised when an input cannot be a well-formed query for a given source."""


def validate_uniprot_accession(accession: str) -> str:
    acc = (accession or "").strip().upper()
    if not acc:
        raise ValidationError("empty UniProt accession")
    if not UNIPROT_ACCESSION.match(acc):
        raise ValidationError(
            f"'{accession}' is not a valid UniProt accession (expected e.g. "
            "P04637). If you have a gene symbol like TP53, look up the gene "
            "first, then use its accession."
        )
    return acc


def validate_gene_symbol(symbol: str) -> str:
    sym = (symbol or "").strip()
    if not sym:
        raise ValidationError("empty gene symbol")
    if not GENE_SYMBOL.match(sym):
        raise ValidationError(
            f"'{symbol}' is not a valid gene symbol (letters/digits/-/. only, "
            "no spaces or punctuation)."
        )
    return sym


def validate_species(species: str) -> str:
    sp = (species or "").strip().lower()
    if not sp:
        raise ValidationError("empty species")
    if not SPECIES_SLUG.match(sp):
        raise ValidationError(
            f"'{species}' is not a valid species slug. Use the binomial slug, "
            "e.g. 'homo_sapiens' not 'human'."
        )
    return sp


def validate_search_term(term: str) -> str:
    t = (term or "").strip()
    if not t:
        raise ValidationError("empty search term")
    if len(t) > 100:
        raise ValidationError("search term too long (>100 chars)")
    if any(c in t for c in ";'\"\\<>"):
        raise ValidationError(
            f"'{term}' contains characters not allowed in a search term."
        )
    return t


# Map each tool to the validators its arguments must pass.
def precheck(tool: str, args: Dict[str, str]) -> Tuple[str, str]:
    """Return ('ok', '') if ``args`` are well-formed for ``tool``, else
    ('malformed_input', message). Never touches the network."""
    try:
        if tool == "get_protein":
            validate_uniprot_accession(args.get("accession", ""))
        elif tool == "lookup_gene":
            validate_gene_symbol(args.get("symbol", ""))
            validate_species(args.get("species", ""))
        elif tool == "search_gene":
            validate_search_term(args.get("term", ""))
            validate_species(args.get("organism", ""))
        else:
            raise ValidationError(f"unknown tool '{tool}'")
        return "ok", ""
    except ValidationError as exc:
        return "malformed_input", str(exc)
