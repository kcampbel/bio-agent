"""Tool wrappers over public biological databases.

Every tool returns a uniform structured envelope::

    {"status": "ok" | "not_found" | "malformed_input" | "upstream_error"
               | "planned",
     "data": {...} | None,
     "message": "..."}

so the agent can *reason about failure* instead of hallucinating around it.
Inputs are validated by :mod:`bio_agent.guardrails` before any network call.

Beyond the three lookup tools (UniProt / Ensembl / NCBI), this module adds a
"drug-target" toolset used by :mod:`bio_agent.dossier`: identifier resolution,
sequence retrieval, Human Protein Atlas expression, PDB + AlphaFold structures,
DGIdb known drugs, and a Boltz input builder. Two capabilities that need heavy
dependencies (CZ CELLxGENE census expression; chemical-similarity / antibody
motif search) are shipped as clearly-labelled ``planned`` stubs rather than
faked.
"""

from __future__ import annotations

import re
from typing import Any, Callable, Dict, List, Optional

from . import guardrails as g
from .http import http_get, http_post_json

UNIPROT = "https://rest.uniprot.org/uniprotkb"
ENSEMBL = "https://rest.ensembl.org"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ALPHAFOLD = "https://alphafold.ebi.ac.uk"
HPA = "https://www.proteinatlas.org/api/search_download.php"
DGIDB = "https://dgidb.org/api/graphql"

# Species slug -> NCBI taxonomy id, for UniProt gene->accession resolution.
TAXID = {
    "homo_sapiens": 9606, "mus_musculus": 10090,
    "rattus_norvegicus": 10116, "danio_rerio": 7955,
}


def _ok(data: Any, message: str = "") -> Dict[str, Any]:
    return {"status": "ok", "data": data, "message": message}


def _fail(status: str, message: str) -> Dict[str, Any]:
    return {"status": status, "data": None, "message": message}


def _planned(message: str) -> Dict[str, Any]:
    return {"status": "planned", "data": None, "message": message}


def _dig(d: Any, *path: str, default: Any = None) -> Any:
    """Safely walk nested dict keys; return ``default`` if any key is missing.
    Guards against upstream schema drift."""
    for key in path:
        if not isinstance(d, dict) or key not in d:
            return default
        d = d[key]
    return d


def _uniprot_raw(accession: str):
    """Fetch a full UniProt entry. Returns (status, data, info) where ``info``
    is the normalized accession on success or an error message otherwise."""
    try:
        acc = g.validate_uniprot_accession(accession)
    except g.ValidationError as exc:
        return "malformed_input", None, str(exc)
    status, data, err = http_get(f"{UNIPROT}/{acc}.json")
    if err:
        return "upstream_error", None, f"UniProt: {err}"
    if status == 404 or not data:
        return "not_found", None, f"No UniProt entry for accession {acc}."
    return "ok", data, acc


# ---- core lookups ---------------------------------------------------------

def get_protein(accession: str) -> Dict[str, Any]:
    """UniProt: look up a protein by accession (e.g. ``P04637`` = TP53)."""
    status, data, info = _uniprot_raw(accession)
    if status != "ok":
        return _fail(status, info)
    return _ok({
        "accession": info,
        "protein_name": _dig(data, "proteinDescription", "recommendedName",
                             "fullName", "value"),
        "gene": _dig((data.get("genes") or [{}])[0], "geneName", "value"),
        "organism": _dig(data, "organism", "scientificName"),
        "length": _dig(data, "sequence", "length"),
    })


def get_sequence(accession: str) -> Dict[str, Any]:
    """UniProt: return the amino-acid sequence for an accession."""
    status, data, info = _uniprot_raw(accession)
    if status != "ok":
        return _fail(status, info)
    seq = _dig(data, "sequence", "value")
    if not seq:
        return _fail("not_found", f"No sequence for {info}.")
    return _ok({"accession": info, "length": _dig(data, "sequence", "length"),
                "sequence": seq})


def lookup_gene(symbol: str, species: str) -> Dict[str, Any]:
    """Ensembl: look up a gene by symbol within a species slug."""
    try:
        sym = g.validate_gene_symbol(symbol)
        sp = g.validate_species(species)
    except g.ValidationError as exc:
        return _fail("malformed_input", str(exc))

    status, data, err = http_get(
        f"{ENSEMBL}/lookup/symbol/{sp}/{sym}",
        params={"content-type": "application/json"},
    )
    if err:
        return _fail("upstream_error", f"Ensembl: {err}")
    if status == 404 or not data:
        return _fail("not_found", f"No Ensembl gene '{sym}' in {sp}.")

    return _ok({
        "ensembl_id": data.get("id"),
        "display_name": data.get("display_name"),
        "biotype": data.get("biotype"),
        "chromosome": data.get("seq_region_name"),
        "start": data.get("start"),
        "end": data.get("end"),
        "strand": data.get("strand"),
    })


def search_gene(term: str, organism: str) -> Dict[str, Any]:
    """NCBI Gene (E-utilities): search for ``term`` within ``organism``."""
    try:
        t = g.validate_search_term(term)
        org = g.validate_species(organism)
    except g.ValidationError as exc:
        return _fail("malformed_input", str(exc))

    status, data, err = http_get(
        f"{EUTILS}/esearch.fcgi",
        params={"db": "gene", "term": f"{t}[sym] AND {org}[orgn]",
                "retmode": "json"},
    )
    if err:
        return _fail("upstream_error", f"NCBI: {err}")

    result = _dig(data, "esearchresult", default={})
    idlist = result.get("idlist", [])
    if not idlist:
        return _fail("not_found", f"No NCBI Gene match for '{t}' in {org}.")

    return _ok({
        "count": int(result.get("count", len(idlist))),
        "gene_ids": idlist,
        "query_translation": result.get("querytranslation"),
    })


# ---- drug-target toolset --------------------------------------------------

def resolve_target(identifier: str, species: str = "homo_sapiens") -> Dict[str, Any]:
    """Resolve a gene symbol OR UniProt accession to a UniProt accession.

    If ``identifier`` is already a valid accession it is returned as-is;
    otherwise it is treated as a gene symbol and mapped via UniProt search
    (reviewed/Swiss-Prot entry within ``species``)."""
    ident = (identifier or "").strip()
    try:
        acc = g.validate_uniprot_accession(ident)
        return _ok({"accession": acc, "resolved_from": "accession"})
    except g.ValidationError:
        pass  # not an accession; try as a gene symbol

    try:
        sym = g.validate_gene_symbol(ident)
        sp = g.validate_species(species)
    except g.ValidationError as exc:
        return _fail("malformed_input", str(exc))

    taxid = TAXID.get(sp)
    if taxid is None:
        return _fail("malformed_input",
                     f"unsupported species '{sp}' (supported: {', '.join(TAXID)})")

    query = f"(gene:{sym}) AND (organism_id:{taxid}) AND (reviewed:true)"
    status, data, err = http_get(
        f"{UNIPROT}/search",
        params={"query": query, "format": "json",
                "fields": "accession,gene_primary", "size": "1"},
    )
    if err:
        return _fail("upstream_error", f"UniProt: {err}")
    results = (data or {}).get("results") or []
    if not results:
        return _fail("not_found",
                     f"No reviewed UniProt entry for gene '{sym}' in {sp}.")
    return _ok({"accession": results[0].get("primaryAccession"),
                "gene": sym, "resolved_from": "gene_symbol"})


def expression_hpa(gene: str) -> Dict[str, Any]:
    """Human Protein Atlas: tissue / single-cell-type RNA expression + location.

    Column codes (may need verification against the current HPA API):
    g=Gene, eg=Ensembl, rnatsm=RNA tissue specificity,
    rnatd=RNA tissue distribution, rnascs=RNA single-cell-type specificity,
    scl=Subcellular location."""
    try:
        sym = g.validate_gene_symbol(gene)
    except g.ValidationError as exc:
        return _fail("malformed_input", str(exc))

    status, data, err = http_get(
        HPA, params={"search": sym, "format": "json",
                     "columns": "g,eg,rnatsm,rnatd,rnascs,scl", "compress": "no"},
    )
    if err:
        return _fail("upstream_error", f"HPA: {err}")
    if not data:
        return _fail("not_found", f"No Human Protein Atlas entry for {sym}.")
    rec = data[0] if isinstance(data, list) and data else data
    if not isinstance(rec, dict):
        return _fail("upstream_error", "unexpected HPA response shape")

    def pick(*needles: str):
        for k, v in rec.items():
            kl = k.lower()
            if all(n in kl for n in needles):
                return v
        return None

    return _ok({
        "gene": rec.get("Gene") or sym,
        "ensembl": rec.get("Ensembl"),
        "rna_tissue_specificity": pick("tissue", "specificity"),
        "rna_tissue_distribution": pick("tissue", "distribution"),
        "rna_single_cell_type_specificity": pick("single", "cell"),
        "subcellular_location": pick("subcellular"),
    })


def get_structures(accession: str) -> Dict[str, Any]:
    """Structures for a target: experimental PDB entries (from UniProt
    cross-references) plus the AlphaFold predicted model."""
    status, data, info = _uniprot_raw(accession)
    if status != "ok":
        return _fail(status, info)
    acc = info

    pdb: List[dict] = []
    af_id: Optional[str] = None
    for xref in data.get("uniProtKBCrossReferences") or []:
        db = xref.get("database")
        if db == "PDB":
            props = {p.get("key"): p.get("value")
                     for p in (xref.get("properties") or [])}
            pdb.append({"id": xref.get("id"), "method": props.get("Method"),
                        "resolution": props.get("Resolution"),
                        "chains": props.get("Chains")})
        elif db == "AlphaFoldDB":
            af_id = xref.get("id")

    alphafold: Dict[str, Any] = {}
    _, adata, aerr = http_get(f"{ALPHAFOLD}/api/prediction/{af_id or acc}")
    if not aerr and isinstance(adata, list) and adata:
        m = adata[0]
        alphafold = {"uniprot": m.get("uniprotAccession"),
                     "cif_url": m.get("cifUrl"), "pdb_url": m.get("pdbUrl"),
                     "version": m.get("latestVersion")}

    return _ok({"accession": acc, "pdb_count": len(pdb),
                "pdb": pdb[:25], "alphafold": alphafold})


_DGIDB_QUERY = (
    "query($names:[String!]!){genes(names:$names){nodes{name "
    "interactions{drug{name conceptId} interactionScore "
    "interactionTypes{type} sources{sourceDbName}}}}}"
)


def get_known_drugs(gene: str) -> Dict[str, Any]:
    """DGIdb: known drug / gene interactions (ranked by interaction score)."""
    try:
        sym = g.validate_gene_symbol(gene)
    except g.ValidationError as exc:
        return _fail("malformed_input", str(exc))

    status, data, err = http_post_json(
        DGIDB, {"query": _DGIDB_QUERY, "variables": {"names": [sym]}})
    if err:
        return _fail("upstream_error", f"DGIdb: {err}")

    nodes = _dig(data, "data", "genes", "nodes", default=[]) or []
    if not nodes:
        return _fail("not_found", f"No DGIdb record for gene {sym}.")

    drugs = []
    for it in nodes[0].get("interactions") or []:
        drugs.append({
            "drug": _dig(it, "drug", "name"),
            "concept_id": _dig(it, "drug", "conceptId"),
            "score": it.get("interactionScore"),
            "types": [t.get("type") for t in (it.get("interactionTypes") or [])],
            "sources": [s.get("sourceDbName") for s in (it.get("sources") or [])],
        })
    if not drugs:
        return _fail("not_found", f"No known drug interactions for {sym}.")
    drugs.sort(key=lambda d: (d["score"] or 0), reverse=True)
    return _ok({"gene": sym, "n_drugs": len(drugs), "drugs": drugs[:50]})


_AA = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYXBZUO]+$")


def build_boltz_input(sequence: str, ligand_smiles: Optional[str] = None,
                      chain_id: str = "A", ligand_id: str = "L") -> Dict[str, Any]:
    """Assemble a Boltz-ready YAML input from a protein sequence and an optional
    ligand SMILES (for apo or holo structure/complex prediction)."""
    seq = (sequence or "").strip().upper()
    if not seq or not _AA.match(seq):
        return _fail("malformed_input",
                     "sequence must be non-empty amino-acid letters")
    lines = ["version: 1", "sequences:", "  - protein:",
             f"      id: {chain_id}", f"      sequence: {seq}"]
    if ligand_smiles:
        lines += ["  - ligand:", f"      id: {ligand_id}",
                  f"      smiles: '{ligand_smiles}'"]
    return _ok({"format": "boltz-yaml", "has_ligand": bool(ligand_smiles),
                "yaml": "\n".join(lines) + "\n"})


def expression_czi(gene: str) -> Dict[str, Any]:
    """CZ CELLxGENE cell-type expression — PLANNED (needs cellxgene-census)."""
    try:
        sym = g.validate_gene_symbol(gene)
    except g.ValidationError as exc:
        return _fail("malformed_input", str(exc))
    return _planned(
        "CZ CELLxGENE Discover cell-type expression is not exposed as a "
        "lightweight REST call; it requires the 'cellxgene-census' (TileDB-SOMA) "
        f"API. Planned: query the Census for per-cell-type mean expression of "
        f"{sym}. See https://chanzuckerberg.github.io/cellxgene-census/")


def similar_molecules(smiles: Optional[str] = None,
                      gene: Optional[str] = None) -> Dict[str, Any]:
    """Chemical-similarity / antibody-motif search — PLANNED (needs RDKit)."""
    return _planned(
        "Chemical-similarity and antibody-motif search is planned. Design: pull "
        "known-ligand SMILES from ChEMBL, compute Tanimoto similarity on Morgan "
        "fingerprints via RDKit, and match antibody CDR motifs against "
        "SAbDab/IMGT. Requires RDKit and antibody structure databases.")


# ---- registry used by the agent -------------------------------------------

DISPATCH: Dict[str, Callable[..., Dict[str, Any]]] = {
    "get_protein": get_protein,
    "get_sequence": get_sequence,
    "lookup_gene": lookup_gene,
    "search_gene": search_gene,
    "resolve_target": resolve_target,
    "expression_hpa": expression_hpa,
    "get_structures": get_structures,
    "get_known_drugs": get_known_drugs,
    "build_boltz_input": build_boltz_input,
    "expression_czi": expression_czi,
    "similar_molecules": similar_molecules,
}


def _schema(name, desc, props, required):
    return {"name": name, "description": desc,
            "input_schema": {"type": "object", "properties": props,
                             "required": required}}


_STR = {"type": "string"}
TOOL_SCHEMAS = [
    _schema("get_protein", "Look up a protein in UniProt by accession (e.g. "
            "P04637). Returns name, gene, organism, length.",
            {"accession": {**_STR, "description": "UniProt accession, e.g. P04637"}},
            ["accession"]),
    _schema("get_sequence", "Return the amino-acid sequence for a UniProt "
            "accession.", {"accession": _STR}, ["accession"]),
    _schema("lookup_gene", "Look up a gene in Ensembl by symbol and species "
            "slug (e.g. BRCA1, homo_sapiens).",
            {"symbol": _STR, "species": {**_STR, "description": "e.g. homo_sapiens"}},
            ["symbol", "species"]),
    _schema("search_gene", "Search NCBI Gene for a term within an organism.",
            {"term": _STR, "organism": {**_STR, "description": "e.g. homo_sapiens"}},
            ["term", "organism"]),
    _schema("resolve_target", "Resolve a gene symbol or UniProt accession to a "
            "UniProt accession within a species.",
            {"identifier": {**_STR, "description": "gene symbol or accession"},
             "species": {**_STR, "description": "e.g. homo_sapiens"}},
            ["identifier"]),
    _schema("expression_hpa", "Human Protein Atlas RNA tissue / single-cell-type "
            "expression and subcellular location for a gene.",
            {"gene": _STR}, ["gene"]),
    _schema("get_structures", "Experimental PDB structures and the AlphaFold "
            "model for a UniProt accession.", {"accession": _STR}, ["accession"]),
    _schema("get_known_drugs", "Known drug/gene interactions from DGIdb for a "
            "gene symbol.", {"gene": _STR}, ["gene"]),
    _schema("build_boltz_input", "Build a Boltz YAML input from a protein "
            "sequence and optional ligand SMILES.",
            {"sequence": _STR, "ligand_smiles": _STR}, ["sequence"]),
    _schema("expression_czi", "CZ CELLxGENE cell-type expression for a gene "
            "(planned capability).", {"gene": _STR}, ["gene"]),
    _schema("similar_molecules", "Chemical-similarity / antibody-motif search "
            "(planned capability).", {"smiles": _STR, "gene": _STR}, []),
]


def dispatch(name: str, args: Dict[str, Any]) -> Dict[str, Any]:
    """Call a tool by name with keyword ``args``, safely."""
    fn = DISPATCH.get(name)
    if fn is None:
        return _fail("malformed_input", f"unknown tool '{name}'")
    try:
        return fn(**args)
    except TypeError as exc:
        return _fail("malformed_input", f"bad arguments for '{name}': {exc}")
