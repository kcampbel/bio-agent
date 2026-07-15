"""Drug-target dossier: given a gene symbol or UniProt accession, assemble a
single structured "targetability" report by orchestrating the tools in
:mod:`bio_agent.tools`.

Sections
--------
- **identity**        UniProt accession, protein name, organism, length
- **expression**      Human Protein Atlas (tissue + single-cell type); CZ
                      CELLxGENE (planned)
- **structures**      experimental PDB entries + AlphaFold model
- **known_drugs**     DGIdb drug/gene interactions
- **boltz_input**     a Boltz-ready YAML for (apo) structure prediction; a
                      ligand SMILES can be added for complex prediction
- **provenance**      the status of every underlying tool call, so a partial
                      dossier is transparent about what succeeded

This runs deterministically without an LLM (each step is a plain tool call);
the agent in :mod:`bio_agent.agent` can also drive the same tools conversationally.
"""

from __future__ import annotations

import json
from typing import Any, Dict

from . import tools as T


def target_dossier(identifier: str, species: str = "homo_sapiens",
                   with_boltz: bool = True) -> Dict[str, Any]:
    """Assemble a target dossier for ``identifier`` (gene symbol or accession)."""
    prov: Dict[str, str] = {}

    res = T.resolve_target(identifier, species)
    prov["resolve"] = res["status"]
    if res["status"] != "ok":
        return {"status": res["status"], "identifier": identifier,
                "message": res.get("message"), "provenance": prov}
    acc = res["data"]["accession"]

    prot = T.get_protein(acc)
    prov["protein"] = prot["status"]
    gene = (prot.get("data") or {}).get("gene") or res["data"].get("gene") or identifier

    expr = T.expression_hpa(gene); prov["expression_hpa"] = expr["status"]
    czi = T.expression_czi(gene); prov["expression_czi"] = czi["status"]
    struct = T.get_structures(acc); prov["structures"] = struct["status"]
    drugs = T.get_known_drugs(gene); prov["known_drugs"] = drugs["status"]

    boltz_data = None
    if with_boltz:
        seq = T.get_sequence(acc); prov["sequence"] = seq["status"]
        if seq["status"] == "ok":
            b = T.build_boltz_input(seq["data"]["sequence"])
            prov["boltz_input"] = b["status"]
            boltz_data = b.get("data")

    return {
        "status": "ok",
        "identifier": identifier,
        "accession": acc,
        "gene": gene,
        "identity": prot.get("data"),
        "expression_hpa": expr.get("data"),
        "expression_czi": {"status": czi["status"], "message": czi.get("message")},
        "structures": struct.get("data"),
        "known_drugs": drugs.get("data"),
        "boltz_input": boltz_data,
        "provenance": prov,
    }


def to_markdown(d: Dict[str, Any]) -> str:
    """Render a dossier dict as a readable Markdown report."""
    if d.get("status") != "ok":
        return f"# Target dossier: {d.get('identifier')}\n\n**Failed** ({d.get('status')}): {d.get('message')}\n"

    ident = d.get("identity") or {}
    lines = [f"# Target dossier: {d.get('gene')} ({d.get('accession')})", ""]
    lines += [
        "## Identity",
        f"- Protein: {ident.get('protein_name')}",
        f"- Organism: {ident.get('organism')}",
        f"- Length: {ident.get('length')} aa",
        "",
    ]

    hpa = d.get("expression_hpa") or {}
    lines += [
        "## Expression",
        f"- RNA tissue specificity (HPA): {hpa.get('rna_tissue_specificity')}",
        f"- RNA single-cell-type specificity (HPA): {hpa.get('rna_single_cell_type_specificity')}",
        f"- Subcellular location (HPA): {hpa.get('subcellular_location')}",
        f"- CZ CELLxGENE cell-type expression: {d.get('expression_czi', {}).get('status')} "
        f"({d.get('expression_czi', {}).get('message', '')[:80]}...)",
        "",
    ]

    st = d.get("structures") or {}
    af = (st.get("alphafold") or {})
    pdb_ids = ", ".join(p.get("id") for p in (st.get("pdb") or [])[:8]) or "none"
    lines += [
        "## Structures",
        f"- Experimental PDB entries: {st.get('pdb_count', 0)} ({pdb_ids})",
        f"- AlphaFold model: {af.get('pdb_url') or af.get('cif_url') or 'n/a'}",
        "",
    ]

    kd = d.get("known_drugs") or {}
    lines += ["## Known drugs (DGIdb)"]
    if kd.get("drugs"):
        lines.append(f"- {kd.get('n_drugs')} interactions; top:")
        for drug in kd["drugs"][:8]:
            types = ", ".join(t for t in (drug.get("types") or []) if t) or "n/a"
            lines.append(f"  - {drug.get('drug')} (score {drug.get('score')}; {types})")
    else:
        lines.append("- none found")
    lines.append("")

    lines += ["## Structure-modeling input"]
    if d.get("boltz_input"):
        lines += ["- Boltz YAML generated (apo). Add a ligand SMILES for complex prediction.",
                  "", "```yaml", d["boltz_input"]["yaml"].rstrip(), "```", ""]
    else:
        lines.append("- not generated")
    lines += ["", f"_Provenance: {d.get('provenance')}_"]
    return "\n".join(lines)


def _main() -> int:  # pragma: no cover
    import argparse
    ap = argparse.ArgumentParser(description="Assemble a drug-target dossier.")
    ap.add_argument("identifier", help="gene symbol (e.g. BRCA1) or UniProt accession")
    ap.add_argument("--species", default="homo_sapiens")
    ap.add_argument("--json", action="store_true", help="emit JSON instead of Markdown")
    ap.add_argument("--boltz-out", metavar="PATH", help="also write the Boltz YAML here")
    args = ap.parse_args()

    d = target_dossier(args.identifier, args.species)
    if args.boltz_out and (d.get("boltz_input") or {}).get("yaml"):
        with open(args.boltz_out, "w") as fh:
            fh.write(d["boltz_input"]["yaml"])
    print(json.dumps(d, indent=2) if args.json else to_markdown(d))
    return 0 if d.get("status") == "ok" else 1


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(_main())
