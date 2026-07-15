"""Offline tests for the drug-target toolset and dossier orchestration."""

import bio_agent.tools as tools
from bio_agent import dossier


# ---- build_boltz_input (pure) --------------------------------------------

def test_boltz_apo():
    out = tools.build_boltz_input("MVLSPADKTNVKAAW")
    assert out["status"] == "ok"
    assert "version: 1" in out["data"]["yaml"]
    assert out["data"]["has_ligand"] is False


def test_boltz_with_ligand():
    out = tools.build_boltz_input("MVLSPADK", ligand_smiles="CC(=O)Oc1ccccc1C(=O)O")
    assert out["data"]["has_ligand"] is True
    assert "smiles:" in out["data"]["yaml"]


def test_boltz_rejects_garbage():
    assert tools.build_boltz_input("not a sequence!! 123")["status"] == "malformed_input"


# ---- resolve_target -------------------------------------------------------

def test_resolve_accession_passthrough(monkeypatch):
    def boom(*a, **k):
        raise AssertionError("should not hit network for a valid accession")
    monkeypatch.setattr(tools, "http_get", boom)
    out = tools.resolve_target("P04637")
    assert out["status"] == "ok" and out["data"]["resolved_from"] == "accession"


def test_resolve_gene_symbol(monkeypatch):
    monkeypatch.setattr(tools, "http_get",
                        lambda *a, **k: (200, {"results": [{"primaryAccession": "P38398"}]}, None))
    out = tools.resolve_target("BRCA1", "homo_sapiens")
    assert out["status"] == "ok" and out["data"]["accession"] == "P38398"


def test_resolve_unsupported_species():
    assert tools.resolve_target("BRCA1", "felis_catus")["status"] in ("malformed_input",)


# ---- get_structures (parses UniProt xrefs + AlphaFold) --------------------

def test_get_structures(monkeypatch):
    uniprot = (200, {"sequence": {"value": "MVLS", "length": 4},
                     "uniProtKBCrossReferences": [
                         {"database": "PDB", "id": "1TUP",
                          "properties": [{"key": "Method", "value": "X-ray"},
                                         {"key": "Resolution", "value": "2.2 A"}]},
                         {"database": "AlphaFoldDB", "id": "P04637"}]}, None)
    alphafold = (200, [{"uniprotAccession": "P04637", "cifUrl": "http://x.cif",
                        "pdbUrl": "http://x.pdb", "latestVersion": 4}], None)

    def router(url, *a, **k):
        return alphafold if "alphafold" in url else uniprot
    monkeypatch.setattr(tools, "http_get", router)

    out = tools.get_structures("P04637")
    assert out["status"] == "ok"
    assert out["data"]["pdb_count"] == 1
    assert out["data"]["pdb"][0]["id"] == "1TUP"
    assert out["data"]["alphafold"]["pdb_url"] == "http://x.pdb"


# ---- get_known_drugs (DGIdb GraphQL) --------------------------------------

def test_get_known_drugs(monkeypatch):
    payload = {"data": {"genes": {"nodes": [{"name": "BRCA1", "interactions": [
        {"drug": {"name": "OLAPARIB", "conceptId": "chembl:CHEMBL521686"},
         "interactionScore": 5.0, "interactionTypes": [{"type": "inhibitor"}],
         "sources": [{"sourceDbName": "ChEMBL"}]},
        {"drug": {"name": "DRUG2", "conceptId": "x"}, "interactionScore": 1.0,
         "interactionTypes": [], "sources": []}]}]}}}
    monkeypatch.setattr(tools, "http_post_json", lambda *a, **k: (200, payload, None))
    out = tools.get_known_drugs("BRCA1")
    assert out["status"] == "ok" and out["data"]["n_drugs"] == 2
    assert out["data"]["drugs"][0]["drug"] == "OLAPARIB"  # sorted by score desc


def test_get_known_drugs_none(monkeypatch):
    monkeypatch.setattr(tools, "http_post_json",
                        lambda *a, **k: (200, {"data": {"genes": {"nodes": []}}}, None))
    assert tools.get_known_drugs("ZZZ")["status"] == "not_found"


# ---- expression tools -----------------------------------------------------

def test_expression_hpa(monkeypatch):
    rec = [{"Gene": "TP53", "Ensembl": "ENSG00000141510",
            "RNA tissue specificity": "Low tissue specificity",
            "RNA single cell type specificity": "Low cell type specificity",
            "Subcellular location": "Nucleoplasm"}]
    monkeypatch.setattr(tools, "http_get", lambda *a, **k: (200, rec, None))
    out = tools.expression_hpa("TP53")
    assert out["status"] == "ok"
    assert out["data"]["subcellular_location"] == "Nucleoplasm"


def test_expression_czi_planned():
    assert tools.expression_czi("TP53")["status"] == "planned"


def test_similar_molecules_planned():
    assert tools.similar_molecules(gene="TP53")["status"] == "planned"


# ---- dossier orchestration (all tools stubbed) ----------------------------

def test_target_dossier(monkeypatch):
    monkeypatch.setattr(tools, "resolve_target",
                        lambda i, s="homo_sapiens": tools._ok({"accession": "P04637", "gene": "TP53"}))
    monkeypatch.setattr(tools, "get_protein",
                        lambda a: tools._ok({"gene": "TP53", "protein_name": "p53",
                                             "organism": "Homo sapiens", "length": 393}))
    monkeypatch.setattr(tools, "expression_hpa",
                        lambda g: tools._ok({"subcellular_location": "Nucleoplasm"}))
    monkeypatch.setattr(tools, "expression_czi", lambda g: tools._planned("planned"))
    monkeypatch.setattr(tools, "get_structures",
                        lambda a: tools._ok({"pdb_count": 1, "pdb": [{"id": "1TUP"}],
                                             "alphafold": {"pdb_url": "http://x.pdb"}}))
    monkeypatch.setattr(tools, "get_known_drugs",
                        lambda g: tools._ok({"n_drugs": 1,
                                             "drugs": [{"drug": "X", "score": 3, "types": ["inhibitor"]}]}))
    monkeypatch.setattr(tools, "get_sequence",
                        lambda a: tools._ok({"sequence": "MVLSPADK"}))

    d = dossier.target_dossier("TP53")
    assert d["status"] == "ok"
    assert d["accession"] == "P04637" and d["gene"] == "TP53"
    assert d["boltz_input"]["has_ligand"] is False
    assert d["provenance"]["known_drugs"] == "ok"

    md = dossier.to_markdown(d)
    assert "Target dossier: TP53" in md
    assert "1TUP" in md and "Boltz YAML" in md


def test_target_dossier_resolve_fails(monkeypatch):
    monkeypatch.setattr(tools, "resolve_target",
                        lambda i, s="homo_sapiens": tools._fail("not_found", "nope"))
    d = dossier.target_dossier("NOTAGENE")
    assert d["status"] == "not_found"
    assert "Failed" in dossier.to_markdown(d)
