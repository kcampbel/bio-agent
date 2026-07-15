"""Offline tests for the tool layer. Network is monkeypatched so these run
deterministically in CI."""

import bio_agent.tools as tools


def _patch(monkeypatch, ret):
    monkeypatch.setattr(tools, "http_get", lambda *a, **k: ret)


def test_get_protein_ok(monkeypatch):
    fake = {
        "proteinDescription": {"recommendedName": {"fullName": {"value": "Cellular tumor antigen p53"}}},
        "genes": [{"geneName": {"value": "TP53"}}],
        "organism": {"scientificName": "Homo sapiens"},
        "sequence": {"length": 393},
    }
    _patch(monkeypatch, (200, fake, None))
    out = tools.get_protein("P04637")
    assert out["status"] == "ok"
    assert out["data"]["gene"] == "TP53"
    assert out["data"]["length"] == 393


def test_get_protein_malformed_shortcircuits_network(monkeypatch):
    # Should never call the network for a malformed accession.
    def boom(*a, **k):
        raise AssertionError("network should not be called")
    monkeypatch.setattr(tools, "http_get", boom)
    out = tools.get_protein("TP53")  # a gene symbol, not an accession
    assert out["status"] == "malformed_input"


def test_get_protein_not_found(monkeypatch):
    _patch(monkeypatch, (404, None, None))
    assert tools.get_protein("P04637")["status"] == "not_found"


def test_get_protein_upstream_error(monkeypatch):
    _patch(monkeypatch, (None, None, "network error: timed out"))
    assert tools.get_protein("P04637")["status"] == "upstream_error"


def test_lookup_gene_ok(monkeypatch):
    fake = {"id": "ENSG00000012048", "display_name": "BRCA1",
            "biotype": "protein_coding", "seq_region_name": "17",
            "start": 43044295, "end": 43125483, "strand": -1}
    _patch(monkeypatch, (200, fake, None))
    out = tools.lookup_gene("BRCA1", "homo_sapiens")
    assert out["status"] == "ok"
    assert out["data"]["ensembl_id"] == "ENSG00000012048"


def test_lookup_gene_bad_species(monkeypatch):
    out = tools.lookup_gene("BRCA1", "human")
    assert out["status"] == "malformed_input"


def test_search_gene_ok(monkeypatch):
    fake = {"esearchresult": {"count": "1", "idlist": ["7157"],
                              "querytranslation": "TP53[sym] AND homo_sapiens[orgn]"}}
    _patch(monkeypatch, (200, fake, None))
    out = tools.search_gene("TP53", "homo_sapiens")
    assert out["status"] == "ok" and out["data"]["gene_ids"] == ["7157"]


def test_search_gene_empty(monkeypatch):
    _patch(monkeypatch, (200, {"esearchresult": {"count": "0", "idlist": []}}, None))
    assert tools.search_gene("ZZZZZ", "homo_sapiens")["status"] == "not_found"


def test_dispatch_unknown_tool():
    assert tools.dispatch("frobnicate", {})["status"] == "malformed_input"
