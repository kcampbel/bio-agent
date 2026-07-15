import pytest

from bio_agent import guardrails as g


@pytest.mark.parametrize("acc", ["P04637", "p04637", "  Q9Y6K9 ", "A0A024R1R8"])
def test_valid_accessions(acc):
    assert g.validate_uniprot_accession(acc) == acc.strip().upper()


@pytest.mark.parametrize("acc", ["TP53", "", "12345", "P0", "not-an-acc"])
def test_invalid_accessions(acc):
    with pytest.raises(g.ValidationError):
        g.validate_uniprot_accession(acc)


@pytest.mark.parametrize("sym", ["BRCA1", "TP53", "HLA-A", "C1orf112"])
def test_valid_symbols(sym):
    assert g.validate_gene_symbol(sym) == sym


@pytest.mark.parametrize("sym", ["", "BRCA1; DROP TABLE", "a b", "!!"])
def test_invalid_symbols(sym):
    with pytest.raises(g.ValidationError):
        g.validate_gene_symbol(sym)


def test_species_slug():
    assert g.validate_species("Homo_Sapiens") == "homo_sapiens"
    for bad in ["human", "", "homo sapiens", "homosapiens"]:
        with pytest.raises(g.ValidationError):
            g.validate_species(bad)


def test_precheck_taxonomy():
    assert g.precheck("get_protein", {"accession": "P04637"}) == ("ok", "")
    status, msg = g.precheck("get_protein", {"accession": "TP53"})
    assert status == "malformed_input" and msg
    assert g.precheck("nope", {})[0] == "malformed_input"
