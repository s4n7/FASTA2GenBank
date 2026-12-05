"""Tests for the NCBI client (E-utilities + BLAST) using mocked requests."""

from unittest.mock import patch

from fasta2genbank.ncbi import NcbiClient


def test_esearch_returns_idlist():
    client = NcbiClient()
    fake_json = {
        "esearchresult": {"idlist": ["12345", "67890"]},
    }
    with patch.object(client, "_get", return_value=type("R", (), {"json": lambda self: fake_json})()):
        result = client.esearch(db="nucleotide", term="TP53[Gene Name]")
        assert result["esearchresult"]["idlist"] == ["12345", "67890"]


def test_find_reference_builds_candidates():
    client = NcbiClient()
    esearch_json = {
        "esearchresult": {"idlist": ["1"]},
    }
    esummary_json = {
        "result": {
            "1": {
                "uid": "1",
                "title": "Homo sapiens TP53",
                "accessionversion": "NM_000546.5",
                "slen": "2512",
            },
        }
    }

    def fake_get(url, params=None):
        class R:
            def json(self):
                if "esearch" in url:
                    return esearch_json
                return esummary_json
        return R()

    with patch.object(client, "_get", side_effect=fake_get):
        cands = client.find_reference(gene="TP53", organism="Homo sapiens")
        assert len(cands) == 1
        assert cands[0]["id"] == "1"
        assert cands[0]["accession"] == "NM_000546.5"
        assert cands[0]["length"] == "2512"


def test_find_reference_falls_back_to_all_fields_for_regions():
    client = NcbiClient()
    terms = []
    esummary_json = {
        "result": {
            "1": {
                "title": "Homo sapiens control region",
                "accessionversion": "NC_012920.1",
                "slen": "16569",
            }
        }
    }

    def fake_get(url, params=None):
        term = (params or {}).get("term", "")
        terms.append(term)

        class R:
            def json(self):
                if "esearch" in url:
                    if "[Gene Name]" in term:
                        return {"esearchresult": {"idlist": []}}
                    return {"esearchresult": {"idlist": ["1"]}}
                return esummary_json

        return R()

    with patch.object(client, "_get", side_effect=fake_get):
        candidates = client.find_reference(gene="control region", organism="Homo sapiens")

    assert any("[Gene Name]" in term for term in terms)
    assert any("[All Fields]" in term for term in terms)
    assert candidates[0]["accession"] == "NC_012920.1"


def test_blast_put_returns_rid():
    client = NcbiClient()

    class Resp:
        text = "RID = H0T0AW7G014\nRTOE = 15\n"

    def raise_for_status(self):
        pass

    Resp.raise_for_status = raise_for_status

    with patch.object(client._session, "post", return_value=Resp()):
        rid = client.blast_put(query="ATGC")
        assert rid == "H0T0AW7G014"


def test_blast_is_ready_detects_xml():
    client = NcbiClient()
    assert client.blast_is_ready("<BlastOutput><hit/></BlastOutput>")
    assert client.blast_is_ready("<BlastXML2>...</BlastXML2>")
    assert not client.blast_is_ready("<html>not ready</html>")
    assert not client.blast_is_ready("")


def test_find_gene_location_uses_genomicinfo():
    client = NcbiClient()
    gene_search = {"esearchresult": {"idlist": ["7157"]}}
    gene_summary = {
        "result": {
            "7157": {
                "name": "TP53",
                "description": "tumor protein p53",
                "genomicinfo": [
                    {
                        "chraccver": "NC_000017.11",
                        "chrstart": "7687489",
                        "chrstop": "7668420",
                    }
                ],
            }
        }
    }

    def fake_get(url, params=None):
        class R:
            def json(self):
                return gene_summary if "esummary" in url else gene_search

        return R()

    with patch.object(client, "_get", side_effect=fake_get):
        location = client.find_gene_location("TP53", "Homo sapiens")

    assert location == {
        "gene_id": "7157",
        "name": "TP53",
        "description": "tumor protein p53",
        "accession": "NC_000017.11",
        "start": 7668420,
        "end": 7687489,
    }


def test_efetch_passes_region_bounds():
    client = NcbiClient()
    captured = {}

    class Resp:
        text = "LOCUS ..."

    def fake_get(url, params=None):
        captured.update(params or {})
        return Resp()

    with patch.object(client, "_get", side_effect=fake_get):
        client.efetch(
            db="nucleotide",
            id_list=["NC_000017.11"],
            rettype="gb",
            seq_start=100,
            seq_stop=200,
        )

    assert captured["seq_start"] == "100"
    assert captured["seq_stop"] == "200"


def test_search_nucleotide_returns_accession_first_candidates():
    client = NcbiClient()
    esearch_json = {"esearchresult": {"idlist": ["42"]}}
    esummary_json = {
        "result": {
            "42": {
                "title": "Escherichia coli lacZ, complete CDS",
                "accessionversion": "NC_000913.3",
                "slen": "4641652",
                "moltype": "genomic DNA",
            }
        }
    }

    captured = {}
    def fake_get(url, params=None):
        captured.update(params or {})
        class R:
            def json(self):
                return esearch_json if "esearch" in url else esummary_json
        return R()

    with patch.object(client, "_get", side_effect=fake_get):
        candidates = client.search_nucleotide("Escherichia coli lacZ")

    assert "refseq[Filter]" in captured["term"]

    assert candidates == [{
        "id": "42",
        "accession": "NC_000913.3",
        "title": "Escherichia coli lacZ, complete CDS",
        "length": "4641652",
        "moltype": "genomic DNA",
    }]


def test_search_nucleotide_explicit_accession_bypasses_refseq_filter():
    client = NcbiClient()
    captured = {}
    esearch_json = {"esearchresult": {"idlist": ["99"]}}
    esummary_json = {"result": {"99": {
        "title": "Example submitted nucleotide record",
        "accessionversion": "AB123456.1",
        "slen": "1200",
        "moltype": "genomic DNA",
    }}}

    def fake_get(url, params=None):
        captured.update(params or {})
        class R:
            def json(self):
                return esearch_json if "esearch" in url else esummary_json
        return R()

    with patch.object(client, "_get", side_effect=fake_get):
        candidates = client.search_nucleotide("AB123456.1")

    assert captured["term"] == "AB123456.1[Accession]"
    assert "refseq[Filter]" not in captured["term"]
    assert candidates[0]["accession"] == "AB123456.1"


def test_search_nucleotide_empty_query_does_not_call_ncbi():
    client = NcbiClient()
    with patch.object(client, "esearch") as search:
        assert client.search_nucleotide("  ") == []
        search.assert_not_called()
