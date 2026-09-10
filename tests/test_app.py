"""End-to-end tests for the Flask app routes."""

import pytest

import app as appmod
from biotools.samples import INSULIN_CDS, EGFP_CDS, SAMPLE_PROTEIN


@pytest.fixture()
def client():
    appmod.app.config["TESTING"] = True
    with appmod.app.test_client() as c:
        yield c


@pytest.mark.parametrize("path", [
    "/", "/dna", "/protein", "/restriction", "/align", "/primers",
    "/mutations", "/fasta", "/blast", "/assistant", "/api/samples",
])
def test_pages_render(client, path):
    assert client.get(path).status_code == 200


def test_dna_analysis_flow(client):
    r = client.post("/dna", data={"sequence": INSULIN_CDS, "min_orf": "90"})
    assert r.status_code == 200
    body = r.get_data(as_text=True)
    assert "Open reading frames" in body


def test_protein_analysis_flow(client):
    r = client.post("/protein", data={"sequence": SAMPLE_PROTEIN})
    assert r.status_code == 200
    assert "Instability index" in r.get_data(as_text=True)


def test_primer_flow(client):
    r = client.post("/primers", data={
        "fwd": "ACGTAAACGGCCACAAGTTC", "rev": "TTACTTGTACAGCTCGTCCA",
        "template": EGFP_CDS})
    assert r.status_code == 200
    assert "Amplicon" in r.get_data(as_text=True)


def test_mutation_flow(client):
    r = client.post("/mutations", data={
        "wt": "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTG",
        "mut": "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCTCATCCTG"})
    assert r.status_code == 200
    assert "missense" in r.get_data(as_text=True)


def test_ai_chat_api(client):
    r = client.post("/api/ai/chat", json={
        "messages": [{"role": "user", "content": "what is an ORF?"}]})
    assert r.status_code == 200
    assert "stop codon" in r.get_json()["reply"]


def test_ai_report_api(client):
    r = client.post("/api/ai/report", json={"sequence": INSULIN_CDS})
    assert r.status_code == 200
    assert r.get_json()["kind"] == "dna"


def test_404(client):
    assert client.get("/does-not-exist").status_code == 404
