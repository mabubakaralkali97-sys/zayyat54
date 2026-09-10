"""Tests for the Zayyat BioAI layer."""

from ai import assistant
from biotools.samples import INSULIN_CDS, SAMPLE_PROTEIN


def test_answer_known_topic():
    ans = assistant.answer_question("How do I design PCR primers?")
    assert ans["matched"]
    assert "primer" in ans["text"].lower()


def test_answer_unknown_topic_falls_back():
    ans = assistant.answer_question("quasiturbine xylophone")
    assert not ans["matched"]


def test_chat_builtin_engine():
    out = assistant.chat([{"role": "user", "content": "explain CRISPR"}], None)
    assert out["engine"] == "builtin"
    assert "Cas9" in out["reply"] or "CRISPR" in out["reply"]


def test_report_dna_insulin():
    rep = assistant.generate_report(INSULIN_CDS, "auto")
    assert rep["kind"] == "dna"
    titles = [s["title"] for s in rep["sections"]]
    assert any("GC content" in t for t in titles)
    assert any("Coding potential" in t for t in titles)


def test_report_protein():
    rep = assistant.generate_report(SAMPLE_PROTEIN, "auto")
    assert rep["kind"] == "protein"
    titles = [s["title"] for s in rep["sections"]]
    assert any("Isoelectric" in t for t in titles)
    assert any("Stability" in t for t in titles)


def test_report_empty_input():
    rep = assistant.generate_report("", "auto")
    assert "error" in rep
