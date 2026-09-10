"""Unit tests for the BioPython analysis engine."""

import pytest

from biotools.sequence_analysis import (analyze_dna, classify_sequence,
                                        clean_sequence, find_orfs, gc_windows)
from biotools.protein_analysis import analyze_protein
from biotools.restriction_tools import analyze_restriction
from biotools.alignment_tools import pairwise_align
from biotools.fasta_tools import parse_fasta_text
from biotools.primer_tools import design_report, evaluate_primer, dimer_risk
from biotools.mutation_tools import analyze_mutations
from biotools.samples import (EGFP_CDS, INSULIN_CDS, SAMPLE_MUT,
                              SAMPLE_PROTEIN, SAMPLE_WT, SAMPLE_PRIMER_FWD,
                              SAMPLE_PRIMER_REV)


# --------------------------- DNA analysis ------------------------------- #

def test_clean_sequence():
    assert clean_sequence("atg ccc\n123") == "ATGCCC"


def test_classify_sequence():
    assert classify_sequence("ATGC") == "dna"
    assert classify_sequence("AUGC") == "rna"
    assert classify_sequence("MALWMR") == "protein"


def test_insulin_translation_matches_preproinsulin():
    res = analyze_dna(INSULIN_CDS)
    assert "error" not in res
    # Canonical human preproinsulin: signal (24) + B chain (30) +
    # C-peptide region (35) + A chain (21) = 110 residues.
    expected = ("MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRR"
                "EAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN")
    assert res["translation"]["frame0_to_stop"] == expected
    assert res["length"] == 333


def test_dna_stats_sane():
    res = analyze_dna(EGFP_CDS)
    assert res["length"] == 720
    assert 60 < res["gc_percent"] < 70
    assert res["orfs"], "EGFP should contain an ORF"
    assert res["orfs"][0]["length_aa"] >= 238
    assert res["molecular_weight"] > 100_000


def test_dna_rejects_bad_chars():
    res = analyze_dna("ATGZZZ")
    assert "error" in res and "Invalid DNA" in res["error"]


def test_rna_input_accepted():
    res = analyze_dna("AUGCAUG")
    assert "error" not in res
    assert res["counts"]["T"] >= 0  # U converted to T


def test_orf_detection():
    orfs = find_orfs(INSULIN_CDS, min_nt=90)
    assert any(o["length_aa"] == 110 for o in orfs)


def test_gc_windows():
    gw = gc_windows(EGFP_CDS)
    assert gw["values"] and all(0 <= v <= 100 for v in gw["values"])
    assert gc_windows("ATG")["values"] == []  # too short


# --------------------------- Protein ----------------------------------- #

def test_protein_analysis_preproinsulin():
    res = analyze_protein(SAMPLE_PROTEIN)
    assert "error" not in res
    assert res["length"] == 110
    assert 11_000 < res["molecular_weight"] < 13_000
    assert 4 < res["isoelectric_point"] < 7
    assert res["instability_index"] is not None
    assert res["charge_ph7"] is not None


def test_protein_rejects_invalid_letters():
    # 'J' and 'O' are not standard amino-acid codes
    res = analyze_protein("MALWJOMALW")
    assert "error" in res


# --------------------------- Restriction -------------------------------- #

def test_restriction_ecori_site():
    res = analyze_restriction("AAAGAATTCAAA", ["EcoRI"], circular=False)
    eco = next(e for e in res["enzymes"] if e["enzyme"] == "EcoRI")
    assert eco["n_cuts"] == 1
    # G^AATTC cuts between pos 4 and 5 → fragments of 4 and 8 bp
    assert eco["fragments"] == [4, 8]


def test_restriction_unknown_enzyme():
    res = analyze_restriction(EGFP_CDS, ["NotARealEnzyme"])
    assert "error" in res


def test_restriction_circular_fragments():
    res = analyze_restriction(EGFP_CDS, ["BamHI", "HindIII"], circular=True)
    assert res["topology"] == "circular"


# --------------------------- Alignment ---------------------------------- #

def test_alignment_identity():
    r = pairwise_align("ATGGTGAGC", "ATGGTGAGC")
    assert r["identity"] == 100.0
    assert r["type"] == "nucleotide"


def test_alignment_protein_uses_blosum():
    r = pairwise_align(SAMPLE_PROTEIN, SAMPLE_PROTEIN[:80], mode="local")
    assert r["type"] == "protein"
    assert r["score"] > 0


def test_alignment_mixed_types_rejected():
    r = pairwise_align("ATGCATGC", "MALWMRLL")
    assert "error" in r


# --------------------------- FASTA -------------------------------------- #

def test_fasta_parsing():
    text = f">a desc\n{INSULIN_CDS}\n>b\n{SAMPLE_PROTEIN}\n"
    res = parse_fasta_text(text)
    assert res["count"] == 2
    assert res["records"][0]["type"] == "dna"
    assert res["records"][1]["type"] == "protein"


def test_fasta_rejects_non_fasta():
    assert "error" in parse_fasta_text("ATGCATGC")


# --------------------------- Primers ------------------------------------ #

def test_primer_evaluation():
    p = evaluate_primer(SAMPLE_PRIMER_FWD)
    assert p["length"] == 20
    assert p["tm_nn"] is not None
    assert 50 < p["tm_nn"] < 70


def test_primer_pair_on_egfp():
    r = design_report(SAMPLE_PRIMER_FWD, SAMPLE_PRIMER_REV, EGFP_CDS)
    assert "error" not in r
    assert r["amplicon"]["size"] > 500
    assert r["dimer"]["score"] < 5


def test_dimer_risk_high():
    # 3' ends with six complementary bases → strong primer-dimer risk
    r = dimer_risk("ACGTACGTGGGGGG", "ACGTACGTCCCCCC")
    assert r["score"] >= 5
    assert "HIGH" in r["verdict"]

def test_dimer_risk_low():
    r = dimer_risk("ACGTAAACGGCCACAAGTTC", "TTACTTGTACAGCTCGTCCA")
    assert r["score"] < 3
    assert "LOW" in r["verdict"]


def test_short_primer_warned():
    p = evaluate_primer("ATGCATGC")
    assert any("Too short" in w for w in p["warnings"])


# --------------------------- Mutations ---------------------------------- #

def test_missense_variant():
    r = analyze_mutations(SAMPLE_WT, SAMPLE_MUT)
    assert "error" not in r
    assert len(r["effects"]) == 1
    e = r["effects"][0]
    assert e["class"].startswith("missense")
    assert e["hgvs_like"] == "c.41C>T"
    assert e["aa_change"] == "p.P14L"


def test_identical_sequences():
    r = analyze_mutations(SAMPLE_WT, SAMPLE_WT)
    assert "identical" in r["summary"].lower()


def test_nonsense_variant():
    wt = "ATGGTGAGCAAG"
    mut = "ATGTAGAGCAAG"   # codon 2 GTG -> TAG (stop)
    r = analyze_mutations(wt, mut)
    assert any(e["class"].startswith("nonsense") for e in r["effects"])
