"""
DNA/RNA sequence analysis built on BioPython.

Developed by: Mohammed A Alkali
"""

import re
import warnings

from Bio import BiopythonWarning
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils.MeltingTemp import Tm_Wallace, Tm_NN

DNA_LETTERS = set("ACGTN")
AMBIG_DNA = set("ACGTRYSWKMBDHVN")
RNA_LETTERS = set("ACGUN")
STOPS = {"TAA", "TAG", "TGA"}


def clean_sequence(raw: str) -> str:
    """Uppercase and strip everything that is not an IUPAC letter."""
    return re.sub(r"[^A-Za-z]", "", raw or "").upper()


def classify_sequence(seq: str) -> str:
    """Guess whether a sequence is DNA, RNA or protein."""
    chars = set(seq)
    if chars <= RNA_LETTERS or ("U" in chars and chars <= AMBIG_DNA | {"U"}):
        return "rna"
    if chars <= AMBIG_DNA:
        return "dna"
    return "protein"


def validate_dna(seq: str):
    bad = sorted(set(seq) - AMBIG_DNA)
    return (len(bad) == 0, bad)


def validate_protein(seq: str):
    valid = set("ACDEFGHIKLMNPQRSTVWYXBZ*")
    bad = sorted(set(seq) - valid)
    return (len(bad) == 0, bad)


def molecular_weight_dna(seq: str) -> float:
    """ssDNA molecular weight (g/mol, Na-salt) — IDT-style formula."""
    counts = {b: seq.count(b) for b in "ACGT"}
    mw = (counts["A"] * 313.21 + counts["T"] * 304.19
          + counts["C"] * 289.18 + counts["G"] * 329.21 + 79.0)
    return round(mw, 2)


def melting_temps(seq: str) -> dict:
    out = {"tm_wallace": None, "tm_nn": None}
    try:
        out["tm_wallace"] = round(Tm_Wallace(seq), 1)
    except Exception:
        pass
    try:
        if len(seq) <= 5000:
            out["tm_nn"] = round(Tm_NN(seq), 1)
    except Exception:
        pass
    return out


def find_orfs(seq: str, min_nt: int = 90):
    """Find open reading frames in all six frames."""
    orfs = []
    rev = str(Seq(seq).reverse_complement())
    for frame, s, strand in ((0, seq, "+"), (1, seq, "+"), (2, seq, "+"),
                             (0, rev, "-"), (1, rev, "-"), (2, rev, "-")):
        i = frame
        n = len(s)
        while i + 3 <= n:
            if s[i:i + 3] == "ATG":
                j = i + 3
                found = None
                while j + 3 <= n:
                    if s[j:j + 3] in STOPS:
                        found = j
                        break
                    j += 3
                if found is not None and (found - i) >= min_nt:
                    orf = s[i:found]
                    orfs.append({
                        "strand": strand,
                        "frame": frame + 1 if strand == "+" else -(frame + 1),
                        "start": i + 1,
                        "end": found + 2 if strand == "+" else None,
                        "length_nt": len(orf),
                        "length_aa": len(orf) // 3,
                        "protein": str(Seq(orf).translate()),
                    })
                    i = found + 3
                    continue
            i += 3
    orfs.sort(key=lambda o: -o["length_nt"])
    return orfs[:60]


def codon_usage(seq: str):
    """Raw codon counts for the given sequence (frame 0)."""
    codons = {}
    for i in range(0, len(seq) - 2, 3):
        c = seq[i:i + 3]
        if re.fullmatch(r"[ACGT]{3}", c):
            codons[c] = codons.get(c, 0) + 1
    top = sorted(codons.items(), key=lambda kv: -kv[1])[:10]
    return {"counts": codons, "top": top, "total": sum(codons.values())}


def find_motif(seq: str, motif: str):
    """Find a motif on both strands; returns hit positions (1-based)."""
    motif = clean_sequence(motif)
    if not motif:
        return None
    hits = []
    for s, strand in ((seq, "+"), (str(Seq(seq).reverse_complement()), "-")):
        start = 0
        while True:
            idx = s.find(motif, start)
            if idx == -1:
                break
            hits.append({"strand": strand, "position": idx + 1})
            start = idx + 1
    return {"motif": motif, "hits": hits}


def gc_windows(seq: str, window: int = 0, points: int = 60) -> dict:
    """Sliding-window GC profile, downsampled to ≤ `points` values so it can
    be rendered as an SVG sparkline in the UI."""
    n = len(seq)
    if n < 20:
        return {"values": [], "window": 0}
    if window <= 0:
        window = max(20, n // points)
    values = []
    step = max(1, (n - window) // points)
    for i in range(0, n - window + 1, step):
        values.append(round(gc_fraction(seq[i:i + window]) * 100, 1))
    if values:
        values[-1] = round(gc_fraction(seq[-window:]) * 100, 1)
    return {"values": values, "window": window}


def _translate_quiet(seq_obj, to_stop=False):
    """Translate while ignoring partial-codon warnings (input padded)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonWarning)
        return str(seq_obj.translate(to_stop=to_stop))


def analyze_dna(raw: str, min_orf: int = 90, motif: str = "") -> dict:
    """Full DNA characterisation. Returns dict with 'error' on bad input."""
    seq = clean_sequence(raw)
    if not seq:
        return {"error": "Please paste a DNA sequence first."}
    # Allow RNA input by converting U -> T
    if "U" in seq and classify_sequence(seq) == "rna":
        seq = seq.replace("U", "T")
    ok, bad = validate_dna(seq)
    if not ok:
        return {"error": f"Invalid DNA characters found: {', '.join(bad)}. "
                         f"Only A, C, G, T (and IUPAC ambiguity codes) are allowed."}

    s = Seq(seq)
    counts = {b: seq.count(b) for b in "ACGT"}
    counts["other"] = len(seq) - sum(counts.values())
    gc = round(gc_fraction(seq) * 100, 2) if len(seq) else 0.0

    result = {
        "input": seq,
        "length": len(seq),
        "counts": counts,
        "gc_percent": gc,
        "molecular_weight": molecular_weight_dna(seq),
        "melting": melting_temps(seq),
        "reverse_complement": str(s.reverse_complement()),
        "transcription": str(s.transcribe()),
    }

    # Translation: full-frame and first-ORF style (partial-codon warnings muted)
    translation = {"frame0": _translate_quiet(s), "frame0_to_stop": None}
    try:
        translation["frame0_to_stop"] = _translate_quiet(s, to_stop=True)
    except Exception:
        pass
    result["translation"] = translation

    result["orfs"] = find_orfs(seq, min_orf)
    result["codon_usage"] = codon_usage(seq)
    result["gc_windows"] = gc_windows(seq)

    if motif:
        result["motif"] = find_motif(seq, motif)

    return result
