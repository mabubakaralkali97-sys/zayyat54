"""
Pairwise sequence alignment built on Bio.Align.PairwiseAligner.

Developed by: Mohammed A Alkali
"""

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils import gc_fraction

NUC = set("ACGTUNRYSWKMBDHV")


def _is_nucleotide(seq: str) -> bool:
    return set(seq) <= NUC


def pairwise_align(seq_a: str, seq_b: str, mode: str = "global",
                   match: float = 2.0, mismatch: float = -1.0,
                   gap_open: float = -5.0, gap_extend: float = -0.5) -> dict:
    """Align two sequences (nucleotide or protein) and return a report."""
    if not seq_a or not seq_b:
        return {"error": "Two sequences are required for alignment."}

    nuc_a, nuc_b = _is_nucleotide(seq_a), _is_nucleotide(seq_b)
    if nuc_a != nuc_b:
        return {"error": "Both sequences must be of the same type "
                         "(one looks like DNA/RNA, the other like protein)."}

    aligner = PairwiseAligner()
    aligner.mode = "local" if mode == "local" else "global"
    if nuc_a:
        aligner.match_score = match
        aligner.mismatch_score = mismatch
        aligner.open_gap_score = gap_open
        aligner.extend_gap_score = gap_extend
    else:
        try:
            aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
        except Exception:
            aligner.match_score = match
            aligner.mismatch_score = mismatch
        aligner.open_gap_score = -10
        aligner.extend_gap_score = -1

    try:
        alignments = aligner.align(seq_a, seq_b)
    except Exception as exc:  # pragma: no cover
        return {"error": f"Alignment failed: {exc}"}

    best = alignments[0]
    score = best.score

    # Gapped rows for identity calculation
    try:
        row_a, row_b = str(best[0]), str(best[1])
    except Exception:
        row_a = row_b = ""

    if row_a and len(row_a) == len(row_b):
        matches = sum(1 for x, y in zip(row_a, row_b) if x == y and x != "-")
        identity = round(100.0 * matches / len(row_a), 2)
        gaps = row_a.count("-") + row_b.count("-")
    else:
        identity, matches, gaps = None, None, None

    return {
        "mode": mode,
        "type": "nucleotide" if nuc_a else "protein",
        "score": round(score, 1),
        "identity": identity,
        "matches": matches,
        "alignment_length": len(row_a) if row_a else None,
        "gaps": gaps,
        "length_a": len(seq_a),
        "length_b": len(seq_b),
        "formatted": str(best),
        "row_a": row_a,
        "row_b": row_b,
    }
