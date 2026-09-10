"""
Protein sequence analysis built on BioPython.

Developed by: Mohammed A Alkali
"""

import re

from Bio.SeqUtils.ProtParam import ProteinAnalysis

AA_NAMES = {
    "A": "Alanine", "R": "Arginine", "N": "Asparagine", "D": "Aspartate",
    "C": "Cysteine", "E": "Glutamate", "Q": "Glutamine", "G": "Glycine",
    "H": "Histidine", "I": "Isoleucine", "L": "Leucine", "K": "Lysine",
    "M": "Methionine", "F": "Phenylalanine", "P": "Proline", "S": "Serine",
    "T": "Threonine", "W": "Tryptophan", "Y": "Tyrosine", "V": "Valine",
}


def clean_protein(raw: str) -> str:
    return re.sub(r"[^A-Za-z*]", "", raw or "").upper()


def analyze_protein(raw: str) -> dict:
    """Physico-chemical profile of a protein sequence."""
    seq = clean_protein(raw)
    if not seq:
        return {"error": "Please paste a protein sequence first."}
    seq = seq.rstrip("*")
    valid = set("ACDEFGHIKLMNPQRSTVWY")
    bad = sorted(set(seq) - valid)
    if bad:
        return {"error": f"Invalid amino-acid letters found: {', '.join(bad)}. "
                         f"Use single-letter codes only."}
    if len(seq) < 2:
        return {"error": "Protein sequence is too short to analyse."}

    pa = ProteinAnalysis(seq)
    counts = pa.count_amino_acids()

    # Percent composition — BioPython >= 1.88 exposes `amino_acids_percent`
    # (values already in %); older versions had get_amino_acid_percent() as
    # a fraction. Handle both.
    try:
        percent = pa.amino_acids_percent  # already percent
    except AttributeError:  # pragma: no cover
        percent = {k: v * 100 for k, v in pa.get_amino_acid_percent().items()}

    def _safe(fn):
        try:
            return fn()
        except Exception:
            return None

    ii = _safe(pa.instability_index)
    gravy = _safe(pa.gravy)
    helix, turn, sheet = None, None, None
    try:
        helix, turn, sheet = pa.secondary_structure_fraction()
    except AttributeError:  # pragma: no cover — older BioPython
        helix, turn, sheet = pa.secondary_structure_fractions()
    except Exception:
        pass

    charge = _safe(lambda: pa.charge_at_pH(7.0))
    if charge is None:
        charge = (counts.get("K", 0) + counts.get("R", 0) + counts.get("H", 0)
                  - counts.get("D", 0) - counts.get("E", 0))

    result = {
        "input": seq,
        "length": len(seq),
        "molecular_weight": round(_safe(pa.molecular_weight) or 0, 2),
        "isoelectric_point": round(_safe(pa.isoelectric_point) or 0, 3),
        "instability_index": round(ii, 2) if ii is not None else None,
        "gravy": round(gravy, 3) if gravy is not None else None,
        "aromaticity": round(_safe(pa.aromaticity) or 0, 3),
        "secondary_structure": {
            "helix": round(helix, 3) if helix is not None else None,
            "turn": round(turn, 3) if turn is not None else None,
            "sheet": round(sheet, 3) if sheet is not None else None,
        },
        "composition": [
            {"aa": aa, "name": AA_NAMES.get(aa, aa), "count": counts.get(aa, 0),
             "percent": round(percent.get(aa, 0), 2)}
            for aa in sorted(counts, key=lambda a: -counts[a])
        ],
        "charge_ph7": round(charge, 2),
    }

    # Interpretation flags used by the AI layer and UI
    result["interpretation"] = {
        "stable": (ii < 40) if ii is not None else None,
        "hydrophobic": (gravy > 0) if gravy is not None else None,
    }
    return result
