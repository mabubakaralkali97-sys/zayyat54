"""
Restriction enzyme mapping built on Bio.Restriction.

Developed by: Mohammed A Alkali
"""

from Bio.Seq import Seq
from Bio.Restriction import RestrictionBatch, Analysis

# A curated panel of enzymes commonly used in molecular cloning.
COMMON_ENZYMES = [
    "EcoRI", "BamHI", "HindIII", "PstI", "SalI", "XhoI", "XbaI", "NotI",
    "NcoI", "NdeI", "NheI", "SpeI", "KpnI", "SacI", "SacII", "SmaI",
    "BglII", "ApaI", "EcoRV", "ScaI", "PvuI", "PvuII", "BsaI", "BbsI",
]


def analyze_restriction(raw_seq: str, enzymes=None, circular: bool = False) -> dict:
    """Digest a sequence with the given enzymes and report sites/fragments."""
    seq = Seq(raw_seq)
    names = enzymes or COMMON_ENZYMES

    # Keep only enzyme names Bio.Restriction knows about.
    valid, unknown = [], []
    for n in names:
        n = n.strip()
        if not n:
            continue
        try:
            RestrictionBatch([n])
            valid.append(n)
        except ValueError:
            unknown.append(n)
    if not valid:
        return {"error": "No valid restriction enzymes were provided.",
                "unknown": unknown}

    rb = RestrictionBatch(valid)
    analysis = Analysis(rb, seq, linear=not circular)
    # .full() keys are enzyme *objects* — normalise to names.
    sites = {str(k): v for k, v in analysis.full().items()}

    n = len(raw_seq)
    results = []
    for name in valid:
        cuts = sorted(sites.get(name, []))
        frags = _fragment_sizes(cuts, n, circular)
        results.append({
            "enzyme": name,
            "cuts": cuts,
            "n_cuts": len(cuts),
            "fragments": frags,
        })
    results.sort(key=lambda r: (-r["n_cuts"], r["enzyme"]))

    return {
        "enzymes": results,
        "unknown": unknown,
        "cutters": [r["enzyme"] for r in results if r["n_cuts"] > 0],
        "non_cutters": [r["enzyme"] for r in results if r["n_cuts"] == 0],
        "topology": "circular" if circular else "linear",
        "length": n,
    }


def _fragment_sizes(cuts, length, circular):
    """Fragment sizes produced by a digest.

    Bio.Restriction reports each cut as the 1-based position of the first
    nucleotide of the downstream fragment, so the fragment boundary sits just
    before that position (i.e. at 0-based index ``cut - 1``).
    """
    if not cuts:
        return [length]
    if not circular:
        bounds = [0] + [c - 1 for c in cuts] + [length]
        return [bounds[i + 1] - bounds[i] for i in range(len(bounds) - 1)
                if bounds[i + 1] - bounds[i] > 0]
    # Circular: fragments wrap around the origin; constant offsets cancel,
    # so relative spacing between cuts is all that matters.
    pts = list(cuts) + [cuts[0] + length]
    return [pts[i + 1] - pts[i] for i in range(len(pts) - 1)
            if pts[i + 1] - pts[i] > 0]
