"""
Mutation analysis — compare wild-type and mutant DNA and classify variants.

Developed by: Mohammed A Alkali
"""

from Bio.Seq import Seq

from .sequence_analysis import clean_sequence, validate_dna
from .alignment_tools import pairwise_align


def analyze_mutations(wt_raw: str, mut_raw: str) -> dict:
    """Align mutant to wild-type, then classify coding changes."""
    wt = clean_sequence(wt_raw)
    mut = clean_sequence(mut_raw)
    if not wt or not mut:
        return {"error": "Both wild-type and mutant sequences are required."}
    for name, s in (("wild-type", wt), ("mutant", mut)):
        ok, bad = validate_dna(s)
        if not ok:
            return {"error": f"Invalid characters in {name}: {', '.join(bad)}."}

    # Global alignment with heavy mismatch penalty → best effort to line up
    # sequences that differ by substitutions/indels.
    aln = pairwise_align(wt, mut, mode="global", match=2, mismatch=-3,
                         gap_open=-8, gap_extend=-2)
    if "error" in aln:
        return aln

    row_wt, row_mut = aln["row_a"], aln["row_b"]
    substitutions, insertions, deletions = [], [], []

    wt_pos = 0
    for a, b in zip(row_wt, row_mut):
        if a != "-":
            wt_pos += 1
        if a == "-" and b != "-":
            insertions.append({"position": wt_pos, "base": b})
        elif b == "-" and a != "-":
            deletions.append({"position": wt_pos, "base": a})
        elif a != b:
            substitutions.append({"position": wt_pos, "wt": a, "mut": b})

    # Classify coding effect (frame-0 assumption)
    effects = []
    wt_prot = str(Seq(wt).translate())
    mut_prot = str(Seq(mut).translate())
    for sub in substitutions:
        p = sub["position"] - 1          # 0-based
        codon_idx = p // 3
        pos_in_codon = p % 3 + 1
        wt_aa = wt_prot[codon_idx] if codon_idx < len(wt_prot) else "?"
        mut_aa = mut_prot[codon_idx] if codon_idx < len(mut_prot) else "?"
        if wt_aa == mut_aa:
            cls = "synonymous (silent)"
        elif mut_aa == "*":
            cls = "nonsense (premature stop)"
        elif wt_aa == "*":
            cls = "stop-loss"
        else:
            cls = "missense"
        effects.append({
            **sub,
            "codon": codon_idx + 1,
            "codon_position": pos_in_codon,
            "wt_codon": wt[p - pos_in_codon + 1:p - pos_in_codon + 4],
            "wt_aa": wt_aa,
            "mut_aa": mut_aa,
            "class": cls,
            "hgvs_like": f"c.{sub['position']}{sub['wt']}>{sub['mut']}",
            "aa_change": f"p.{wt_aa}{codon_idx + 1}{mut_aa}",
        })

    indel_frameshift = None
    net = len(insertions) - len(deletions)
    if net % 3 != 0:
        indel_frameshift = (f"Net indel of {net:+d} bp is not a multiple of 3 — "
                            f"a FRAMESHIFT is expected downstream.")

    return {
        "identity": aln["identity"],
        "score": aln["score"],
        "alignment": aln["formatted"],
        "substitutions": substitutions,
        "effects": effects,
        "insertions": insertions,
        "deletions": deletions,
        "frameshift": indel_frameshift,
        "summary": _summary(effects, insertions, deletions, indel_frameshift),
        "wt_protein": wt_prot,
        "mut_protein": mut_prot,
        "proteins_differ": wt_prot != mut_prot,
    }


def _summary(effects, insertions, deletions, frameshift) -> str:
    n_sub = len(effects)
    counts = {}
    for e in effects:
        key = e["class"].split(" ")[0]
        counts[key] = counts.get(key, 0) + 1
    parts = [f"{n_sub} substitution(s)", f"{len(insertions)} insertion(s)",
             f"{len(deletions)} deletion(s)"]
    if counts:
        detail = ", ".join(f"{v} {k}" for k, v in sorted(counts.items()))
        parts.append(f"({detail})")
    s = "Variants found: " + " · ".join(parts) + "."
    if frameshift:
        s += " " + frameshift
    if not effects and not insertions and not deletions:
        s = "The sequences are identical — no variants detected."
    return s
