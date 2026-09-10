"""
PCR primer design & evaluation built on BioPython.

Developed by: Mohammed A Alkali
"""

from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils.MeltingTemp import Tm_Wallace, Tm_NN


def _comp(seq: str) -> str:
    return str(Seq(seq).complement())


def evaluate_primer(seq: str) -> dict:
    """Quality metrics for a single primer."""
    seq = seq.strip().upper()
    length = len(seq)
    gc = round(gc_fraction(seq) * 100, 2) if length else 0.0

    tm_wallace = round(Tm_Wallace(seq), 1) if length else None
    try:
        # Standard PCR-like conditions: 250 nM primer, 50 mM Na+
        tm_nn = round(Tm_NN(seq, dnac1=250, dnac2=0, Na=50), 1) \
            if 4 <= length <= 5000 else None
    except Exception:
        tm_nn = None

    warnings, tips = [], []

    if length < 18:
        warnings.append(f"Too short ({length} nt) — primers should be 18–25 nt "
                        f"for genome-level specificity.")
    elif length > 30:
        warnings.append(f"Long primer ({length} nt) — longer primers raise Tm and "
                        f"can reduce efficiency; keep to 18–30 nt.")

    if gc < 40:
        warnings.append(f"Low GC content ({gc} %) — weak binding; aim for 40–60 %.")
    elif gc > 60:
        warnings.append(f"High GC content ({gc} %) — risk of mis-priming and "
                        f"secondary structure; aim for 40–60 %.")

    # GC clamp: G/C in the last 5 bases, but not 3+ consecutive G/C at the 3' end
    tail = seq[-5:]
    if length >= 5:
        if not any(b in "GC" for b in tail):
            tips.append("No GC clamp — consider ending with a G or C within the "
                        "last 5 bases for firmer 3′ extension.")
        run = 0
        for b in seq[::-1]:
            if b in "GC":
                run += 1
            else:
                break
        if run >= 3:
            warnings.append(f"{run} consecutive G/C residues at the 3′ end — "
                            f"promotes mis-priming.")

    # Homopolymer runs
    for b in "ACGT":
        if b * 4 in seq:
            warnings.append(f"Homopolymer run of ≥4× {b} — prone to slippage.")

    # Self complementarity (hairpin risk): simple inverted-repeat scan
    hp = _hairpin_score(seq)
    if hp >= 6:
        warnings.append(f"Strong self-complementarity ({hp} bp inverted repeat) — "
                        f"hairpin formation likely.")
    elif hp >= 4:
        tips.append(f"Moderate self-complementarity ({hp} bp) — check for hairpins "
                    f"in a dedicated folding tool.")

    return {
        "sequence": seq,
        "length": length,
        "gc": gc,
        "tm_wallace": tm_wallace,
        "tm_nn": tm_nn,
        "hairpin_score": hp,
        "warnings": warnings,
        "tips": tips,
        "ok": len(warnings) == 0,
    }


def _hairpin_score(seq: str) -> int:
    """Length of the longest inverted-complement repeat within the primer."""
    best = 0
    rc = _comp(seq)[::-1]
    n = len(seq)
    for i in range(n):
        for j in range(i + 4, n + 1):
            sub = seq[i:j]
            if sub in rc:
                best = max(best, len(sub))
    return best


def dimer_risk(primer_a: str, primer_b: str) -> dict:
    """3′ complementarity between two primers (primer-dimer risk)."""
    a, b = primer_a.strip().upper(), primer_b.strip().upper()
    if not a or not b:
        return {"score": 0, "note": "Two primers required."}
    tail_a = a[-12:]
    tail_b = b[-12:]
    comp_b = _comp(tail_b)
    score = 0
    for k in range(3, len(tail_a) + 1):
        if tail_a[-k:] in comp_b or tail_a[-k:][::-1] in tail_b:
            score = k
    if score >= 5:
        verdict = "HIGH — strong 3′ complementarity; primer-dimers likely."
    elif score >= 3:
        verdict = "MODERATE — some 3′ overlap; usually tolerable."
    else:
        verdict = "LOW — 3′ ends are largely independent."
    return {"score": score, "verdict": verdict}


def design_report(fwd: str, rev: str, template: str = "") -> dict:
    """Full evaluation of a primer pair, plus amplicon prediction if a
    template is supplied (both primers must bind it)."""
    if not fwd.strip() and not rev.strip():
        return {"error": "Provide at least one primer sequence."}

    out = {
        "forward": evaluate_primer(fwd) if fwd.strip() else None,
        "reverse": evaluate_primer(rev) if rev.strip() else None,
    }
    if out["forward"] and out["reverse"]:
        out["dimer"] = dimer_risk(fwd, rev)
        tm_f = out["forward"]["tm_nn"] or out["forward"]["tm_wallace"]
        tm_r = out["reverse"]["tm_nn"] or out["reverse"]["tm_wallace"]
        if tm_f is not None and tm_r is not None:
            delta = abs(tm_f - tm_r)
            out["tm_delta"] = round(delta, 1)
            out["tm_warning"] = (
                f"Tm difference of {delta:.1f} °C — keep primers within 2–3 °C "
                f"of each other." if delta > 3 else None)
            out["annealing_suggestion"] = round(min(tm_f, tm_r) - 4, 1)

    if template.strip():
        tpl = "".join(template.upper().split())
        rc_tpl = _comp(tpl)[::-1]
        amp = _predict_amplicon(tpl, rc_tpl, fwd.strip().upper(), rev.strip().upper())
        out["amplicon"] = amp

    return out


def _predict_amplicon(tpl: str, rc_tpl: str, fwd: str, rev: str) -> dict:
    """Locate the forward primer and the reverse primer on the template.

    Convention: primers are pasted 5′→3′ exactly as they would be ordered.
    The forward primer equals a region of the sense strand; the reverse
    primer equals the reverse-complement of a downstream region, so its
    *reverse complement* is searched on the sense strand. A fallback also
    accepts a reverse primer pasted as its sense-strand binding site.
    """
    if not fwd or not rev:
        return {"error": "Both primers are needed to predict an amplicon."}

    i_fwd = tpl.find(fwd)
    if i_fwd == -1:
        return {"error": "Forward primer not found on the template (exact "
                         "match required)."}

    rc_rev = str(Seq(rev).reverse_complement())
    i_rev = tpl.find(rc_rev)
    sense_mode = False
    if i_rev == -1:
        i_rev = tpl.find(rev)   # fallback: pasted as the binding site itself
        sense_mode = True
    if i_rev == -1:
        return {"error": "Reverse primer not found on the template (neither as "
                         "given nor as its reverse complement)."}

    start = i_fwd
    end = i_rev + len(rev)
    if end <= start:
        return {"error": "Primers face the wrong way or are in the wrong order — "
                         "the reverse primer must bind downstream of the forward "
                         "primer on the opposite strand."}
    return {
        "start": start + 1,
        "end": end,
        "size": end - start,
        "sense_mode": sense_mode,
        "note": f"Amplicon: {end - start} bp (template positions "
                f"{start + 1}–{end}).",
    }
