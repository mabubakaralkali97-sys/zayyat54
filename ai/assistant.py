"""
Zayyat BioAI — the artificial-intelligence layer of Zayyat BioLab.

Two engines are provided:

1. A built-in expert engine (works fully offline) that interprets
   BioPython analysis results and answers biotechnology questions.
2. An optional connector for any OpenAI-compatible LLM API, used
   automatically when the user supplies an API key in the Assistant page.

Developed by: Mohammed A Alkali
"""

import json
import os

import requests

from biotools.sequence_analysis import analyze_dna, classify_sequence
from biotools.protein_analysis import analyze_protein
from biotools.restriction_tools import analyze_restriction

MODEL_NAME = "Zayyat BioAI v1.0"

SYSTEM_PROMPT = (
    "You are Zayyat BioAI, an expert biotechnology tutor and lab assistant "
    "built into Zayyat BioLab (developed by Mohammed A Alkali). You answer "
    "questions about molecular biology, genetics, bioinformatics and lab "
    "techniques clearly, accurately and concisely, and you help interpret "
    "sequence-analysis results produced with BioPython."
)


# --------------------------------------------------------------------------- #
#  Report generation: turn raw analysis numbers into scientific insight
# --------------------------------------------------------------------------- #

def generate_report(sequence: str, kind: str = "auto") -> dict:
    """Produce an AI interpretation report for a DNA or protein sequence."""
    sequence = (sequence or "").strip()
    if not sequence:
        return {"error": "No sequence was provided for the AI report."}

    from biotools.sequence_analysis import clean_sequence
    seq = clean_sequence(sequence)
    if kind == "auto":
        kind = "protein" if classify_sequence(seq) == "protein" else "dna"

    if kind == "protein":
        res = analyze_protein(seq)
        if "error" in res:
            return res
        return {
            "kind": "protein",
            "sections": _report_protein(res),
            "analysis": res,
        }

    res = analyze_dna(seq)
    if "error" in res:
        return res
    return {
        "kind": "dna",
        "sections": _report_dna(res),
        "analysis": res,
    }


def _report_dna(res: dict):
    sections = []
    length = res["length"]
    gc = res["gc_percent"]

    sections.append({
        "title": "Sequence overview",
        "text": (f"The input is a DNA fragment of {length:,} bp. Base composition: "
                 f"A={res['counts']['A']}, T={res['counts']['T']}, "
                 f"G={res['counts']['G']}, C={res['counts']['C']}. "
                 f"Molecular weight ≈ {res['molecular_weight']:,.1f} g/mol (ssDNA)."),
    })

    # GC content interpretation
    if gc > 65:
        gc_note = ("This GC content is unusually high (>65 %). GC-rich regions are "
                   "common in actinobacteria and some eukaryotic gene promoters; "
                   "they raise duplex stability and melting temperature, and can "
                   "cause secondary structures that hinder PCR. Consider additives "
                   "such as DMSO or betaine, and higher denaturation temperatures.")
    elif gc > 55:
        gc_note = ("The GC content is on the high side (55–65 %), which gives the "
                   "duplex extra thermal stability. Design primers carefully and "
                   "watch for hairpins in GC-rich stretches.")
    elif gc < 35:
        gc_note = ("The AT-rich composition (<35 % GC) means lower duplex "
                   "stability and a low melting temperature. Such regions are "
                   "found in many introns, replication origins and "
                   "Plasmodium/mitochondrial genomes. Use lower annealing "
                   "temperatures in PCR.")
    else:
        gc_note = ("The GC content is in the moderate, typical range "
                   "(35–55 %), consistent with most bacterial and eukaryotic "
                   "coding sequences.")
    sections.append({"title": f"GC content — {gc} %", "text": gc_note})

    # Melting temperature
    tm = res["melting"]
    if tm["tm_nn"] is not None:
        sections.append({
            "title": "Thermal stability",
            "text": (f"Predicted melting temperature ≈ {tm['tm_nn']} °C "
                     f"(nearest-neighbour model, 50 mM Na⁺). "
                     f"The simple Wallace rule gives {tm['tm_wallace']} °C. "
                     f"For PCR, annealing temperatures are usually 3–5 °C below "
                     f"the primer Tm."),
        })

    # Coding potential
    orfs = res["orfs"]
    if orfs:
        top = orfs[0]
        cov = round(100.0 * top["length_nt"] / length, 1) if length else 0
        txt = (f"I found {len(orfs)} open reading frame(s) of at least the "
               f"requested minimum length. The longest ORF is {top['length_nt']} bp "
               f"({top['length_aa']} aa) on strand '{top['strand']}', covering "
               f"{cov} % of the sequence — strong evidence this fragment is "
               f"protein-coding.")
        if top["protein"].startswith("M"):
            txt += (" It begins with methionine, as expected for a translation "
                    "initiator, suggesting the ORF may contain a complete "
                    "start codon.")
        if len(orfs) > 1:
            txt += (f" {len(orfs) - 1} additional shorter ORF(s) were detected; "
                    f"short ORFs are common by chance in long sequences and are "
                    f"usually not functional.")
        sections.append({"title": "Coding potential", "text": txt})
    else:
        sections.append({
            "title": "Coding potential",
            "text": ("No open reading frame met the minimum length threshold. "
                     "This fragment is likely non-coding (e.g. a regulatory "
                     "region, intron or intergenic DNA), or the true ORF is "
                     "shorter than the threshold. Try lowering the minimum ORF "
                     "length in the DNA Toolkit."),
        })

    # Translation sanity
    tr = res["translation"].get("frame0_to_stop")
    if tr and len(tr) >= 20 and "*" not in tr[:-1]:
        sections.append({
            "title": "Frame-0 translation",
            "text": (f"Translation of frame 0 produces a {len(tr)}-residue "
                     f"polypeptide before the first stop codon, consistent with "
                     f"a genuine coding sequence if this is the expected reading "
                     f"frame."),
        })

    # Restriction sites of cloning interest
    try:
        r = analyze_restriction(res["input"], ["EcoRI", "BamHI", "HindIII",
                                               "XhoI", "NotI", "NcoI", "XbaI",
                                               "SalI"])
        hits = [f"{e['enzyme']} ({e['n_cuts']})" for e in r["enzymes"] if e["n_cuts"]]
        if hits:
            sections.append({
                "title": "Cloning-relevant restriction sites",
                "text": ("The fragment contains sites for common cloning "
                         f"enzymes: {', '.join(hits)}. These could be exploited "
                         f"for directional cloning into a matching MCS. Enzymes "
                         f"with no site: {', '.join(r['non_cutters']) or 'none'}."),
            })
        else:
            sections.append({
                "title": "Cloning-relevant restriction sites",
                "text": ("None of the common cloning enzymes (EcoRI, BamHI, "
                         "HindIII, XhoI, NotI, NcoI, XbaI, SalI) cut this "
                         "fragment — convenient if you plan to clone it into a "
                         "vector that uses those sites."),
            })
    except Exception:
        pass

    # Codon usage highlight
    cu = res["codon_usage"]
    if cu["top"]:
        rare_note = ", ".join(f"{c} ({n}×)" for c, n in cu["top"][:3])
        sections.append({
            "title": "Codon usage",
            "text": (f"Most frequent codons: {rare_note}. Skewed codon usage "
                     f"can indicate highly expressed genes or species-specific "
                     f"bias, and is worth checking when expressing a gene in a "
                     f"heterologous host (e.g. human gene in E. coli)."),
        })

    sections.append({
        "title": "Suggested next steps",
        "text": ("• Run the full restriction map to plan cloning or genotyping.\n"
                 "• Align the sequence against a reference to check for "
                 "mutations.\n"
                 "• If protein-coding, translate and run the Protein Toolkit to "
                 "predict stability and solubility.\n"
                 "• Verify the sequence by Sanger sequencing after any "
                 "manipulation."),
    })
    return sections


def _report_protein(res: dict):
    sections = []
    sections.append({
        "title": "Protein overview",
        "text": (f"A polypeptide of {res['length']} residues with a predicted "
                 f"molecular weight of {res['molecular_weight']:,.1f} Da "
                 f"(≈ {res['molecular_weight'] / 1000:.1f} kDa)."),
    })

    pi = res["isoelectric_point"]
    if pi < 6:
        pi_note = ("acidic — it carries a net negative charge at neutral pH and "
                   "would bind an anion-exchange column")
    elif pi > 8:
        pi_note = ("basic — it carries a net positive charge at neutral pH and "
                   "would bind a cation-exchange column")
    else:
        pi_note = "near-neutral, so charge-based separations need careful buffer choice"
    sections.append({
        "title": f"Isoelectric point — {pi}",
        "text": (f"The predicted pI is {pi}. The protein is {pi_note}. "
                 f"For isoelectric focusing it will migrate to pH {pi}; for "
                 f"ion-exchange chromatography, choose a buffer pH at least one "
                 f"unit away from the pI."),
    })

    ii = res["instability_index"]
    if ii is not None:
        if ii < 40:
            txt = (f"Instability index {ii} (< 40) classifies the protein as "
                   f"STABLE — it is expected to have a comfortable half-life "
                   f"in vitro, favouring expression and purification work.")
        else:
            txt = (f"Instability index {ii} (≥ 40) classifies the protein as "
                   f"UNSTABLE — it likely contains degradation signals "
                   f"(PEST-like motifs) and may be turned over rapidly in vivo. "
                   f"Consider protease-deficient hosts and rapid, cold "
                   f"purification.")
        sections.append({"title": "Stability", "text": txt})

    gravy = res["gravy"]
    if gravy is not None:
        if gravy > 0:
            txt = (f"GRAVY score {gravy} is positive: the protein is overall "
                   f"hydrophobic, typical of membrane proteins. Expect "
                   f"poor solubility in aqueous buffers — detergents or "
                   f"denaturing conditions may be needed.")
        else:
            txt = (f"GRAVY score {gavy} is negative: the protein is overall "
                   f"hydrophilic and likely soluble in aqueous buffer — a good "
                   f"sign for recombinant expression.")
        sections.append({"title": "Hydropathy", "text": txt})

    ss = res["secondary_structure"]
    if ss.get("helix") is not None:
        sections.append({
            "title": "Secondary-structure propensity",
            "text": (f"Chou–Fasman fractions: helix {ss['helix']:.0%}, "
                     f"sheet {ss['sheet']:.0%}, turn {ss['turn']:.0%}. "
                     f"{'Helical character dominates, common in DNA-binding and structural proteins.' if ss['helix'] > 0.4 else 'A mixed structure suggests a globular fold.'}"),
        })

    sections.append({
        "title": "Suggested next steps",
        "text": ("• Add a His₆ or GST tag for affinity purification; check that "
                 "the tag does not sit near the active site.\n"
                 "• Run SDS-PAGE at the predicted molecular weight to verify "
                 "expression.\n"
                 "• If the pI is far from your working pH, use ion-exchange "
                 "polishing steps.\n"
                 "• For therapeutic use, check immunogenicity and aggregation "
                 "propensity with dedicated tools."),
    })
    return sections


# --------------------------------------------------------------------------- #
#  Built-in biotechnology knowledge engine
# --------------------------------------------------------------------------- #

KNOWLEDGE_BASE = [
    {
        "keys": ["pcr", "polymerase chain", "amplif", "annealing", "taq",
                 "denaturation", "extension"],
        "title": "PCR — polymerase chain reaction",
        "text": ("PCR amplifies a DNA region through repeated cycles of "
                 "denaturation (~95 °C), primer annealing (typically "
                 "Tm − 3–5 °C) and extension (~72 °C for Taq). Key design "
                 "rules: primers 18–25 nt, 40–60 % GC, similar Tm, no 3′ "
                 "complementarity between primers (avoids primer–dimers), and "
                 "an amplicon size suited to the polymerase. Use a high-"
                 "fidelity polymerase if the product will be cloned or "
                 "sequenced, and always include a no-template control."),
    },
    {
        "keys": ["primer"],
        "title": "Primer design",
        "text": ("Good primers are 18–25 nt long with 40–60 % GC content, a "
                 "Tm of 55–65 °C (within 2 °C of each other), and end in a G "
                 "or C clamp if possible. Avoid runs of a single base, "
                 "self-complementarity (hairpins) and 3′ complementarity "
                 "between the pair (primer–dimers). Check specificity by "
                 "BLASTing each primer against the target genome. For cloning, "
                 "add your restriction sites plus 3–6 extra bases at the 5′ end "
                 "so the enzyme can cut efficiently."),
    },
    {
        "keys": ["gc content", "gc-content", "gc rich", "melting", "tm",
                 "melting temperature"],
        "title": "GC content & melting temperature",
        "text": ("GC content is the fraction of G + C bases; it governs duplex "
                 "stability because G–C pairs have three hydrogen bonds. "
                 "Typical coding sequences sit at 35–65 % GC. The melting "
                 "temperature (Tm) is where half the duplex is denatured; for "
                 "short primers Tm ≈ 2 °C × (A+T) + 4 °C × (G+C) (Wallace "
                 "rule), while longer molecules are better predicted by "
                 "nearest-neighbour models (computed in the DNA Toolkit). High "
                 "GC raises Tm and can create secondary structures that block "
                 "polymerases."),
    },
    {
        "keys": ["orf", "open reading frame", "start codon", "stop codon"],
        "title": "Open reading frames (ORFs)",
        "text": ("An ORF runs from a start codon (usually ATG) to an in-frame "
                 "stop codon (TAA, TAG or TGA). Every sequence has six reading "
                 "frames — three per strand. Long ORFs (> 100 codons in "
                 "prokaryotes) are strong evidence of a protein-coding gene. "
                 "When annotating a new sequence, choose the ORF with a "
                 "ribosome-binding site upstream (prokaryotes) or a Kozak "
                 "consensus (eukaryotes), and confirm by homology to known "
                 "proteins."),
    },
    {
        "keys": ["codon usage", "codon optimization", "codon bias", "rare codon"],
        "title": "Codon usage & optimisation",
        "text": ("Organisms prefer certain synonymous codons, reflecting their "
                 "tRNA pools. Expressing a human gene in E. coli often fails "
                 "at rare codons (e.g. AGG/AGA arginine) causing ribosome "
                 "stalling and truncation. Codon optimisation rewrites the "
                 "gene with host-preferred codons while keeping the protein "
                 "sequence identical; also tune GC content and remove cryptic "
                 "splice sites or internal restriction sites."),
    },
    {
        "keys": ["restriction", "enzyme", "digest", "cut site", "palindrom"],
        "title": "Restriction enzymes",
        "text": ("Restriction endonucleases cut DNA at specific palindromic "
                 "recognition sites. Type II enzymes (EcoRI GAATTC, BamHI "
                 "GGATCC, HindIII AAGCTT…) are the cloning workhorses. They "
                 "produce sticky ends (cohesive overhangs that ligate "
                 "efficiently) or blunt ends. Star activity — relaxed "
                 "specificity — occurs with excess enzyme, glycerol or long "
                 "incubations. Use two different enzymes for directional "
                 "cloning, and verify clones by diagnostic digest or "
                 "sequencing. The Restriction Map tool in this app computes "
                 "cut sites with Bio.Restriction."),
    },
    {
        "keys": ["cloning", "ligation", "vector", "plasmid", "insert",
                 "gibson", "mcs"],
        "title": "Molecular cloning",
        "text": ("Classical cloning: cut insert and vector with the same "
                 "restriction enzymes, purify, ligate (typical insert:vector "
                 "molar ratio 3:1), transform and screen colonies. Modern "
                 "alternatives: Gibson assembly (overlap-based, seamless), "
                 "Golden Gate (Type IIS enzymes, scarless), Gateway and TOPO "
                 "cloning. Always design an out-of-frame negative control, "
                 "dephosphorylate linearised vector to reduce background, and "
                 "sequence-verify the final construct."),
    },
    {
        "keys": ["gel", "electrophoresis", "agarose", "page", "sds"],
        "title": "Gel electrophoresis",
        "text": ("Agarose gels (0.8–2 %) separate DNA by size under an "
                 "electric field; DNA migrates to the anode. Use a ladder for "
                 "sizing and an intercalating dye (e.g. GelRed) to visualise "
                 "bands. SDS-PAGE separates proteins by mass after denaturing "
                 "them with SDS and reducing disulfides; the stacking gel "
                 "sharpens bands. Native PAGE preserves activity for zymograms. "
                 "Supercoiled plasmid runs faster than its linear form — "
                 "single bands can still be mixtures of topoisomers."),
    },
    {
        "keys": ["crispr", "cas9", "guide rna", "genome editing", "knockout"],
        "title": "CRISPR–Cas9 genome editing",
        "text": ("Cas9 is guided by a ~20 nt guide RNA to a complementary "
                 "genomic site next to a PAM (NGG for SpCas9) and creates a "
                 "double-strand break. Repair by NHEJ introduces indels "
                 "(knockouts); a donor template enables HDR (precise edits). "
                 "Design guides with high on-target scores and minimal "
                 "predicted off-targets, and validate edits by sequencing "
                 "across the cut site. Delivery options: plasmid, RNP or "
                 "viral vectors."),
    },
    {
        "keys": ["blast", "homology", "similarity search", "ncbi"],
        "title": "BLAST homology searching",
        "text": ("BLAST compares a query against sequence databases to find "
                 "homologues. Use blastn for nucleotides, blastp for proteins, "
                 "blastx to translate a nucleotide query in all frames, and "
                 "tblastn to search a protein against translated genomes. "
                 "Judge hits by E-value (< 1e-5 is usually significant), "
                 "percent identity and query coverage; remember distant "
                 "homologues may share structure and function despite low "
                 "identity. This app's BLAST page submits to NCBI when the "
                 "network allows."),
    },
    {
        "keys": ["transformation", "competent", "heat shock", "electroporation"],
        "title": "Bacterial transformation",
        "text": ("Make cells competent with CaCl₂ (chemical) or a brief "
                 "electric pulse (electroporation, 10–100× more efficient). "
                 "Heat-shock at 42 °C for 30–60 s, recover 45–60 min in rich "
                 "medium before plating on selective antibiotic plates. "
                 "Efficiency is reported as cfu/µg plasmid; >10⁷ is fine for "
                 "routine cloning, electroporation reaches 10⁹–10¹⁰. Blue/white "
                 "screening via lacZα flags inserts in the MCS."),
    },
    {
        "keys": ["purification", "his tag", "affinity", "chromatography",
                 "fplc", "imidazole"],
        "title": "Protein purification",
        "text": ("A His₆ tag binds Ni²⁺/Co²⁺ IMAC resin; elute with 150–500 mM "
                 "imidazole. Follow with size-exclusion chromatography for "
                 "polishing and buffer exchange. Keep everything cold, add "
                 "protease inhibitors, and work near the protein's pI only if "
                 "it stays soluble. Monitor by SDS-PAGE and A280; check purity "
                 "> 95 % before functional assays. Ion-exchange separates by "
                 "charge relative to the pI (see Protein Toolkit)."),
    },
    {
        "keys": ["western", "antibody", "immunoblot"],
        "title": "Western blotting",
        "text": ("Separate proteins by SDS-PAGE, transfer to PVDF or "
                 "nitrocellulose, block (5 % milk or BSA), probe with a "
                 "primary antibody, then an enzyme- or fluor-conjugated "
                 "secondary, and detect. Include a loading control "
                 "(β-actin, GAPDH, tubulin) and a no-primary control. "
                 "Quantify band intensity only within the linear range of the "
                 "detector."),
    },
    {
        "keys": ["transcription", "rna", "mrna", "promoter", "rt-pcr",
                 "rtqpcr", "expression"],
        "title": "Transcription & expression analysis",
        "text": ("RNA polymerase copies a gene into mRNA from the promoter "
                 "(bacteria: −10/−35 boxes; eukaryotes: TATA, enhancers). "
                 "Measure expression with RT-qPCR: extract RNA, reverse-"
                 "transcribe to cDNA, amplify with gene-specific primers and "
                 "normalise to housekeeping genes (ΔΔCt method). RNA-seq gives "
                 "the whole transcriptome. Protect RNA from RNases — use "
                 "DEPC-treated water and gloves."),
    },
    {
        "keys": ["translation", "ribosome", "protein synthesis", "genetic code"],
        "title": "Translation & the genetic code",
        "text": ("Ribosomes read mRNA in triplets starting at AUG (Met). The "
                 "code is nearly universal, degenerate (multiple codons per "
                 "amino acid), and non-overlapping. Stop codons UAA/UAG/UGA "
                 "terminate synthesis. The Protein Toolkit on this app derives "
                 "physico-chemical properties directly from a translated "
                 "sequence using BioPython's ProtParam."),
    },
    {
        "keys": ["sequencing", "sanger", "ngs", "illumina", "nanopore",
                 "read", "coverage"],
        "title": "DNA sequencing",
        "text": ("Sanger sequencing reads 500–900 bp per reaction and remains "
                 "the gold standard for verifying clones. NGS platforms "
                 "(Illumina short reads; Oxford Nanopore/PacBio long reads) "
                 "deliver whole genomes. Aim for ≥30× coverage of a genome "
                 "for variant calling; check Phred quality scores (Q30 = 1 "
                 "error in 1,000 bases). Always confirm engineered constructs "
                 "by sequencing, not just by gel."),
    },
    {
        "keys": ["mutation", "snp", "point mutation", "silent", "missense",
                 "nonsense", "frameshift"],
        "title": "Mutations",
        "text": ("Point mutations: silent (same amino acid), missense "
                 "(different amino acid), nonsense (premature stop). Indels not "
                 "in multiples of three cause frameshifts. Assess impact with "
                 "the DNA Toolkit's translation: compare wild-type and mutant "
                 "protein outputs. Introduce defined mutations by site-directed "
                 "mutagenesis (e.g. QuikChange-style PCR) or CRISPR HDR, and "
                 "verify by sequencing."),
    },
    {
        "keys": ["spectro", "a260", "a280", "nanodrop", "concentration",
                 "purity", "dna quantification"],
        "title": "Nucleic-acid quantification",
        "text": ("A260 measures nucleic acids: 1.0 AU ≈ 50 µg/mL dsDNA, "
                 "40 µg/mL RNA, 33 µg/mL ssDNA. Purity ratios: A260/280 ≈ 1.8 "
                 "for pure DNA, ≈ 2.0 for pure RNA (protein contamination "
                 "lowers it); A260/230 should be 2.0–2.2 (low values indicate "
                 "salt/phenol carry-over). Fluorometric assays (Qubit) are "
                 "more specific than absorbance for dilute samples."),
    },
    {
        "keys": ["biopython", "seqio", "bio.seq", "python", "this app",
                 "how does this", "toolkit"],
        "title": "About BioPython and this app",
        "text": ("BioPython (biopython.org) is the standard Python library for "
                 "computational biology: Bio.Seq handles transcription, "
                 "translation and reverse-complements; Bio.SeqUtils computes "
                 "GC content, Tm and protein parameters; Bio.Restriction maps "
                 "enzyme sites; Bio.Align performs alignments; Bio.SeqIO reads "
                 "FASTA/GenBank files. Zayyat BioLab wraps these modules in an "
                 "interactive interface and adds the Zayyat BioAI "
                 "interpretation layer. Developed by Mohammed A Alkali."),
    },
]

FALLBACK_ANSWER = (
    "I don't have a specific article on that topic in my built-in library, "
    "but here's how I can still help:\n\n"
    "• Paste any DNA or protein sequence into the **AI Report** panel and I "
    "will interpret it.\n"
    "• Try keywords like: PCR, primer design, GC content, ORF, restriction "
    "enzymes, cloning, CRISPR, BLAST, transformation, purification, western "
    "blot, sequencing, mutation, codon usage.\n"
    "• For deeper research questions you can connect an external LLM API in "
    "the settings panel above."
)


def answer_question(question: str) -> dict:
    """Answer a biotech question with the built-in knowledge engine."""
    q = (question or "").lower().strip()
    if not q:
        return {"title": "No question", "text": "Type a biotechnology question to get started."}

    best, best_score = None, 0
    for entry in KNOWLEDGE_BASE:
        score = sum(1 for k in entry["keys"] if k in q)
        if score > best_score:
            best, best_score = entry, score

    if best is None:
        return {"title": "Zayyat BioAI", "text": FALLBACK_ANSWER, "matched": False}
    return {"title": best["title"], "text": best["text"], "matched": True}


# --------------------------------------------------------------------------- #
#  Chat orchestration (built-in engine, or external LLM when configured)
# --------------------------------------------------------------------------- #

def chat(messages: list, llm_config: dict | None = None) -> dict:
    """Reply to the latest user message.

    If ``llm_config`` contains an API key and URL, an OpenAI-compatible
    endpoint is used; otherwise the built-in expert engine answers.
    """
    last_user = next(
        (m["content"] for m in reversed(messages) if m["role"] == "user"), "")

    if llm_config and llm_config.get("api_key") and llm_config.get("base_url"):
        try:
            return {"engine": "external-llm",
                    "reply": _call_external_llm(messages, llm_config)}
        except Exception as exc:
            return {
                "engine": "builtin",
                "reply": (f"(External LLM unavailable — {exc}. "
                          f"Falling back to the built-in Zayyat BioAI engine.)\n\n"
                          + answer_question(last_user)["text"]),
                "title": answer_question(last_user).get("title"),
            }

    ans = answer_question(last_user)
    return {"engine": "builtin", "reply": ans["text"], "title": ans["title"]}


def _call_external_llm(messages: list, cfg: dict) -> str:
    """Call any OpenAI-compatible chat completions endpoint."""
    url = cfg["base_url"].rstrip("/")
    if not url.endswith("/chat/completions"):
        url = url + "/chat/completions"
    payload = {
        "model": cfg.get("model") or "gpt-4o-mini",
        "messages": [{"role": "system", "content": SYSTEM_PROMPT}] + messages,
        "temperature": 0.4,
    }
    resp = requests.post(
        url,
        json=payload,
        headers={"Authorization": f"Bearer {cfg['api_key']}"},
        timeout=45,
    )
    resp.raise_for_status()
    data = resp.json()
    return data["choices"][0]["message"]["content"].strip()


def config_from_env() -> dict:
    """Pick up optional LLM settings from the environment."""
    return {
        "api_key": os.environ.get("ZAYYAT_LLM_API_KEY", ""),
        "base_url": os.environ.get("ZAYYAT_LLM_BASE_URL", ""),
        "model": os.environ.get("ZAYYAT_LLM_MODEL", ""),
    }
