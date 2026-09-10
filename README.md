# 🧬 Zayyat BioLab — BioPython Suite for Biotechnology Studies

An interactive web application for biotechnology education and research, built
on **BioPython** and enhanced with **Zayyat BioAI**, an integrated artificial-
intelligence assistant.

> **Developed by Mohammed A Alkali**

---

## ✨ Features

### BioPython tools
| Tool | What it does | BioPython modules |
|---|---|---|
| 🧪 **DNA Toolkit** | GC content + sliding-window GC profile chart, molecular weight, melting temperature (Wallace + nearest-neighbour), transcription, translation, 6-frame ORF detection, codon usage, motif search | `Bio.Seq`, `Bio.SeqUtils`, `Bio.SeqUtils.MeltingTemp` |
| 🔬 **Protein Toolkit** | Molecular weight, isoelectric point, instability index, GRAVY hydropathy, aromaticity, net charge @ pH 7, secondary-structure propensity, composition | `Bio.SeqUtils.ProtParam` |
| ✂️ **Restriction Map** | Digest sequences with 24 common cloning enzymes (or any enzyme in the REBASE collection), linear or circular topology, fragment prediction | `Bio.Restriction` |
| 🔗 **Pairwise Alignment** | Global (Needleman–Wunsch) and local (Smith–Waterman) alignment, nucleotide scoring or BLOSUM62 for proteins, identity statistics | `Bio.Align.PairwiseAligner` |
| 🎯 **Primer Designer** | Evaluate primer length/GC/Tm, GC-clamp, homopolymer runs, hairpin (inverted-repeat) score, primer–dimer risk, ΔTm check, annealing-temperature suggestion and amplicon prediction on a template | `Bio.SeqUtils.MeltingTemp` |
| 🧩 **Mutation Analyzer** | Compare wild-type vs mutant DNA: substitutions, insertions, deletions, frameshift detection and frame-0 coding effects (synonymous / missense / nonsense / stop-loss) with HGVS-style `c.`/`p.` annotations | `Bio.Seq`, `Bio.Align` |
| 📁 **FASTA Viewer** | Paste or upload multi-FASTA; records auto-classified as DNA/RNA/protein and routed to the right toolkit | `Bio.SeqIO` |
| 🌐 **NCBI BLAST** | Submit blastn/blastp/blastx queries to NCBI (fails gracefully when offline) | `Bio.Blast.NCBIWWW`, `NCBIXML` |

### 🤖 AI — Zayyat BioAI
* **AI Sequence Report** — paste any DNA or protein sequence; the AI runs the
  full BioPython pipeline and writes an interpretation: GC-content
  implications, coding potential, thermal stability, cloning-relevant
  restriction sites, protein stability/solubility guidance and suggested next
  experiments.
* **Biotech knowledge engine** — an offline chat assistant covering PCR,
  primer design, cloning, CRISPR, restriction enzymes, purification,
  electrophoresis, western blotting, sequencing, codon optimisation and more.
* **Optional external LLM** — connect any OpenAI-compatible
  `/chat/completions` API (OpenAI, Groq, local Ollama/vLLM…) from the
  Assistant page settings for open-ended questions. Falls back to the built-in
  engine automatically if the API is unreachable.

## 🚀 Getting started

```bash
# 1. Clone the repository
git clone <this-repo-url> zayyat54 && cd zayyat54

# 2. Create a virtual environment and install dependencies
python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt

# 3. Run the app
python app.py
```

Then open **http://localhost:8000** in your browser.

Set `PORT` to change the port (default 8000).

### Running the test suite

```bash
pip install pytest
pytest tests/ -v
```

50 tests cover the analysis engine (sequence stats, ORFs, restriction
fragments, alignments, primers, mutation classification), the AI layer and
every Flask route end-to-end.

## 🤖 Optional: connect an external LLM

Either from the **AI Assistant → ⚙️ LLM Settings** panel, or via environment
variables:

```bash
export ZAYYAT_LLM_BASE_URL="https://api.openai.com/v1"   # any OpenAI-compatible URL
export ZAYYAT_LLM_API_KEY="sk-..."
export ZAYYAT_LLM_MODEL="gpt-4o-mini"
python app.py
```

Without a key the app still works 100 % — all analysis and AI interpretation
runs locally.

## 📂 Project structure

```
zayyat54/
├── app.py                     # Flask application (routes + views)
├── biotools/                  # BioPython analysis engine
│   ├── sequence_analysis.py   # DNA/RNA characterisation, ORFs, codons
│   ├── protein_analysis.py    # ProtParam physico-chemical profiling
│   ├── restriction_tools.py   # Restriction mapping & fragments
│   ├── alignment_tools.py     # Pairwise alignment
│   ├── primer_tools.py        # Primer QC, dimer check, amplicon prediction
│   ├── mutation_tools.py      # Variant calling & coding-effect classification
│   ├── fasta_tools.py         # FASTA parsing & classification
│   └── samples.py             # Bundled sample sequences (insulin, EGFP, primers)
├── ai/
│   └── assistant.py           # Zayyat BioAI: reports, knowledge engine, LLM bridge
├── templates/                 # Jinja2 UI
├── static/style.css           # Styling
├── tests/                     # pytest suite (50 tests)
└── requirements.txt
```

## 🧪 Bundled sample sequences

* **Human insulin (INS) CDS** — translates exactly to canonical human
  preproinsulin (110 aa).
* **EGFP CDS** — Enhanced Green Fluorescent Protein (239 aa), plus a fragment
  for alignment practice.

## ⚠️ Notes

* NCBI BLAST requires outbound internet access to `blast.ncbi.nlm.nih.gov`;
  in restricted networks the page reports this clearly instead of failing
  silently.
* BioAI's built-in engine is rule-based and deterministic — great for study.
  For publication-grade predictions, combine with dedicated tools (AlphaFold,
  InterProScan, etc.).

---

**Zayyat BioLab** · BioPython for biotechnology studies · Developed with 💚 by **Mohammed A Alkali** · 2026
