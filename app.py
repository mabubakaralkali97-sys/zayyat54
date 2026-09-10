#!/usr/bin/env python3
"""
Zayyat BioLab — a BioPython web application for biotechnology studies,
with an integrated AI assistant (Zayyat BioAI).

Developed by: Mohammed A Alkali
"""

import os

from flask import Flask, render_template, request, jsonify, flash, redirect, url_for

import Bio

from biotools.sequence_analysis import analyze_dna, clean_sequence
from biotools.protein_analysis import analyze_protein
from biotools.restriction_tools import analyze_restriction, COMMON_ENZYMES
from biotools.alignment_tools import pairwise_align
from biotools.fasta_tools import parse_fasta_text
from biotools.primer_tools import design_report as primer_report
from biotools.mutation_tools import analyze_mutations
from biotools.samples import (SAMPLES, SAMPLE_PROTEIN, INSULIN_CDS, EGFP_CDS,
                              SAMPLE_PRIMER_FWD, SAMPLE_PRIMER_REV,
                              SAMPLE_WT, SAMPLE_MUT)
from ai import assistant

app = Flask(__name__)
app.secret_key = os.environ.get("ZAYYAT_SECRET", "zayyat54-biolab-dev-key")

# In-memory store for the optional external-LLM configuration.
LLM_CONFIG = assistant.config_from_env()

APP_META = {
    "author": "Mohammed A Alkali",
    "app_name": "Zayyat BioLab",
    "biopython": Bio.__version__,
    "ai": assistant.MODEL_NAME,
}


@app.context_processor
def inject_meta():
    return {"meta": APP_META, "samples": SAMPLES}


# --------------------------------------------------------------------------- #
#  Dashboard
# --------------------------------------------------------------------------- #

@app.route("/")
def index():
    return render_template("index.html")


# --------------------------------------------------------------------------- #
#  DNA Toolkit
# --------------------------------------------------------------------------- #

@app.route("/dna", methods=["GET", "POST"])
def dna_tool():
    result = None
    seq = ""
    motif = ""
    min_orf = 90
    if request.method == "POST":
        seq = request.form.get("sequence", "")
        motif = request.form.get("motif", "").strip()
        try:
            min_orf = max(9, int(request.form.get("min_orf", 90)))
        except ValueError:
            min_orf = 90
        result = analyze_dna(seq, min_orf=min_orf, motif=motif)
    return render_template("dna.html", result=result, seq=seq, motif=motif,
                           min_orf=min_orf)


# --------------------------------------------------------------------------- #
#  Protein Toolkit
# --------------------------------------------------------------------------- #

@app.route("/protein", methods=["GET", "POST"])
def protein_tool():
    result = None
    seq = ""
    if request.method == "POST":
        seq = request.form.get("sequence", "")
        result = analyze_protein(seq)
    return render_template("protein.html", result=result, seq=seq,
                           sample_protein=SAMPLE_PROTEIN)


# --------------------------------------------------------------------------- #
#  Restriction Map
# --------------------------------------------------------------------------- #

@app.route("/restriction", methods=["GET", "POST"])
def restriction_tool():
    result = None
    seq = ""
    selected = COMMON_ENZYMES[:]
    circular = False
    if request.method == "POST":
        seq = request.form.get("sequence", "")
        circular = request.form.get("circular") == "on"
        picked = request.form.getlist("enzymes")
        custom = request.form.get("custom_enzymes", "")
        extra = [e.strip() for e in custom.replace(",", " ").split() if e.strip()]
        selected = list(dict.fromkeys(picked + extra)) or None
        clean = clean_sequence(seq)
        if not clean:
            result = {"error": "Please paste a DNA sequence first."}
        else:
            result = analyze_restriction(clean, selected, circular=circular)
    return render_template("restriction.html", result=result, seq=seq,
                           enzymes=COMMON_ENZYMES, selected=selected,
                           circular=circular)


# --------------------------------------------------------------------------- #
#  Pairwise Alignment
# --------------------------------------------------------------------------- #

@app.route("/align", methods=["GET", "POST"])
def align_tool():
    result = None
    seq_a = request.form.get("seq_a", "") if request.method == "POST" else ""
    seq_b = request.form.get("seq_b", "") if request.method == "POST" else ""
    mode = request.form.get("mode", "global") if request.method == "POST" else "global"
    if request.method == "POST":
        result = pairwise_align(clean_sequence(seq_a), clean_sequence(seq_b),
                                mode=mode)
    return render_template("align.html", result=result, seq_a=seq_a,
                           seq_b=seq_b, mode=mode,
                           full_egfp=EGFP_CDS, egfp_frag=SAMPLES[2]["sequence"])


# --------------------------------------------------------------------------- #
#  Primer Designer
# --------------------------------------------------------------------------- #

@app.route("/primers", methods=["GET", "POST"])
def primer_tool():
    result = None
    fwd = rev = template = ""
    if request.method == "POST":
        fwd = request.form.get("fwd", "")
        rev = request.form.get("rev", "")
        template = request.form.get("template", "")
        result = primer_report(fwd, rev, template)
    return render_template("primers.html", result=result, fwd=fwd, rev=rev,
                           template=template, egfp=EGFP_CDS,
                           s_fwd=SAMPLE_PRIMER_FWD, s_rev=SAMPLE_PRIMER_REV)


# --------------------------------------------------------------------------- #
#  Mutation Analyzer
# --------------------------------------------------------------------------- #

@app.route("/mutations", methods=["GET", "POST"])
def mutation_tool():
    result = None
    wt = mut = ""
    if request.method == "POST":
        wt = request.form.get("wt", "")
        mut = request.form.get("mut", "")
        result = analyze_mutations(wt, mut)
    return render_template("mutations.html", result=result, wt=wt, mut=mut,
                           s_wt=SAMPLE_WT, s_mut=SAMPLE_MUT)


# --------------------------------------------------------------------------- #
#  FASTA Viewer
# --------------------------------------------------------------------------- #

@app.route("/fasta", methods=["GET", "POST"])
def fasta_tool():
    result = None
    if request.method == "POST":
        text = request.form.get("fasta_text", "")
        uploaded = request.files.get("fasta_file")
        if uploaded and uploaded.filename:
            try:
                text = uploaded.read().decode("utf-8", errors="replace")
            except Exception:
                flash("Could not read the uploaded file.", "error")
        result = parse_fasta_text(text)
    return render_template("fasta.html", result=result)


# --------------------------------------------------------------------------- #
#  NCBI BLAST (requires internet access to NCBI)
# --------------------------------------------------------------------------- #

@app.route("/blast", methods=["GET", "POST"])
def blast_tool():
    result = None
    seq = ""
    program = "blastn"
    database = "nt"
    if request.method == "POST":
        seq = request.form.get("sequence", "")
        program = request.form.get("program", "blastn")
        database = request.form.get("database", "nt")
        result = run_blast(seq, program, database)
    return render_template("blast.html", result=result, seq=seq,
                           program=program, database=database)


def run_blast(seq: str, program: str, database: str) -> dict:
    seq = clean_sequence(seq)
    if len(seq) < 15:
        return {"error": "Please provide a sequence of at least 15 characters."}
    try:
        import socket
        socket.setdefaulttimeout(15)
        from Bio.Blast import NCBIWWW
        handle = NCBIWWW.qblast(program, database, seq, hitlist_size=10)
        from Bio.Blast import NCBIXML
        record = NCBIXML.read(handle)
        hits = []
        for alignment in record.alignments[:10]:
            for hsp in alignment.hsps[:1]:
                hits.append({
                    "title": alignment.title[:140],
                    "score": round(hsp.score, 1),
                    "e_value": hsp.expect,
                    "identity": round(100.0 * hsp.identities / hsp.align_length, 1)
                    if hsp.align_length else None,
                    "length": hsp.align_length,
                })
        return {"hits": hits, "query_length": len(seq)}
    except Exception as exc:
        return {"error": (
            "BLAST could not be completed. This usually means NCBI is not "
            f"reachable from this environment (network restriction) or the "
            f"request timed out. Details: {exc.__class__.__name__}: {exc}")}


# --------------------------------------------------------------------------- #
#  AI Assistant page + API
# --------------------------------------------------------------------------- #

@app.route("/assistant")
def assistant_page():
    return render_template("assistant.html", llm_configured=bool(LLM_CONFIG.get("api_key")))


@app.post("/api/ai/chat")
def api_ai_chat():
    data = request.get_json(silent=True) or {}
    messages = data.get("messages") or []
    if not messages:
        return jsonify({"error": "No messages received."}), 400
    out = assistant.chat(messages, LLM_CONFIG)
    return jsonify(out)


@app.post("/api/ai/config")
def api_ai_config():
    global LLM_CONFIG
    data = request.get_json(silent=True) or {}
    LLM_CONFIG = {
        "api_key": (data.get("api_key") or "").strip(),
        "base_url": (data.get("base_url") or "").strip(),
        "model": (data.get("model") or "").strip(),
    }
    status = "connected" if LLM_CONFIG["api_key"] and LLM_CONFIG["base_url"] else "builtin"
    return jsonify({"status": status})


@app.post("/api/ai/report")
def api_ai_report():
    data = request.get_json(silent=True) or {}
    seq = data.get("sequence") or ""
    kind = data.get("kind") or "auto"
    report = assistant.generate_report(seq, kind)
    if "error" in report:
        return jsonify(report), 400
    return jsonify({
        "kind": report["kind"],
        "engine": assistant.MODEL_NAME,
        "sections": report["sections"],
    })


# --------------------------------------------------------------------------- #
#  Sample loader API (fills forms via JS)
# --------------------------------------------------------------------------- #

@app.get("/api/samples")
def api_samples():
    return jsonify({"samples": SAMPLES, "protein": SAMPLE_PROTEIN})


# --------------------------------------------------------------------------- #
#  Error handlers
# --------------------------------------------------------------------------- #

@app.errorhandler(404)
def not_found(_):
    return render_template("error.html", code=404,
                           message="Page not found."), 404


@app.errorhandler(500)
def server_error(_):
    return render_template("error.html", code=500,
                           message="Something went wrong on our side."), 500


if __name__ == "__main__":
    port = int(os.environ.get("PORT", 8000))
    print(f"🧬 Zayyat BioLab — developed by Mohammed A Alkali")
    print(f"   BioPython {Bio.__version__} | {assistant.MODEL_NAME}")
    app.run(host="0.0.0.0", port=port, debug=False)
