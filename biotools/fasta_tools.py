"""
FASTA parsing utilities built on Bio.SeqIO.

Developed by: Mohammed A Alkali
"""

import io

from Bio import SeqIO

from .sequence_analysis import clean_sequence, classify_sequence


def parse_fasta_text(text: str, limit: int = 200) -> dict:
    """Parse pasted or uploaded FASTA text into record summaries."""
    if not text or not text.strip():
        return {"error": "No FASTA content provided."}
    if ">" not in text:
        return {"error": "This does not look like FASTA — records must start "
                         "with a '>' header line."}

    records = []
    try:
        for i, rec in enumerate(SeqIO.parse(io.StringIO(text), "fasta")):
            if i >= limit:
                break
            seq = clean_sequence(str(rec.seq))
            records.append({
                "id": rec.id,
                "description": rec.description,
                "length": len(seq),
                "sequence": seq,
                "type": classify_sequence(seq) if seq else "unknown",
            })
    except Exception as exc:
        return {"error": f"Could not parse FASTA: {exc}"}

    if not records:
        return {"error": "No valid FASTA records were found."}
    return {"records": records, "count": len(records)}
