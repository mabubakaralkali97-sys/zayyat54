"""
Sample biological sequences bundled with Zayyat BioLab.

Developed by: Mohammed A Alkali
"""

# Human insulin (INS) preproprotein coding sequence (333 nt).
# Translates exactly to canonical human preproinsulin (110 aa):
# signal peptide (24) + B chain (30) + C-peptide region (35) + A chain (21).
INSULIN_CDS = (
    "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCA"
    "GCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTGGTGTGCGGGGAGCGGGG"
    "CTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGGG"
    "GCCCTGGTGCAGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAA"
    "TGCTGTACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG"
)

# Enhanced Green Fluorescent Protein (EGFP) coding sequence — 720 nt,
# translates to the canonical 239-aa EGFP.
EGFP_CDS = (
    "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTA"
    "AACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAG"
    "TTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTG"
    "CAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGC"
    "TACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTC"
    "GAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTG"
    "GGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGC"
    "ATCAAGGTCAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAG"
    "CAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCC"
    "CTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATC"
    "ACTCTCGGCATGGACGAGCTGTACAAGTAA"
)

# Truncated version of EGFP used to demonstrate pairwise alignment against
# the full-length sequence above.
EGFP_TRUNCATED = EGFP_CDS[60:600]

SAMPLES = [
    {
        "id": "insulin",
        "name": "Human Insulin (INS) — coding sequence",
        "description": "Human insulin preproprotein CDS (336 nt). Translates to "
                       "preproinsulin; the mature hormone is produced by proteolytic "
                       "processing of the B and A chains.",
        "kind": "dna",
        "sequence": INSULIN_CDS,
    },
    {
        "id": "egfp",
        "name": "EGFP — coding sequence",
        "description": "Enhanced Green Fluorescent Protein CDS (720 nt, 239 aa). "
                       "The workhorse reporter protein of molecular biology.",
        "kind": "dna",
        "sequence": EGFP_CDS,
    },
    {
        "id": "egfp_frag",
        "name": "EGFP fragment (for alignment)",
        "description": "A 540 nt fragment of EGFP — use with the Alignment tool "
                       "against the full-length EGFP sequence.",
        "kind": "dna",
        "sequence": EGFP_TRUNCATED,
    },
]

SAMPLE_PROTEIN = (
    "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQVELG"
    "GGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN"
)

# A primer pair that amplifies a ~200 bp region of the EGFP CDS above.
# Reverse primer is written 5'->3' as it would be ordered (reverse-complement
# of its binding site).
SAMPLE_PRIMER_FWD = "ACGTAAACGGCCACAAGTTC"
SAMPLE_PRIMER_REV = "TTACTTGTACAGCTCGTCCA"

# Wild-type / mutant pair for the Mutation Analyzer (single base change in
# EGFP creating a missense substitution).
SAMPLE_WT = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTG"
SAMPLE_MUT = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCTCATCCTG"
