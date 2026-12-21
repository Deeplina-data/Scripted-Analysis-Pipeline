
import os
from pathlib import Path
BASE_DIR = Path(__file__).resolve().parent.parent
import pandas as pd
import matplotlib.pyplot as plt

from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# =====================================
# 1. PIPELINE PARAMETERS
# =====================================

INPUT_FASTA = str(BASE_DIR / "data" / "query_sequence.fasta")
INPUT_BLAST = str(BASE_DIR / "data" / "blast_results.csv")
OUTPUT_DIR = str(BASE_DIR / "results")

IDENTITY_THRESHOLD = 30
EVALUE_THRESHOLD = 0.001
TOP_HITS = 10

os.makedirs(OUTPUT_DIR, exist_ok=True)

print("\nHUMAN HBB ANALYSIS PIPELINE")
print("==========================")

# =====================================
# 2. FASTA PROCESSING
# =====================================

records = list(SeqIO.parse(INPUT_FASTA, "fasta"))

if not records:
    raise ValueError("No FASTA sequence found.")

protein_sequence = str(records[0].seq)
protein_analysis = ProteinAnalysis(protein_sequence)

print("Protein:", records[0].id)
print("Sequence length:", len(protein_sequence))

# =====================================
# 3. BLAST DATA LOADING
# =====================================

columns = [
    "query_id", "subject_id", "percent_identity",
    "alignment_length", "mismatches", "gap_openings",
    "query_start", "query_end", "subject_start",
    "subject_end", "evalue", "bit_score",
    "query_coverage"
]

blast_df = pd.read_csv(INPUT_BLAST, header=None)

if blast_df.shape[1] != 13:
    raise ValueError("BLAST file must contain 13 columns.")

blast_df.columns = columns

# =====================================
# 4. DATA CLEANING
# =====================================

numeric_cols = columns[2:]

for col in numeric_cols:
    blast_df[col] = pd.to_numeric(
        blast_df[col], errors="coerce"
    )

blast_df = blast_df.dropna(
    subset=["subject_id", "percent_identity",
            "evalue", "bit_score"]
)

blast_df = blast_df.drop_duplicates(
    subset=["subject_id"]
)

blast_df = blast_df.sort_values(
    "bit_score", ascending=False
)

blast_df.to_csv(
    f"{OUTPUT_DIR}/cleaned_blast_results.csv",
    index=False
)

# =====================================
# 5. SIGNIFICANT HIT FILTERING
# =====================================

significant = blast_df[
    (blast_df["percent_identity"] >= IDENTITY_THRESHOLD) &
    (blast_df["evalue"] <= EVALUE_THRESHOLD)
].copy()

significant.to_csv(
    f"{OUTPUT_DIR}/significant_blast_hits.csv",
    index=False
)

# =====================================
# 6. TOP HIT SELECTION
# =====================================

top_hits = significant.head(TOP_HITS).copy()

top_hits.to_csv(
    f"{OUTPUT_DIR}/top_blast_hits.csv",
    index=False
)

# =====================================
# 7. PROTEIN ANNOTATION
# =====================================

annotation = top_hits[
    ["subject_id", "percent_identity",
     "alignment_length", "evalue",
     "bit_score", "query_coverage"]
].copy()

annotation.insert(0, "query_protein", "Human HBB")
annotation.insert(1, "query_uniprot_id", "P68871")

annotation.to_csv(
    f"{OUTPUT_DIR}/protein_annotation_summary.csv",
    index=False
)

# =====================================
# 8. AMINO ACID COMPOSITION
# =====================================

aa_counts = protein_analysis.count_amino_acids()

composition_df = pd.DataFrame([
    {
        "Amino_Acid": aa,
        "Count": count,
        "Percentage": count / len(protein_sequence) * 100
    }
    for aa, count in aa_counts.items()
])

composition_df.to_csv(
    f"{OUTPUT_DIR}/amino_acid_composition.csv",
    index=False
)

print("Molecular weight:", protein_analysis.molecular_weight())
print("Isoelectric point:", protein_analysis.isoelectric_point())

# =====================================
# 9. VISUALIZATION
# =====================================

if not top_hits.empty:

    for column, filename, ylabel in [
        ("percent_identity", "protein_identity_comparison.png", "Identity (%)"),
        ("bit_score", "blast_score_comparison.png", "Bit Score")
    ]:

        plt.figure(figsize=(12, 6))

        plt.bar(
            top_hits["subject_id"].astype(str),
            top_hits[column]
        )

        plt.xlabel("Protein Accession")
        plt.ylabel(ylabel)
        plt.title("Human HBB - BLASTp Comparison")
        plt.xticks(rotation=45, ha="right")
        plt.tight_layout()

        plt.savefig(f"{OUTPUT_DIR}/{filename}", dpi=300)
        plt.close()

    # =====================================
    # 10. BIOLOGICAL INTERPRETATION
    # =====================================

    best = top_hits.iloc[0]

    report = f"""
HUMAN HBB BIOINFORMATICS REPORT

Query: Human Hemoglobin Subunit Beta
UniProt ID: P68871
Sequence length: {len(protein_sequence)}

Total cleaned matches: {len(blast_df)}
Significant matches: {len(significant)}
Top matches selected: {len(top_hits)}

Best matching accession: {best['subject_id']}
Percentage identity: {best['percent_identity']}%
E-value: {best['evalue']}
Bit score: {best['bit_score']}

Interpretation:
The BLASTp analysis identified protein sequences
similar to the human HBB query. Sequence similarity
may suggest evolutionary or functional relatedness,
but does not independently establish identical function.
"""

    with open(
        f"{OUTPUT_DIR}/biological_interpretation.txt", "w"
    ) as file:
        file.write(report)

else:
    print("No significant hits found.")

print("\nPIPELINE COMPLETED SUCCESSFULLY!")

for filename in sorted(os.listdir(OUTPUT_DIR)):
    print("-", filename)
