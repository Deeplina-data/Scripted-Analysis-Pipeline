
# Scripted Analysis Pipeline

## Project Overview

An automated bioinformatics pipeline for analyzing
Human Hemoglobin Subunit Beta (HBB) protein sequences
using BLASTp results.

## Dataset

- Protein: Human Hemoglobin Subunit Beta
- UniProt ID: P68871
- Sequence length: 147 amino acids
- Analysis: BLASTp protein similarity analysis

## Technologies

- Python
- Biopython
- Pandas
- Matplotlib

## Pipeline Workflow

1. FASTA sequence processing
2. BLAST result loading
3. Data cleaning
4. Significant hit filtering
5. Top protein hit selection
6. Protein annotation summary
7. Amino acid composition analysis
8. Data visualization
9. Biological interpretation

## How to Run

Install dependencies:

pip install -r requirements.txt

Run the pipeline:

python scripts/pipeline.py

## Input Files

- data/query_sequence.fasta
- data/blast_results.csv

## Output

All generated CSV files, graphs and the
biological interpretation report are saved
in the results directory.

## Reproducibility

The pipeline uses configurable parameters
and automatically generates its analysis outputs.
