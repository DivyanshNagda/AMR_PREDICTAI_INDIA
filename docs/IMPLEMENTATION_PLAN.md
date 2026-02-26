# Implementation Plan (MVP -> v1)

## Stage 1 (Complete in this repo)

- Sequence parser (FASTA)
- k-mer feature extractor
- RandomForest pathogen and antibiotic classifiers
- Training and prediction CLI
- JSON/text reporting

## Stage 2 (Next sprint)

- CARD alignment-based gene features
- SNP features for key resistance loci
- Probability calibration and threshold tuning
- Better evaluation metrics (macro F1, AUROC per antibiotic)

## Stage 3 (Pilot)

- Streamlit upload + dashboard
- Batch prediction mode
- PDF report export
- Versioned model registry and reproducibility metadata
