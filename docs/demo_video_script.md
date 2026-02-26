# Demo Video Script (5 Minutes, Evidence-Only)

## 0:00-0:30 - Intro
"This is AMR-PredictAI India, an open-source research workflow for genomic AMR prediction."

## 0:30-1:15 - Problem
"Conventional susceptibility workflows can take 48-120 hours. This prototype aims to provide earlier computational guidance from genome sequence input."

## 1:15-2:15 - Live Product Walkthrough
1. Open Streamlit app.
2. Upload a FASTA sample.
3. Run analysis.
4. Show predicted pathogen and antibiotic S/I/R outputs.

## 2:15-3:00 - Pipeline Reproducibility
Show commands:
1. `python scripts/build_real_metadata.py --input data/patric_india --output data/patric_india/metadata_real_small.csv`
2. `amr-pipeline --config config/pipeline_real_india_small.json`
3. `python scripts/generate_evaluation_report.py --metrics output/real_india_small/05_models/train_metrics.json --evaluation output/real_india_small/06_evaluation/evaluation_report.json --out-dir output/real_india_small/06_evaluation`

## 3:00-4:00 - Measured Results (Only)
Read directly from `output/real_india_small/06_evaluation/evaluation_summary.json`:
1. Genomes used
2. Antibiotics evaluated
3. Average holdout accuracy
4. Best and lowest antibiotic accuracy

## 4:00-4:40 - Limitations
1. External clinical validation is pending.
2. Dataset coverage is limited.
3. This is not an approved standalone diagnostic.

## 4:40-5:00 - Close
"We are seeking hospital and research partners for external validation and dataset expansion."
