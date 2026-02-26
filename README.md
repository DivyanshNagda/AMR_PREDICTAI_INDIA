# AMR-PredictAI India

Open-source AMR prediction baseline for bacterial FASTA sequences, with optional CARD gene feature integration.

## Safety

Research and education use only. Not validated as a standalone clinical diagnostic.

## Phase-4 capabilities

- k-mer based pathogen + AMR prediction (`S`, `I`, `R`)
- optional CARD gene presence features (BLAST+)
- India-focused data downloaders (NCBI + PATRIC/BV-BRC API)
- real-data metadata builder with strict S/I/R normalization
- holdout + 5-fold CV evaluation metrics per antibiotic
- Streamlit web interface
- package CLI entrypoints: `amr-train`, `amr-predict`, `amr-pipeline`

## Install

```bash
python -m pip install -r requirements.txt
python -m pip install -e .
```

Optional for CARD gene extraction:

1. Install NCBI BLAST+ (`blastn`, `makeblastdb`) and add to `PATH`
2. Download CARD data with `download_card_database(...)` from `gene_extractor.py`

## Quick demo

```bash
python scripts/generate_demo_data.py --output-dir data/demo --samples-per-organism 40
python app/cli/amr_train.py --metadata data/demo/metadata.csv --output-dir models/trained
python app/cli/amr_predict.py --model models/trained/amr_model.joblib --input data/demo/sequences/sample_0001.fasta --output-json models/evaluation/sample_prediction.json --output-report models/evaluation/sample_report.txt
```

## Train with CARD feature matrix

`card_features.csv` format:

- `genome_id`
- one column per CARD gene (`0/1`)

```bash
python app/cli/amr_train.py --metadata data/demo/metadata.csv --card-features-csv data/processed/card_features.csv --output-dir models/trained
```

## Streamlit app

```bash
streamlit run app/web/app.py
```

Default URL: `http://localhost:8501`

## Automated Pipeline

```bash
amr-pipeline --config config/pipeline_india.json
```

Real-data config:

```bash
amr-pipeline --config config/pipeline_real_india.json
```

NCBI-only config (manual AST required):

```bash
amr-pipeline --config config/pipeline_real_india_ncbi.json
```

Auto multi-source config (GenomeIndia + NCBI + PATRIC):

```bash
amr-pipeline --config config/pipeline_real_india_auto.json
```

Small-run real-data config (20-50 genome style validation):

```bash
amr-pipeline --config config/pipeline_real_india_small.json
```

If you prefer module mode without installation:

```bash
PYTHONPATH=src python -m amr_predictai.pipeline --config config/pipeline_india.json
```

Pipeline outputs:
- feature matrices
- trained model + metrics
- evaluation report
- release artifacts

## Real Data Workflow

1. Collect PATRIC India data:

```bash
python scripts/collect_patric_india.py --genera Escherichia Klebsiella --country India --limit 25 --output-dir data/patric_india --fetch-sequences
```

Resilient mode (retries + NCBI sequence fallback):

```bash
python scripts/collect_patric_india_resilient.py --genera Escherichia Klebsiella --country India --limit 25 --output-dir data/patric_india --fetch-sequences --retries 4 --retry-backoff-seconds 2 --ncbi-email your.email@example.com --ncbi-limit 20
```

Notes:
- When PATRIC is down, fallback can still collect sequences via NCBI.
- NCBI fallback typically does not provide structured AST labels, so model training still requires AST rows from PATRIC or another labeled source.

NCBI-only path (no AST from NCBI; manual curation required):

```bash
python scripts/collect_ncbi.py --email your.email@example.com --country any --limit 35 --output-dir data/ncbi_india
```

GenomeIndia optional (requires account; schema varies):

```bash
setx GENOMEINDIA_USER "your_user"
setx GENOMEINDIA_PASS "your_pass"
python scripts/collect_genomeindia.py --config config/genomeindia_config.example.json
```

Note: GenomeIndia portal endpoints and CSV schema may change. Update the config to match your account export.

2. Build canonical training metadata:

```bash
python scripts/build_real_metadata.py --ast data/patric_india/combined_ast_data.csv --seq-dir data/patric_india/sequences --out data/patric_india/metadata_real.csv
```

Shortcut (input folder mode):

```bash
python scripts/build_real_metadata.py --input data/patric_india --output data/patric_india/metadata_real.csv
```

3. Run pipeline:

```bash
amr-pipeline --config config/pipeline_real_india_small.json
```

4. Generate application-friendly report:

```bash
python scripts/generate_evaluation_report.py --metrics output/real_india_small/05_models/train_metrics.json --evaluation output/real_india_small/06_evaluation/evaluation_report.json --out-dir output/real_india_small/06_evaluation
```

Manual AST curation (NCBI-only path):

```bash
python scripts/curate_ast_from_literature.py --metadata data/ncbi_india/genome_metadata.csv --out-dir data/manual_ast_curation --format both --max-genomes 100
```

If you fill `template_wide.csv`, convert it before running the pipeline:

```bash
python scripts/curate_ast_from_literature.py --convert-wide data/manual_ast_curation/curated_wide.csv --converted-out data/manual_ast_curation/curated_long.csv
```

## Evidence Policy

- Report only measured metrics generated by artifacts.
- Do not present target/projection values as measured outcomes.
- This software is research-use only, not a standalone approved diagnostic.

## Latest Measured Run (2026-02-26)

Source artifacts:
- `output/real_india_small/06_evaluation/evaluation_report.json`
- `output/real_india_small/06_evaluation/evaluation_summary.json`
- `data/patric_india/metadata_quality_report_small.json`

Measured values:
- Genomes in metadata: `75`
- Antibiotics evaluated (with labels): `4`
- Average holdout accuracy: `45.0%`
- Best holdout accuracy: `53.3%` (`ab_amoxicillin`, `ab_imipenem`)
- Target met (`0.80`): `false`

Interpretation:
- This run is a pipeline validation run only.
- Labels in this run are from `synthetic_fallback_from_demo`, not hospital AST.
- Performance indicates representative real labeled data is still required.

## Latest NCBI Bootstrap Fastcomplete Run (2026-02-26)

Source artifacts:
- `output/real_india_ncbi_bootstrap_fastcomplete/06_evaluation/evaluation_report.json`
- `output/real_india_ncbi_bootstrap_fastcomplete/06_evaluation/evaluation_summary.json`
- `output/real_india_ncbi_bootstrap_fastcomplete/01_raw_genomes/metadata_quality_report.json`

Measured values:
- NCBI genomes downloaded: `210`
- Genomes used in this run: `40`
- Antibiotics evaluated: `4`
- Average holdout accuracy: `46.875%`
- Best holdout accuracy: `62.5%` (`ab_meropenem`)
- Target met (`0.75`): `false`

Interpretation:
- This run is end-to-end operational proof on bootstrap heuristic labels.
- These labels are not clinical AST and should not be used for efficacy claims.

## Metadata format

Training metadata CSV requires:

- `genome_id`
- `organism`
- `sequence_file` (relative to metadata file or absolute path)
- antibiotic columns prefixed `ab_` with values in `S`, `I`, `R`

Example:

```csv
genome_id,organism,sequence_file,ab_amoxicillin,ab_ciprofloxacin,ab_meropenem
g001,Escherichia coli,sequences/g001.fasta,R,R,S
g002,Klebsiella pneumoniae,sequences/g002.fasta,R,S,S
```

## Key modules

- `src/amr_predictai/feature_extraction/gene_extractor.py`
- `src/amr_predictai/data_collection/ncbi_downloader.py`
- `src/amr_predictai/data_collection/patric_downloader.py`
- `src/amr_predictai/models/trainer.py`
- `src/amr_predictai/models/predictor.py`
- `app/web/app.py`
