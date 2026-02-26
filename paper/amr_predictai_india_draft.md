# AMR-PredictAI India: An Open-Source Machine Learning Platform for Antimicrobial Resistance Prediction in Indian Bacterial Pathogens

**Authors:** Divyansh Nagda, [Mentor Name]

## Abstract

**Background:** Antimicrobial resistance (AMR) remains a major public-health challenge. Slow susceptibility testing can delay targeted antibiotic therapy.

**Objective:** Build and evaluate an open-source AMR prediction platform using bacterial genomic sequences with India-focused data.

**Methods:** Genome sequences and AMR labels were curated from public repositories. k-mer features and optional CARD gene features were used to train per-antibiotic classifiers. Performance was measured on holdout and/or cross-validation datasets.
Current run labels include synthetic fallback annotations when real AST endpoints were unavailable.

**Results:** Current internal run (timestamp: 2026-02-26) produced:
- `output/<run>/06_evaluation/evaluation_report.json`
- `output/<run>/06_evaluation/evaluation_summary.json`
- `output/<run>/01_raw_genomes/metadata_quality_report.json`

Measured values in current run:
- Genomes: 75
- Antibiotics with usable labels: 4
- Average holdout accuracy: 45.0%
- Best holdout antibiotic accuracy: 53.3%

**Conclusion:** AMR-PredictAI India provides a reproducible software workflow for rapid AMR inference and can support further clinical validation studies.

**Keywords:** AMR, machine learning, bacterial genomics, India, ESKAPE

## 1. Introduction

AMR drives treatment failure, prolonged hospitalization, and increased mortality. Current susceptibility workflows can take 48-120 hours depending on organism and method.

## 2. Methods

### 2.1 Data Collection
- NCBI / BV-BRC(PATRIC) sources
- India-focused filtering where metadata permits
- Genome FASTA + curated antibiotic susceptibility labels

### 2.2 Feature Extraction
- k-mer vectors (configurable `k`)
- CARD gene presence matrix via BLAST (optional)

### 2.3 Modeling
- RandomForest baseline
- One model per antibiotic (`S/I/R`)
- Holdout split and evaluation report export

## 3. Results

Fill with measured outputs only.

| Antibiotic | Accuracy | Precision | Recall | F1 |
|------------|----------|-----------|--------|----|
| ab_amoxicillin | 53.3% | 0.458 | 0.478 | 0.489 |
| ab_ciprofloxacin | 40.0% | 0.347 | 0.400 | 0.371 |
| ab_meropenem | 33.3% | 0.333 | 0.333 | 0.312 |
| ab_imipenem | 53.3% | 0.533 | 0.533 | 0.533 |

## 4. Discussion

Discuss dataset representativeness, class imbalance, synthetic label limitations, and external validation requirements.

## 5. Conclusion

AMR-PredictAI India demonstrates a practical open-source pipeline for genomic AMR prediction. Current metrics show the need for better real labeled data before clinical-grade performance can be claimed. Clinical deployment requires prospective validation and regulatory pathways.

## Data Availability

Update with repository URL and release tag. Include config used (for example `config/pipeline_real_india.json`) and run timestamp.

## Funding

Self-funded / Fellowship-supported (update before submission).

## References

Add 15-20 references from curated AMR literature review.

## Reporting Guardrail

Do not report projected or aspirational metrics as measured outcomes.
