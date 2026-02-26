# BIRAC E-YUVA Field-by-Field Guide (Evidence-Only)

## 1. Project Title
`AMR-PredictAI India: Open-Source Genomic AMR Prediction Workflow`

## 2. Problem Statement
Focus on:
- Delay in susceptibility insights
- Cost and accessibility barriers
- Need for reproducible low-cost software workflows

Do not claim clinical replacement.

## 3. Innovation Description
Use concrete implemented points:
- Resilient data collection (retry + fallback)
- Strict AST normalization pipeline
- Reproducible training + evaluation artifacts
- Open-source CLI + Streamlit interface

## 4. Current Stage
Use measured evidence:
- Include latest `evaluation_summary.json`
- Include `metadata_quality_report.json`
- Mention current performance candidly (target not yet met)

## 5. Technical Approach
Reference:
- `scripts/collect_patric_india_resilient.py`
- `scripts/build_real_metadata.py`
- `amr-pipeline --config ...`
- `scripts/generate_evaluation_report.py`

## 6. Validation
Required attachments:
- Evaluation report markdown
- Evaluation summary JSON
- Metadata quality report

## 7. Budget
Keep validation-heavy line items:
- Data curation and partner-lab validation
- Compute/storage
- Documentation/training
- Travel/collaboration

## 8. Outcomes
Phrase as milestones, not guarantees:
- Expand labeled genomes
- Improve antibiotic coverage
- External validation with partner hospitals

## 9. Compliance Statement (Use as-is)
`This software is a research-use decision-support prototype. It is not a standalone approved diagnostic and requires external clinical validation.`
