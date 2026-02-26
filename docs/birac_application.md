# BIRAC E-YUVA Fellowship Application Draft

## Project Title
AMR-PredictAI India: AI-Assisted Antimicrobial Resistance Prediction Platform

## Applicant Details
- Name: Divyansh Nagda
- Age: [Fill]
- School: [Fill]
- State: Rajasthan
- Email: [Fill]

## Problem Statement
Delayed antimicrobial susceptibility testing often leads to empirical therapy and increased AMR risk.

## Proposed Solution
Open-source genomic AMR prediction software that outputs probable resistance profile from bacterial FASTA input.

## Current Technical Status
- CLI pipeline implemented
- Optional CARD integration implemented
- Streamlit demo app implemented
- Automated release artifacts implemented

## Validation Status
- Current internal validation: attach latest
  - `output/<run>/06_evaluation/evaluation_report.json`
  - `output/<run>/06_evaluation/evaluation_summary.json`
  - `output/<run>/01_raw_genomes/metadata_quality_report.json` (or equivalent)
- External clinical validation: not yet completed
- Current labels are synthetic fallback labels where PATRIC AST was unavailable.

### Current Measured Snapshot (2026-02-26)
- Genomes used: 75
- Antibiotics with labels: 4
- Average holdout accuracy: 45.0%
- Best holdout accuracy: 53.3%
- Target accuracy 80% (small-run config): Not met

Use this section as evidence of transparent reporting. Do not replace with projected values.

## Innovation Points
- India-focused configurable data workflows
- Low-cost software-first architecture
- Open-source implementation for reproducibility

## Proposed Budget (Editable)
| Item | Cost (INR) |
|------|------------|
| Cloud/GPU + storage | 50,000 |
| Validation datasets / partner lab costs | 200,000 |
| Documentation and training | 50,000 |
| Travel and collaboration meetings | 100,000 |
| Contingency | 100,000 |

## Timeline (12 months)
- Month 1-3: Data curation + model refinement
- Month 4-6: External validation pilots
- Month 7-9: Product hardening + deployment
- Month 10-12: Reporting, publication, and handover

## Mandatory Attachments Checklist
- GitHub repository link
- Demo video
- Supervisor/mentor endorsement
- Parent/guardian consent (if required)
- Latest pipeline evaluation artifact
- Metadata quality report showing label coverage and dropped records

## Compliance Note
This tool is currently research-use software. It should not be presented as a standalone approved diagnostic.

## Evidence Binding Rule
- Use numbers only from generated artifacts, not target projections.
- Cite run date and config file used for each metric.
