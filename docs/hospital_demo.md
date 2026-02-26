# Hospital Demo Script (10 Minutes)

## 1. Setup (Before Demo)
- Laptop with `streamlit run app/web/app.py`
- Pre-loaded sample FASTA files
- One printed example report
- Internet optional (required only for download steps)

## 2. Demo Flow

### Minute 1-2: Clinical Problem
Explain delay in culture-based susceptibility and impact on early treatment choices.

### Minute 3-4: Product Walkthrough
- Upload FASTA
- Select `quick` mode (or `comprehensive` if CARD + BLAST is configured)
- Run analysis

### Minute 5-7: Output Interpretation
- Predicted pathogen with confidence
- Antibiotic `R/I/S` predictions
- Sensitive options list
- Show measured model metrics from latest `output/real_india_small/06_evaluation/evaluation_summary.json`
  - Current internal snapshot (2026-02-26): 75 genomes, 4 antibiotics, 45.0% average holdout accuracy

### Minute 8-9: Operational Fit
- Local deployment possible on standard workstation
- JSON/text report export
- Open-source codebase for auditability

### Minute 10: Limitations and Next Step
- Research-use status
- Need parallel wet-lab validation before routine clinical use
- Current internal benchmark may include synthetic fallback labels if real AST endpoints are down
- Invite partner site for validation pilot

## Expected Questions

**Q: Is this clinically approved?**  
A: Not yet. It is a research tool and requires formal validation and approvals.

**Q: What is accuracy?**  
A: Share only measured results from latest evaluation artifacts, with dataset and run date.

**Q: What is required to run it?**  
A: Python environment, trained model, and FASTA input. CARD mode additionally requires BLAST+ and CARD DB.

## Compliance Disclaimer to Speak Verbatim
"This is a research-use decision-support prototype. It is not a standalone approved diagnostic and needs external clinical validation."
