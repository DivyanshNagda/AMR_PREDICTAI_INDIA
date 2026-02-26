# GitHub Release Checklist v0.4.0

## Evidence Policy
- [ ] Only measured metrics from generated artifacts are used.
- [ ] No clinical-approval claims are present.
- [ ] Research-use disclaimer is visible in README and docs.

## Code Quality
- [ ] `pytest -q` passes.
- [ ] `amr-pipeline --config config/pipeline_real_india_small.json` succeeds.
- [ ] `scripts/generate_evaluation_report.py` produces markdown + JSON.
- [ ] No hardcoded local absolute paths in committed configs/docs.

## Data Pipeline
- [ ] `scripts/collect_patric_india.py` runs for at least one genus.
- [ ] `scripts/collect_genomeindia.py` configured (optional) and produces metadata.csv.
- [ ] `scripts/collect_ncbi.py` produces `data/ncbi_india/genome_metadata.csv` (NCBI-only path).
- [ ] `scripts/curate_ast_from_literature.py` template created for manual labels.
- [ ] `scripts/build_real_metadata.py` outputs metadata + quality report.
- [ ] Quality report includes dropped-label and missing-sequence counts.

## Model + Evaluation
- [ ] `output/.../05_models/train_metrics.json` exists.
- [ ] `output/.../06_evaluation/evaluation_report.json` exists.
- [ ] Holdout + CV metrics present per antibiotic where feasible.
- [ ] AUROC missing values include explicit reason fields.

## Release Artifacts
- [ ] `07_release/release_notes.json`
- [ ] `07_release/amr_model.joblib`
- [ ] `07_release/train_metrics.json`
- [ ] `07_release/evaluation_report.json`
- [ ] `07_release/metadata_quality_report.json` (if prepare step used)

## Documentation
- [ ] README has real-data workflow commands.
- [ ] BIRAC doc points to generated evidence files.
- [ ] Hospital demo script references evidence-only claims.
- [ ] Paper draft references measured result sources.
