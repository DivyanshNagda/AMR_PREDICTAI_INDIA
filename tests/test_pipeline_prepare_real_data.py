from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from amr_predictai.pipeline import AutomatedPipeline


def _write_fasta(path: Path, header: str, sequence: str) -> None:
    path.write_text(f">{header}\n{sequence}\n", encoding="utf-8")


def test_pipeline_prepare_real_data_smoke(tmp_path: Path):
    data_dir = tmp_path / "patric"
    seq_dir = data_dir / "sequences"
    seq_dir.mkdir(parents=True, exist_ok=True)
    _write_fasta(seq_dir / "p001.fasta", "p001", "ACGT" * 120)
    _write_fasta(seq_dir / "p002.fasta", "p002", "TGCA" * 120)

    ast = pd.DataFrame(
        [
            {"genome_id": "p001", "antibiotic": "amoxicillin", "resistant_phenotype": "R", "organism": "Escherichia coli"},
            {"genome_id": "p001", "antibiotic": "ciprofloxacin", "resistant_phenotype": "S", "organism": "Escherichia coli"},
            {"genome_id": "p002", "antibiotic": "amoxicillin", "resistant_phenotype": "S", "organism": "Klebsiella pneumoniae"},
            {"genome_id": "p002", "antibiotic": "ciprofloxacin", "resistant_phenotype": "R", "organism": "Klebsiella pneumoniae"},
            {"genome_id": "p003", "antibiotic": "amoxicillin", "resistant_phenotype": "R", "organism": "Klebsiella pneumoniae"},
        ]
    )
    ast_path = data_dir / "combined_ast_data.csv"
    data_dir.mkdir(parents=True, exist_ok=True)
    ast.to_csv(ast_path, index=False)

    cfg = {
        "version": "test-prepare",
        "output_dir": str(tmp_path / "out"),
        "download": {"enabled": False},
        "prepare_real_data": {
            "enabled": True,
            "ast_csv": str(ast_path),
            "sequence_dir": str(seq_dir),
            "output_metadata_csv": str(data_dir / "metadata_real.csv"),
            "output_quality_report_json": str(data_dir / "quality.json"),
            "force": True,
        },
        "kmer": {"enabled": True, "k": 5, "top_n": 80},
        "card": {"enabled": False},
        "training": {
            "enabled": True,
            "kmer_size": 5,
            "top_kmers": 80,
            "n_estimators": 50,
            "test_size": 0.25,
            "antibiotics": ["amoxicillin", "ciprofloxacin"],
            "min_samples_per_antibiotic": 2
        },
        "evaluation": {"enabled": True, "target_accuracy": 0.5, "cross_validation": 2},
    }
    cfg_path = tmp_path / "pipeline_prepare.json"
    cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")

    pipeline = AutomatedPipeline(cfg_path)
    pipeline.run()

    release_dir = tmp_path / "out" / "07_release"
    assert (release_dir / "amr_model.joblib").exists()
    assert (release_dir / "metadata_quality_report.json").exists()
    eval_report = json.loads((release_dir / "evaluation_report.json").read_text(encoding="utf-8"))
    assert "holdout_metrics" in eval_report
    assert "cv_metrics" in eval_report
    assert "label_coverage" in eval_report


def test_pipeline_prepare_real_data_missing_seq_dir_error(tmp_path: Path):
    ast = pd.DataFrame(
        [
            {"genome_id": "p001", "antibiotic": "amoxicillin", "resistant_phenotype": "R"},
        ]
    )
    ast_path = tmp_path / "ast.csv"
    ast.to_csv(ast_path, index=False)

    cfg = {
        "version": "test-missing-seq",
        "output_dir": str(tmp_path / "out"),
        "prepare_real_data": {
            "enabled": True,
            "ast_csv": str(ast_path),
            "sequence_dir": str(tmp_path / "does_not_exist"),
            "output_metadata_csv": str(tmp_path / "metadata.csv"),
            "output_quality_report_json": str(tmp_path / "quality.json"),
            "force": True,
        },
        "training": {"enabled": False},
        "evaluation": {"enabled": False},
    }
    cfg_path = tmp_path / "pipeline_missing_seq.json"
    cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")

    with pytest.raises(FileNotFoundError, match="Sequence directory"):
        AutomatedPipeline(cfg_path).run()
