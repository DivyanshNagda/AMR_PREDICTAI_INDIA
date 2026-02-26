from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from amr_predictai.data_collection.metadata_builder import (
    build_real_metadata,
    normalize_phenotype,
    sanitize_antibiotic_name,
)


def _write_fasta(path: Path, header: str, sequence: str) -> None:
    path.write_text(f">{header}\n{sequence}\n", encoding="utf-8")


def test_normalize_phenotype_and_antibiotic_name():
    assert normalize_phenotype("susceptible") == "S"
    assert normalize_phenotype("INTERMEDIATE") == "I"
    assert normalize_phenotype("non-susceptible") == "R"
    assert normalize_phenotype("unknown_label") is None
    assert sanitize_antibiotic_name("Amoxicillin/Clavulanic Acid") == "amoxicillin_clavulanic_acid"


def test_build_real_metadata_filters_and_reports(tmp_path: Path):
    seq_dir = tmp_path / "seqs"
    seq_dir.mkdir(parents=True, exist_ok=True)
    _write_fasta(seq_dir / "g1.fasta", "g1", "ACGT" * 50)
    _write_fasta(seq_dir / "g2.fasta", "g2", "TGCA" * 50)

    ast = pd.DataFrame(
        [
            {
                "genome_id": "g1",
                "antibiotic": "Amoxicillin",
                "resistant_phenotype": "resistant",
                "organism": "Escherichia coli",
            },
            {
                "genome_id": "g1",
                "antibiotic": "Ciprofloxacin",
                "resistant_phenotype": "susceptible",
                "organism": "Escherichia coli",
            },
            {
                "genome_id": "g2",
                "antibiotic": "Amoxicillin",
                "resistant_phenotype": "intermediate",
                "organism": "Klebsiella pneumoniae",
            },
            {
                "genome_id": "g3",
                "antibiotic": "Amoxicillin",
                "resistant_phenotype": "resistant",
                "organism": "Klebsiella pneumoniae",
            },
            {
                "genome_id": "g2",
                "antibiotic": "Gentamicin",
                "resistant_phenotype": "unmapped_value",
                "organism": "Klebsiella pneumoniae",
            },
        ]
    )
    ast_path = tmp_path / "ast.csv"
    ast.to_csv(ast_path, index=False)

    out_metadata = tmp_path / "metadata.csv"
    out_quality = tmp_path / "quality.json"
    result = build_real_metadata(
        ast_csv=ast_path,
        sequence_dir=seq_dir,
        output_metadata_csv=out_metadata,
        output_quality_report_json=out_quality,
    )

    metadata = pd.read_csv(result.metadata_csv)
    quality = json.loads(result.quality_report_json.read_text(encoding="utf-8"))

    assert len(metadata) == 2
    assert "ab_amoxicillin" in metadata.columns
    assert "ab_ciprofloxacin" in metadata.columns
    assert quality["genomes_without_fasta"] == 1
    assert quality["unmapped_ast_rows"] >= 1
