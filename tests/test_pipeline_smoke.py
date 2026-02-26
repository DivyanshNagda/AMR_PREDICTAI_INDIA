from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from amr_predictai.pipeline import AutomatedPipeline


def _write_fasta(path: Path, header: str, sequence: str) -> None:
    path.write_text(f">{header}\n{sequence}\n", encoding="utf-8")


def test_pipeline_end_to_end_smoke(tmp_path: Path) -> None:
    seq_dir = tmp_path / "seqs"
    seq_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for i in range(20):
        gid = f"p{i:03d}"
        organism = "Escherichia coli" if i < 10 else "Klebsiella pneumoniae"
        seq = ("AAAAAACCCCCGGGGG" * 40)[:900] if i < 10 else ("CCCCCCAAAAATTTTT" * 40)[:900]
        fasta = seq_dir / f"{gid}.fasta"
        _write_fasta(fasta, gid, seq)
        rows.append(
            {
                "genome_id": gid,
                "organism": organism,
                "sequence_file": str(Path("seqs") / fasta.name),
                "ab_amoxicillin": "R" if i % 2 == 0 else "S",
                "ab_meropenem": "S" if i % 3 else "R",
            }
        )

    metadata = pd.DataFrame(rows)
    metadata_path = tmp_path / "metadata.csv"
    metadata.to_csv(metadata_path, index=False)

    config = {
        "version": "test",
        "output_dir": str(tmp_path / "out"),
        "data": {"metadata_csv": str(metadata_path)},
        "download": {"enabled": False},
        "kmer": {"enabled": True, "k": 5, "top_n": 80},
        "card": {"enabled": False},
        "training": {
            "enabled": True,
            "kmer_size": 5,
            "top_kmers": 80,
            "test_size": 0.25,
            "n_estimators": 50,
            "antibiotics": ["amoxicillin", "meropenem"],
        },
        "evaluation": {"enabled": True, "target_accuracy": 0.5},
    }
    cfg_path = tmp_path / "pipeline.json"
    cfg_path.write_text(json.dumps(config, indent=2), encoding="utf-8")

    pipeline = AutomatedPipeline(cfg_path)
    pipeline.run()

    release_dir = tmp_path / "out" / "07_release"
    assert (release_dir / "amr_model.joblib").exists()
    assert (release_dir / "train_metrics.json").exists()
    assert (release_dir / "evaluation_report.json").exists()
