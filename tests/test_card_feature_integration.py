from pathlib import Path

import pandas as pd

from amr_predictai.models.predictor import AMRPredictor
from amr_predictai.models.trainer import AMRModelTrainer, TrainingConfig


def _write_fasta(path: Path, header: str, sequence: str) -> None:
    path.write_text(f">{header}\n{sequence}\n", encoding="utf-8")


def test_train_with_card_features_smoke(tmp_path: Path):
    seq_dir = tmp_path / "seqs"
    seq_dir.mkdir(parents=True, exist_ok=True)

    metadata_rows = []
    card_rows = []
    for i in range(10):
        gid = f"c{i:03d}"
        org = "Escherichia coli" if i < 5 else "Klebsiella pneumoniae"
        seq = ("AAAAAACCCCCG" * 70)[:700] if i < 5 else ("CCCCCCAAAAAT" * 70)[:700]
        fasta = seq_dir / f"{gid}.fasta"
        _write_fasta(fasta, gid, seq)
        metadata_rows.append(
            {
                "genome_id": gid,
                "organism": org,
                "sequence_file": str(Path("seqs") / fasta.name),
                "ab_amoxicillin": "R" if i % 2 == 0 else "S",
            }
        )
        card_rows.append({"genome_id": gid, "gene_A": 1 if i % 2 == 0 else 0})

    metadata_path = tmp_path / "metadata.csv"
    card_path = tmp_path / "card.csv"
    pd.DataFrame(metadata_rows).to_csv(metadata_path, index=False)
    pd.DataFrame(card_rows).to_csv(card_path, index=False)

    trainer = AMRModelTrainer(
        TrainingConfig(kmer_size=5, top_kmers=100, test_size=0.3, random_state=21)
    )
    artifacts, metrics = trainer.train(
        metadata_csv=metadata_path,
        antibiotic_columns=["ab_amoxicillin"],
        card_features_csv=card_path,
    )
    assert metrics["num_card_genes"] == 1

    model_path = tmp_path / "amr_model.joblib"
    trainer.save(artifacts, model_path)

    predictor = AMRPredictor(model_path)
    result = predictor.predict_fasta(
        seq_dir / "c000.fasta",
        mode="comprehensive",
        card_gene_presence={"gene_A": 1},
    )
    assert result["used_card_gene_features"] is True
    assert "ab_amoxicillin" in result["antibiotic_predictions"]
