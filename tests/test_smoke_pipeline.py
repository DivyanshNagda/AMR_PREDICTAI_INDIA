from pathlib import Path

from amr_predictai.models.predictor import AMRPredictor
from amr_predictai.models.trainer import AMRModelTrainer, TrainingConfig


def _write_fasta(path: Path, header: str, sequence: str) -> None:
    path.write_text(f">{header}\n{sequence}\n", encoding="utf-8")


def test_training_and_prediction_smoke(tmp_path: Path):
    seq_dir = tmp_path / "seqs"
    seq_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for i in range(12):
        gid = f"g{i:03d}"
        org = "Escherichia coli" if i < 6 else "Klebsiella pneumoniae"
        base = "AAAAAAA" if i < 6 else "CCCCCCC"
        seq = (base * 80)[:520]
        fasta = seq_dir / f"{gid}.fasta"
        _write_fasta(fasta, gid, seq)
        rows.append(
            {
                "genome_id": gid,
                "organism": org,
                "sequence_file": str(Path("seqs") / fasta.name),
                "ab_amoxicillin": "R" if i % 2 == 0 else "S",
            }
        )

    metadata_file = tmp_path / "metadata.csv"
    import pandas as pd

    pd.DataFrame(rows).to_csv(metadata_file, index=False)

    trainer = AMRModelTrainer(
        TrainingConfig(kmer_size=5, top_kmers=60, test_size=0.25, random_state=7)
    )
    artifacts, _metrics = trainer.train(metadata_file, ["ab_amoxicillin"])
    model_path = tmp_path / "amr_model.joblib"
    trainer.save(artifacts, model_path)

    predictor = AMRPredictor(model_path)
    result = predictor.predict_fasta(seq_dir / "g000.fasta")
    assert "pathogen" in result
    assert "antibiotic_predictions" in result
    assert "ab_amoxicillin" in result["antibiotic_predictions"]

