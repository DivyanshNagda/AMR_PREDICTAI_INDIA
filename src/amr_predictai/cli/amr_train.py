from __future__ import annotations

import argparse
import json

from amr_predictai.models.trainer import AMRModelTrainer, TrainingConfig
from amr_predictai.utils.io import ensure_dir


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Train AMR-PredictAI baseline models.")
    parser.add_argument("--metadata", required=True, help="Path to metadata CSV")
    parser.add_argument("--output-dir", required=True, help="Directory for trained model")
    parser.add_argument("--antibiotics", nargs="*", default=None)
    parser.add_argument("--card-features-csv", default=None)
    parser.add_argument("--kmer-size", type=int, default=7)
    parser.add_argument("--top-kmers", type=int, default=1200)
    parser.add_argument("--test-size", type=float, default=0.2)
    parser.add_argument("--random-state", type=int, default=42)
    parser.add_argument("--n-estimators", type=int, default=300)
    parser.add_argument("--max-depth", type=int, default=None)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    cfg = TrainingConfig(
        kmer_size=args.kmer_size,
        top_kmers=args.top_kmers,
        test_size=args.test_size,
        random_state=args.random_state,
        n_estimators=args.n_estimators,
        max_depth=args.max_depth,
    )
    trainer = AMRModelTrainer(cfg)
    artifacts, metrics = trainer.train(
        metadata_csv=args.metadata,
        antibiotic_columns=args.antibiotics,
        card_features_csv=args.card_features_csv,
    )

    out_dir = ensure_dir(args.output_dir)
    model_file = out_dir / "amr_model.joblib"
    metrics_file = out_dir / "train_metrics.json"
    trainer.save(artifacts, model_file)
    metrics_file.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print(f"Model saved: {model_file}")
    print(f"Metrics saved: {metrics_file}")
    print(json.dumps(metrics, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
