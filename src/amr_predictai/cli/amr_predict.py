from __future__ import annotations

import argparse
import json
from pathlib import Path

from amr_predictai.models.predictor import AMRPredictor
from amr_predictai.reporting.generator import (
    prediction_to_text_report,
    save_json,
    save_text_report,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Predict AMR profile from FASTA.")
    parser.add_argument("--model", required=True, help="Path to trained model joblib")
    parser.add_argument("--input", required=True, help="Path to FASTA file")
    parser.add_argument("--mode", default="quick", choices=["quick", "comprehensive"])
    parser.add_argument("--card-genes-json", default=None)
    parser.add_argument("--output-json", default=None)
    parser.add_argument("--output-report", default=None)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    predictor = AMRPredictor(args.model)
    card_genes = None
    if args.card_genes_json:
        card_genes = json.loads(Path(args.card_genes_json).read_text(encoding="utf-8"))

    prediction = predictor.predict_fasta(
        args.input,
        card_gene_presence=card_genes,
        mode=args.mode,
    )
    report = prediction_to_text_report(prediction)

    print(json.dumps(prediction, indent=2))
    print()
    print(report)

    if args.output_json:
        save_json(prediction, args.output_json)
        print(f"Saved JSON: {args.output_json}")
    if args.output_report:
        save_text_report(report, args.output_report)
        print(f"Saved report: {args.output_report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
