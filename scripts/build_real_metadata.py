from __future__ import annotations

import argparse
import json
from pathlib import Path

from amr_predictai.data_collection.metadata_builder import build_real_metadata


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build canonical training metadata from real AST + FASTA data."
    )
    parser.add_argument(
        "--input",
        default=None,
        help=(
            "Optional input directory containing combined_ast_data.csv and sequences/. "
            "If provided, --ast and --seq-dir become optional."
        ),
    )
    parser.add_argument("--ast", default=None, help="Path to combined AST CSV.")
    parser.add_argument(
        "--seq-dir",
        default=None,
        help="Directory containing genome FASTA files named by genome_id.",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Output metadata CSV path (genome_id, organism, sequence_file, ab_*).",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Alias for --out.",
    )
    parser.add_argument(
        "--quality-report",
        default=None,
        help="Output quality report JSON path.",
    )
    parser.add_argument(
        "--normalized-ast-out",
        default=None,
        help="Optional path for normalized AST rows CSV.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()

    out_value = args.out or args.output
    if not out_value:
        raise SystemExit("Provide --out/--output for metadata CSV path.")
    out_metadata = Path(out_value)

    if args.input:
        input_dir = Path(args.input)
        if args.ast is None:
            args.ast = str(input_dir / "combined_ast_data.csv")
        if args.seq_dir is None:
            args.seq_dir = str(input_dir / "sequences")

    if args.ast is None or args.seq_dir is None:
        raise SystemExit(
            "Provide --ast and --seq-dir, or provide --input containing combined_ast_data.csv and sequences/."
        )

    out_quality = (
        Path(args.quality_report)
        if args.quality_report
        else out_metadata.parent / "metadata_quality_report.json"
    )
    out_normalized = (
        Path(args.normalized_ast_out)
        if args.normalized_ast_out
        else out_metadata.parent / "ast_normalized.csv"
    )

    result = build_real_metadata(
        ast_csv=args.ast,
        sequence_dir=args.seq_dir,
        output_metadata_csv=out_metadata,
        output_quality_report_json=out_quality,
        output_ast_normalized_csv=out_normalized,
    )

    print(f"Metadata CSV: {result.metadata_csv}")
    print(f"Quality report: {result.quality_report_json}")
    print(f"Normalized AST: {result.ast_normalized_csv}")
    print(json.dumps(result.records, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
