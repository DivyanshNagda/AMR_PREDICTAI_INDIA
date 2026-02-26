from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from amr_predictai.data_collection.patric_downloader import PATRICDownloader


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Collect India-focused genome + AST data from PATRIC/BV-BRC."
    )
    parser.add_argument(
        "--genera",
        nargs="+",
        default=["Escherichia", "Klebsiella"],
        help="Genus list to query from PATRIC.",
    )
    parser.add_argument("--country", default="India")
    parser.add_argument("--limit", type=int, default=25, help="Rows per genus search.")
    parser.add_argument(
        "--output-dir",
        default="data/patric_india",
        help="Output directory for raw files and sequences.",
    )
    parser.add_argument(
        "--fetch-sequences",
        action="store_true",
        help="Fetch FASTA for each genome_id (recommended).",
    )
    return parser.parse_args()


def collect_india_dataset(
    genera: list[str],
    country: str,
    limit: int,
    output_dir: str | Path,
    fetch_sequences: bool,
) -> pd.DataFrame:
    downloader = PATRICDownloader()
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    all_ast = []
    all_seq_status = []

    for genus in genera:
        print(f"\n{'=' * 60}")
        print(f"Collecting genus: {genus}")
        print(f"{'=' * 60}")
        try:
            _genomes, ast_df, seq_df = downloader.collect_genus_data(
                genus=genus,
                output_dir=out_dir,
                country=country,
                limit=limit,
                fetch_sequences=fetch_sequences,
            )
            print(f"AST rows: {len(ast_df)}")
            if fetch_sequences and not seq_df.empty:
                available = int((seq_df["sequence_source"] != "unavailable").sum())
                print(f"Sequences available: {available}/{len(seq_df)}")
            if not ast_df.empty:
                all_ast.append(ast_df)
            if not seq_df.empty:
                all_seq_status.append(seq_df)
        except Exception as exc:
            print(f"Failed genus {genus}: {exc}")

    combined_ast = pd.concat(all_ast, ignore_index=True) if all_ast else pd.DataFrame()
    combined_ast_file = out_dir / "combined_ast_data.csv"
    combined_ast.to_csv(combined_ast_file, index=False)
    print(f"\nSaved combined AST: {combined_ast_file} rows={len(combined_ast)}")

    if all_seq_status:
        seq_status = pd.concat(all_seq_status, ignore_index=True)
        seq_status_file = out_dir / "combined_sequence_status.csv"
        seq_status.to_csv(seq_status_file, index=False)
        available = int((seq_status["sequence_source"] != "unavailable").sum())
        print(f"Saved sequence status: {seq_status_file} available={available}/{len(seq_status)}")

    if not combined_ast.empty:
        print("\nOrganism counts:")
        print(combined_ast["organism"].value_counts().head(20))
        print("\nAntibiotic counts:")
        print(combined_ast["antibiotic"].value_counts().head(20))
        print("\nPhenotype counts:")
        print(combined_ast["resistant_phenotype"].value_counts().head(20))

    return combined_ast


def main() -> int:
    args = parse_args()
    collect_india_dataset(
        genera=args.genera,
        country=args.country,
        limit=args.limit,
        output_dir=args.output_dir,
        fetch_sequences=args.fetch_sequences,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
