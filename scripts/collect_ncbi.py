from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from amr_predictai.data_collection.ncbi_downloader import NCBIDownloader, get_eskape_organisms


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Collect genomes from NCBI.")
    parser.add_argument("--email", required=True, help="NCBI requires a valid email.")
    parser.add_argument(
        "--api-key",
        default="",
        help="Optional NCBI API key for higher throughput.",
    )
    parser.add_argument(
        "--country",
        default="any",
        help="Country filter (use 'any' to disable).",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=35,
        help="Max records per organism.",
    )
    parser.add_argument(
        "--organisms",
        nargs="+",
        default=get_eskape_organisms(),
        help="Organism list (space separated).",
    )
    parser.add_argument(
        "--output-dir",
        default="data/ncbi_india",
        help="Output directory for FASTA files + metadata.csv",
    )
    parser.add_argument(
        "--merge-existing",
        action="store_true",
        default=True,
        help="Merge new metadata with existing genome_metadata.csv (default: true).",
    )
    parser.add_argument(
        "--no-merge-existing",
        dest="merge_existing",
        action="store_false",
        help="Do not merge with existing metadata.",
    )
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        default=True,
        help="Skip downloading FASTA files that already exist (default: true).",
    )
    parser.add_argument(
        "--no-skip-existing",
        dest="skip_existing",
        action="store_false",
        help="Always re-download FASTA files even if they exist.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    api_key = args.api_key.strip() or None
    downloader = NCBIDownloader(email=args.email, api_key=api_key)
    output_dir = Path(args.output_dir)
    metadata_path = output_dir / "genome_metadata.csv"
    existing_df = pd.DataFrame()
    if args.merge_existing and metadata_path.exists():
        try:
            existing_df = pd.read_csv(metadata_path)
        except Exception:
            existing_df = pd.DataFrame()

    df = downloader.download_batch(
        organism_list=list(args.organisms),
        output_dir=output_dir,
        country=args.country,
        limit_per_organism=args.limit,
        skip_existing=args.skip_existing,
    )

    if args.merge_existing and not existing_df.empty:
        merged = pd.concat([existing_df, df], ignore_index=True)
        key_col = "accession" if "accession" in merged.columns else "uid"
        merged = merged.drop_duplicates(subset=[key_col], keep="last")
        merged.to_csv(metadata_path, index=False)
        print(f"Downloaded records this run: {len(df)}")
        print(f"Total merged records: {len(merged)}")
    else:
        print(f"Downloaded records: {len(df)}")
    print(f"Metadata: {metadata_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
