from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import pandas as pd


DEFAULT_ANTIBIOTICS = [
    "amoxicillin",
    "ciprofloxacin",
    "meropenem",
    "imipenem",
    "gentamicin",
    "ceftriaxone",
    "azithromycin",
    "tetracycline",
]


def _read_metadata(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    if "accession" in df.columns:
        df = df.rename(columns={"accession": "genome_id"})
    if "uid" in df.columns and "genome_id" not in df.columns:
        df = df.rename(columns={"uid": "genome_id"})
    if "organism" not in df.columns:
        df["organism"] = "unknown"
    if "country" not in df.columns:
        df["country"] = "unknown"
    return df


def _build_long_template(
    metadata: pd.DataFrame,
    antibiotics: Iterable[str],
) -> pd.DataFrame:
    rows = []
    for _, row in metadata.iterrows():
        genome_id = str(row["genome_id"])
        organism = row.get("organism", "unknown")
        country = row.get("country", "unknown")
        for ab in antibiotics:
            rows.append(
                {
                    "genome_id": genome_id,
                    "organism": organism,
                    "country": country,
                    "antibiotic": ab,
                    "resistant_phenotype": "",
                    "data_origin": "literature_curation",
                    "curation_status": "pending",
                    "curation_notes": "",
                }
            )
    return pd.DataFrame(rows)


def _build_wide_template(
    metadata: pd.DataFrame,
    antibiotics: Iterable[str],
) -> pd.DataFrame:
    rows = []
    for _, row in metadata.iterrows():
        genome_id = str(row["genome_id"])
        organism = row.get("organism", "unknown")
        country = row.get("country", "unknown")
        entry = {
            "genome_id": genome_id,
            "organism": organism,
            "country": country,
            "data_origin": "literature_curation",
            "curation_status": "pending",
            "curation_notes": "",
        }
        for ab in antibiotics:
            entry[ab] = ""
        rows.append(entry)
    return pd.DataFrame(rows)


def convert_wide_to_long(wide_csv: Path, out_csv: Path) -> Path:
    df = pd.read_csv(wide_csv)
    meta_cols = {
        "genome_id",
        "organism",
        "country",
        "data_origin",
        "curation_status",
        "curation_notes",
    }
    antibiotic_cols = [c for c in df.columns if c not in meta_cols]
    long_df = df.melt(
        id_vars=[c for c in df.columns if c in meta_cols],
        value_vars=antibiotic_cols,
        var_name="antibiotic",
        value_name="resistant_phenotype",
    )
    long_df = long_df.dropna(subset=["resistant_phenotype"])
    long_df = long_df[long_df["resistant_phenotype"].astype(str).str.strip() != ""]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    long_df.to_csv(out_csv, index=False)
    return out_csv


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create manual AST curation templates or convert curated wide CSV to long format."
    )
    parser.add_argument(
        "--metadata",
        default="data/ncbi_india/genome_metadata.csv",
        help="Path to NCBI genome_metadata.csv",
    )
    parser.add_argument(
        "--out-dir",
        default="data/manual_ast_curation",
        help="Output directory for templates.",
    )
    parser.add_argument(
        "--antibiotics",
        nargs="+",
        default=DEFAULT_ANTIBIOTICS,
        help="List of antibiotics to include.",
    )
    parser.add_argument(
        "--format",
        choices=["long", "wide", "both"],
        default="both",
        help="Template format to generate.",
    )
    parser.add_argument(
        "--max-genomes",
        type=int,
        default=None,
        help="Limit number of genomes in template.",
    )
    parser.add_argument(
        "--convert-wide",
        default=None,
        help="If provided, convert this curated wide CSV to long format.",
    )
    parser.add_argument(
        "--converted-out",
        default="data/manual_ast_curation/curated_long.csv",
        help="Output path for converted long CSV.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.convert_wide:
        out_csv = convert_wide_to_long(Path(args.convert_wide), Path(args.converted_out))
        print(f"Converted long AST: {out_csv}")
        return 0

    metadata_path = Path(args.metadata)
    if not metadata_path.exists():
        raise SystemExit(f"Metadata CSV not found: {metadata_path}")
    metadata = _read_metadata(metadata_path)
    if args.max_genomes:
        metadata = metadata.head(args.max_genomes)

    if args.format in {"long", "both"}:
        long_df = _build_long_template(metadata, args.antibiotics)
        long_path = out_dir / "template_long.csv"
        long_df.to_csv(long_path, index=False)
        print(f"Template (long): {long_path} rows={len(long_df)}")

    if args.format in {"wide", "both"}:
        wide_df = _build_wide_template(metadata, args.antibiotics)
        wide_path = out_dir / "template_wide.csv"
        wide_df.to_csv(wide_path, index=False)
        print(f"Template (wide): {wide_path} rows={len(wide_df)}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
