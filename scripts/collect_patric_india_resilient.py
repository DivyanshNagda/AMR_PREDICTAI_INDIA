from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path
from typing import Any

import pandas as pd

from amr_predictai.data_collection.ncbi_downloader import NCBIDownloader
from amr_predictai.data_collection.patric_downloader import PATRICDownloader


DEFAULT_GENUS_TO_ORGANISM = {
    "Escherichia": "Escherichia coli",
    "Klebsiella": "Klebsiella pneumoniae",
    "Staphylococcus": "Staphylococcus aureus",
    "Acinetobacter": "Acinetobacter baumannii",
    "Pseudomonas": "Pseudomonas aeruginosa",
    "Enterococcus": "Enterococcus faecium",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Resilient India data collection with PATRIC retries and optional NCBI fallback."
    )
    parser.add_argument(
        "--genera",
        nargs="+",
        default=["Escherichia", "Klebsiella"],
    )
    parser.add_argument("--country", default="India")
    parser.add_argument("--limit", type=int, default=30, help="PATRIC limit per genus.")
    parser.add_argument("--output-dir", default="data/patric_india")
    parser.add_argument("--fetch-sequences", action="store_true")
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument("--retry-backoff-seconds", type=float, default=3.0)
    parser.add_argument(
        "--ncbi-email",
        default="",
        help="Optional. Enable NCBI fallback if provided.",
    )
    parser.add_argument("--ncbi-api-key", default="")
    parser.add_argument("--ncbi-limit", type=int, default=20)
    return parser.parse_args()


def _copy_ncbi_sequences_to_shared(
    fallback_dir: Path,
    shared_seq_dir: Path,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for fasta in fallback_dir.rglob("*.fasta"):
        target = shared_seq_dir / fasta.name
        if not target.exists():
            shutil.copy2(fasta, target)
        rows.append(
            {
                "genome_id": fasta.stem,
                "sequence_file": str(target),
                "sequence_source": "ncbi_fallback",
            }
        )
    return rows


def collect_resilient(
    genera: list[str],
    country: str,
    limit: int,
    output_dir: str | Path,
    fetch_sequences: bool,
    retries: int,
    retry_backoff_seconds: float,
    ncbi_email: str,
    ncbi_api_key: str,
    ncbi_limit: int,
) -> dict[str, Any]:
    out_dir = Path(output_dir)
    raw_dir = out_dir / "raw"
    seq_dir = out_dir / "sequences"
    raw_dir.mkdir(parents=True, exist_ok=True)
    seq_dir.mkdir(parents=True, exist_ok=True)

    patric = PATRICDownloader(
        max_retries=max(retries, 1),
        backoff_seconds=max(retry_backoff_seconds, 0.1),
    )

    ncbi: NCBIDownloader | None = None
    if ncbi_email.strip():
        ncbi = NCBIDownloader(email=ncbi_email.strip(), api_key=ncbi_api_key.strip() or None)

    all_ast: list[pd.DataFrame] = []
    all_seq_status: list[pd.DataFrame] = []
    report: dict[str, Any] = {
        "country": country,
        "genera": genera,
        "patric_limit_per_genus": limit,
        "attempts": {},
        "fallbacks": {},
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
    }

    for genus in genera:
        print(f"\n{'='*64}\nGenus: {genus}\n{'='*64}")
        success = False
        last_error = ""
        report["attempts"][genus] = []

        for attempt in range(1, retries + 1):
            try:
                genomes, ast_df, seq_df = patric.collect_genus_data(
                    genus=genus,
                    output_dir=out_dir,
                    country=country,
                    limit=limit,
                    fetch_sequences=fetch_sequences,
                )
                report["attempts"][genus].append(
                    {
                        "attempt": attempt,
                        "status": "ok",
                        "genomes_rows": int(len(genomes)),
                        "ast_rows": int(len(ast_df)),
                        "seq_rows": int(len(seq_df)),
                    }
                )
                print(
                    f"PATRIC success (attempt {attempt}) "
                    f"genomes={len(genomes)} ast={len(ast_df)} seq={len(seq_df)}"
                )
                if not ast_df.empty:
                    all_ast.append(ast_df)
                if not seq_df.empty:
                    all_seq_status.append(seq_df)
                success = True
                break
            except Exception as exc:
                last_error = str(exc)
                report["attempts"][genus].append(
                    {"attempt": attempt, "status": "error", "error": last_error}
                )
                print(f"PATRIC failed (attempt {attempt}): {last_error}")
                if attempt < retries:
                    sleep_for = retry_backoff_seconds * attempt
                    time.sleep(max(sleep_for, 0.1))

        if success:
            continue

        print(f"PATRIC exhausted for {genus}.")
        if ncbi is None:
            report["fallbacks"][genus] = {"status": "skipped", "reason": "ncbi_email_not_provided"}
            continue

        organism = DEFAULT_GENUS_TO_ORGANISM.get(genus, f"{genus} spp")
        fallback_dir = out_dir / "ncbi_fallback" / genus.replace(" ", "_")
        print(f"Running NCBI fallback for {organism} ...")
        try:
            df = ncbi.download_batch(
                organism_list=[organism],
                output_dir=fallback_dir,
                country=country,
                limit_per_organism=ncbi_limit,
            )
            seq_rows = _copy_ncbi_sequences_to_shared(fallback_dir, seq_dir)
            if seq_rows:
                all_seq_status.append(pd.DataFrame(seq_rows))
            report["fallbacks"][genus] = {
                "status": "ok",
                "organism": organism,
                "records": int(len(df)),
                "sequences_copied": int(len(seq_rows)),
                "note": "NCBI fallback provides sequences/metadata; AST labels usually unavailable.",
            }
            print(
                f"NCBI fallback success records={len(df)} sequences_copied={len(seq_rows)}"
            )
        except Exception as exc:
            report["fallbacks"][genus] = {
                "status": "error",
                "organism": organism,
                "error": str(exc),
            }
            print(f"NCBI fallback failed: {exc}")

    combined_ast = pd.concat(all_ast, ignore_index=True) if all_ast else pd.DataFrame()
    combined_ast_file = out_dir / "combined_ast_data.csv"
    combined_ast.to_csv(combined_ast_file, index=False)

    if all_seq_status:
        combined_seq = pd.concat(all_seq_status, ignore_index=True)
    else:
        combined_seq = pd.DataFrame(columns=["genome_id", "sequence_file", "sequence_source"])
    combined_seq_file = out_dir / "combined_sequence_status.csv"
    combined_seq.to_csv(combined_seq_file, index=False)

    report.update(
        {
            "combined_ast_file": str(combined_ast_file),
            "combined_ast_rows": int(len(combined_ast)),
            "combined_sequence_status_file": str(combined_seq_file),
            "combined_sequence_rows": int(len(combined_seq)),
            "distinct_ast_genomes": int(combined_ast["genome_id"].nunique()) if not combined_ast.empty else 0,
        }
    )
    report_file = out_dir / "collection_report.json"
    report_file.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nSaved combined AST: {combined_ast_file} rows={len(combined_ast)}")
    print(f"Saved sequence status: {combined_seq_file} rows={len(combined_seq)}")
    print(f"Saved collection report: {report_file}")
    if combined_ast.empty:
        print("Warning: No AST rows collected. Retry later or use another labeled source.")
    return report


def main() -> int:
    args = parse_args()
    collect_resilient(
        genera=args.genera,
        country=args.country,
        limit=args.limit,
        output_dir=args.output_dir,
        fetch_sequences=args.fetch_sequences,
        retries=args.retries,
        retry_backoff_seconds=args.retry_backoff_seconds,
        ncbi_email=args.ncbi_email,
        ncbi_api_key=args.ncbi_api_key,
        ncbi_limit=args.ncbi_limit,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
