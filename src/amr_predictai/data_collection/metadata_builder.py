from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd


SUSCEPTIBLE_TOKENS = {
    "s",
    "susceptible",
    "sensitive",
    "susceptible-dose dependent",
    "susceptible dose dependent",
}
INTERMEDIATE_TOKENS = {
    "i",
    "intermediate",
}
RESISTANT_TOKENS = {
    "r",
    "resistant",
    "non-susceptible",
    "nonsusceptible",
}


def normalize_phenotype(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value).strip().lower()
    if not text or text == "nan":
        return None
    if text in SUSCEPTIBLE_TOKENS:
        return "S"
    if text in INTERMEDIATE_TOKENS:
        return "I"
    if text in RESISTANT_TOKENS:
        return "R"
    return None


def sanitize_antibiotic_name(value: str) -> str:
    text = value.strip().lower()
    text = re.sub(r"[^a-z0-9]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_")
    return text


@dataclass
class MetadataBuildResult:
    metadata_csv: Path
    quality_report_json: Path
    ast_normalized_csv: Path
    records: dict[str, Any]


def build_real_metadata(
    ast_csv: str | Path,
    sequence_dir: str | Path,
    output_metadata_csv: str | Path,
    output_quality_report_json: str | Path,
    output_ast_normalized_csv: str | Path | None = None,
) -> MetadataBuildResult:
    ast_path = Path(ast_csv)
    if not ast_path.exists():
        raise FileNotFoundError(f"AST CSV not found: {ast_path}")

    seq_dir = Path(sequence_dir)
    if not seq_dir.exists():
        raise FileNotFoundError(f"Sequence directory not found: {seq_dir}")

    ast_df = pd.read_csv(ast_path)
    required = {"genome_id", "antibiotic", "resistant_phenotype"}
    missing = required - set(ast_df.columns)
    if missing:
        raise ValueError(f"AST CSV missing required columns: {sorted(missing)}")

    ast_df["genome_id"] = ast_df["genome_id"].astype(str)
    ast_df["antibiotic_raw"] = ast_df["antibiotic"].astype(str)
    ast_df["antibiotic_clean"] = ast_df["antibiotic_raw"].map(sanitize_antibiotic_name)
    ast_df["normalized_phenotype"] = ast_df["resistant_phenotype"].map(normalize_phenotype)
    ast_df["ab_col"] = "ab_" + ast_df["antibiotic_clean"]

    total_rows = int(len(ast_df))
    unmapped_rows = int(ast_df["normalized_phenotype"].isna().sum())
    mapped_df = ast_df.dropna(subset=["normalized_phenotype"]).copy()

    if mapped_df.empty:
        raise ValueError("No mappable AST phenotype rows found after strict S/I/R mapping.")

    mapped_df = (
        mapped_df.sort_values(["genome_id", "ab_col"])
        .drop_duplicates(subset=["genome_id", "ab_col"], keep="first")
        .copy()
    )

    pivot = mapped_df.pivot(index="genome_id", columns="ab_col", values="normalized_phenotype")
    pivot = pivot.reset_index()
    pivot.columns.name = None

    organism_col = "organism" if "organism" in ast_df.columns else None
    if organism_col:
        organism_map = (
            ast_df[["genome_id", "organism"]]
            .dropna(subset=["organism"])
            .drop_duplicates(subset=["genome_id"], keep="first")
            .set_index("genome_id")["organism"]
            .to_dict()
        )
    else:
        organism_map = {}

    def resolve_fasta_path(genome_id: str) -> Path | None:
        for ext in (".fasta", ".fa", ".fna"):
            candidate = seq_dir / f"{genome_id}{ext}"
            if candidate.exists():
                return candidate
        # NCBI downloads are commonly organized in nested organism folders.
        for ext in (".fasta", ".fa", ".fna"):
            matches = list(seq_dir.rglob(f"{genome_id}{ext}"))
            if matches:
                return matches[0]
        return None

    rows: list[dict[str, Any]] = []
    genomes_with_fasta = 0
    genomes_without_fasta = 0
    dropped_no_label = 0
    for _, row in pivot.iterrows():
        genome_id = str(row["genome_id"])
        fasta_path = resolve_fasta_path(genome_id)
        if fasta_path is None:
            genomes_without_fasta += 1
            continue
        genomes_with_fasta += 1

        ab_values = {k: row[k] for k in pivot.columns if k != "genome_id"}
        valid_labels = {
            k: v for k, v in ab_values.items() if isinstance(v, str) and v in {"S", "I", "R"}
        }
        if not valid_labels:
            dropped_no_label += 1
            continue

        record: dict[str, Any] = {
            "genome_id": genome_id,
            "organism": organism_map.get(genome_id, "unknown"),
            "sequence_file": str(fasta_path.resolve()),
        }
        record.update(valid_labels)
        rows.append(record)

    metadata_df = pd.DataFrame(rows)
    out_metadata = Path(output_metadata_csv)
    out_metadata.parent.mkdir(parents=True, exist_ok=True)
    metadata_df.to_csv(out_metadata, index=False)

    if output_ast_normalized_csv is None:
        out_ast_normalized = out_metadata.parent / "ast_normalized.csv"
    else:
        out_ast_normalized = Path(output_ast_normalized_csv)
    out_ast_normalized.parent.mkdir(parents=True, exist_ok=True)
    mapped_df.to_csv(out_ast_normalized, index=False)

    antibiotic_class_counts: dict[str, dict[str, int]] = {}
    for col in sorted(c for c in metadata_df.columns if c.startswith("ab_")):
        counts = metadata_df[col].value_counts(dropna=True).to_dict()
        antibiotic_class_counts[col] = {k: int(v) for k, v in counts.items()}

    dropped_unmapped_labels = (
        ast_df.loc[ast_df["normalized_phenotype"].isna(), "resistant_phenotype"]
        .astype(str)
        .value_counts()
        .to_dict()
    )

    quality = {
        "total_ast_rows": total_rows,
        "mapped_ast_rows": int(len(mapped_df)),
        "unmapped_ast_rows": unmapped_rows,
        "genomes_discovered_in_ast": int(ast_df["genome_id"].nunique()),
        "genomes_with_fasta": genomes_with_fasta,
        "genomes_without_fasta": genomes_without_fasta,
        "genomes_in_final_metadata": int(len(metadata_df)),
        "dropped_genomes_without_valid_labels": dropped_no_label,
        "antibiotic_class_counts": antibiotic_class_counts,
        "dropped_label_reasons": {
            "unmapped_resistant_phenotype_values": {
                str(k): int(v) for k, v in dropped_unmapped_labels.items()
            },
            "missing_fasta_genome_count": genomes_without_fasta,
            "no_valid_label_after_pivot_count": dropped_no_label,
        },
    }

    out_quality = Path(output_quality_report_json)
    out_quality.parent.mkdir(parents=True, exist_ok=True)
    out_quality.write_text(json.dumps(quality, indent=2), encoding="utf-8")

    return MetadataBuildResult(
        metadata_csv=out_metadata,
        quality_report_json=out_quality,
        ast_normalized_csv=out_ast_normalized,
        records=quality,
    )
