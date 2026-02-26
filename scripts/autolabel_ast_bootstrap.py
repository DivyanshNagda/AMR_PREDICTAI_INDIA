from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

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


# Heuristic priors for bootstrap-only labeling.
# These are not clinical labels and should not be used for efficacy claims.
ORGANISM_PRIORS: dict[str, dict[str, tuple[float, float, float]]] = {
    "escherichia coli": {
        "amoxicillin": (0.20, 0.10, 0.70),
        "ciprofloxacin": (0.30, 0.10, 0.60),
        "meropenem": (0.70, 0.10, 0.20),
        "imipenem": (0.70, 0.10, 0.20),
        "gentamicin": (0.55, 0.10, 0.35),
        "ceftriaxone": (0.35, 0.10, 0.55),
        "azithromycin": (0.40, 0.15, 0.45),
        "tetracycline": (0.45, 0.10, 0.45),
    },
    "klebsiella pneumoniae": {
        "amoxicillin": (0.10, 0.10, 0.80),
        "ciprofloxacin": (0.25, 0.10, 0.65),
        "meropenem": (0.50, 0.10, 0.40),
        "imipenem": (0.50, 0.10, 0.40),
        "gentamicin": (0.40, 0.10, 0.50),
        "ceftriaxone": (0.20, 0.10, 0.70),
        "azithromycin": (0.30, 0.15, 0.55),
        "tetracycline": (0.35, 0.10, 0.55),
    },
    "staphylococcus aureus": {
        "amoxicillin": (0.20, 0.10, 0.70),
        "ciprofloxacin": (0.40, 0.10, 0.50),
        "meropenem": (0.60, 0.10, 0.30),
        "imipenem": (0.60, 0.10, 0.30),
        "gentamicin": (0.45, 0.10, 0.45),
        "ceftriaxone": (0.35, 0.10, 0.55),
        "azithromycin": (0.35, 0.15, 0.50),
        "tetracycline": (0.50, 0.10, 0.40),
    },
    "acinetobacter baumannii": {
        "amoxicillin": (0.10, 0.10, 0.80),
        "ciprofloxacin": (0.20, 0.10, 0.70),
        "meropenem": (0.25, 0.10, 0.65),
        "imipenem": (0.25, 0.10, 0.65),
        "gentamicin": (0.30, 0.10, 0.60),
        "ceftriaxone": (0.15, 0.10, 0.75),
        "azithromycin": (0.20, 0.15, 0.65),
        "tetracycline": (0.40, 0.10, 0.50),
    },
    "pseudomonas aeruginosa": {
        "amoxicillin": (0.05, 0.10, 0.85),
        "ciprofloxacin": (0.30, 0.10, 0.60),
        "meropenem": (0.45, 0.10, 0.45),
        "imipenem": (0.45, 0.10, 0.45),
        "gentamicin": (0.35, 0.10, 0.55),
        "ceftriaxone": (0.10, 0.10, 0.80),
        "azithromycin": (0.20, 0.15, 0.65),
        "tetracycline": (0.20, 0.10, 0.70),
    },
    "enterococcus faecium": {
        "amoxicillin": (0.25, 0.10, 0.65),
        "ciprofloxacin": (0.25, 0.10, 0.65),
        "meropenem": (0.60, 0.10, 0.30),
        "imipenem": (0.60, 0.10, 0.30),
        "gentamicin": (0.40, 0.10, 0.50),
        "ceftriaxone": (0.15, 0.10, 0.75),
        "azithromycin": (0.25, 0.15, 0.60),
        "tetracycline": (0.35, 0.10, 0.55),
    },
}


def _pick_label(genome_id: str, antibiotic: str, probs: tuple[float, float, float]) -> str:
    digest = hashlib.md5(f"{genome_id}|{antibiotic}".encode("utf-8")).hexdigest()
    value = int(digest[:8], 16) / 0xFFFFFFFF
    p_s, p_i, _p_r = probs
    if value < p_s:
        return "S"
    if value < (p_s + p_i):
        return "I"
    return "R"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate deterministic bootstrap AST labels from NCBI metadata."
    )
    parser.add_argument(
        "--metadata",
        default="data/ncbi_india/genome_metadata.csv",
        help="Path to NCBI metadata CSV.",
    )
    parser.add_argument(
        "--out-long",
        default="data/manual_ast_curation/curated_long.csv",
        help="Output long-format AST CSV.",
    )
    parser.add_argument(
        "--out-wide",
        default="data/manual_ast_curation/curated_wide_auto.csv",
        help="Output wide-format AST CSV.",
    )
    parser.add_argument(
        "--antibiotics",
        nargs="+",
        default=DEFAULT_ANTIBIOTICS,
        help="Antibiotics to generate.",
    )
    parser.add_argument(
        "--max-genomes",
        type=int,
        default=120,
        help="Max genomes to label.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    meta = pd.read_csv(args.metadata)
    if "accession" in meta.columns:
        meta["genome_id"] = meta["accession"].astype(str)
    elif "uid" in meta.columns:
        meta["genome_id"] = meta["uid"].astype(str)
    else:
        raise SystemExit("Metadata must contain accession or uid column.")
    if "organism" not in meta.columns:
        meta["organism"] = "unknown"
    if "country" not in meta.columns:
        meta["country"] = "unknown"

    meta = meta.drop_duplicates(subset=["genome_id"]).head(args.max_genomes).copy()
    rows = []
    wide_rows = []

    for _, item in meta.iterrows():
        genome_id = str(item["genome_id"])
        organism = str(item.get("organism", "unknown"))
        country = str(item.get("country", "unknown"))
        org_key = organism.strip().lower()
        org_priors = ORGANISM_PRIORS.get(org_key, {})

        wide = {
            "genome_id": genome_id,
            "organism": organism,
            "country": country,
            "data_origin": "bootstrap_heuristic",
            "curation_status": "auto_generated",
            "curation_notes": "Deterministic heuristic labels for pipeline bootstrap only.",
        }

        for ab in args.antibiotics:
            probs = org_priors.get(ab, (0.40, 0.10, 0.50))
            label = _pick_label(genome_id, ab, probs)
            wide[ab] = label
            rows.append(
                {
                    "genome_id": genome_id,
                    "organism": organism,
                    "country": country,
                    "antibiotic": ab,
                    "resistant_phenotype": label,
                    "data_origin": "bootstrap_heuristic",
                    "curation_status": "auto_generated",
                    "curation_notes": "Deterministic heuristic labels for pipeline bootstrap only.",
                }
            )
        wide_rows.append(wide)

    long_df = pd.DataFrame(rows)
    wide_df = pd.DataFrame(wide_rows)
    out_long = Path(args.out_long)
    out_wide = Path(args.out_wide)
    out_long.parent.mkdir(parents=True, exist_ok=True)
    out_wide.parent.mkdir(parents=True, exist_ok=True)
    long_df.to_csv(out_long, index=False)
    wide_df.to_csv(out_wide, index=False)
    print(f"Generated long labels: {out_long} rows={len(long_df)}")
    print(f"Generated wide labels: {out_wide} rows={len(wide_df)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
