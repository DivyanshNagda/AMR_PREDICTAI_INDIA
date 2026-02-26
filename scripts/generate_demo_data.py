from __future__ import annotations

import argparse
import random
from pathlib import Path

import pandas as pd


ORGANISMS = [
    "Escherichia coli",
    "Klebsiella pneumoniae",
    "Staphylococcus aureus",
]

ANTIBIOTICS = [
    "ab_amoxicillin",
    "ab_ciprofloxacin",
    "ab_meropenem",
    "ab_imipenem",
]

BASE_PATTERN = {
    "Escherichia coli": "ATGCGT",
    "Klebsiella pneumoniae": "CGTACG",
    "Staphylococcus aureus": "TTGACA",
}

RESISTANCE_MOTIF = {
    "ab_amoxicillin": "AAAAAAA",
    "ab_ciprofloxacin": "CCCCCCC",
    "ab_meropenem": "GGGGGGG",
    "ab_imipenem": "TTTTTTT",
}


def random_sequence(length: int, seed_pattern: str) -> str:
    seq = [random.choice("ACGT") for _ in range(length)]
    for i in range(0, length - len(seed_pattern), max(len(seed_pattern), 37)):
        seq[i : i + len(seed_pattern)] = list(seed_pattern)
    return "".join(seq)


def inject_motif(seq: str, motif: str, times: int) -> str:
    seq_list = list(seq)
    n = len(seq_list)
    for _ in range(times):
        idx = random.randint(0, n - len(motif))
        seq_list[idx : idx + len(motif)] = list(motif)
    return "".join(seq_list)


def label_from_motif_presence(seq: str, motif: str) -> str:
    count = seq.count(motif)
    if count >= 3:
        return "R"
    if count == 2:
        return "I"
    return "S"


def write_fasta(path: Path, genome_id: str, seq: str) -> None:
    lines = [f">{genome_id}"]
    width = 80
    for i in range(0, len(seq), width):
        lines.append(seq[i : i + width])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def generate(output_dir: Path, samples_per_organism: int, seq_len: int, seed: int) -> None:
    random.seed(seed)
    sequences_dir = output_dir / "sequences"
    sequences_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    idx = 0
    for organism in ORGANISMS:
        base_pattern = BASE_PATTERN[organism]
        for _ in range(samples_per_organism):
            idx += 1
            genome_id = f"sample_{idx:04d}"
            seq = random_sequence(seq_len, base_pattern)
            labels = {}
            for ab in ANTIBIOTICS:
                motif = RESISTANCE_MOTIF[ab]
                injections = random.choice([0, 1, 2, 3, 4])
                seq = inject_motif(seq, motif, injections)
                labels[ab] = label_from_motif_presence(seq, motif)

            fasta_file = sequences_dir / f"{genome_id}.fasta"
            write_fasta(fasta_file, genome_id, seq)

            rows.append(
                {
                    "genome_id": genome_id,
                    "organism": organism,
                    "sequence_file": str(Path("sequences") / fasta_file.name),
                    **labels,
                }
            )

    metadata = pd.DataFrame(rows)
    metadata_file = output_dir / "metadata.csv"
    metadata.to_csv(metadata_file, index=False)
    print(f"Generated metadata: {metadata_file}")
    print(f"Generated FASTA files: {sequences_dir}")
    print(f"Total samples: {len(metadata)}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate synthetic AMR training data.")
    parser.add_argument("--output-dir", default="data/demo")
    parser.add_argument("--samples-per-organism", type=int, default=40)
    parser.add_argument("--sequence-length", type=int, default=3500)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    generate(
        output_dir=Path(args.output_dir),
        samples_per_organism=args.samples_per_organism,
        seq_len=args.sequence_length,
        seed=args.seed,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

