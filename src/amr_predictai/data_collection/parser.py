from __future__ import annotations

from pathlib import Path


VALID_BASES = set("ACGTN")


def read_fasta_sequence(path: str | Path) -> str:
    """Read a FASTA file and return a single uppercase sequence string."""
    fasta_path = Path(path)
    if not fasta_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    lines = fasta_path.read_text(encoding="utf-8").splitlines()
    seq_parts: list[str] = []
    for line in lines:
        if not line or line.startswith(">"):
            continue
        seq_parts.append(line.strip().upper())

    sequence = "".join(seq_parts)
    if not sequence:
        raise ValueError(f"No sequence data found in FASTA: {fasta_path}")

    invalid = set(sequence) - VALID_BASES
    if invalid:
        raise ValueError(
            f"Invalid nucleotide symbols in {fasta_path}: {sorted(invalid)}"
        )
    return sequence

