from __future__ import annotations

import json
import shutil
import subprocess
import tarfile
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd


def extract_genes(fasta_file: str | Path, card_db: str | Path) -> dict[str, int]:
    """
    Convenience wrapper for extracting CARD gene presence from a single FASTA.
    """
    extractor = CARDGeneExtractor(card_db)
    return extractor.extract_gene_presence(fasta_file)


def _safe_extract_tar(archive_path: Path, output_dir: Path) -> None:
    with tarfile.open(archive_path, "r:bz2") as tar:
        for member in tar.getmembers():
            member_path = output_dir / member.name
            if not str(member_path.resolve()).startswith(str(output_dir.resolve())):
                raise RuntimeError("Blocked unsafe tar extraction path.")
        tar.extractall(output_dir)


@dataclass
class BlastConfig:
    evalue: float = 1e-10
    identity_threshold: float = 80.0
    coverage_threshold: float = 70.0
    max_target_seqs: int = 10
    num_threads: int = 4


class CARDGeneExtractor:
    """
    Extract resistance genes from genomic FASTA using local BLAST+ against CARD DB.
    """

    def __init__(self, card_db_path: str | Path) -> None:
        self.card_db_path = Path(card_db_path)
        if not self.card_db_path.exists():
            raise FileNotFoundError(f"CARD FASTA not found: {self.card_db_path}")
        self.card_metadata = self._load_card_metadata()
        self._blastn = shutil.which("blastn")
        self._makeblastdb = shutil.which("makeblastdb")

    def _load_card_metadata(self) -> dict[str, Any]:
        metadata_path = self.card_db_path.parent / "aro_index.json"
        if metadata_path.exists():
            return json.loads(metadata_path.read_text(encoding="utf-8"))
        return {}

    def _require_blast(self) -> None:
        if not self._blastn or not self._makeblastdb:
            raise RuntimeError(
                "BLAST+ binaries not found in PATH. Install NCBI BLAST+ and add "
                "'blastn' and 'makeblastdb' to PATH."
            )

    def ensure_blast_db(self) -> None:
        self._require_blast()
        expected = [
            self.card_db_path.with_suffix(self.card_db_path.suffix + ".nhr"),
            self.card_db_path.with_suffix(self.card_db_path.suffix + ".nin"),
            self.card_db_path.with_suffix(self.card_db_path.suffix + ".nsq"),
        ]
        if all(p.exists() for p in expected):
            return

        cmd = [
            self._makeblastdb,
            "-in",
            str(self.card_db_path),
            "-dbtype",
            "nucl",
            "-parse_seqids",
        ]
        subprocess.run(cmd, check=True, capture_output=True, text=True)

    @staticmethod
    def _extract_aro_id(seqid: str) -> str:
        if "ARO:" in seqid:
            return seqid.split("ARO:")[1].split("|")[0]
        return "unknown"

    def run_blast(
        self,
        query_fasta: str | Path,
        output_dir: str | Path,
        config: BlastConfig | None = None,
    ) -> pd.DataFrame:
        """
        Run BLASTN query against local CARD DB and return filtered hits.
        """
        cfg = config or BlastConfig()
        self.ensure_blast_db()

        query_path = Path(query_fasta)
        if not query_path.exists():
            raise FileNotFoundError(f"Query FASTA not found: {query_path}")

        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        out_tsv = out_dir / "card_blast_results.tsv"

        fields = (
            "qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
            "evalue bitscore qlen slen"
        )
        cmd = [
            self._blastn,
            "-query",
            str(query_path),
            "-db",
            str(self.card_db_path),
            "-out",
            str(out_tsv),
            "-outfmt",
            f"6 {fields}",
            "-evalue",
            str(cfg.evalue),
            "-max_target_seqs",
            str(cfg.max_target_seqs),
            "-num_threads",
            str(cfg.num_threads),
        ]
        subprocess.run(cmd, check=True, capture_output=True, text=True)
        return self._parse_blast_results(out_tsv, cfg.identity_threshold, cfg.coverage_threshold)

    def _parse_blast_results(
        self,
        blast_tsv: str | Path,
        identity_threshold: float,
        coverage_threshold: float,
    ) -> pd.DataFrame:
        columns = [
            "query_id",
            "subject_id",
            "identity_pct",
            "alignment_length",
            "mismatches",
            "gap_opens",
            "qstart",
            "qend",
            "sstart",
            "send",
            "evalue",
            "bitscore",
            "query_length",
            "subject_length",
        ]
        path = Path(blast_tsv)
        if not path.exists() or path.stat().st_size == 0:
            return pd.DataFrame(columns=columns + ["coverage_pct", "gene_name", "aro_id"])

        df = pd.read_csv(path, sep="\t", header=None, names=columns)
        df["coverage_pct"] = (df["alignment_length"] / df["subject_length"]) * 100.0
        df = df[
            (df["identity_pct"] >= identity_threshold)
            & (df["coverage_pct"] >= coverage_threshold)
        ].copy()

        if df.empty:
            return df

        df["gene_name"] = df["subject_id"].astype(str)
        df["aro_id"] = df["subject_id"].astype(str).map(self._extract_aro_id)
        df = df.sort_values(["gene_name", "identity_pct", "coverage_pct"], ascending=[True, False, False])
        df = df.drop_duplicates(subset=["gene_name"], keep="first").reset_index(drop=True)
        return df

    def extract_gene_presence(
        self,
        fasta_file: str | Path,
        work_dir: str | Path | None = None,
        config: BlastConfig | None = None,
    ) -> dict[str, int]:
        temp_dir = Path(work_dir) if work_dir else Path("temp") / "card_hits_single"
        hits = self.run_blast(fasta_file, temp_dir, config)
        if hits.empty:
            return {}
        return {gene: 1 for gene in hits["gene_name"].astype(str).tolist()}

    def create_gene_presence_matrix(
        self,
        genomes_dir: str | Path,
        output_path: str | Path,
        config: BlastConfig | None = None,
    ) -> pd.DataFrame:
        genomes_path = Path(genomes_dir)
        if not genomes_path.exists():
            raise FileNotFoundError(f"Genomes directory not found: {genomes_path}")

        fasta_files = sorted(
            list(genomes_path.glob("*.fasta")) + list(genomes_path.glob("*.fa"))
        )
        if not fasta_files:
            raise ValueError(f"No FASTA files found in: {genomes_path}")

        all_genes: set[str] = set()
        genome_to_genes: dict[str, set[str]] = {}

        for fasta_file in fasta_files:
            genome_id = fasta_file.stem
            hits = self.run_blast(
                fasta_file,
                Path("temp") / f"card_hits_{genome_id}",
                config=config,
            )
            genes = set(hits["gene_name"].astype(str).tolist()) if not hits.empty else set()
            genome_to_genes[genome_id] = genes
            all_genes.update(genes)

        ordered_genes = sorted(all_genes)
        rows = []
        for genome_id, genes in genome_to_genes.items():
            row = {"genome_id": genome_id}
            for gene in ordered_genes:
                row[gene] = 1 if gene in genes else 0
            rows.append(row)

        matrix = pd.DataFrame(rows)
        out_path = Path(output_path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        matrix.to_csv(out_path, index=False)
        return matrix


def download_card_database(output_dir: str | Path) -> Path:
    """
    Download and extract CARD data archive. Returns CARD nucleotide FASTA path.
    """
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    card_tar = out_dir / "card-data.tar.bz2"
    extract_dir = out_dir / "card-data"
    if not extract_dir.exists():
        urllib.request.urlretrieve("https://card.mcmaster.ca/latest/data", card_tar)
        extract_dir.mkdir(parents=True, exist_ok=True)
        _safe_extract_tar(card_tar, extract_dir)

    matches = list(extract_dir.rglob("*nucleotide_fasta_protein_homolog_model.fasta"))
    if not matches:
        raise FileNotFoundError(
            "CARD nucleotide FASTA not found after extraction. Inspect downloaded files."
        )
    return matches[0]
