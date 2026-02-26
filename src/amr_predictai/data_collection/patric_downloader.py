from __future__ import annotations

import time
from pathlib import Path
from typing import Any
from urllib.parse import quote_plus

import pandas as pd
import requests


class PATRICDownloader:
    """
    Download genome metadata and AMR phenotype records from BV-BRC/PATRIC APIs.

    Note:
    The API uses RQL-style query syntax, e.g.:
    - eq(field,value)
    - and(eq(a,x),eq(b,y))
    - limit(100)
    """

    def __init__(
        self,
        timeout_seconds: int = 45,
        max_retries: int = 4,
        backoff_seconds: float = 2.0,
    ) -> None:
        self.base_url = "https://patricbrc.org/api"
        self.timeout_seconds = timeout_seconds
        self.max_retries = max_retries
        self.backoff_seconds = backoff_seconds

    def _endpoint_url(self, endpoint: str) -> str:
        return f"{self.base_url}/{endpoint}/"

    def _request_with_retry(
        self,
        method: str,
        url: str,
        *,
        params: dict[str, Any] | None = None,
    ) -> requests.Response:
        last_error: Exception | None = None
        for attempt in range(1, self.max_retries + 1):
            try:
                response = requests.request(
                    method=method,
                    url=url,
                    params=params,
                    timeout=self.timeout_seconds,
                )
                # Retry server-side failures.
                if response.status_code >= 500 and attempt < self.max_retries:
                    time.sleep(self.backoff_seconds * attempt)
                    continue
                response.raise_for_status()
                return response
            except Exception as exc:
                last_error = exc
                if attempt >= self.max_retries:
                    break
                time.sleep(self.backoff_seconds * attempt)
        raise RuntimeError(f"PATRIC request failed after retries: {last_error}")

    def _get_json_rql(self, endpoint: str, rql_query: str) -> list[dict[str, Any]]:
        url = self._endpoint_url(endpoint) + "?" + rql_query
        response = self._request_with_retry("GET", url)
        payload = response.json()
        if isinstance(payload, list):
            return payload
        # Some deployments may return {"response": {"docs": [...]}} style payloads.
        return payload.get("response", {}).get("docs", [])

    def _get_text(self, endpoint: str, params: dict[str, Any] | None = None) -> str:
        response = self._request_with_retry(
            "GET",
            self._endpoint_url(endpoint),
            params=params,
        )
        return response.text

    def search_genomes(
        self,
        genus: str,
        country: str = "India",
        limit: int = 100,
    ) -> pd.DataFrame:
        filter_expr = f"and(eq(genus,{genus}),eq(isolation_country,{country}))"
        records = self._get_json_rql("genome", f"{filter_expr}&limit({limit})")
        rows = []
        for doc in records:
            rows.append(
                {
                    "genome_id": doc.get("genome_id"),
                    "genome_name": doc.get("genome_name"),
                    "organism": doc.get("organism_name") or doc.get("genome_name"),
                    "country": doc.get("isolation_country"),
                    "collection_date": doc.get("collection_date"),
                    "host": doc.get("host_name"),
                    "disease": doc.get("disease"),
                    "genbank_accessions": doc.get("genbank_accessions"),
                }
            )
        return pd.DataFrame(rows)

    def get_ast_data(self, genome_id: str) -> pd.DataFrame:
        records = self._get_json_rql("genome_amr", f"eq(genome_id,{genome_id})&limit(500)")
        rows = []
        for doc in records:
            rows.append(
                {
                    "genome_id": doc.get("genome_id"),
                    "antibiotic": doc.get("antibiotic"),
                    "resistant_phenotype": doc.get("resistant_phenotype"),
                    "measurement": doc.get("measurement"),
                    "measurement_sign": doc.get("measurement_sign"),
                    "laboratory_typing_method": doc.get("laboratory_typing_method"),
                }
            )
        return pd.DataFrame(rows)

    def _fetch_sequence_from_patric(self, genome_id: str) -> str | None:
        # Preferred route: FASTA response from genome_sequence endpoint.
        url = (
            f"{self._endpoint_url('genome_sequence')}"
            f"?eq(genome_id,{genome_id})&limit(5000)&http_accept=application/dna+fasta"
        )
        try:
            response = self._request_with_retry("GET", url)
        except Exception:
            return None
        text = response.text.strip()
        if text.startswith(">"):
            return text + "\n"
        return None

    def _fetch_sequence_from_ncbi(self, accession: str) -> str | None:
        if not accession:
            return None
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
            f"db=nuccore&id={quote_plus(accession)}&rettype=fasta&retmode=text"
        )
        try:
            response = requests.get(url, timeout=self.timeout_seconds)
            response.raise_for_status()
        except Exception:
            return None
        text = response.text.strip()
        if text.startswith(">"):
            return text + "\n"
        return None

    def fetch_genome_fasta(
        self,
        genome_id: str,
        output_dir: str | Path,
        genbank_accessions: str | None = None,
    ) -> tuple[Path | None, str]:
        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        out_file = out_dir / f"{genome_id}.fasta"
        if out_file.exists():
            return out_file, "cached"

        sequence = self._fetch_sequence_from_patric(genome_id)
        source = "patric_api"
        if sequence is None:
            source = "ncbi_fallback"
            acc = ""
            if genbank_accessions:
                acc = str(genbank_accessions).split(",")[0].strip()
            sequence = self._fetch_sequence_from_ncbi(acc)

        if sequence is None:
            return None, "unavailable"

        out_file.write_text(sequence, encoding="utf-8")
        return out_file, source

    def collect_genus_data(
        self,
        genus: str,
        output_dir: str | Path,
        country: str = "India",
        limit: int = 100,
        fetch_sequences: bool = True,
    ) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
        out_dir = Path(output_dir)
        raw_dir = out_dir / "raw"
        seq_dir = out_dir / "sequences"
        raw_dir.mkdir(parents=True, exist_ok=True)
        seq_dir.mkdir(parents=True, exist_ok=True)

        genomes = self.search_genomes(genus=genus, country=country, limit=limit)
        ast_parts = []
        sequence_rows: list[dict[str, Any]] = []

        for _, row in genomes.iterrows():
            genome_id = str(row["genome_id"])
            ast = self.get_ast_data(genome_id)
            if not ast.empty:
                ast["genome_name"] = row.get("genome_name")
                ast["organism"] = row.get("organism")
                ast["country"] = row.get("country")
                ast_parts.append(ast)

            if fetch_sequences:
                fasta_path, source = self.fetch_genome_fasta(
                    genome_id=genome_id,
                    output_dir=seq_dir,
                    genbank_accessions=row.get("genbank_accessions"),
                )
                sequence_rows.append(
                    {
                        "genome_id": genome_id,
                        "sequence_file": str(fasta_path) if fasta_path else "",
                        "sequence_source": source,
                    }
                )

        ast_df = pd.concat(ast_parts, ignore_index=True) if ast_parts else pd.DataFrame()
        seq_df = pd.DataFrame(sequence_rows)

        genomes_file = raw_dir / f"{genus}_genomes.csv"
        ast_file = raw_dir / f"{genus}_ast.csv"
        seq_file = raw_dir / f"{genus}_sequence_status.csv"
        genomes.to_csv(genomes_file, index=False)
        ast_df.to_csv(ast_file, index=False)
        seq_df.to_csv(seq_file, index=False)
        return genomes, ast_df, seq_df

    def download_with_ast(
        self,
        genus: str,
        output_dir: str | Path,
        country: str = "India",
        limit: int = 100,
    ) -> pd.DataFrame:
        _genomes, combined, _seq = self.collect_genus_data(
            genus=genus,
            output_dir=output_dir,
            country=country,
            limit=limit,
            fetch_sequences=False,
        )
        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        out_file = out_dir / f"{genus}_ast_data.csv"
        combined.to_csv(out_file, index=False)
        return combined
