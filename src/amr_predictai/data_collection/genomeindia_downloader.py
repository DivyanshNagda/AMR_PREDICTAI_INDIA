from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd
import requests


@dataclass
class GenomeIndiaConfig:
    base_url: str
    login_url: str
    metadata_url: str
    output_dir: Path
    username: str | None = None
    password: str | None = None
    username_env: str | None = None
    password_env: str | None = None
    login_payload: dict[str, Any] | None = None
    timeout_seconds: int = 45
    max_retries: int = 4
    backoff_seconds: float = 2.0
    taxonomy_column: str | None = None
    taxonomy_contains: list[str] | None = None
    genome_id_column: str | None = None
    fasta_url_column: str | None = None
    fasta_id_column: str | None = None
    fasta_url_template: str | None = None
    max_genomes: int | None = None

    @staticmethod
    def from_dict(cfg: dict[str, Any]) -> "GenomeIndiaConfig":
        output_dir = Path(cfg.get("output_dir", "data/genomeindia"))
        return GenomeIndiaConfig(
            base_url=str(cfg.get("base_url", "")).rstrip("/"),
            login_url=str(cfg.get("login_url", "")),
            metadata_url=str(cfg.get("metadata_url", "")),
            output_dir=output_dir,
            username=cfg.get("username"),
            password=cfg.get("password"),
            username_env=cfg.get("username_env"),
            password_env=cfg.get("password_env"),
            login_payload=cfg.get("login_payload"),
            timeout_seconds=int(cfg.get("timeout_seconds", 45)),
            max_retries=int(cfg.get("max_retries", 4)),
            backoff_seconds=float(cfg.get("backoff_seconds", 2.0)),
            taxonomy_column=cfg.get("taxonomy_column"),
            taxonomy_contains=cfg.get("taxonomy_contains"),
            genome_id_column=cfg.get("genome_id_column"),
            fasta_url_column=cfg.get("fasta_url_column"),
            fasta_id_column=cfg.get("fasta_id_column"),
            fasta_url_template=cfg.get("fasta_url_template"),
            max_genomes=cfg.get("max_genomes"),
        )

    def resolve_credentials(self) -> tuple[str | None, str | None]:
        username = self.username
        password = self.password
        if not username and self.username_env:
            username = os.getenv(self.username_env)
        if not password and self.password_env:
            password = os.getenv(self.password_env)
        return username, password


class GenomeIndiaDownloader:
    """
    Best-effort downloader for GenomeIndia data.

    This implementation is intentionally configurable because the portal
    requires registration and may change endpoints or CSV schema.
    """

    def __init__(self, config: GenomeIndiaConfig) -> None:
        if not config.base_url:
            raise ValueError("GenomeIndia base_url is required.")
        if not config.login_url:
            raise ValueError("GenomeIndia login_url is required.")
        if not config.metadata_url:
            raise ValueError("GenomeIndia metadata_url is required.")
        self.config = config
        self.session = requests.Session()

    def _request_with_retry(
        self,
        method: str,
        url: str,
        *,
        params: dict[str, Any] | None = None,
        data: dict[str, Any] | None = None,
    ) -> requests.Response:
        last_error: Exception | None = None
        for attempt in range(1, self.config.max_retries + 1):
            try:
                response = self.session.request(
                    method=method,
                    url=url,
                    params=params,
                    data=data,
                    timeout=self.config.timeout_seconds,
                )
                if response.status_code >= 500 and attempt < self.config.max_retries:
                    time.sleep(self.config.backoff_seconds * attempt)
                    continue
                response.raise_for_status()
                return response
            except Exception as exc:
                last_error = exc
                if attempt >= self.config.max_retries:
                    break
                time.sleep(self.config.backoff_seconds * attempt)
        raise RuntimeError(f"GenomeIndia request failed after retries: {last_error}")

    def login(self) -> None:
        username, password = self.config.resolve_credentials()
        if not username or not password:
            raise ValueError(
                "GenomeIndia credentials missing. Provide username/password or env vars."
            )
        payload = dict(self.config.login_payload or {})
        if not payload:
            payload = {"username": username, "password": password}
        else:
            # Fill placeholders if provided.
            for key, value in list(payload.items()):
                if isinstance(value, str):
                    payload[key] = (
                        value.replace("{username}", username).replace("{password}", password)
                    )
        self._request_with_retry("POST", self.config.login_url, data=payload)

    def download_metadata(self) -> pd.DataFrame:
        self.config.output_dir.mkdir(parents=True, exist_ok=True)
        metadata_path = self.config.output_dir / "metadata.csv"
        response = self._request_with_retry("GET", self.config.metadata_url)
        metadata_path.write_text(response.text, encoding="utf-8")
        df = pd.read_csv(metadata_path)
        return df

    def filter_bacterial_genomes(self, df: pd.DataFrame) -> pd.DataFrame:
        if df.empty:
            return df
        if not self.config.taxonomy_column:
            return df
        column = self.config.taxonomy_column
        if column not in df.columns:
            raise ValueError(f"taxonomy_column '{column}' not found in metadata.")
        tokens = self.config.taxonomy_contains or ["bacteria"]
        mask = df[column].astype(str).str.lower().str.contains("|".join(tokens))
        filtered = df.loc[mask].copy()
        if self.config.max_genomes:
            filtered = filtered.head(int(self.config.max_genomes))
        return filtered

    def _resolve_fasta_url(self, row: pd.Series) -> str:
        if self.config.fasta_url_column and self.config.fasta_url_column in row:
            return str(row[self.config.fasta_url_column])
        if self.config.fasta_id_column and self.config.fasta_url_template:
            file_id = str(row[self.config.fasta_id_column])
            return self.config.fasta_url_template.format(file_id=file_id)
        raise ValueError(
            "Unable to resolve FASTA URL. Provide fasta_url_column or fasta_id_column + fasta_url_template."
        )

    def download_fasta_files(self, df: pd.DataFrame) -> list[dict[str, Any]]:
        sequences_dir = self.config.output_dir / "sequences"
        sequences_dir.mkdir(parents=True, exist_ok=True)
        rows: list[dict[str, Any]] = []
        for idx, row in df.iterrows():
            genome_id = (
                str(row[self.config.genome_id_column])
                if self.config.genome_id_column and self.config.genome_id_column in row
                else f"genome_{idx:05d}"
            )
            url = self._resolve_fasta_url(row)
            out_file = sequences_dir / f"{genome_id}.fasta"
            try:
                response = self._request_with_retry("GET", url)
                out_file.write_text(response.text, encoding="utf-8")
                status = "ok"
            except Exception as exc:
                status = f"error:{exc.__class__.__name__}"
            rows.append(
                {
                    "genome_id": genome_id,
                    "sequence_file": str(out_file) if out_file.exists() else "",
                    "sequence_source": "genomeindia",
                    "status": status,
                    "source_url": url,
                }
            )
        status_df = pd.DataFrame(rows)
        status_df.to_csv(self.config.output_dir / "sequence_status.csv", index=False)
        return rows

    def run(self) -> dict[str, Any]:
        self.login()
        metadata = self.download_metadata()
        filtered = self.filter_bacterial_genomes(metadata)
        seq_rows = self.download_fasta_files(filtered)
        report = {
            "total_metadata_rows": int(len(metadata)),
            "filtered_rows": int(len(filtered)),
            "sequences_downloaded": int(sum(1 for r in seq_rows if r["status"] == "ok")),
            "output_dir": str(self.config.output_dir),
        }
        report_path = self.config.output_dir / "collection_report.json"
        report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
        return report
