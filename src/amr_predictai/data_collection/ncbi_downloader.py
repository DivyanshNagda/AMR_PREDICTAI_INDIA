from __future__ import annotations

import time
from pathlib import Path
from typing import Any

import pandas as pd
from Bio import Entrez


class NCBIDownloader:
    """
    Download bacterial genomes from NCBI with country filtering.
    """

    def __init__(
        self,
        email: str,
        api_key: str | None = None,
        max_retries: int = 4,
        backoff_seconds: float = 0.75,
    ) -> None:
        if not email:
            raise ValueError("NCBI requires a valid email.")
        Entrez.email = email
        if api_key:
            Entrez.api_key = api_key
        self.api_key = api_key
        self.sleep_seconds = 0.11 if api_key else 0.34
        self.max_retries = max(max_retries, 1)
        self.backoff_seconds = max(backoff_seconds, 0.1)

    @staticmethod
    def _safe_close(handle: Any) -> None:
        try:
            handle.close()
        except Exception:
            pass

    def search_genomes(
        self,
        organism: str,
        country: str | None = "India",
        limit: int = 100,
    ) -> list[str]:
        base_query = f'"{organism}"[Organism] AND "complete genome"[Title]'
        if country and str(country).strip().lower() not in {"any", "all", "none"}:
            query = f'{base_query} AND "{country}"[All Fields]'
        else:
            query = base_query
        for attempt in range(1, self.max_retries + 1):
            handle = None
            try:
                handle = Entrez.esearch(
                    db="nucleotide",
                    term=query,
                    retmax=limit,
                    sort="relevance",
                )
                record = Entrez.read(handle)
                return list(record.get("IdList", []))
            except Exception:
                if attempt >= self.max_retries:
                    return []
                time.sleep(self.backoff_seconds * attempt)
            finally:
                self._safe_close(handle)
        return []

    def _fetch_metadata(self, uid: str) -> dict[str, Any]:
        for attempt in range(1, self.max_retries + 1):
            handle = None
            try:
                handle = Entrez.esummary(db="nucleotide", id=uid)
                record = Entrez.read(handle)
                if not record:
                    return {"uid": uid}
                doc = record[0]
                title = str(doc.get("Title", ""))
                metadata = {
                    "uid": uid,
                    "accession": str(doc.get("Caption", uid)),
                    "organism": str(doc.get("Organism", "unknown")),
                    "title": title,
                    "length": int(doc.get("Length", 0)) if doc.get("Length") else 0,
                }
                if "India" in title:
                    metadata["country"] = "India"
                return metadata
            except Exception:
                if attempt >= self.max_retries:
                    return {"uid": uid, "accession": uid, "organism": "unknown"}
                time.sleep(self.backoff_seconds * attempt)
            finally:
                self._safe_close(handle)
        return {"uid": uid, "accession": uid, "organism": "unknown"}

    def fetch_genome(
        self,
        uid: str,
        output_dir: str | Path,
        *,
        skip_existing: bool = False,
    ) -> dict[str, Any] | None:
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)

        metadata = self._fetch_metadata(uid)
        accession = metadata.get("accession", uid)
        fasta_file = output_path / f"{accession}.fasta"
        if skip_existing and fasta_file.exists():
            metadata["fasta_path"] = str(fasta_file)
            metadata["cached"] = True
            return metadata

        try:
            fasta_text = ""
            handle = None
            for attempt in range(1, self.max_retries + 1):
                try:
                    handle = Entrez.efetch(
                        db="nucleotide",
                        id=uid,
                        rettype="fasta",
                        retmode="text",
                    )
                    fasta_text = handle.read()
                    break
                except Exception:
                    if attempt >= self.max_retries:
                        return None
                    time.sleep(self.backoff_seconds * attempt)
                finally:
                    self._safe_close(handle)
        except Exception:
            return None

        fasta_file.write_text(fasta_text, encoding="utf-8")
        metadata["fasta_path"] = str(fasta_file)
        time.sleep(self.sleep_seconds)
        return metadata

    def download_batch(
        self,
        organism_list: list[str],
        output_dir: str | Path,
        country: str | None = "India",
        limit_per_organism: int = 100,
        *,
        skip_existing: bool = False,
    ) -> pd.DataFrame:
        all_rows: list[dict[str, Any]] = []
        base = Path(output_dir)
        base.mkdir(parents=True, exist_ok=True)

        for organism in organism_list:
            uids = self.search_genomes(
                organism=organism,
                country=country,
                limit=limit_per_organism,
            )
            org_dir = base / organism.replace(" ", "_")
            for uid in uids:
                row = self.fetch_genome(uid, org_dir, skip_existing=skip_existing)
                if row:
                    row["organism_query"] = organism
                    row["country_query"] = country or ""
                    all_rows.append(row)

        df = pd.DataFrame(all_rows)
        metadata_path = base / "genome_metadata.csv"
        df.to_csv(metadata_path, index=False)
        return df


def get_eskape_organisms() -> list[str]:
    return [
        "Enterococcus faecium",
        "Staphylococcus aureus",
        "Klebsiella pneumoniae",
        "Acinetobacter baumannii",
        "Pseudomonas aeruginosa",
        "Enterobacter cloacae",
    ]
