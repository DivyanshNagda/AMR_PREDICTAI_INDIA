from __future__ import annotations

import argparse
import json
import shutil
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from statistics import mean
from typing import Any

import pandas as pd

from amr_predictai.data_collection.metadata_builder import build_real_metadata
from amr_predictai.data_collection.ncbi_downloader import NCBIDownloader
from amr_predictai.data_collection.patric_downloader import PATRICDownloader
from amr_predictai.data_collection.genomeindia_downloader import (
    GenomeIndiaConfig,
    GenomeIndiaDownloader,
)
from amr_predictai.data_collection.parser import read_fasta_sequence
from amr_predictai.feature_extraction.gene_extractor import (
    BlastConfig,
    CARDGeneExtractor,
    download_card_database,
)
from amr_predictai.feature_extraction.kmer_counter import KmerVectorizer
from amr_predictai.models.trainer import AMRModelTrainer, TrainingConfig


@dataclass
class PipelineState:
    ast_csv: str | None = None
    metadata_csv: str | None = None
    quality_report_json: str | None = None
    kmer_matrix_csv: str | None = None
    card_matrix_csv: str | None = None
    combined_matrix_csv: str | None = None
    model_file: str | None = None
    metrics_file: str | None = None
    evaluation_file: str | None = None
    release_dir: str | None = None


class AutomatedPipeline:
    """
    End-to-end workflow:
    download (optional) -> prepare_real_data (optional) -> feature extraction
    -> train -> evaluate -> release.
    """

    def __init__(self, config_path: str | Path) -> None:
        self.config_path = Path(config_path).resolve()
        if not self.config_path.exists():
            raise FileNotFoundError(f"Config not found: {self.config_path}")

        self.config = json.loads(self.config_path.read_text(encoding="utf-8"))
        self.project_root = Path(__file__).resolve().parents[2]
        self.output_dir = self._resolve_path(self.config.get("output_dir", "output/pipeline_run"))
        self.output_dir.mkdir(parents=True, exist_ok=True)

        self.dirs = {
            "raw_genomes": self.output_dir / "01_raw_genomes",
            "kmer_features": self.output_dir / "02_kmer_features",
            "card_features": self.output_dir / "03_card_features",
            "combined": self.output_dir / "04_combined_features",
            "models": self.output_dir / "05_models",
            "evaluation": self.output_dir / "06_evaluation",
            "release": self.output_dir / "07_release",
        }
        for d in self.dirs.values():
            d.mkdir(parents=True, exist_ok=True)

        self.log_file = self.output_dir / "pipeline.log"
        self.state = PipelineState()

    def _resolve_path(self, value: str | None) -> Path:
        if value is None:
            return self.config_path.parent
        path = Path(value)
        if path.is_absolute():
            return path
        candidate_config_relative = self.config_path.parent / path
        if candidate_config_relative.exists():
            return candidate_config_relative.resolve()
        return (self.project_root / path).resolve()

    def _resolve_metadata_path(self) -> Path:
        if self.state.metadata_csv:
            path = Path(self.state.metadata_csv)
            if path.exists():
                return path

        data_cfg = self.config.get("data", {})
        metadata_value = data_cfg.get("metadata_csv")
        if not metadata_value:
            raise ValueError(
                "Missing metadata path. Provide config.data.metadata_csv or enable "
                "config.prepare_real_data with output_metadata_csv."
            )
        path = self._resolve_path(metadata_value)
        if not path.exists():
            raise FileNotFoundError(f"Metadata CSV not found: {path}")
        return path

    @staticmethod
    def _is_true(cfg: dict[str, Any], key: str) -> bool:
        return bool(cfg.get(key, False))

    def log(self, message: str) -> None:
        ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        line = f"[{ts}] {message}"
        print(line)
        with self.log_file.open("a", encoding="utf-8") as f:
            f.write(line + "\n")

    def run(self) -> None:
        self.log("=" * 68)
        self.log("AMR-PredictAI India - Automated Pipeline")
        self.log(f"Config: {self.config_path}")
        self.log("=" * 68)

        download_cfg = self.config.get("download", {})
        prepare_cfg = self.config.get("prepare_real_data", {})
        kmer_cfg = self.config.get("kmer", {})
        card_cfg = self.config.get("card", {})
        train_cfg = self.config.get("training", {})
        eval_cfg = self.config.get("evaluation", {})

        if self._is_true(download_cfg, "enabled"):
            self.step_download()

        if self._is_true(prepare_cfg, "enabled"):
            self.step_prepare_real_data()

        metadata_path = self._resolve_metadata_path()
        self.state.metadata_csv = str(metadata_path)
        self.log(f"Using metadata: {metadata_path}")

        if self._is_true(kmer_cfg, "enabled"):
            self.step_kmer_extraction(metadata_path)

        if self._is_true(card_cfg, "enabled"):
            self.step_card_extraction(metadata_path)

        self.step_combine_features()

        if self._is_true(train_cfg, "enabled"):
            self.step_train(metadata_path)

        if self._is_true(eval_cfg, "enabled"):
            self.step_evaluate()

        self.step_release()

        run_summary = {
            "timestamp_utc": datetime.now(UTC).isoformat(),
            "config_path": str(self.config_path),
            "state": asdict(self.state),
        }
        summary_file = self.output_dir / "run_summary.json"
        summary_file.write_text(json.dumps(run_summary, indent=2), encoding="utf-8")
        self.log(f"Run summary: {summary_file}")
        self.log("Pipeline completed.")

    def step_download(self) -> None:
        cfg = self.config.get("download", {})
        source = str(cfg.get("source", "patric")).lower()
        country = str(cfg.get("country", "India"))
        limit = int(cfg.get("limit_per_organism", 50))
        fetch_sequences = bool(cfg.get("fetch_sequences", True))

        self.log("-" * 68)
        self.log(f"STEP 1 - Download ({source})")
        self.log("-" * 68)

        if source == "auto":
            self._step_download_auto(cfg)
            return

        if source == "genomeindia":
            self._step_download_genomeindia(cfg)
            return

        if source == "ncbi":
            email = cfg.get("email")
            if not email:
                raise ValueError("download.email is required for NCBI source.")
            downloader = NCBIDownloader(email=email, api_key=cfg.get("api_key"))
            organisms = cfg.get("organisms", [])
            if not organisms:
                raise ValueError("download.organisms is empty.")
            df = downloader.download_batch(
                organism_list=list(organisms),
                output_dir=self.dirs["raw_genomes"],
                country=country,
                limit_per_organism=limit,
            )
            self.log(f"NCBI records: {len(df)}")
            return

        if source != "patric":
            raise ValueError(f"Unsupported download source: {source}")

        downloader = PATRICDownloader()
        genera = cfg.get("genera", [])
        if not genera:
            raise ValueError("download.genera is empty.")

        all_ast = []
        all_seq_status = []
        for genus in genera:
            self.log(f"Collecting genus: {genus}")
            _genomes, ast_df, seq_df = downloader.collect_genus_data(
                genus=str(genus),
                output_dir=self.dirs["raw_genomes"],
                country=country,
                limit=limit,
                fetch_sequences=fetch_sequences,
            )
            if not ast_df.empty:
                all_ast.append(ast_df)
            if not seq_df.empty:
                all_seq_status.append(seq_df)
            self.log(
                f"Genus {genus}: ast_rows={len(ast_df)}, sequences={len(seq_df)}"
            )

        combined_ast = (
            pd.concat(all_ast, ignore_index=True) if all_ast else pd.DataFrame()
        )
        combined_ast_file = self.dirs["raw_genomes"] / "combined_ast_data.csv"
        combined_ast.to_csv(combined_ast_file, index=False)
        self.state.ast_csv = str(combined_ast_file)

        if all_seq_status:
            seq_status = pd.concat(all_seq_status, ignore_index=True)
            seq_status_file = self.dirs["raw_genomes"] / "combined_sequence_status.csv"
            seq_status.to_csv(seq_status_file, index=False)
            available = int((seq_status["sequence_source"] != "unavailable").sum())
            self.log(f"Sequence availability: {available}/{len(seq_status)}")
        self.log(f"Combined AST rows: {len(combined_ast)} -> {combined_ast_file}")

    def _step_download_genomeindia(self, cfg: dict[str, Any]) -> None:
        self.log("-" * 68)
        self.log("STEP 1 - Download (genomeindia)")
        self.log("-" * 68)

        gi_cfg = cfg.get("genomeindia", {})
        if not gi_cfg:
            raise ValueError("download.genomeindia config is required for genomeindia source.")
        gi_cfg = dict(gi_cfg)
        gi_cfg.setdefault("output_dir", str(self.dirs["raw_genomes"] / "genomeindia"))

        config = GenomeIndiaConfig.from_dict(gi_cfg)
        downloader = GenomeIndiaDownloader(config)
        report = downloader.run()
        report_file = Path(report["output_dir"]) / "collection_report.json"
        self.log(f"GenomeIndia report: {report_file}")

    def _step_download_auto(self, cfg: dict[str, Any]) -> None:
        self.log("-" * 68)
        self.log("STEP 1 - Download (auto)")
        self.log("-" * 68)

        auto_cfg = cfg.get("auto", {})
        if not auto_cfg:
            raise ValueError("download.auto config is required for source=auto.")

        # 1) GenomeIndia
        if auto_cfg.get("genomeindia", {}).get("enabled"):
            self._step_download_genomeindia({"genomeindia": auto_cfg["genomeindia"]})

        # 2) NCBI supplement
        if auto_cfg.get("ncbi", {}).get("enabled"):
            ncbi_cfg = auto_cfg["ncbi"]
            email = ncbi_cfg.get("email")
            if not email:
                raise ValueError("download.auto.ncbi.email is required.")
            downloader = NCBIDownloader(email=email, api_key=ncbi_cfg.get("api_key"))
            organisms = ncbi_cfg.get("organisms", [])
            if not organisms:
                raise ValueError("download.auto.ncbi.organisms is empty.")
            output_dir = self.dirs["raw_genomes"] / "ncbi"
            df = downloader.download_batch(
                organism_list=list(organisms),
                output_dir=output_dir,
                country=str(ncbi_cfg.get("country", "India")),
                limit_per_organism=int(ncbi_cfg.get("limit_per_organism", 50)),
            )
            self.log(f"NCBI records: {len(df)} -> {output_dir}")

        # 3) PATRIC labels (AST + sequences)
        if auto_cfg.get("patric", {}).get("enabled"):
            patric_cfg = auto_cfg["patric"]
            downloader = PATRICDownloader(
                max_retries=int(patric_cfg.get("max_retries", 4)),
                backoff_seconds=float(patric_cfg.get("backoff_seconds", 2.0)),
                timeout_seconds=int(patric_cfg.get("timeout_seconds", 45)),
            )
            genera = patric_cfg.get("genera", [])
            if not genera:
                raise ValueError("download.auto.patric.genera is empty.")
            country = str(patric_cfg.get("country", "India"))
            limit = int(patric_cfg.get("limit_per_organism", 50))
            fetch_sequences = bool(patric_cfg.get("fetch_sequences", True))

            all_ast = []
            all_seq_status = []
            for genus in genera:
                self.log(f"Collecting genus: {genus}")
                _genomes, ast_df, seq_df = downloader.collect_genus_data(
                    genus=str(genus),
                    output_dir=self.dirs["raw_genomes"],
                    country=country,
                    limit=limit,
                    fetch_sequences=fetch_sequences,
                )
                if not ast_df.empty:
                    all_ast.append(ast_df)
                if not seq_df.empty:
                    all_seq_status.append(seq_df)
                self.log(
                    f"Genus {genus}: ast_rows={len(ast_df)}, sequences={len(seq_df)}"
                )

            combined_ast = (
                pd.concat(all_ast, ignore_index=True) if all_ast else pd.DataFrame()
            )
            combined_ast_file = self.dirs["raw_genomes"] / "combined_ast_data.csv"
            combined_ast.to_csv(combined_ast_file, index=False)
            self.state.ast_csv = str(combined_ast_file)

            if all_seq_status:
                seq_status = pd.concat(all_seq_status, ignore_index=True)
                seq_status_file = (
                    self.dirs["raw_genomes"] / "combined_sequence_status.csv"
                )
                seq_status.to_csv(seq_status_file, index=False)
                available = int((seq_status["sequence_source"] != "unavailable").sum())
                self.log(f"Sequence availability: {available}/{len(seq_status)}")
            self.log(
                f"Combined AST rows: {len(combined_ast)} -> {combined_ast_file}"
            )

    def step_prepare_real_data(self) -> None:
        cfg = self.config.get("prepare_real_data", {})
        force = bool(cfg.get("force", False))
        output_metadata_csv = self._resolve_path(
            cfg.get("output_metadata_csv", self.dirs["raw_genomes"] / "metadata_real.csv")
        )
        output_quality_json = self._resolve_path(
            cfg.get(
                "output_quality_report_json",
                output_metadata_csv.parent / "metadata_quality_report.json",
            )
        )
        output_ast_normalized = self._resolve_path(
            cfg.get("output_ast_normalized_csv", output_metadata_csv.parent / "ast_normalized.csv")
        )

        if output_metadata_csv.exists() and output_quality_json.exists() and not force:
            self.log("STEP 1.5 - Prepare real data skipped (existing outputs + force=false)")
            self.state.metadata_csv = str(output_metadata_csv)
            self.state.quality_report_json = str(output_quality_json)
            return

        ast_csv_cfg = cfg.get("ast_csv")
        if ast_csv_cfg:
            ast_csv = self._resolve_path(ast_csv_cfg)
        elif self.state.ast_csv:
            ast_csv = Path(self.state.ast_csv)
        else:
            ast_csv = self.dirs["raw_genomes"] / "combined_ast_data.csv"
        if not ast_csv.exists():
            raise FileNotFoundError(
                f"prepare_real_data AST CSV not found: {ast_csv}. Provide prepare_real_data.ast_csv or enable download."
            )

        manual_ast_cfg = cfg.get("manual_ast_csv")
        if manual_ast_cfg:
            manual_ast_path = self._resolve_path(manual_ast_cfg)
            if manual_ast_path.exists():
                output_ast_combined = self._resolve_path(
                    cfg.get(
                        "output_ast_combined_csv",
                        output_metadata_csv.parent / "combined_ast_with_manual.csv",
                    )
                )
                prefer_manual = bool(cfg.get("manual_overrides", True))
                ast_csv = self._merge_ast_sources(
                    primary_ast=ast_csv,
                    manual_ast=manual_ast_path,
                    output_ast=output_ast_combined,
                    prefer_manual=prefer_manual,
                )
                self.log(f"Combined AST (manual merge): {ast_csv}")
            else:
                self.log(f"Manual AST not found, skipping merge: {manual_ast_path}")

        seq_dir_cfg = cfg.get("sequence_dir")
        if seq_dir_cfg:
            sequence_dir = self._resolve_path(seq_dir_cfg)
        else:
            sequence_dir = self.dirs["raw_genomes"] / "sequences"

        self.log("-" * 68)
        self.log("STEP 1.5 - Prepare real metadata from AST + sequences")
        self.log("-" * 68)

        result = build_real_metadata(
            ast_csv=ast_csv,
            sequence_dir=sequence_dir,
            output_metadata_csv=output_metadata_csv,
            output_quality_report_json=output_quality_json,
            output_ast_normalized_csv=output_ast_normalized,
        )
        self.state.ast_csv = str(ast_csv)
        self.state.metadata_csv = str(result.metadata_csv)
        self.state.quality_report_json = str(result.quality_report_json)
        self.log(
            f"Real metadata generated: {result.metadata_csv} "
            f"(genomes={result.records['genomes_in_final_metadata']})"
        )

    @staticmethod
    def _ensure_long_ast(ast_df: pd.DataFrame) -> pd.DataFrame:
        required = {"genome_id", "antibiotic", "resistant_phenotype"}
        if required.issubset(ast_df.columns):
            return ast_df

        if "genome_id" not in ast_df.columns:
            raise ValueError("AST data must include genome_id column.")

        meta_cols = {
            "genome_id",
            "organism",
            "country",
            "data_source",
            "data_origin",
            "curation_status",
            "curation_notes",
            "notes",
        }
        antibiotic_cols = [c for c in ast_df.columns if c not in meta_cols]
        if not antibiotic_cols:
            raise ValueError(
                "Unable to infer antibiotic columns from AST data. Provide long format "
                "with antibiotic/resistant_phenotype columns."
            )
        long_df = ast_df.melt(
            id_vars=[c for c in ast_df.columns if c in meta_cols],
            value_vars=antibiotic_cols,
            var_name="antibiotic",
            value_name="resistant_phenotype",
        )
        long_df = long_df.dropna(subset=["resistant_phenotype"])
        long_df = long_df[long_df["resistant_phenotype"].astype(str).str.strip() != ""]
        return long_df

    def _merge_ast_sources(
        self,
        primary_ast: Path,
        manual_ast: Path,
        output_ast: Path,
        prefer_manual: bool,
    ) -> Path:
        primary_df = pd.read_csv(primary_ast)
        manual_df = pd.read_csv(manual_ast)
        primary_df = self._ensure_long_ast(primary_df)
        manual_df = self._ensure_long_ast(manual_df)

        primary_df["genome_id"] = primary_df["genome_id"].astype(str)
        manual_df["genome_id"] = manual_df["genome_id"].astype(str)
        primary_df["antibiotic"] = primary_df["antibiotic"].astype(str)
        manual_df["antibiotic"] = manual_df["antibiotic"].astype(str)

        combined = pd.concat([primary_df, manual_df], ignore_index=True)
        if prefer_manual:
            combined = combined.drop_duplicates(
                subset=["genome_id", "antibiotic"],
                keep="last",
            )
        else:
            combined = combined.drop_duplicates(
                subset=["genome_id", "antibiotic"],
                keep="first",
            )

        output_ast.parent.mkdir(parents=True, exist_ok=True)
        combined.to_csv(output_ast, index=False)
        return output_ast

    @staticmethod
    def _resolve_seq_path(metadata_path: Path, seq_file: str) -> Path:
        p = Path(seq_file)
        if p.is_absolute():
            return p
        return (metadata_path.parent / p).resolve()

    def step_kmer_extraction(self, metadata_path: Path) -> None:
        cfg = self.config.get("kmer", {})
        k = int(cfg.get("k", 7))
        top_n = int(cfg.get("top_n", 1000))

        self.log("-" * 68)
        self.log("STEP 2 - K-mer matrix")
        self.log("-" * 68)

        df = pd.read_csv(metadata_path)
        sequences = []
        genome_ids = []
        for _, row in df.iterrows():
            seq_path = self._resolve_seq_path(metadata_path, str(row["sequence_file"]))
            sequences.append(read_fasta_sequence(seq_path))
            genome_ids.append(str(row["genome_id"]))

        vec = KmerVectorizer(k=k, top_kmers=top_n)
        X = vec.fit_transform(sequences)
        columns = [f"kmer_{idx:04d}" for idx in range(X.shape[1])]
        matrix = pd.DataFrame(X, columns=columns)
        matrix.insert(0, "genome_id", genome_ids)
        out_file = self.dirs["kmer_features"] / "kmer_matrix.csv"
        matrix.to_csv(out_file, index=False)

        vocab_file = self.dirs["kmer_features"] / "kmer_vocabulary.json"
        vocab_file.write_text(json.dumps(vec.vocabulary_, indent=2), encoding="utf-8")
        self.state.kmer_matrix_csv = str(out_file)
        self.log(f"K-mer matrix: {out_file} ({matrix.shape[0]} x {matrix.shape[1] - 1})")

    def step_card_extraction(self, metadata_path: Path) -> None:
        cfg = self.config.get("card", {})
        card_db_cfg = cfg.get("card_fasta")
        blast_cfg = BlastConfig(
            identity_threshold=float(cfg.get("identity_threshold", 80.0)),
            coverage_threshold=float(cfg.get("coverage_threshold", 70.0)),
            evalue=float(cfg.get("evalue", 1e-10)),
            max_target_seqs=int(cfg.get("max_target_seqs", 10)),
            num_threads=int(cfg.get("num_threads", 4)),
        )

        self.log("-" * 68)
        self.log("STEP 3 - CARD matrix")
        self.log("-" * 68)

        if card_db_cfg:
            card_fasta = self._resolve_path(card_db_cfg)
        else:
            card_fasta = download_card_database(self.output_dir / "card_db")

        extractor = CARDGeneExtractor(card_fasta)
        df = pd.read_csv(metadata_path)

        all_genes: set[str] = set()
        genome_to_genes: dict[str, set[str]] = {}
        for _, row in df.iterrows():
            genome_id = str(row["genome_id"])
            seq_path = self._resolve_seq_path(metadata_path, str(row["sequence_file"]))
            genes = extractor.extract_gene_presence(
                fasta_file=seq_path,
                work_dir=self.output_dir / "temp" / f"card_hits_{genome_id}",
                config=blast_cfg,
            )
            gene_set = set(genes.keys())
            genome_to_genes[genome_id] = gene_set
            all_genes.update(gene_set)

        ordered_genes = sorted(all_genes)
        rows = []
        for genome_id, gene_set in genome_to_genes.items():
            row = {"genome_id": genome_id}
            for gene in ordered_genes:
                row[gene] = 1 if gene in gene_set else 0
            rows.append(row)

        matrix = pd.DataFrame(rows)
        out_file = self.dirs["card_features"] / "card_gene_matrix.csv"
        matrix.to_csv(out_file, index=False)
        self.state.card_matrix_csv = str(out_file)
        self.log(f"CARD matrix: {out_file} ({len(matrix)} genomes, {len(ordered_genes)} genes)")

    def step_combine_features(self) -> None:
        self.log("-" * 68)
        self.log("STEP 4 - Combine feature matrices")
        self.log("-" * 68)

        if not self.state.kmer_matrix_csv:
            self.log("K-mer step disabled; no combined matrix generated.")
            return

        kmer_df = pd.read_csv(self.state.kmer_matrix_csv)
        if self.state.card_matrix_csv:
            card_df = pd.read_csv(self.state.card_matrix_csv)
            combined = pd.merge(kmer_df, card_df, on="genome_id", how="inner")
            feature_types = ["kmer", "card"]
        else:
            combined = kmer_df
            feature_types = ["kmer"]

        out_file = self.dirs["combined"] / "feature_matrix.csv"
        combined.to_csv(out_file, index=False)
        info = {
            "n_samples": int(len(combined)),
            "n_features": int(max(len(combined.columns) - 1, 0)),
            "feature_types": feature_types,
        }
        info_file = self.dirs["combined"] / "feature_info.json"
        info_file.write_text(json.dumps(info, indent=2), encoding="utf-8")
        self.state.combined_matrix_csv = str(out_file)
        self.log(f"Combined matrix: {out_file} ({combined.shape[0]} x {combined.shape[1] - 1})")

    def step_train(self, metadata_path: Path) -> None:
        cfg = self.config.get("training", {})
        eval_cfg = self.config.get("evaluation", {})
        self.log("-" * 68)
        self.log("STEP 5 - Train models")
        self.log("-" * 68)

        tc = TrainingConfig(
            kmer_size=int(cfg.get("kmer_size", self.config.get("kmer", {}).get("k", 7))),
            top_kmers=int(cfg.get("top_kmers", self.config.get("kmer", {}).get("top_n", 1200))),
            test_size=float(cfg.get("test_size", 0.2)),
            random_state=int(cfg.get("random_state", 42)),
            n_estimators=int(cfg.get("n_estimators", 300)),
            max_depth=cfg.get("max_depth"),
            cv_folds=int(eval_cfg.get("cross_validation", 5)),
            min_samples_per_antibiotic=int(cfg.get("min_samples_per_antibiotic", 10)),
        )
        trainer = AMRModelTrainer(tc)

        antibiotics = cfg.get("antibiotics")
        antibiotic_columns = None
        if antibiotics:
            antibiotic_columns = [
                f"ab_{a}" if not str(a).startswith("ab_") else str(a) for a in antibiotics
            ]

        artifacts, metrics = trainer.train(
            metadata_csv=metadata_path,
            antibiotic_columns=antibiotic_columns,
            card_features_csv=self.state.card_matrix_csv,
        )

        model_file = self.dirs["models"] / "amr_model.joblib"
        metrics_file = self.dirs["models"] / "train_metrics.json"
        trainer.save(artifacts, model_file)
        metrics_file.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

        self.state.model_file = str(model_file)
        self.state.metrics_file = str(metrics_file)
        self.log(f"Model: {model_file}")
        self.log(f"Train metrics: {metrics_file}")

    def step_evaluate(self) -> None:
        self.log("-" * 68)
        self.log("STEP 6 - Evaluate")
        self.log("-" * 68)

        if not self.state.metrics_file:
            self.log("Training disabled; evaluation skipped.")
            return

        metrics = json.loads(Path(self.state.metrics_file).read_text(encoding="utf-8"))
        holdout = metrics.get("holdout_metrics", {})
        antibiotic_scores = [
            float(v["accuracy"])
            for v in holdout.values()
            if isinstance(v, dict) and isinstance(v.get("accuracy"), (float, int))
        ]
        avg_acc = float(mean(antibiotic_scores)) if antibiotic_scores else 0.0
        target = float(self.config.get("evaluation", {}).get("target_accuracy", 0.85))

        label_coverage = None
        if self.state.quality_report_json and Path(self.state.quality_report_json).exists():
            label_coverage = json.loads(Path(self.state.quality_report_json).read_text(encoding="utf-8"))

        evaluation = {
            "pathogen_accuracy": metrics.get("pathogen_accuracy"),
            "avg_antibiotic_accuracy": avg_acc,
            "trained_antibiotics": metrics.get("trained_antibiotics", []),
            "target_accuracy": target,
            "target_met": avg_acc >= target,
            "holdout_metrics": holdout,
            "cv_metrics": metrics.get("cv_metrics", {}),
            "antibiotic_status": metrics.get("antibiotic_status", {}),
            "label_coverage": label_coverage,
            "notes": (
                "Accuracy is dataset-dependent. Treat as internal validation only until "
                "external clinical validation is completed."
            ),
        }
        out_file = self.dirs["evaluation"] / "evaluation_report.json"
        out_file.write_text(json.dumps(evaluation, indent=2), encoding="utf-8")
        self.state.evaluation_file = str(out_file)
        self.log(f"Evaluation report: {out_file}")

    def step_release(self) -> None:
        self.log("-" * 68)
        self.log("STEP 7 - Prepare release artifacts")
        self.log("-" * 68)

        release_dir = self.dirs["release"]
        release_dir.mkdir(parents=True, exist_ok=True)
        self.state.release_dir = str(release_dir)

        copy_pairs = []
        if self.state.model_file:
            copy_pairs.append((Path(self.state.model_file), release_dir / "amr_model.joblib"))
        if self.state.metrics_file:
            copy_pairs.append((Path(self.state.metrics_file), release_dir / "train_metrics.json"))
        if self.state.evaluation_file:
            copy_pairs.append((Path(self.state.evaluation_file), release_dir / "evaluation_report.json"))
        if self.state.quality_report_json:
            copy_pairs.append(
                (Path(self.state.quality_report_json), release_dir / "metadata_quality_report.json")
            )
        if self.state.card_matrix_csv:
            copy_pairs.append((Path(self.state.card_matrix_csv), release_dir / "card_gene_matrix.csv"))
        if self.state.combined_matrix_csv:
            copy_pairs.append((Path(self.state.combined_matrix_csv), release_dir / "feature_matrix.csv"))

        for src, dst in copy_pairs:
            if src.exists():
                shutil.copy2(src, dst)

        notes = {
            "version": str(self.config.get("version", "0.1.0")),
            "created_utc": datetime.now(UTC).isoformat(),
            "state": asdict(self.state),
        }
        (release_dir / "release_notes.json").write_text(
            json.dumps(notes, indent=2),
            encoding="utf-8",
        )
        self.log(f"Release directory: {release_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description="AMR-PredictAI India automated pipeline")
    parser.add_argument("--config", "-c", required=True, help="Path to JSON config file")
    args = parser.parse_args()
    pipeline = AutomatedPipeline(args.config)
    pipeline.run()


if __name__ == "__main__":
    main()
