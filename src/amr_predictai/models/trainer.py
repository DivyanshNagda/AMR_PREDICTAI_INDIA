from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from statistics import mean, stdev
from typing import Any

import joblib
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    accuracy_score,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedKFold, train_test_split

from amr_predictai.data_collection.parser import read_fasta_sequence
from amr_predictai.feature_extraction.kmer_counter import KmerVectorizer
from amr_predictai.utils.io import load_metadata


@dataclass
class TrainingConfig:
    kmer_size: int = 7
    top_kmers: int = 1200
    test_size: float = 0.2
    random_state: int = 42
    n_estimators: int = 300
    max_depth: int | None = None
    cv_folds: int = 5
    min_samples_per_antibiotic: int = 10


class AMRModelTrainer:
    def __init__(self, config: TrainingConfig) -> None:
        self.config = config
        self.vectorizer = KmerVectorizer(k=config.kmer_size, top_kmers=config.top_kmers)

    @staticmethod
    def _resolve_sequence_path(metadata_path: Path, seq_file: str) -> Path:
        seq_path = Path(seq_file)
        if seq_path.is_absolute():
            return seq_path
        return metadata_path.parent / seq_path

    def _load_sequences(self, metadata: pd.DataFrame, metadata_path: Path) -> list[str]:
        sequences = []
        for seq_file in metadata["sequence_file"].astype(str):
            seq_path = self._resolve_sequence_path(metadata_path, seq_file)
            sequences.append(read_fasta_sequence(seq_path))
        return sequences

    @staticmethod
    def prepare_features(
        kmer_features: pd.DataFrame,
        card_features: pd.DataFrame | None = None,
    ) -> pd.DataFrame:
        if "genome_id" not in kmer_features.columns:
            raise ValueError("kmer_features must include 'genome_id'.")
        if card_features is None:
            return kmer_features
        if "genome_id" not in card_features.columns:
            raise ValueError("card_features must include 'genome_id'.")
        merged = pd.merge(kmer_features, card_features, on="genome_id", how="inner")
        if merged.empty:
            raise ValueError(
                "No overlapping genome_id between k-mer features and CARD features."
            )
        return merged

    @staticmethod
    def _build_classifier(config: TrainingConfig) -> RandomForestClassifier:
        return RandomForestClassifier(
            n_estimators=config.n_estimators,
            max_depth=config.max_depth,
            class_weight="balanced_subsample",
            random_state=config.random_state,
            n_jobs=-1,
        )

    @staticmethod
    def _stratify_or_none(labels: np.ndarray) -> np.ndarray | None:
        unique, counts = np.unique(labels, return_counts=True)
        if len(unique) < 2:
            return None
        if counts.min() < 2:
            return None
        return labels

    @staticmethod
    def _compute_auroc(
        y_true: np.ndarray,
        y_proba: np.ndarray | None,
        classes: np.ndarray,
    ) -> tuple[float | None, str | None]:
        if y_proba is None:
            return None, "predict_proba_unavailable"
        unique = np.unique(y_true)
        if len(unique) < 2:
            return None, "single_class_truth"
        try:
            if len(classes) == 2:
                positive_class = classes[1]
                positive_scores = y_proba[:, 1]
                y_binary = (y_true == positive_class).astype(int)
                return float(roc_auc_score(y_binary, positive_scores)), None
            return float(
                roc_auc_score(
                    y_true,
                    y_proba,
                    labels=classes,
                    multi_class="ovr",
                    average="macro",
                )
            ), None
        except Exception as exc:
            return None, f"auroc_unavailable:{exc.__class__.__name__}"

    def _fold_metrics(
        self,
        y_true: np.ndarray,
        y_pred: np.ndarray,
        y_proba: np.ndarray | None,
        classes: np.ndarray,
    ) -> dict[str, float | None | str]:
        auroc, auroc_reason = self._compute_auroc(y_true, y_proba, classes)
        return {
            "accuracy": float(accuracy_score(y_true, y_pred)),
            "precision_macro": float(
                precision_score(y_true, y_pred, average="macro", zero_division=0)
            ),
            "recall_macro": float(
                recall_score(y_true, y_pred, average="macro", zero_division=0)
            ),
            "f1_macro": float(f1_score(y_true, y_pred, average="macro", zero_division=0)),
            "precision_weighted": float(
                precision_score(y_true, y_pred, average="weighted", zero_division=0)
            ),
            "recall_weighted": float(
                recall_score(y_true, y_pred, average="weighted", zero_division=0)
            ),
            "f1_weighted": float(
                f1_score(y_true, y_pred, average="weighted", zero_division=0)
            ),
            "auroc": auroc,
            "auroc_reason": auroc_reason,
        }

    @staticmethod
    def _summarize_fold_metrics(
        fold_metrics: list[dict[str, float | None | str]],
    ) -> dict[str, dict[str, float | None]]:
        metric_names = [
            "accuracy",
            "precision_macro",
            "recall_macro",
            "f1_macro",
            "precision_weighted",
            "recall_weighted",
            "f1_weighted",
            "auroc",
        ]
        summary: dict[str, dict[str, float | None]] = {}
        for name in metric_names:
            values = [m[name] for m in fold_metrics if isinstance(m[name], float)]
            if not values:
                summary[name] = {"mean": None, "std": None}
                continue
            summary[name] = {
                "mean": float(mean(values)),
                "std": float(stdev(values)) if len(values) > 1 else 0.0,
            }
        return summary

    def _compute_cv_metrics(
        self,
        X: np.ndarray,
        y: np.ndarray,
    ) -> tuple[dict[str, Any], str | None]:
        min_class_count = int(np.min(np.unique(y, return_counts=True)[1]))
        n_splits = min(self.config.cv_folds, min_class_count)
        if n_splits < 2:
            return {"folds": n_splits, "metrics": {}}, "insufficient_class_samples_for_cv"

        skf = StratifiedKFold(
            n_splits=n_splits,
            shuffle=True,
            random_state=self.config.random_state,
        )
        fold_results: list[dict[str, float | None | str]] = []
        base_model = self._build_classifier(self.config)

        for train_idx, test_idx in skf.split(X, y):
            model = clone(base_model)
            X_train, X_test = X[train_idx], X[test_idx]
            y_train, y_test = y[train_idx], y[test_idx]
            model.fit(X_train, y_train)
            y_pred = model.predict(X_test)
            y_proba = model.predict_proba(X_test) if hasattr(model, "predict_proba") else None
            fold_results.append(self._fold_metrics(y_test, y_pred, y_proba, model.classes_))

        auroc_reasons = sorted(
            {
                str(m["auroc_reason"])
                for m in fold_results
                if isinstance(m.get("auroc_reason"), str) and m.get("auroc") is None
            }
        )
        return (
            {
                "folds": n_splits,
                "metrics": self._summarize_fold_metrics(fold_results),
                "auroc_notes": auroc_reasons,
            },
            None,
        )

    def train(
        self,
        metadata_csv: str | Path,
        antibiotic_columns: list[str] | None = None,
        card_features_csv: str | Path | None = None,
    ) -> tuple[dict, dict]:
        metadata_path = Path(metadata_csv)
        df = load_metadata(metadata_path)
        sequences = self._load_sequences(df, metadata_path)
        X_kmer = self.vectorizer.fit_transform(sequences)
        kmer_cols = [f"kmer_{i:04d}" for i in range(X_kmer.shape[1])]
        kmer_df = pd.DataFrame(X_kmer, columns=kmer_cols)
        kmer_df.insert(0, "genome_id", df["genome_id"].astype(str).values)

        card_gene_columns: list[str] = []
        card_features_df: pd.DataFrame | None = None
        if card_features_csv:
            card_path = Path(card_features_csv)
            if not card_path.exists():
                raise FileNotFoundError(f"CARD feature matrix not found: {card_path}")
            card_features_df = pd.read_csv(card_path)
            card_features_df["genome_id"] = card_features_df["genome_id"].astype(str)
            card_gene_columns = [c for c in card_features_df.columns if c != "genome_id"]

        combined_features = self.prepare_features(kmer_df, card_features_df)
        feature_indexed = combined_features.set_index("genome_id")

        aligned_df = df.copy()
        aligned_df["genome_id"] = aligned_df["genome_id"].astype(str)
        aligned_df = aligned_df[aligned_df["genome_id"].isin(feature_indexed.index)].copy()
        if aligned_df.empty:
            raise ValueError("No training samples remain after feature alignment.")

        aligned_features = feature_indexed.loc[aligned_df["genome_id"]]
        feature_names = list(aligned_features.columns)
        X = aligned_features.to_numpy(dtype=np.float32)

        y_organism = aligned_df["organism"].astype(str).values
        X_train, X_test, y_train, y_test = train_test_split(
            X,
            y_organism,
            test_size=self.config.test_size,
            random_state=self.config.random_state,
            stratify=self._stratify_or_none(y_organism),
        )
        pathogen_model = self._build_classifier(self.config)
        pathogen_model.fit(X_train, y_train)
        pathogen_acc = float(pathogen_model.score(X_test, y_test))

        if antibiotic_columns is None:
            antibiotic_columns = [c for c in aligned_df.columns if c.startswith("ab_")]
        if not antibiotic_columns:
            raise ValueError("No antibiotic columns found. Use 'ab_' prefix columns.")

        antibiotic_models: dict[str, RandomForestClassifier] = {}
        antibiotic_accuracy: dict[str, float] = {}
        holdout_metrics: dict[str, dict[str, Any]] = {}
        cv_metrics: dict[str, dict[str, Any]] = {}
        antibiotic_status: dict[str, dict[str, Any]] = {}

        for ab_col in antibiotic_columns:
            if ab_col not in aligned_df.columns:
                antibiotic_status[ab_col] = {
                    "status": "missing_column",
                    "n_valid_samples": 0,
                    "class_distribution": {},
                    "reason": "column_not_present_in_metadata",
                }
                continue

            labels = aligned_df[ab_col].astype(str).str.upper()
            valid_mask = labels.isin(["S", "I", "R"])
            X_ab = X[valid_mask.values]
            y_ab = labels[valid_mask].values

            status: dict[str, Any] = {
                "status": "ready",
                "n_valid_samples": int(len(y_ab)),
                "class_distribution": {
                    str(k): int(v)
                    for k, v in zip(*np.unique(y_ab, return_counts=True), strict=False)
                },
                "reason": None,
            }

            if len(y_ab) < self.config.min_samples_per_antibiotic:
                status["status"] = "insufficient_samples"
                status["reason"] = "below_min_samples_per_antibiotic"
                antibiotic_status[ab_col] = status
                continue
            if len(np.unique(y_ab)) < 2:
                status["status"] = "single_class"
                status["reason"] = "only_one_class_present"
                antibiotic_status[ab_col] = status
                continue
            if int(np.min(np.unique(y_ab, return_counts=True)[1])) < 2:
                status["status"] = "insufficient_minority"
                status["reason"] = "minority_class_lt_2_samples"
                antibiotic_status[ab_col] = status
                continue

            X_ab_train, X_ab_test, y_ab_train, y_ab_test = train_test_split(
                X_ab,
                y_ab,
                test_size=self.config.test_size,
                random_state=self.config.random_state,
                stratify=self._stratify_or_none(y_ab),
            )
            model = self._build_classifier(self.config)
            model.fit(X_ab_train, y_ab_train)
            antibiotic_models[ab_col] = model

            y_pred = model.predict(X_ab_test)
            y_proba = model.predict_proba(X_ab_test) if hasattr(model, "predict_proba") else None
            fold = self._fold_metrics(y_ab_test, y_pred, y_proba, model.classes_)
            holdout_metrics[ab_col] = {
                **fold,
                "n_train": int(len(y_ab_train)),
                "n_test": int(len(y_ab_test)),
            }
            antibiotic_accuracy[ab_col] = float(fold["accuracy"])

            cv_summary, cv_error = self._compute_cv_metrics(X_ab, y_ab)
            if cv_error:
                cv_summary["error"] = cv_error
                if cv_summary.get("folds", 0) < self.config.cv_folds:
                    status["status"] = "cv_limited"
                    status["reason"] = cv_error
            cv_metrics[ab_col] = cv_summary
            antibiotic_status[ab_col] = status

        metrics = {
            "pathogen_accuracy": pathogen_acc,
            "antibiotic_accuracy": antibiotic_accuracy,
            "holdout_metrics": holdout_metrics,
            "cv_metrics": cv_metrics,
            "antibiotic_status": antibiotic_status,
            "trained_antibiotics": sorted(antibiotic_models.keys()),
            "num_samples": len(aligned_df),
            "num_features": int(X.shape[1]),
            "num_card_genes": len(card_gene_columns),
        }

        artifacts = {
            "config": self.config.__dict__,
            "vectorizer_k": self.vectorizer.k,
            "vectorizer_vocabulary": self.vectorizer.vocabulary_,
            "feature_names": feature_names,
            "card_gene_columns": card_gene_columns,
            "pathogen_model": pathogen_model,
            "antibiotic_models": antibiotic_models,
        }
        return artifacts, metrics

    @staticmethod
    def save(artifacts: dict, output_file: str | Path) -> Path:
        out_path = Path(output_file)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        joblib.dump(artifacts, out_path)
        return out_path
