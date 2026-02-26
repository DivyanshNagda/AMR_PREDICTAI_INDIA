from __future__ import annotations

from pathlib import Path

import joblib
import numpy as np

from amr_predictai.data_collection.parser import read_fasta_sequence
from amr_predictai.feature_extraction.kmer_counter import KmerVectorizer


class AMRPredictor:
    def __init__(self, model_path: str | Path) -> None:
        self.model_path = Path(model_path)
        self.artifacts = joblib.load(self.model_path)
        vocab = self.artifacts["vectorizer_vocabulary"]
        self.vectorizer = KmerVectorizer(
            k=int(self.artifacts["vectorizer_k"]),
            top_kmers=len(vocab),
            vocabulary_=vocab,
        )
        self.card_gene_columns: list[str] = list(self.artifacts.get("card_gene_columns", []))
        self.feature_names: list[str] = list(
            self.artifacts.get("feature_names", [f"kmer_{i:04d}" for i in range(len(vocab))])
        )
        self.pathogen_model = self.artifacts["pathogen_model"]
        self.antibiotic_models = self.artifacts["antibiotic_models"]

    def _predict_pathogen(self, X: np.ndarray) -> dict:
        pred = self.pathogen_model.predict(X)[0]
        proba = self.pathogen_model.predict_proba(X)[0]
        max_idx = int(np.argmax(proba))
        confidence = float(proba[max_idx])
        return {"label": str(pred), "confidence": confidence}

    def _predict_antibiotics(self, X: np.ndarray) -> dict:
        results: dict[str, dict] = {}
        for antibiotic, model in self.antibiotic_models.items():
            label = str(model.predict(X)[0])
            if hasattr(model, "predict_proba"):
                probs = model.predict_proba(X)[0]
                max_idx = int(np.argmax(probs))
                confidence = float(probs[max_idx])
            else:
                confidence = 0.0
            results[antibiotic] = {"label": label, "confidence": confidence}
        return results

    @staticmethod
    def _recommend_sensitive(antibiotic_predictions: dict) -> list[str]:
        sensitive = []
        for name, pred in antibiotic_predictions.items():
            if pred["label"] == "S":
                sensitive.append((name, pred["confidence"]))
        sensitive.sort(key=lambda x: x[1], reverse=True)
        return [name for name, _ in sensitive]

    @staticmethod
    def _normalize_card_presence(card_gene_presence: dict[str, int] | None) -> dict[str, int]:
        if not card_gene_presence:
            return {}
        normalized: dict[str, int] = {}
        for key, value in card_gene_presence.items():
            normalized[str(key)] = 1 if int(value) > 0 else 0
        return normalized

    def _build_feature_vector(
        self,
        sequence: str,
        card_gene_presence: dict[str, int] | None = None,
    ) -> np.ndarray:
        X_kmer = self.vectorizer.transform([sequence])
        if not self.card_gene_columns:
            return X_kmer

        card_presence = self._normalize_card_presence(card_gene_presence)
        card_vector = np.array(
            [[float(card_presence.get(gene, 0)) for gene in self.card_gene_columns]],
            dtype=np.float32,
        )
        return np.hstack([X_kmer, card_vector])

    def predict_sequence(
        self,
        sequence: str,
        card_gene_presence: dict[str, int] | None = None,
        mode: str = "quick",
    ) -> dict:
        _ = mode
        X = self._build_feature_vector(sequence, card_gene_presence)
        pathogen = self._predict_pathogen(X)
        antibiotic_predictions = self._predict_antibiotics(X)
        recommendations = self._recommend_sensitive(antibiotic_predictions)
        return {
            "pathogen": pathogen,
            "antibiotic_predictions": antibiotic_predictions,
            "recommended_sensitive_antibiotics": recommendations,
        }

    def predict_fasta(
        self,
        fasta_file: str | Path,
        card_gene_presence: dict[str, int] | None = None,
        mode: str = "quick",
    ) -> dict:
        sequence = read_fasta_sequence(fasta_file)
        result = self.predict_sequence(
            sequence=sequence,
            card_gene_presence=card_gene_presence,
            mode=mode,
        )
        result["input_file"] = str(Path(fasta_file))
        result["mode"] = mode
        result["used_card_gene_features"] = bool(self.card_gene_columns)
        return result

    def predict_from_file(
        self,
        fasta_file: str | Path,
        mode: str = "quick",
        card_gene_presence: dict[str, int] | None = None,
    ) -> dict:
        return self.predict_fasta(
            fasta_file=fasta_file,
            card_gene_presence=card_gene_presence,
            mode=mode,
        )
