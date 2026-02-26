from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Iterable

import numpy as np


def count_kmers(sequence: str, k: int) -> Counter[str]:
    if k <= 0:
        raise ValueError("k must be > 0")
    if len(sequence) < k:
        return Counter()
    return Counter(sequence[i : i + k] for i in range(len(sequence) - k + 1))


@dataclass
class KmerVectorizer:
    k: int = 7
    top_kmers: int = 1000
    vocabulary_: list[str] | None = None

    def fit(self, sequences: Iterable[str]) -> "KmerVectorizer":
        aggregate = Counter()
        for seq in sequences:
            aggregate.update(count_kmers(seq, self.k))
        self.vocabulary_ = [kmer for kmer, _ in aggregate.most_common(self.top_kmers)]
        if not self.vocabulary_:
            raise ValueError("No k-mers extracted. Check sequence content and k value.")
        return self

    def transform(self, sequences: Iterable[str]) -> np.ndarray:
        if not self.vocabulary_:
            raise ValueError("Vectorizer not fitted.")

        seq_list = list(sequences)
        vocab_index = {kmer: idx for idx, kmer in enumerate(self.vocabulary_)}
        X = np.zeros((len(seq_list), len(self.vocabulary_)), dtype=np.float32)

        for row_idx, seq in enumerate(seq_list):
            kmers = count_kmers(seq, self.k)
            total = float(sum(kmers.values())) or 1.0
            for kmer, c in kmers.items():
                if kmer in vocab_index:
                    X[row_idx, vocab_index[kmer]] = c / total
        return X

    def fit_transform(self, sequences: Iterable[str]) -> np.ndarray:
        seq_list = list(sequences)
        self.fit(seq_list)
        return self.transform(seq_list)
