from amr_predictai.feature_extraction.kmer_counter import KmerVectorizer, count_kmers


def test_count_kmers_basic():
    counts = count_kmers("ACGTA", 3)
    assert counts["ACG"] == 1
    assert counts["CGT"] == 1
    assert counts["GTA"] == 1


def test_vectorizer_fit_transform_shapes():
    seqs = ["AAAAACCCCC", "AAAAGGGGG", "TTTTTCCCCC"]
    vectorizer = KmerVectorizer(k=3, top_kmers=5)
    X = vectorizer.fit_transform(seqs)
    assert X.shape[0] == 3
    assert X.shape[1] <= 5

