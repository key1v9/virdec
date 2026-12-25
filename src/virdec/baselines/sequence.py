"""Primary-sequence H1 baselines: all-vs-all BLASTn bit-score and nucleotide k-mer TF-IDF cosine.

Exposes:
    - ``blastn_similarity`` (raw bit-score and ``log1p`` bit-score variants),
      ``blastn_bitscore_similarity``, ``blastn_log1p_similarity``
    - ``kmer_similarity`` (L2-normalized smooth TF-IDF cosine similarity over canonical
      RNA ``A/C/G/U`` k-mers via ``scipy.sparse`` matrix multiplication; supports single
      ``k=4``, ``k=5``, ``k=6`` or combined ``ks=(4, 5, 6)``)
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Sequence

import numpy as np
from scipy.sparse import csr_matrix

from virdec.benchmark.dataset import BenchmarkDataset, SequenceRecord
from virdec.representations.tokens import normalize_rna

_BASE_TO_INT: dict[str, int] = {"A": 0, "C": 1, "G": 2, "U": 3}


def _extract_sequence_strings(
    sequences: BenchmarkDataset | Sequence[str | SequenceRecord],
) -> list[str]:
    if isinstance(sequences, BenchmarkDataset):
        return [normalize_rna(rec.sequence) for rec in sequences.sequences]
    out: list[str] = []
    for item in sequences:
        if isinstance(item, SequenceRecord):
            out.append(normalize_rna(item.sequence))
        elif isinstance(item, str):
            out.append(normalize_rna(item))
        else:
            raise TypeError(f"Expected str or SequenceRecord, got {type(item)!r}")
    return out


def _normalize_ks(ks: int | Iterable[int]) -> tuple[int, ...]:
    if isinstance(ks, int):
        k_tuple = (ks,)
    else:
        k_tuple = tuple(int(k) for k in ks)
    if not k_tuple:
        raise ValueError("ks must contain at least one positive integer k")
    for k in k_tuple:
        if k < 1:
            raise ValueError(f"k-mer size must be >= 1, got {k}")
    # Deduplicate while preserving order
    return tuple(dict.fromkeys(k_tuple))


def blastn_similarity(
    dataset: BenchmarkDataset,
    *,
    log1p: bool = False,
) -> np.ndarray:
    """Return symmetric ``(N, N)`` float32 BLASTn similarity matrix for ``dataset``.

    Off-diagonal entries equal the symmetric maximum all-vs-all BLASTn bit score
    (``0.0`` when no alignment hit occurs at ``-word_size 7 -evalue 10``), optionally
    transformed via ``np.log1p`` to compress high-bitscore outliers for linear
    distance-based clustering. Diagonal entries are set to a self-match upper bound
    ``max(1.0, 2.0 * length, row_max)`` (or its ``log1p`` transform).
    """
    mat = dataset.get_blastn_matrix().astype(np.float32, copy=True)
    n = mat.shape[0]
    if n == 0:
        return mat

    # Ensure exact symmetry and non-negativity
    mat = np.maximum(0.0, 0.5 * (mat + mat.T)).astype(np.float32)

    lengths = np.array([rec.length for rec in dataset.sequences], dtype=np.float32)
    row_max = mat.max(axis=1)
    diag_raw = np.maximum(np.maximum(1.0, 2.0 * lengths), row_max)
    np.fill_diagonal(mat, diag_raw)

    if log1p:
        mat = np.log1p(mat).astype(np.float32)
    return mat


def blastn_bitscore_similarity(dataset: BenchmarkDataset) -> np.ndarray:
    """Raw symmetric ``(N, N)`` float32 BLASTn bit-score matrix."""
    return blastn_similarity(dataset, log1p=False)


def blastn_log1p_similarity(dataset: BenchmarkDataset) -> np.ndarray:
    """``log1p``-transformed symmetric ``(N, N)`` float32 BLASTn bit-score matrix."""
    return blastn_similarity(dataset, log1p=True)


def kmer_similarity(
    sequences: BenchmarkDataset | Sequence[str | SequenceRecord],
    ks: int | Iterable[int] = (4, 5, 6),
    *,
    use_idf: bool = True,
    sublinear_tf: bool = False,
) -> np.ndarray:
    """Compute L2-normalized smooth TF-IDF cosine similarity over RNA nucleotide k-mers.

    Only canonical ``{A, C, G, U}^k`` windows are indexed so IUPAC ambiguity runs
    (e.g. ``NNNN``) do not create spurious similarity between unrelated sequences.
    Returns a symmetric ``(N, N)`` float32 matrix in ``[0.0, 1.0]`` with unit diagonal.
    """
    rna_seqs = _extract_sequence_strings(sequences)
    n = len(rna_seqs)
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)

    k_tuple = _normalize_ks(ks)

    vocab: dict[tuple[int, int], int] = {}
    row_indices: list[int] = []
    col_indices: list[int] = []
    values: list[float] = []

    b2i = _BASE_TO_INT
    for doc_idx, seq in enumerate(rna_seqs):
        seq_len = len(seq)
        if seq_len == 0:
            continue
        # Encode canonical bases as 0..3 and non-canonical ambiguity symbols as -1
        codes = [b2i.get(ch, -1) for ch in seq]
        counts: Counter[tuple[int, int]] = Counter()

        for k in k_tuple:
            if seq_len < k:
                continue
            mask = (1 << (2 * k)) - 1
            rolling = 0
            valid_run = 0
            for code in codes:
                if code < 0:
                    rolling = 0
                    valid_run = 0
                else:
                    rolling = ((rolling << 2) | code) & mask
                    valid_run += 1
                    if valid_run >= k:
                        counts[(k, rolling)] += 1

        for key, cnt in counts.items():
            col = vocab.get(key)
            if col is None:
                col = len(vocab)
                vocab[key] = col
            row_indices.append(doc_idx)
            col_indices.append(col)
            tf_val = (1.0 + float(np.log(cnt))) if sublinear_tf else float(cnt)
            values.append(tf_val)

    if not vocab:
        sim = np.eye(n, dtype=np.float32)
        return sim

    n_feats = len(vocab)
    X = csr_matrix(
        (
            np.asarray(values, dtype=np.float64),
            (np.asarray(row_indices, dtype=np.int32), np.asarray(col_indices, dtype=np.int32)),
        ),
        shape=(n, n_feats),
        dtype=np.float64,
    )

    if use_idf:
        # Smooth IDF: log((1 + N) / (1 + df)) + 1.0 (strictly >= 1.0 even for small N)
        df = np.bincount(X.indices, minlength=n_feats).astype(np.float64)
        idf = np.log((1.0 + float(n)) / (1.0 + df)) + 1.0
        X.data *= idf[X.indices]

    # Row-wise L2 normalization
    row_sq = np.asarray(X.multiply(X).sum(axis=1)).ravel()
    nonzero_rows = row_sq > 0.0
    inv_norms = np.zeros(n, dtype=np.float64)
    inv_norms[nonzero_rows] = 1.0 / np.sqrt(row_sq[nonzero_rows])
    # Scale CSR rows in-place via indptr repeats
    row_repeats = np.diff(X.indptr)
    X.data *= np.repeat(inv_norms, row_repeats)

    sim64 = (X @ X.T).toarray()
    sim64 = 0.5 * (sim64 + sim64.T)
    np.clip(sim64, 0.0, 1.0, out=sim64)
    np.fill_diagonal(sim64, 1.0)
    return sim64.astype(np.float32)
