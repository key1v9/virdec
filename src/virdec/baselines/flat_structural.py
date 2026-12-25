"""Flat alignment-free structural baselines: Boltzmann RNAshapes, BEAR/covar k-mers, and NCD.

Exposes:
    - ``boltzmann_shape_similarity``: TF-IDF cosine similarity over Boltzmann abstract-shape
      probability distributions across Giegerich levels ``(5, 3, 1)``.
    - ``structural_kmer_similarity``: TF-IDF cosine similarity over ``structural_tokens``
      or ``covariation_rle_tokens`` (MFE-only or Boltzmann-ensemble pooled).
    - ``encode_ncd_strings`` & ``ncd_similarity``: parallel exact Normalized Compression
      Distance similarity ``1 - (C(xy) - min(C(x), C(y))) / max(C(x), C(y))`` using ``zlib``
      or ``zstd`` across modes ``raw_seq``, ``mfe_dotbracket``, ``structural_tokens``, and
      ``covar_tokens``.
    - ``ncd_decoy_scores`` & ``ncd_all_decoy_scores``: Task 1C length-normalized
      (``-C(x)/len(x)``) and length-residualized compression anomaly scores for real RNAs
      vs. dinucleotide-shuffled decoys.
"""

from __future__ import annotations

import os
import zlib
from collections import Counter
from collections.abc import Callable, Iterable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from typing import Literal

import numpy as np
import zstandard as zstd
from scipy.sparse import csr_matrix

from virdec.representations.folding import FoldFeatures
from virdec.representations.shapes import abstract_shape
from virdec.representations.tokens import (
    covariation_rle_tokens,
    covariation_tokens,
    normalize_rna,
    structural_tokens,
)

StructuralKmerMode = Literal["structural", "covar"]
NCDMode = Literal["raw_seq", "mfe_dotbracket", "structural_tokens", "covar_tokens"]
CompressorName = Literal["zlib", "zstd"]
VALID_NCD_MODES: tuple[str, ...] = (
    "raw_seq",
    "mfe_dotbracket",
    "structural_tokens",
    "covar_tokens",
)


def _coerce_fold_list(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    seq_ids: Sequence[str] | None = None,
) -> list[FoldFeatures]:
    if isinstance(folds, Mapping):
        if seq_ids is not None:
            return [folds[sid] for sid in seq_ids]
        return list(folds.values())
    fold_list = list(folds)
    if seq_ids is not None:
        by_id = {f.seq_id: f for f in fold_list}
        return [by_id[sid] for sid in seq_ids]
    return fold_list


def _tfidf_cosine_from_term_weights(
    doc_terms: list[dict[str, float]],
    *,
    use_idf: bool = True,
) -> np.ndarray:
    """Build smooth TF-IDF L2-normalized sparse matrix from ``doc_terms`` and return cosine matrix."""
    n = len(doc_terms)
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)

    vocab: dict[str, int] = {}
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []

    for doc_idx, tdict in enumerate(doc_terms):
        for term, weight in tdict.items():
            if weight <= 0.0:
                continue
            col = vocab.get(term)
            if col is None:
                col = len(vocab)
                vocab[term] = col
            rows.append(doc_idx)
            cols.append(col)
            vals.append(float(weight))

    if not vocab:
        return np.eye(n, dtype=np.float32)

    n_feats = len(vocab)
    X = csr_matrix(
        (
            np.asarray(vals, dtype=np.float64),
            (np.asarray(rows, dtype=np.int32), np.asarray(cols, dtype=np.int32)),
        ),
        shape=(n, n_feats),
        dtype=np.float64,
    )

    if use_idf:
        df = np.bincount(X.indices, minlength=n_feats).astype(np.float64)
        idf = np.log((1.0 + float(n)) / (1.0 + df)) + 1.0
        X.data *= idf[X.indices]

    row_sq = np.asarray(X.multiply(X).sum(axis=1)).ravel()
    nz = row_sq > 0.0
    inv_norms = np.zeros(n, dtype=np.float64)
    inv_norms[nz] = 1.0 / np.sqrt(row_sq[nz])
    X.data *= np.repeat(inv_norms, np.diff(X.indptr))

    sim64 = (X @ X.T).toarray()
    sim64 = 0.5 * (sim64 + sim64.T)
    np.clip(sim64, 0.0, 1.0, out=sim64)
    np.fill_diagonal(sim64, 1.0)
    return sim64.astype(np.float32)


# ---------------------------------------------------------- Boltzmann RNAshapes


def _shape_distribution_for_level(feat: FoldFeatures, level: int) -> list[tuple[str, float]]:
    if level == 5 and feat.boltzmann_shapes_l5:
        return feat.boltzmann_shapes_l5
    if level == 3 and feat.boltzmann_shapes_l3:
        return feat.boltzmann_shapes_l3
    if level == 1 and feat.boltzmann_shapes_l1:
        return feat.boltzmann_shapes_l1

    if feat.boltzmann_structures:
        counts = Counter(abstract_shape(s, level=level) for s in feat.boltzmann_structures)
        tot = float(len(feat.boltzmann_structures))
        return [(sh, cnt / tot) for sh, cnt in counts.items()]

    if level == 5:
        mfe_sh = feat.mfe_shape_l5 or abstract_shape(feat.mfe_structure, level=5)
    elif level == 3:
        mfe_sh = feat.mfe_shape_l3 or abstract_shape(feat.mfe_structure, level=3)
    elif level == 1:
        mfe_sh = feat.mfe_shape_l1 or abstract_shape(feat.mfe_structure, level=1)
    else:
        mfe_sh = abstract_shape(feat.mfe_structure, level=level)
    return [(mfe_sh, 1.0)] if mfe_sh else []


def boltzmann_shape_similarity(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    levels: int | Iterable[int] = (5, 3, 1),
    *,
    seq_ids: Sequence[str] | None = None,
    use_idf: bool = True,
) -> np.ndarray:
    """Flat TF-IDF cosine similarity over Boltzmann abstract-shape probability distributions."""
    lvl_tuple = (levels,) if isinstance(levels, int) else tuple(dict.fromkeys(int(x) for x in levels))
    if not lvl_tuple:
        raise ValueError("levels must contain at least one Giegerich shape level in 1..5")
    for lvl in lvl_tuple:
        if lvl not in (1, 2, 3, 4, 5):
            raise ValueError(f"Shape level must be in 1..5, got {lvl}")

    fold_list = _coerce_fold_list(folds, seq_ids=seq_ids)
    doc_terms = list(fold_terms_iter(fold_list, lvl_tuple))
    return _tfidf_cosine_from_term_weights(doc_terms, use_idf=use_idf)


def fold_terms_iter(
    fold_list: list[FoldFeatures],
    levels: tuple[int, ...],
) -> Iterable[dict[str, float]]:
    for feat in fold_list:
        tdict: dict[str, float] = {}
        for lvl in levels:
            for sh, prob in _shape_distribution_for_level(feat, lvl):
                if sh and prob > 0.0:
                    key = f"L{lvl}:{sh}"
                    tdict[key] = tdict.get(key, 0.0) + float(prob)
        yield tdict


# ------------------------------------------------- Structural / Covar token k-mers


def _extract_token_ngrams(
    tokens: list[str],
    k_tuple: tuple[int, ...],
    weight: float,
    acc: dict[str, float],
) -> None:
    m = len(tokens)
    if m == 0:
        return
    for k in k_tuple:
        if m >= k:
            for i in range(m - k + 1):
                key = f"{k}:{' '.join(tokens[i : i + k])}"
                acc[key] = acc.get(key, 0.0) + weight
        else:
            # Clamp short token streams (e.g. unfolded ['E4'] or 3-token hairpin) so norms stay > 0
            key = f"{k}:SHORT:{' '.join(tokens)}"
            acc[key] = acc.get(key, 0.0) + weight


def _tokenize_structure(sequence: str, dot_bracket: str, mode: StructuralKmerMode) -> list[str]:
    if mode == "structural":
        return structural_tokens(dot_bracket)
    if mode == "covar":
        return covariation_rle_tokens(sequence, dot_bracket)
    raise ValueError(f"Unsupported structural k-mer mode {mode!r}; expected 'structural' or 'covar'")


def structural_kmer_similarity(
    folds: Sequence[FoldFeatures | tuple[str, str]] | Mapping[str, FoldFeatures],
    *,
    mode: StructuralKmerMode = "structural",
    ks: int | Iterable[int] = (3, 4, 5),
    ensemble: bool = True,
    seq_ids: Sequence[str] | None = None,
    use_idf: bool = True,
) -> np.ndarray:
    """Flat TF-IDF cosine similarity over ``structural_tokens`` or ``covariation_rle_tokens``."""
    if mode not in ("structural", "covar"):
        raise ValueError(f"mode must be 'structural' or 'covar', got {mode!r}")

    k_tuple = (ks,) if isinstance(ks, int) else tuple(dict.fromkeys(int(k) for k in ks))
    if not k_tuple or any(k < 1 for k in k_tuple):
        raise ValueError(f"ks must contain positive integers, got {ks!r}")

    doc_terms: list[dict[str, float]] = []
    if isinstance(folds, Mapping):
        fold_list = _coerce_fold_list(folds, seq_ids=seq_ids)
        items_are_folds = True
    else:
        raw_list = list(folds)
        if not raw_list:
            return np.zeros((0, 0), dtype=np.float32)
        if isinstance(raw_list[0], FoldFeatures):
            fold_list = _coerce_fold_list(raw_list, seq_ids=seq_ids)  # type: ignore[arg-type]
            items_are_folds = True
        else:
            items_are_folds = False
            for item in raw_list:
                if not isinstance(item, tuple) or len(item) != 2:
                    raise TypeError("Expected FoldFeatures or (sequence, dot_bracket) tuple")
                seq_s, db_s = str(item[0]), str(item[1])
                tdict: dict[str, float] = {}
                toks = _tokenize_structure(seq_s, db_s, mode)
                _extract_token_ngrams(toks, k_tuple, 1.0, tdict)
                doc_terms.append(tdict)

    if items_are_folds:
        for feat in fold_list:
            tdict = {}
            if ensemble and feat.boltzmann_structures:
                counts = Counter(feat.boltzmann_structures)
                inv_tot = 1.0 / float(len(feat.boltzmann_structures))
                for db_s, cnt in counts.items():
                    toks = _tokenize_structure(feat.sequence, db_s, mode)
                    _extract_token_ngrams(toks, k_tuple, float(cnt) * inv_tot, tdict)
            else:
                toks = _tokenize_structure(feat.sequence, feat.mfe_structure, mode)
                _extract_token_ngrams(toks, k_tuple, 1.0, tdict)
            doc_terms.append(tdict)

    return _tfidf_cosine_from_term_weights(doc_terms, use_idf=use_idf)


# ------------------------------------------- Normalized Compression Distance (NCD)


def encode_ncd_strings(
    inputs: Sequence[FoldFeatures | tuple[str, str] | str] | Mapping[str, FoldFeatures],
    *,
    mode: NCDMode = "covar_tokens",
    seq_ids: Sequence[str] | None = None,
) -> list[str]:
    """Encode folded RNAs into self-delimiting bytecode strings for NCD compression."""
    if mode not in VALID_NCD_MODES:
        raise ValueError(f"Invalid NCD mode {mode!r}; expected one of {VALID_NCD_MODES}")

    if isinstance(inputs, Mapping):
        fold_list = _coerce_fold_list(inputs, seq_ids=seq_ids)
        pairs = [(f.sequence, f.mfe_structure) for f in fold_list]
    else:
        raw_list = list(inputs)
        if not raw_list:
            return []
        first = raw_list[0]
        if isinstance(first, FoldFeatures):
            fold_list = _coerce_fold_list(raw_list, seq_ids=seq_ids)  # type: ignore[arg-type]
            pairs = [(f.sequence, f.mfe_structure) for f in fold_list]
        elif isinstance(first, str):
            if mode != "raw_seq":
                raise ValueError(
                    f"Cannot encode plain strings with structural NCD mode {mode!r}; "
                    "pass FoldFeatures or (sequence, dot_bracket) pairs"
                )
            return [normalize_rna(str(s)) for s in raw_list]
        else:
            pairs = []
            for item in raw_list:
                if not isinstance(item, tuple) or len(item) != 2:
                    raise TypeError("Expected FoldFeatures, str, or (sequence, dot_bracket) tuple")
                pairs.append((str(item[0]), str(item[1])))

    encoded: list[str] = []
    for seq, db in pairs:
        if mode == "raw_seq":
            encoded.append(normalize_rna(seq))
        elif mode == "mfe_dotbracket":
            encoded.append(db)
        elif mode == "structural_tokens":
            # Disjoint alphabets (<SsHBIME><1..5>): compact and uniquely self-delimiting
            encoded.append("".join(structural_tokens(db)))
        else:  # mode == "covar_tokens"
            # Disjoint alphabets (<SsHBIME><WOXRYN>): 2 bytes/base, uniquely self-delimiting
            encoded.append("".join(covariation_tokens(seq, db)))
    return encoded


def _make_byte_length_fn(
    compressor: CompressorName,
    level: int | None = None,
) -> Callable[[bytes], int]:
    if compressor == "zlib":
        z_lvl = 9 if level is None else int(level)
        z_comp = zlib.compress
        return lambda data: len(z_comp(data, z_lvl))
    if compressor == "zstd":
        # Note: zstd default level=3 ('dfast') skips LZ77 repeat matching on <128-byte blocks!
        # Using level=19 ('btultra2') finds exact short-RNA LZ77 repeats reliably.
        zstd_lvl = 19 if level is None else int(level)
        zc = zstd.ZstdCompressor(
            level=zstd_lvl,
            write_checksum=False,
            write_content_size=False,
            write_dict_id=False,
        )
        zstd_comp = zc.compress
        return lambda data: len(zstd_comp(data))
    raise ValueError(f"Unsupported compressor {compressor!r}; expected 'zlib' or 'zstd'")


def _ncd_chunk_worker(
    args: tuple[
        int,
        int,
        list[bytes],
        np.ndarray,
        CompressorName,
        int | None,
        Literal["mean", "min"],
    ],
) -> tuple[int, int, np.ndarray]:
    """Compute upper-triangular NCD similarities for rows ``u in [u_start, u_end)``."""
    u_start, u_end, uniq_bytes, c_single, compressor, level, symmetrize = args
    comp_len = _make_byte_length_fn(compressor, level)
    u_total = len(uniq_bytes)
    n_pairs = sum(u_total - u for u in range(u_start, u_end))
    out = np.empty(n_pairs, dtype=np.float32)

    use_mean = symmetrize == "mean"
    cursor = 0
    for u in range(u_start, u_end):
        bu = uniq_bytes[u]
        cu = float(c_single[u])
        for v in range(u, u_total):
            bv = uniq_bytes[v]
            cv = float(c_single[v])
            c_uv = comp_len(bu + bv)
            if u == v:
                c_sym = float(c_uv)
            else:
                c_vu = comp_len(bv + bu)
                c_sym = 0.5 * float(c_uv + c_vu) if use_mean else float(min(c_uv, c_vu))

            c_min = min(cu, cv)
            c_max = max(cu, cv)
            denom = c_max if c_max > 0.0 else 1.0
            sim_val = 1.0 - (c_sym - c_min) / denom
            if sim_val < 0.0:
                sim_val = 0.0
            elif sim_val > 1.0:
                sim_val = 1.0
            out[cursor] = sim_val
            cursor += 1

    return u_start, u_end, out


def _partition_triangular_rows(n_rows: int, n_chunks: int) -> list[tuple[int, int]]:
    """Split ``0..n_rows-1`` into ``<= n_chunks`` row intervals with balanced upper-triangle pair counts."""
    if n_rows <= 0:
        return []
    total_pairs = n_rows * (n_rows + 1) // 2
    target = max(1.0, total_pairs / float(max(1, n_chunks)))

    spans: list[tuple[int, int]] = []
    start = 0
    acc = 0
    for u in range(n_rows):
        acc += n_rows - u
        if acc >= target and len(spans) + 1 < n_chunks:
            spans.append((start, u + 1))
            start = u + 1
            acc = 0
    if start < n_rows:
        spans.append((start, n_rows))
    return spans


def ncd_similarity(
    strings: Sequence[str | FoldFeatures | tuple[str, str]] | Mapping[str, FoldFeatures],
    *,
    mode: NCDMode | None = None,
    compressor: CompressorName = "zlib",
    level: int | None = None,
    symmetrize: Literal["mean", "min"] = "mean",
    n_workers: int = 8,
    seq_ids: Sequence[str] | None = None,
) -> np.ndarray:
    """Compute exact symmetric ``(N, N)`` float32 Normalized Compression Distance similarity.

    Similarity is defined as::

        sim(x, y) = clip(1 - (C_sym(x, y) - min(C(x), C(y))) / max(C(x), C(y)), 0, 1)

    with ``sim[i, i] = 1.0`` on the matrix diagonal, where ``C_sym(x, y)`` is either
    ``(C(xy) + C(yx)) / 2`` (``symmetrize="mean"``) or ``min(C(xy), C(yx))``
    (``symmetrize="min"``).

    Accepts either a sequence of pre-encoded ``str`` values directly, or ``FoldFeatures``
    with ``mode in {'raw_seq', 'mfe_dotbracket', 'structural_tokens', 'covar_tokens'}``.
    """
    if symmetrize not in ("mean", "min"):
        raise ValueError(f"symmetrize must be 'mean' or 'min', got {symmetrize!r}")

    if mode is not None or isinstance(strings, Mapping):
        str_list = encode_ncd_strings(
            strings,
            mode=mode if mode is not None else "covar_tokens",
            seq_ids=seq_ids,
        )
    else:
        raw_items = list(strings)
        if not raw_items:
            return np.zeros((0, 0), dtype=np.float32)
        if isinstance(raw_items[0], str):
            str_list = [str(s) for s in raw_items]
        else:
            str_list = encode_ncd_strings(raw_items, mode="covar_tokens", seq_ids=seq_ids)

    n = len(str_list)
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)

    # Deduplicate identical byte strings so duplicate tokens/structures compress once
    uniq_map: dict[bytes, int] = {}
    uniq_bytes: list[bytes] = []
    inv_idx = np.empty(n, dtype=np.int32)
    for idx, s in enumerate(str_list):
        b = s.encode("utf-8")
        u_id = uniq_map.get(b)
        if u_id is None:
            u_id = len(uniq_bytes)
            uniq_map[b] = u_id
            uniq_bytes.append(b)
        inv_idx[idx] = u_id

    u_total = len(uniq_bytes)
    comp_len = _make_byte_length_fn(compressor, level)
    c_single = np.array([comp_len(b) for b in uniq_bytes], dtype=np.int32)

    workers = max(1, min(int(n_workers), os.cpu_count() or 1))
    total_unique_pairs = u_total * (u_total + 1) // 2
    if workers <= 1 or total_unique_pairs < 8192:
        chunks = [
            _ncd_chunk_worker(
                (0, u_total, uniq_bytes, c_single, compressor, level, symmetrize)
            )
        ]
    else:
        spans = _partition_triangular_rows(u_total, workers * 2)
        work = [
            (u0, u1, uniq_bytes, c_single, compressor, level, symmetrize)
            for u0, u1 in spans
        ]
        with ProcessPoolExecutor(max_workers=workers) as pool:
            chunks = list(pool.map(_ncd_chunk_worker, work))

    uniq_sim = np.empty((u_total, u_total), dtype=np.float32)
    for u_start, u_end, vals in chunks:
        cursor = 0
        for u in range(u_start, u_end):
            row_len = u_total - u
            slice_vals = vals[cursor : cursor + row_len]
            uniq_sim[u, u:] = slice_vals
            uniq_sim[u:, u] = slice_vals
            cursor += row_len

    sim = uniq_sim[np.ix_(inv_idx, inv_idx)].astype(np.float32, copy=True)
    np.fill_diagonal(sim, 1.0)
    return sim


def _compute_compression_ratios_and_residuals(
    real_strs: list[str],
    decoy_strs: list[str],
    *,
    compressor: CompressorName = "zlib",
    level: int | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(real_neg_ratio, decoy_neg_ratio, real_resid, decoy_resid)``."""
    if len(real_strs) != len(decoy_strs):
        raise ValueError(
            f"len(real_strings) ({len(real_strs)}) != len(decoy_strings) ({len(decoy_strs)})"
        )
    n = len(real_strs)
    if n == 0:
        empty = np.zeros(0, dtype=np.float32)
        return empty, empty, empty, empty

    comp_len = _make_byte_length_fn(compressor, level)
    all_bytes = [s.encode("utf-8") for s in real_strs] + [s.encode("utf-8") for s in decoy_strs]
    lengths = np.array([max(1, len(b)) for b in all_bytes], dtype=np.float64)
    c_sizes = np.array([float(comp_len(b)) for b in all_bytes], dtype=np.float64)

    ratios = c_sizes / lengths
    neg_ratios = -ratios

    # Unsupervised OLS residualization of C(x)/L against [1, 1/L, log(L), L] across pooled 2N items
    # Eliminates fixed compressor header/trailer bias (e.g. 8-byte zlib container overhead ~ 8/L)
    design = np.column_stack(
        [
            np.ones_like(lengths),
            1.0 / lengths,
            np.log(lengths),
            lengths,
        ]
    )
    coef, _, _, _ = np.linalg.lstsq(design, ratios, rcond=None)
    expected_ratios = design @ coef
    # Higher score = compressed smaller than expected for its exact byte length
    resid_scores = -(ratios - expected_ratios)

    return (
        neg_ratios[:n].astype(np.float32),
        neg_ratios[n:].astype(np.float32),
        resid_scores[:n].astype(np.float32),
        resid_scores[n:].astype(np.float32),
    )


def ncd_all_decoy_scores(
    real_strings: Sequence[str | FoldFeatures] | Mapping[str, FoldFeatures],
    decoy_strings: Sequence[str | FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    mode: NCDMode | None = None,
    compressor: CompressorName = "zlib",
    level: int | None = None,
    real_seq_ids: Sequence[str] | None = None,
    decoy_seq_ids: Sequence[str] | None = None,
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Compute both ``neg_ratio`` (``-C(x)/len(x)``) and ``length_residual`` Task 1C scores."""
    if mode is not None or isinstance(real_strings, Mapping):
        use_mode: NCDMode = mode if mode is not None else "covar_tokens"
        r_strs = encode_ncd_strings(real_strings, mode=use_mode, seq_ids=real_seq_ids)
        d_strs = encode_ncd_strings(decoy_strings, mode=use_mode, seq_ids=decoy_seq_ids)
    else:
        r_raw = list(real_strings)
        d_raw = list(decoy_strings)
        if r_raw and isinstance(r_raw[0], FoldFeatures):
            r_strs = encode_ncd_strings(r_raw, mode="covar_tokens", seq_ids=real_seq_ids)
            d_strs = encode_ncd_strings(d_raw, mode="covar_tokens", seq_ids=decoy_seq_ids)
        else:
            r_strs = [str(s) for s in r_raw]
            d_strs = [str(s) for s in d_raw]

    r_rat, d_rat, r_res, d_res = _compute_compression_ratios_and_residuals(
        r_strs,
        d_strs,
        compressor=compressor,
        level=level,
    )
    return {
        "neg_ratio": (r_rat, d_rat),
        "length_residual": (r_res, d_res),
    }


def ncd_decoy_scores(
    real_strings: Sequence[str | FoldFeatures] | Mapping[str, FoldFeatures],
    decoy_strings: Sequence[str | FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    compressor: CompressorName = "zlib",
    level: int | None = None,
    residualize: bool = False,
    mode: NCDMode | None = None,
    real_seq_ids: Sequence[str] | None = None,
    decoy_seq_ids: Sequence[str] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute Task 1C compression anomaly scores ``(real_scores, decoy_scores)``.

    When ``residualize=False`` (default), returns ``-C(x) / len(x)`` (higher = fewer compressed
    bytes per input byte). When ``residualize=True``, returns the unsupervised length-residualized
    compression score ``-(C(x)/L - E[C/L | L])`` removing fixed container-header length drift.
    """
    both = ncd_all_decoy_scores(
        real_strings,
        decoy_strings,
        mode=mode,
        compressor=compressor,
        level=level,
        real_seq_ids=real_seq_ids,
        decoy_seq_ids=decoy_seq_ids,
    )
    return both["length_residual"] if residualize else both["neg_ratio"]
