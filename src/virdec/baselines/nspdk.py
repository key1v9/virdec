"""GraphClust / GraphClust2 Neighborhood Subgraph Pairwise Distance Kernel (NSPDK) baseline.

Faithful implementation of:
    - Costa & De Grave (2010), "Fast Neighborhood Subgraph Pairwise Distance Kernel", ICML.
    - Heyne et al. (2012), "GraphClust: alignment-free structural clustering of local RNA
      secondary structures", Bioinformatics 28(12):i224-i232.
    - Miladi et al. (2019), "GraphClust2: annotation and discovery of structured RNAs with
      scalable and accessible integrative clustering", GigaScience 8(12):giz150.

Supports three vertex-labeling modes for controlled sequence vs. covariation ablations:
    - ``seq_struct``: nucleotide ``A/C/G/U`` + paired/unpaired state (standard GraphClust).
    - ``struct_only``: 7-state structural context ``S/s/H/B/I/M/E`` (pure topology).
    - ``covar_struct``: covariation-invariant dual-channel labels from ``covariation_tokens``
      (``SW/SO/SX``, ``sW/sO/sX``, ``HR/HY/...``).

Supports both single-MFE structure NSPDK (``nspdk_similarity``) and Boltzmann-weighted
top-K unique ensemble pooling (``nspdk_ensemble_similarity``).
"""

from __future__ import annotations

import hashlib
import math
import os
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from typing import Literal

import numpy as np
from scipy.sparse import csr_matrix

from virdec.representations.folding import DEFAULT_TEMPERATURE, FoldFeatures
from virdec.representations.shapes import parse_dot_bracket
from virdec.representations.tokens import covariation_tokens, normalize_rna, structural_context

NSPDKMode = Literal["seq_struct", "struct_only", "covar_struct"]
VALID_NSPDK_MODES: tuple[str, ...] = ("seq_struct", "struct_only", "covar_struct")

_MASK64 = 0xFFFFFFFFFFFFFFFF
_STR_HASH_CACHE: dict[str, int] = {}


def _mix64(z: int) -> int:
    """Bijective 64-bit SplitMix64 integer hash mixer (deterministic across processes)."""
    z = (z + 0x9E3779B97F4A7C15) & _MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
    return (z ^ (z >> 31)) & _MASK64


def _str_hash64(label: str) -> int:
    cached = _STR_HASH_CACHE.get(label)
    if cached is not None:
        return cached
    digest = hashlib.blake2b(label.encode("utf-8"), digest_size=8).digest()
    val = int.from_bytes(digest, "little") & _MASK64
    _STR_HASH_CACHE[label] = val
    return val


_DIST_SALTS: tuple[int, ...] = tuple(_mix64(0x243F6A8885A308D3 ^ d) for d in range(32))
_RAD_SALTS: tuple[int, ...] = tuple(_mix64(0x13198A2E03707344 ^ r) for r in range(32))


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


def rna_to_graph(
    sequence: str,
    dot_bracket: str,
    *,
    mode: NSPDKMode = "seq_struct",
) -> tuple[list[str], list[tuple[int, int, str]]]:
    """Build labeled undirected RNA secondary structure graph ``(vertex_labels, edges)``.

    Vertices are ``0..L-1``. Edges consist of backbone edges ``(i, i+1, 'b')`` and
    base-pair edges ``(i, j, 'p')`` for ``i < j``.
    """
    if mode not in VALID_NSPDK_MODES:
        raise ValueError(f"Invalid NSPDK mode {mode!r}; expected one of {VALID_NSPDK_MODES}")
    if len(sequence) != len(dot_bracket):
        raise ValueError(
            f"Sequence length ({len(sequence)}) != dot-bracket length ({len(dot_bracket)})"
        )

    n = len(dot_bracket)
    if n == 0:
        return [], []

    rna = normalize_rna(sequence)
    partner = parse_dot_bracket(dot_bracket)

    if mode == "seq_struct":
        vertex_labels = [
            f"{rna[i]}:{'P' if partner[i] != -1 else 'U'}" for i in range(n)
        ]
    elif mode == "struct_only":
        vertex_labels = list(structural_context(dot_bracket))
    else:  # mode == "covar_struct"
        vertex_labels = covariation_tokens(rna, dot_bracket)

    edges: list[tuple[int, int, str]] = [(i, i + 1, "b") for i in range(n - 1)]
    for i, j in enumerate(partner):
        if j > i:
            edges.append((i, j, "p"))

    return vertex_labels, edges


def _canonical_rooted_r_ball_hash(
    root: int,
    r: int,
    queue: list[int],
    dist_map: dict[int, int],
    v_hashes: list[int],
    adj: list[list[tuple[int, int]]],
) -> int:
    """Compute an isomorphism-invariant 64-bit canonical hash of the rooted ``r``-ball at ``root``."""
    rad_salt = _RAD_SALTS[r] if r < len(_RAD_SALTS) else _mix64(0x13198A2E03707344 ^ r)
    if r == 0:
        return _mix64(v_hashes[root] ^ rad_salt)

    ball_nodes = [u for u in queue if dist_map[u] <= r]
    if len(ball_nodes) == 1:
        return _mix64(v_hashes[root] ^ rad_salt ^ 0x9E3779B97F4A7C15)

    ball_set = set(ball_nodes)
    colors: dict[int, int] = {}
    for u in ball_nodes:
        du = dist_map[u]
        d_salt = _DIST_SALTS[du] if du < len(_DIST_SALTS) else _mix64(0x243F6A8885A308D3 ^ du)
        colors[u] = _mix64(v_hashes[u] ^ d_salt)

    local_adj: dict[int, list[tuple[int, int]]] = {u: [] for u in ball_nodes}
    ball_edges: list[tuple[int, int, int]] = []
    for u in ball_nodes:
        for w, e_hash in adj[u]:
            if w in ball_set:
                local_adj[u].append((w, e_hash))
                if u <= w:
                    ball_edges.append((u, w, e_hash))

    # Iterative 1-WL neighborhood refinement inside the induced rooted r-ball
    for _ in range(r):
        next_colors: dict[int, int] = {}
        for u in ball_nodes:
            nb_sigs = sorted(_mix64(e_hash ^ colors[w]) for w, e_hash in local_adj[u])
            acc = _mix64(colors[u] ^ 0xE7037ED1A0B428DB)
            for sig in nb_sigs:
                acc = _mix64(acc ^ sig)
            next_colors[u] = acc
        colors = next_colors

    sorted_v = sorted(colors[u] for u in ball_nodes)
    sorted_e = sorted(
        (colors[u], colors[w], eh) if colors[u] <= colors[w] else (colors[w], colors[u], eh)
        for u, w, eh in ball_edges
    )

    gh = _mix64(rad_salt ^ colors[root])
    gh = _mix64(gh ^ len(sorted_v))
    for vc in sorted_v:
        gh = _mix64(gh ^ vc)
    gh = _mix64(gh ^ ((len(sorted_e) * 0x517CC1B727220A95) & _MASK64))
    for c1, c2, eh in sorted_e:
        edge_sig = _mix64(_mix64(c1 ^ ((c2 * 0x9E3779B97F4A7C15) & _MASK64)) ^ eh)
        gh = _mix64(gh ^ edge_sig)
    return gh


def _pair_feature_index(r: int, d: int, h_a: int, h_b: int, bit_mask: int) -> int:
    """Hash ``(r, d, min_ball_hash, max_ball_hash)`` into ``0 .. bit_mask``."""
    rd_tag = ((r & 0xFFFF) << 16) | (d & 0xFFFF)
    z = _mix64(rd_tag ^ 0xA4093822299F31D0)
    z = _mix64(z ^ h_a)
    z = _mix64(z ^ ((h_b * 0x9E3779B97F4A7C15) & _MASK64))
    return z & bit_mask


def nspdk_graph_vector(
    vertex_labels: Sequence[str],
    edges: Sequence[tuple[int, int, str]],
    *,
    radii: Iterable[int] = (0, 1, 2),
    distances: Iterable[int] = (0, 1, 2, 3, 4),
    bit_dim: int = 18,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract per-``(r, d)`` block-normalized and L2-normalized sparse NSPDK feature vector.

    Returns ``(sorted_feature_indices_int32, feature_values_float32)`` over ``2**bit_dim`` bins.
    """
    n_nodes = len(vertex_labels)
    if bit_dim < 4 or bit_dim > 28:
        raise ValueError(f"bit_dim must be in [4, 28], got {bit_dim}")
    rad_tuple = tuple(sorted({int(r) for r in radii}))
    dist_tuple = tuple(sorted({int(d) for d in distances}))
    if not rad_tuple or not dist_tuple or n_nodes == 0:
        return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.float32)
    if rad_tuple[0] < 0 or dist_tuple[0] < 0:
        raise ValueError("radii and distances must be non-negative integers")

    bit_mask = (1 << bit_dim) - 1
    v_hashes = [_str_hash64(lbl) for lbl in vertex_labels]
    adj: list[list[tuple[int, int]]] = [[] for _ in range(n_nodes)]
    for u, v, elab in edges:
        eh = _str_hash64(elab)
        adj[u].append((v, eh))
        if u != v:
            adj[v].append((u, eh))

    max_r = rad_tuple[-1]
    max_d = dist_tuple[-1]
    max_bfs_depth = max(max_r, max_d)
    wanted_d_pos = {d for d in dist_tuple if d > 0}

    h_balls: dict[int, list[int]] = {r: [0] * n_nodes for r in rad_tuple}
    pairs_by_dist: dict[int, list[tuple[int, int]]] = {d: [] for d in wanted_d_pos}

    for root in range(n_nodes):
        dist_map: dict[int, int] = {root: 0}
        queue: list[int] = [root]
        q_idx = 0
        while q_idx < len(queue):
            curr = queue[q_idx]
            q_idx += 1
            d_curr = dist_map[curr]
            if d_curr >= max_bfs_depth:
                continue
            nd = d_curr + 1
            for nb, _eh in adj[curr]:
                if nb not in dist_map:
                    dist_map[nb] = nd
                    queue.append(nb)

        for r in rad_tuple:
            h_balls[r][root] = _canonical_rooted_r_ball_hash(
                root, r, queue, dist_map, v_hashes, adj
            )

        # Collect unordered vertex pairs {root, u} at shortest-path distance d > 0 once
        if wanted_d_pos:
            for u, du in dist_map.items():
                if u > root and du in pairs_by_dist:
                    pairs_by_dist[du].append((root, u))

    total_vec: dict[int, float] = {}
    for r in rad_tuple:
        hr = h_balls[r]
        for d in dist_tuple:
            block_counts: dict[int, float] = {}
            if d == 0:
                for v in range(n_nodes):
                    hv = hr[v]
                    f_idx = _pair_feature_index(r, 0, hv, hv, bit_mask)
                    block_counts[f_idx] = block_counts.get(f_idx, 0.0) + 1.0
            else:
                for v, u in pairs_by_dist[d]:
                    hv, hu = hr[v], hr[u]
                    if hv <= hu:
                        f_idx = _pair_feature_index(r, d, hv, hu, bit_mask)
                    else:
                        f_idx = _pair_feature_index(r, d, hu, hv, bit_mask)
                    block_counts[f_idx] = block_counts.get(f_idx, 0.0) + 1.0

            if block_counts:
                sq_sum = sum(c * c for c in block_counts.values())
                if sq_sum > 0.0:
                    inv_block_norm = 1.0 / math.sqrt(sq_sum)
                    for f_idx, c in block_counts.items():
                        total_vec[f_idx] = total_vec.get(f_idx, 0.0) + c * inv_block_norm

    if not total_vec:
        return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.float32)

    tot_sq = sum(v * v for v in total_vec.values())
    if tot_sq <= 0.0:
        return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.float32)
    inv_tot = 1.0 / math.sqrt(tot_sq)

    sorted_items = sorted(total_vec.items())
    indices = np.fromiter((k for k, _ in sorted_items), dtype=np.int32, count=len(sorted_items))
    values = np.fromiter(
        (v * inv_tot for _, v in sorted_items), dtype=np.float32, count=len(sorted_items)
    )
    return indices, values


def nspdk_rna_vector(
    sequence: str,
    dot_bracket: str,
    *,
    mode: NSPDKMode = "seq_struct",
    radii: Iterable[int] = (0, 1, 2),
    distances: Iterable[int] = (0, 1, 2, 3, 4),
    bit_dim: int = 18,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract normalized sparse NSPDK feature vector for one ``(sequence, dot_bracket)`` pair."""
    v_labels, edges = rna_to_graph(sequence, dot_bracket, mode=mode)
    return nspdk_graph_vector(
        v_labels,
        edges,
        radii=radii,
        distances=distances,
        bit_dim=bit_dim,
    )


def top_boltzmann_structures(
    feat: FoldFeatures,
    *,
    top_k: int = 5,
    temperature: float = DEFAULT_TEMPERATURE,
) -> list[tuple[str, float]]:
    """Return top-``top_k`` unique ``pbacktrack`` structures and normalized Boltzmann weights.

    Evaluates exact free energy ``E(s)`` in ``O(L)`` via ViennaRNA ``eval_structure`` so ties
    in empirical sample counts are ranked and weighted by exact Boltzmann probability
    ``P(s) ~ exp(-E(s) / RT)``.
    """
    if top_k < 1:
        raise ValueError(f"top_k must be >= 1, got {top_k}")
    rna = normalize_rna(feat.sequence)
    if not rna:
        return [("", 1.0)]

    samples = feat.boltzmann_structures if feat.boltzmann_structures else [feat.mfe_structure]
    counts = Counter(samples)
    uniq_structs = sorted(counts.keys())
    if len(uniq_structs) == 1:
        return [(uniq_structs[0], 1.0)]

    import RNA

    md = RNA.md()
    md.temperature = temperature
    fc = RNA.fold_compound(rna, md)
    rt = (temperature + 273.15) * float(RNA.GASCONST) / 1000.0

    scored: list[tuple[float, int, str]] = []
    for s in uniq_structs:
        e_kcal = float(fc.eval_structure(s))
        scored.append((round(e_kcal, 4), -counts[s], s))

    scored.sort()
    chosen = scored[:top_k]
    e_min = chosen[0][0]
    raw_weights = [math.exp(-(e_val - e_min) / rt) for e_val, _, _ in chosen]
    w_sum = sum(raw_weights)
    if w_sum <= 0.0:
        unif = 1.0 / float(len(chosen))
        return [(s, unif) for _, _, s in chosen]
    return [(s, w / w_sum) for (_, _, s), w in zip(chosen, raw_weights)]


def _mfe_worker(
    args: tuple[str, str, NSPDKMode, tuple[int, ...], tuple[int, ...], int],
) -> tuple[np.ndarray, np.ndarray]:
    seq, db, mode, radii, distances, bit_dim = args
    return nspdk_rna_vector(
        seq,
        db,
        mode=mode,
        radii=radii,
        distances=distances,
        bit_dim=bit_dim,
    )


def _ensemble_worker(
    args: tuple[FoldFeatures, NSPDKMode, int, tuple[int, ...], tuple[int, ...], int, float],
) -> tuple[np.ndarray, np.ndarray]:
    feat, mode, top_k, radii, distances, bit_dim, temperature = args
    weighted_structs = top_boltzmann_structures(feat, top_k=top_k, temperature=temperature)
    pooled: dict[int, float] = {}
    for db, weight in weighted_structs:
        if not db:
            continue
        idxs, vals = nspdk_rna_vector(
            feat.sequence,
            db,
            mode=mode,
            radii=radii,
            distances=distances,
            bit_dim=bit_dim,
        )
        for idx, val in zip(idxs.tolist(), vals.tolist()):
            pooled[idx] = pooled.get(idx, 0.0) + weight * val

    if not pooled:
        return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.float32)

    sq = sum(v * v for v in pooled.values())
    if sq <= 0.0:
        return np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.float32)
    inv_norm = 1.0 / math.sqrt(sq)
    sorted_items = sorted(pooled.items())
    indices = np.fromiter((k for k, _ in sorted_items), dtype=np.int32, count=len(sorted_items))
    values = np.fromiter(
        (v * inv_norm for _, v in sorted_items), dtype=np.float32, count=len(sorted_items)
    )
    return indices, values


def _assemble_csr(
    sparse_rows: list[tuple[np.ndarray, np.ndarray]],
    n_features: int,
) -> csr_matrix:
    n = len(sparse_rows)
    if n == 0:
        return csr_matrix((0, n_features), dtype=np.float32)

    lengths = [int(idx.size) for idx, _ in sparse_rows]
    indptr = np.zeros(n + 1, dtype=np.int32)
    np.cumsum(lengths, out=indptr[1:])
    total_nnz = int(indptr[-1])
    if total_nnz == 0:
        return csr_matrix((n, n_features), dtype=np.float32)

    indices = np.concatenate([idx for idx, _ in sparse_rows if idx.size > 0]).astype(
        np.int32, copy=False
    )
    data = np.concatenate([val for _, val in sparse_rows if val.size > 0]).astype(
        np.float32, copy=False
    )
    return csr_matrix((data, indices, indptr), shape=(n, n_features), dtype=np.float32)


def _csr_to_cosine_matrix(X: csr_matrix) -> np.ndarray:
    n = X.shape[0]
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)
    sim = (X @ X.T).toarray().astype(np.float32, copy=False)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    np.fill_diagonal(sim, 1.0)
    return sim


def nspdk_feature_matrix(
    inputs: Sequence[FoldFeatures | tuple[str, str]] | Mapping[str, FoldFeatures],
    *,
    mode: NSPDKMode = "seq_struct",
    radii: Iterable[int] = (0, 1, 2),
    distances: Iterable[int] = (0, 1, 2, 3, 4),
    bit_dim: int = 18,
    n_workers: int = 8,
    seq_ids: Sequence[str] | None = None,
) -> csr_matrix:
    """Build ``(N, 2**bit_dim)`` L2-normalized sparse NSPDK feature matrix in parallel."""
    if mode not in VALID_NSPDK_MODES:
        raise ValueError(f"Invalid NSPDK mode {mode!r}; expected one of {VALID_NSPDK_MODES}")
    rad_tuple = tuple(int(r) for r in radii)
    dist_tuple = tuple(int(d) for d in distances)
    n_features = 1 << int(bit_dim)

    pairs: list[tuple[str, str]] = []
    if isinstance(inputs, Mapping):
        fold_list = _coerce_fold_list(inputs, seq_ids=seq_ids)
        pairs = [(f.sequence, f.mfe_structure) for f in fold_list]
    else:
        item_list = list(inputs)
        if item_list and isinstance(item_list[0], FoldFeatures):
            fold_list = _coerce_fold_list(item_list, seq_ids=seq_ids)  # type: ignore[arg-type]
            pairs = [(f.sequence, f.mfe_structure) for f in fold_list]
        else:
            for item in item_list:
                if not isinstance(item, tuple) or len(item) != 2:
                    raise TypeError(
                        "Expected FoldFeatures or (sequence, dot_bracket) 2-tuple"
                    )
                pairs.append((str(item[0]), str(item[1])))

    if not pairs:
        return csr_matrix((0, n_features), dtype=np.float32)

    work = [(seq, db, mode, rad_tuple, dist_tuple, int(bit_dim)) for seq, db in pairs]
    workers = max(1, min(int(n_workers), os.cpu_count() or 1))
    if workers <= 1 or len(work) < 48:
        rows = [_mfe_worker(w) for w in work]
    else:
        chunksize = max(1, len(work) // (workers * 4))
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(_mfe_worker, work, chunksize=chunksize))

    return _assemble_csr(rows, n_features)


def nspdk_similarity(
    inputs: Sequence[FoldFeatures | tuple[str, str]] | Mapping[str, FoldFeatures],
    *,
    mode: NSPDKMode = "seq_struct",
    radii: Iterable[int] = (0, 1, 2),
    distances: Iterable[int] = (0, 1, 2, 3, 4),
    bit_dim: int = 18,
    n_workers: int = 8,
    seq_ids: Sequence[str] | None = None,
) -> np.ndarray:
    """Compute ``(N, N)`` symmetric float32 MFE NSPDK cosine similarity matrix."""
    X = nspdk_feature_matrix(
        inputs,
        mode=mode,
        radii=radii,
        distances=distances,
        bit_dim=bit_dim,
        n_workers=n_workers,
        seq_ids=seq_ids,
    )
    return _csr_to_cosine_matrix(X)


def nspdk_ensemble_feature_matrix(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    mode: NSPDKMode = "seq_struct",
    top_k: int = 5,
    radii: Iterable[int] = (0, 1, 2),
    distances: Iterable[int] = (0, 1, 2, 3, 4),
    bit_dim: int = 18,
    temperature: float = DEFAULT_TEMPERATURE,
    n_workers: int = 8,
    seq_ids: Sequence[str] | None = None,
) -> csr_matrix:
    """Build ``(N, 2**bit_dim)`` Boltzmann-weighted top-K ensemble NSPDK sparse matrix."""
    if mode not in VALID_NSPDK_MODES:
        raise ValueError(f"Invalid NSPDK mode {mode!r}; expected one of {VALID_NSPDK_MODES}")
    fold_list = _coerce_fold_list(folds, seq_ids=seq_ids)
    n_features = 1 << int(bit_dim)
    if not fold_list:
        return csr_matrix((0, n_features), dtype=np.float32)

    rad_tuple = tuple(int(r) for r in radii)
    dist_tuple = tuple(int(d) for d in distances)
    work = [
        (feat, mode, int(top_k), rad_tuple, dist_tuple, int(bit_dim), float(temperature))
        for feat in fold_list
    ]
    workers = max(1, min(int(n_workers), os.cpu_count() or 1))
    if workers <= 1 or len(work) < 24:
        rows = [_ensemble_worker(w) for w in work]
    else:
        chunksize = max(1, len(work) // (workers * 4))
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(_ensemble_worker, work, chunksize=chunksize))

    return _assemble_csr(rows, n_features)


def nspdk_ensemble_similarity(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    mode: NSPDKMode = "seq_struct",
    top_k: int = 5,
    radii: Iterable[int] = (0, 1, 2),
    distances: Iterable[int] = (0, 1, 2, 3, 4),
    bit_dim: int = 18,
    temperature: float = DEFAULT_TEMPERATURE,
    n_workers: int = 8,
    seq_ids: Sequence[str] | None = None,
) -> np.ndarray:
    """Compute ``(N, N)`` symmetric float32 GraphClust2-style Boltzmann-ensemble NSPDK similarity."""
    X = nspdk_ensemble_feature_matrix(
        folds,
        mode=mode,
        top_k=top_k,
        radii=radii,
        distances=distances,
        bit_dim=bit_dim,
        temperature=temperature,
        n_workers=n_workers,
        seq_ids=seq_ids,
    )
    return _csr_to_cosine_matrix(X)
