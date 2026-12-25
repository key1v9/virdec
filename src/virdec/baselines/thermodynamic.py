"""ScanFold-style thermodynamic MFE z-score and standardized feature-vector baselines.

Exposes:
    - ``compute_mfe_zscores``: parallel ViennaRNA MFE z-scores against exact
      Altschul-Erickson dinucleotide-shuffled controls (``z = (mfe - mean_shuf) / (std_shuf + 1e-6)``),
      with incremental atomic gzip-JSON caching (e.g. ``data/cache/dev_mfe_zscores.json.gz``).
    - ``mfe_zscore_decoy_scores``: Task 1C positive-class anomaly scores ``(-z_real, -z_decoy)``
      so higher score indicates stronger evolutionary thermodynamic stabilization.
    - ``mfe_feature_similarity``: standardized 6D thermodynamic feature vector
      ``[mfe/L, ens_energy/L, mfe_zscore, ens_div/L, paired_frac, gc_content]`` converted to
      symmetric RBF or rescaled cosine similarity matrix for Tasks 1A/1B.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import random
from collections.abc import Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Literal

import numpy as np

from virdec.benchmark.dataset import DEFAULT_CACHE_DIR, BenchmarkDataset, compute_gc_content
from virdec.representations.folding import DEFAULT_GLOBAL_SEED, DEFAULT_TEMPERATURE, FoldFeatures
from virdec.representations.tokens import normalize_rna
from virdec.tools import dinucleotide_shuffle

MFE_ZSCORE_CACHE_SCHEMA = "1.0.0"
DEFAULT_DEV_MFE_ZSCORE_CACHE = DEFAULT_CACHE_DIR / "dev_mfe_zscores.json.gz"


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


def _seq_sha1(rna: str) -> str:
    return hashlib.sha1(rna.encode("utf-8")).hexdigest()


def _derive_zscore_rng_seed(seq_id: str, rna: str, global_seed: int) -> bytes:
    payload = f"{global_seed}:mfe_zscore:{seq_id}:{rna}".encode()
    return hashlib.blake2b(payload, digest_size=16).digest()


def _mfe_zscore_worker(
    args: tuple[str, str, int, int, float],
) -> tuple[str, str, float, float, float, float]:
    """Compute ``(seq_id, seq_sha1, mfe, mean_shuf, std_shuf, zscore)`` for one RNA."""
    import RNA

    seq_id, sequence, n_shuffles, global_seed, temperature = args
    rna = normalize_rna(sequence)
    sha1 = _seq_sha1(rna)
    if len(rna) == 0:
        return (seq_id, sha1, 0.0, 0.0, 0.0, 0.0)

    md = RNA.md()
    md.temperature = temperature
    md.uniq_ML = 0

    fc = RNA.fold_compound(rna, md)
    _, mfe_val = fc.mfe()
    mfe = float(mfe_val)

    if n_shuffles <= 0 or len(rna) < 4:
        return (seq_id, sha1, mfe, mfe, 0.0, 0.0)

    rng = random.Random(_derive_zscore_rng_seed(seq_id, rna, global_seed))
    shuf_mfes = np.empty(n_shuffles, dtype=np.float64)
    # Cache identical shuffles (e.g. homopolymers or tiny dinucleotide graphs) within this RNA
    seen_mfe: dict[str, float] = {rna: mfe}
    for idx in range(n_shuffles):
        shuf_seq = dinucleotide_shuffle(rna, rng)
        cached_e = seen_mfe.get(shuf_seq)
        if cached_e is None:
            fc_s = RNA.fold_compound(shuf_seq, md)
            _, e_s = fc_s.mfe()
            cached_e = float(e_s)
            seen_mfe[shuf_seq] = cached_e
        shuf_mfes[idx] = cached_e

    mean_shuf = float(np.mean(shuf_mfes))
    std_shuf = float(np.std(shuf_mfes, ddof=0))
    if np.allclose(shuf_mfes, mfe, atol=1e-7) and abs(mfe - mean_shuf) < 1e-7:
        z = 0.0
    else:
        z = float((mfe - mean_shuf) / (std_shuf + 1e-6))

    return (
        seq_id,
        sha1,
        round(mfe, 6),
        round(mean_shuf, 6),
        round(std_shuf, 6),
        round(z, 6),
    )


def _load_zscore_cache(
    cache_path: Path,
    *,
    n_shuffles: int,
    seed: int,
    temperature: float,
) -> dict[str, dict[str, Any]]:
    if not cache_path.is_file():
        return {}
    try:
        with gzip.open(cache_path, "rt", encoding="utf-8") as fh:
            payload = json.load(fh)
        if (
            payload.get("schema_version") != MFE_ZSCORE_CACHE_SCHEMA
            or int(payload.get("n_shuffles", -1)) != int(n_shuffles)
            or int(payload.get("seed", -1)) != int(seed)
            or abs(float(payload.get("temperature", -999.0)) - float(temperature)) > 1e-6
        ):
            return {}
        entries = payload.get("entries")
        if isinstance(entries, dict):
            return entries
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        return {}
    return {}


def _save_zscore_cache(
    cache_path: Path,
    entries: dict[str, dict[str, Any]],
    *,
    n_shuffles: int,
    seed: int,
    temperature: float,
) -> None:
    import RNA

    cache_path = Path(cache_path)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": MFE_ZSCORE_CACHE_SCHEMA,
        "viennarna_version": getattr(RNA, "__version__", "unknown"),
        "n_shuffles": int(n_shuffles),
        "seed": int(seed),
        "temperature": float(temperature),
        "n_entries": len(entries),
        "entries": entries,
    }
    tmp_path = cache_path.with_suffix(cache_path.suffix + ".tmp")
    with gzip.open(tmp_path, "wt", encoding="utf-8", compresslevel=6) as fh:
        json.dump(payload, fh, separators=(",", ":"))
    tmp_path.replace(cache_path)


def compute_mfe_zscores(
    sequences: Sequence[str],
    seq_ids: Sequence[str] | None = None,
    *,
    n_shuffles: int = 50,
    seed: int = DEFAULT_GLOBAL_SEED,
    temperature: float = DEFAULT_TEMPERATURE,
    n_workers: int = 8,
    cache_path: Path | str | None = None,
    negate: bool = False,
    force_recompute: bool = False,
) -> np.ndarray:
    """Compute exact ScanFold-style dinucleotide-shuffled MFE z-scores in parallel.

    For each sequence, generates ``n_shuffles`` independent Altschul-Erickson exact
    dinucleotide-preserving shuffles with a deterministic per-sequence hash seed and
    computes::

        z = (mfe - mean_shuf) / (std_shuf + 1e-6)

    More negative ``z`` indicates greater thermodynamic stability than expected from
    dinucleotide composition alone. Pass ``negate=True`` (or use
    ``mfe_zscore_decoy_scores``) when a positive-class anomaly score (higher = more
    structured) is required for Task 1C.
    """
    seq_list = [normalize_rna(s) for s in sequences]
    n = len(seq_list)
    if n == 0:
        return np.zeros(0, dtype=np.float32)

    if seq_ids is None:
        id_list = [f"seq_{i}:{_seq_sha1(s)[:12]}" for i, s in enumerate(seq_list)]
    else:
        id_list = [str(sid) for sid in seq_ids]
        if len(id_list) != n:
            raise ValueError(f"len(seq_ids) ({len(id_list)}) != len(sequences) ({n})")

    cpath = Path(cache_path) if cache_path is not None else None
    cached_entries: dict[str, dict[str, Any]] = {}
    if cpath is not None and not force_recompute:
        cached_entries = _load_zscore_cache(
            cpath,
            n_shuffles=n_shuffles,
            seed=seed,
            temperature=temperature,
        )

    # Deduplicate missing work items by (seq_id, sha1)
    missing_work: list[tuple[str, str, int, int, float]] = []
    queued_ids: set[str] = set()
    for sid, rna in zip(id_list, seq_list):
        sha1 = _seq_sha1(rna)
        hit = cached_entries.get(sid)
        if hit is not None and hit.get("seq_sha1") == sha1 and "zscore" in hit:
            continue
        if sid not in queued_ids:
            queued_ids.add(sid)
            missing_work.append((sid, rna, int(n_shuffles), int(seed), float(temperature)))

    if missing_work:
        workers = max(1, min(int(n_workers), os.cpu_count() or 1))
        total_folds = len(missing_work) * max(1, int(n_shuffles))
        if workers <= 1 or len(missing_work) < 4 or total_folds < 300:
            computed = [_mfe_zscore_worker(w) for w in missing_work]
        else:
            chunksize = max(1, len(missing_work) // (workers * 4))
            with ProcessPoolExecutor(max_workers=workers) as pool:
                computed = list(pool.map(_mfe_zscore_worker, missing_work, chunksize=chunksize))

        merged = dict(cached_entries)
        for sid, sha1, mfe, mean_s, std_s, z_val in computed:
            merged[sid] = {
                "seq_sha1": sha1,
                "mfe": mfe,
                "shuf_mean": mean_s,
                "shuf_std": std_s,
                "zscore": z_val,
            }
        cached_entries = merged
        if cpath is not None:
            _save_zscore_cache(
                cpath,
                cached_entries,
                n_shuffles=n_shuffles,
                seed=seed,
                temperature=temperature,
            )

    zscores = np.array(
        [float(cached_entries[sid]["zscore"]) for sid in id_list],
        dtype=np.float32,
    )
    if negate:
        return (-zscores).astype(np.float32)
    return zscores


def mfe_zscore_decoy_scores(
    dataset: BenchmarkDataset,
    *,
    n_shuffles: int = 50,
    seed: int = DEFAULT_GLOBAL_SEED,
    n_workers: int = 8,
    cache_path: Path | str | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute Task 1C positive-class anomaly scores ``(-z_real, -z_decoy)`` for ``dataset``.

    Higher scores correspond to lower (more negative) MFE z-scores, i.e., stronger
    thermodynamic folding stability relative to the dinucleotide-shuffled null.
    """
    if cache_path is None:
        cache_path = dataset.cache_dir / f"{dataset.split}_mfe_zscores.json.gz"

    real_seqs = [rec.sequence for rec in dataset.sequences]
    real_ids = [rec.seq_id for rec in dataset.sequences]
    decoy_seqs = [dec.sequence for dec in dataset.decoys]
    decoy_ids = [dec.decoy_id for dec in dataset.decoys]

    # Batch real + decoys together so a cold cache uses all workers in a single pass
    all_z = compute_mfe_zscores(
        real_seqs + decoy_seqs,
        real_ids + decoy_ids,
        n_shuffles=n_shuffles,
        seed=seed,
        n_workers=n_workers,
        cache_path=cache_path,
        negate=True,
    )
    n = len(real_seqs)
    return all_z[:n].copy(), all_z[n:].copy()


def extract_thermodynamic_features(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    zscores: Sequence[float] | np.ndarray,
    *,
    seq_ids: Sequence[str] | None = None,
) -> np.ndarray:
    """Build ``(N, 6)`` matrix ``[mfe/L, ens_energy/L, mfe_zscore, ens_div/L, paired_frac, gc_content]``."""
    fold_list = _coerce_fold_list(folds, seq_ids=seq_ids)
    n = len(fold_list)
    z_arr = np.asarray(zscores, dtype=np.float64)
    if z_arr.shape != (n,):
        raise ValueError(f"zscores shape {z_arr.shape} does not match {n} folds")

    X = np.zeros((n, 6), dtype=np.float64)
    for i, feat in enumerate(fold_list):
        length = float(max(1, feat.length))
        paired_bases = sum(1 for ch in feat.mfe_structure if ch != ".")
        X[i, 0] = feat.mfe_energy / length
        X[i, 1] = feat.ensemble_energy / length
        X[i, 2] = float(z_arr[i])
        X[i, 3] = feat.ensemble_diversity / length
        X[i, 4] = float(paired_bases) / length
        X[i, 5] = compute_gc_content(feat.sequence)
    return X


def mfe_feature_similarity(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    zscores: Sequence[float] | np.ndarray,
    *,
    seq_ids: Sequence[str] | None = None,
    metric: Literal["rbf", "cosine"] = "rbf",
    gamma: float | None = None,
) -> np.ndarray:
    """Compute symmetric ``(N, N)`` float32 similarity from standardized thermodynamic vectors.

    Standardizes ``[mfe/L, ens_energy/L, mfe_zscore, ens_div/L, paired_frac, gc_content]``
    to zero mean and unit variance per feature across the cohort, then converts to:
      - ``metric="rbf"``: ``exp(-gamma * ||z_i - z_j||^2)`` (default ``gamma = 1 / (2 * d)``
        so expected squared distance ``2 * d`` maps to ``e^-1``), strictly in ``(0, 1]``.
      - ``metric="cosine"``: ``0.5 * (1 + cos(z_i, z_j))`` rescaled cleanly into ``[0, 1]``.
    """
    X = extract_thermodynamic_features(folds, zscores, seq_ids=seq_ids)
    n, d = X.shape
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)

    mean = X.mean(axis=0, keepdims=True)
    std = X.std(axis=0, keepdims=True)
    std = np.where(std > 1e-12, std, 1.0)
    Z = (X - mean) / std

    if metric == "rbf":
        g = (1.0 / float(2 * d)) if gamma is None else float(gamma)
        sq_norms = np.sum(Z * Z, axis=1, keepdims=True)
        sq_dists = np.maximum(0.0, sq_norms + sq_norms.T - 2.0 * (Z @ Z.T))
        sim = np.exp(-g * sq_dists)
    elif metric == "cosine":
        norms = np.linalg.norm(Z, axis=1, keepdims=True)
        Z_norm = np.where(norms > 1e-12, Z / np.maximum(norms, 1e-12), 0.0)
        cos = Z_norm @ Z_norm.T
        sim = 0.5 * (1.0 + np.clip(cos, -1.0, 1.0))
    else:
        raise ValueError(f"Unsupported metric {metric!r}; expected 'rbf' or 'cosine'")

    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    np.fill_diagonal(sim, 1.0)
    return sim.astype(np.float32)
