"""Parallel ViennaRNA 2.8.0 folding, deterministic Boltzmann sampling, and cache helpers.

Computes per-sequence thermodynamic & structural ensembles:
    - MFE structure, MFE energy, ensemble free energy, MFE Boltzmann probability,
      and ensemble diversity (mean base-pair distance).
    - Marginal base-pair probabilities ``p_left``, ``p_right``, ``p_unpaired``
      (rounded to 4 decimals) plus sparse pair probability edges ``(i, j, p)``
      with ``p >= bpp_threshold`` for graph-kernel / SCFG consumers.
    - Deterministic ``K`` Boltzmann suboptimal structures via ``fc.pbacktrack(K)``
      with per-sequence hash-derived seed (worker-count invariant!).
    - Empirical Boltzmann abstract shape distributions at Giegerich levels 5, 3, and 1.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
from collections import Counter
from collections.abc import Iterable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from virdec.representations.shapes import all_shapes
from virdec.representations.tokens import normalize_rna

DEFAULT_GLOBAL_SEED = 20261224
DEFAULT_BOLTZMANN_SAMPLES = 20
DEFAULT_TEMPERATURE = 37.0
DEFAULT_BPP_THRESHOLD = 0.05
FOLD_CACHE_SCHEMA_VERSION = "1.0.0"


def derive_sequence_seed(
    seq_id: str,
    sequence: str,
    global_seed: int = DEFAULT_GLOBAL_SEED,
) -> int:
    """Derive a deterministic positive 31-bit RNG seed for ViennaRNA ``init_rand``.

    Independent of multiprocessing scheduling order so ``n_workers=1`` and
    ``n_workers=N`` produce bit-for-bit identical Boltzmann ensembles.
    """
    payload = f"{global_seed}:{seq_id}:{normalize_rna(sequence)}".encode()
    digest = hashlib.blake2b(payload, digest_size=8).digest()
    val = int.from_bytes(digest, "little") & 0x7FFFFFFF
    return val if val > 0 else 1


@dataclass(frozen=True)
class FoldFeatures:
    """Full ViennaRNA MFE + partition function + Boltzmann ensemble features."""

    seq_id: str
    sequence: str
    length: int
    mfe_structure: str
    mfe_energy: float
    ensemble_energy: float
    mfe_prob: float
    ensemble_diversity: float
    p_left: list[float]
    p_right: list[float]
    p_unpaired: list[float]
    bpp_entropy: float  # mean per-position Shannon entropy of (p_left, p_right, p_unpaired)
    sparse_bpp: list[tuple[int, int, float]]  # 0-based (i, j, prob) for prob >= threshold
    boltzmann_structures: list[str]
    mfe_shape_l5: str
    mfe_shape_l3: str
    mfe_shape_l1: str
    boltzmann_shapes_l5: list[tuple[str, float]]
    boltzmann_shapes_l3: list[tuple[str, float]]
    boltzmann_shapes_l1: list[tuple[str, float]]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> FoldFeatures:
        return cls(
            seq_id=str(data["seq_id"]),
            sequence=str(data["sequence"]),
            length=int(data["length"]),
            mfe_structure=str(data["mfe_structure"]),
            mfe_energy=float(data["mfe_energy"]),
            ensemble_energy=float(data["ensemble_energy"]),
            mfe_prob=float(data["mfe_prob"]),
            ensemble_diversity=float(data["ensemble_diversity"]),
            p_left=[float(x) for x in data["p_left"]],
            p_right=[float(x) for x in data["p_right"]],
            p_unpaired=[float(x) for x in data["p_unpaired"]],
            bpp_entropy=float(data["bpp_entropy"]),
            sparse_bpp=[(int(i), int(j), float(p)) for i, j, p in data["sparse_bpp"]],
            boltzmann_structures=[str(s) for s in data["boltzmann_structures"]],
            mfe_shape_l5=str(data["mfe_shape_l5"]),
            mfe_shape_l3=str(data["mfe_shape_l3"]),
            mfe_shape_l1=str(data["mfe_shape_l1"]),
            boltzmann_shapes_l5=[(str(s), float(p)) for s, p in data["boltzmann_shapes_l5"]],
            boltzmann_shapes_l3=[(str(s), float(p)) for s, p in data["boltzmann_shapes_l3"]],
            boltzmann_shapes_l1=[(str(s), float(p)) for s, p in data["boltzmann_shapes_l1"]],
        )


def _rank_shapes(counts: Counter[str], total: int) -> list[tuple[str, float]]:
    if total <= 0:
        return []
    ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    return [(shape, round(cnt / float(total), 6)) for shape, cnt in ranked]


def fold_sequence(
    sequence: str,
    *,
    seq_id: str = "",
    n_samples: int = DEFAULT_BOLTZMANN_SAMPLES,
    seed: int = DEFAULT_GLOBAL_SEED,
    temperature: float = DEFAULT_TEMPERATURE,
    bpp_threshold: float = DEFAULT_BPP_THRESHOLD,
) -> FoldFeatures:
    """Compute MFE, partition function, marginal BPPs, and Boltzmann samples for one RNA."""
    import RNA

    rna = normalize_rna(sequence)
    n = len(rna)
    if n == 0:
        return FoldFeatures(
            seq_id=seq_id,
            sequence="",
            length=0,
            mfe_structure="",
            mfe_energy=0.0,
            ensemble_energy=0.0,
            mfe_prob=1.0,
            ensemble_diversity=0.0,
            p_left=[],
            p_right=[],
            p_unpaired=[],
            bpp_entropy=0.0,
            sparse_bpp=[],
            boltzmann_structures=[],
            mfe_shape_l5="",
            mfe_shape_l3="",
            mfe_shape_l1="",
            boltzmann_shapes_l5=[],
            boltzmann_shapes_l3=[],
            boltzmann_shapes_l1=[],
        )

    md = RNA.md()
    md.temperature = temperature
    md.uniq_ML = 1
    fc = RNA.fold_compound(rna, md)
    mfe_struct, mfe_e = fc.mfe()
    fc.exp_params_rescale(mfe_e)
    _, ens_e = fc.pf()
    mfe_p = float(fc.pr_structure(mfe_struct))
    mfe_p = min(1.0, max(0.0, mfe_p))
    ens_div = float(fc.mean_bp_distance())

    # Extract 1-based upper-triangular BPP matrix -> 0-based marginal probabilities
    bpp = fc.bpp()
    p_left = [0.0] * n
    p_right = [0.0] * n
    sparse_bpp: list[tuple[int, int, float]] = []
    for i1 in range(1, n + 1):
        row = bpp[i1]
        i0 = i1 - 1
        acc_left = 0.0
        for j1 in range(i1 + 1, n + 1):
            p = float(row[j1])
            if p > 0.0:
                acc_left += p
                p_right[j1 - 1] += p
                if p >= bpp_threshold:
                    sparse_bpp.append((i0, j1 - 1, round(p, 4)))
        p_left[i0] = acc_left

    p_unpaired = [0.0] * n
    ent_sum = 0.0
    for idx in range(n):
        pl = min(1.0, max(0.0, p_left[idx]))
        pr = min(1.0, max(0.0, p_right[idx]))
        pu = max(0.0, 1.0 - pl - pr)
        p_left[idx] = round(pl, 4)
        p_right[idx] = round(pr, 4)
        p_unpaired[idx] = round(pu, 4)
        for prob in (pl, pr, pu):
            if prob > 1e-12:
                ent_sum -= prob * math.log2(prob)
    bpp_entropy = round(ent_sum / float(n), 6)

    # Deterministic per-sequence Boltzmann sampling
    boltzmann_structures: list[str] = []
    if n_samples > 0:
        seq_seed = derive_sequence_seed(seq_id, rna, seed)
        RNA.init_rand(seq_seed)
        sampled = fc.pbacktrack(n_samples)
        boltzmann_structures = [str(s) for s in sampled]

    mfe_shapes = all_shapes(mfe_struct, levels=(5, 3, 1))
    c_l5: Counter[str] = Counter()
    c_l3: Counter[str] = Counter()
    c_l1: Counter[str] = Counter()
    for struct in boltzmann_structures:
        sh = all_shapes(struct, levels=(5, 3, 1))
        c_l5[sh[5]] += 1
        c_l3[sh[3]] += 1
        c_l1[sh[1]] += 1

    return FoldFeatures(
        seq_id=seq_id,
        sequence=rna,
        length=n,
        mfe_structure=str(mfe_struct),
        mfe_energy=round(float(mfe_e), 4),
        ensemble_energy=round(float(ens_e), 4),
        mfe_prob=round(mfe_p, 6),
        ensemble_diversity=round(ens_div, 4),
        p_left=p_left,
        p_right=p_right,
        p_unpaired=p_unpaired,
        bpp_entropy=bpp_entropy,
        sparse_bpp=sparse_bpp,
        boltzmann_structures=boltzmann_structures,
        mfe_shape_l5=mfe_shapes[5],
        mfe_shape_l3=mfe_shapes[3],
        mfe_shape_l1=mfe_shapes[1],
        boltzmann_shapes_l5=_rank_shapes(c_l5, len(boltzmann_structures)),
        boltzmann_shapes_l3=_rank_shapes(c_l3, len(boltzmann_structures)),
        boltzmann_shapes_l1=_rank_shapes(c_l1, len(boltzmann_structures)),
    )


def _fold_worker(args: tuple[str, str, int, int, float, float]) -> FoldFeatures:
    seq_id, sequence, n_samples, seed, temperature, bpp_threshold = args
    return fold_sequence(
        sequence,
        seq_id=seq_id,
        n_samples=n_samples,
        seed=seed,
        temperature=temperature,
        bpp_threshold=bpp_threshold,
    )


def fold_sequences(
    items: Sequence[tuple[str, str]],
    *,
    n_samples: int = DEFAULT_BOLTZMANN_SAMPLES,
    seed: int = DEFAULT_GLOBAL_SEED,
    temperature: float = DEFAULT_TEMPERATURE,
    bpp_threshold: float = DEFAULT_BPP_THRESHOLD,
    n_workers: int | None = None,
) -> dict[str, FoldFeatures]:
    """Fold a batch of ``(seq_id, sequence)`` pairs in parallel with deterministic seeds."""
    if not items:
        return {}
    if n_workers is None:
        cpu = os.cpu_count() or 1
        n_workers = max(1, min(cpu, 8))

    work = [
        (seq_id, seq, n_samples, seed, temperature, bpp_threshold)
        for seq_id, seq in items
    ]

    if n_workers <= 1 or len(work) < 4:
        results = [_fold_worker(w) for w in work]
    else:
        chunksize = max(1, len(work) // (n_workers * 4))
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            results = list(pool.map(_fold_worker, work, chunksize=chunksize))

    return {feat.seq_id: feat for feat in results}


def save_fold_cache(
    cache_path: Path,
    folds: dict[str, FoldFeatures],
    *,
    metadata: dict[str, Any] | None = None,
) -> Path:
    """Save folded features to a compressed ``.json.gz`` cache atomically."""
    import RNA

    cache_path = Path(cache_path)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": FOLD_CACHE_SCHEMA_VERSION,
        "viennarna_version": getattr(RNA, "__version__", "unknown"),
        "n_sequences": len(folds),
        "metadata": metadata or {},
        "folds": {sid: feat.to_dict() for sid, feat in folds.items()},
    }
    tmp_path = cache_path.with_suffix(cache_path.suffix + ".tmp")
    with gzip.open(tmp_path, "wt", encoding="utf-8", compresslevel=6) as fh:
        json.dump(payload, fh, separators=(",", ":"))
    tmp_path.replace(cache_path)
    return cache_path


def load_fold_cache(
    cache_path: Path,
    *,
    expected_metadata: dict[str, Any] | None = None,
) -> dict[str, FoldFeatures]:
    """Load folded features from ``.json.gz`` cache, optionally validating metadata."""
    cache_path = Path(cache_path)
    with gzip.open(cache_path, "rt", encoding="utf-8") as fh:
        payload = json.load(fh)

    if payload.get("schema_version") != FOLD_CACHE_SCHEMA_VERSION:
        raise ValueError(
            f"Fold cache schema mismatch: {payload.get('schema_version')!r} != {FOLD_CACHE_SCHEMA_VERSION!r}"
        )
    if expected_metadata:
        actual = payload.get("metadata", {})
        for key, expected_val in expected_metadata.items():
            if actual.get(key) != expected_val:
                raise ValueError(
                    f"Fold cache metadata mismatch for {key!r}: {actual.get(key)!r} != {expected_val!r}"
                )

    raw_folds = payload["folds"]
    return {sid: FoldFeatures.from_dict(d) for sid, d in raw_folds.items()}


def load_or_compute_fold_cache(
    cache_path: Path,
    items: Iterable[tuple[str, str]],
    *,
    n_samples: int = DEFAULT_BOLTZMANN_SAMPLES,
    seed: int = DEFAULT_GLOBAL_SEED,
    temperature: float = DEFAULT_TEMPERATURE,
    bpp_threshold: float = DEFAULT_BPP_THRESHOLD,
    n_workers: int | None = None,
    metadata: dict[str, Any] | None = None,
    force_recompute: bool = False,
) -> dict[str, FoldFeatures]:
    """Load fold cache if valid and matching all ``seq_id``s, else compute and save."""
    item_list = list(items)
    expected_meta = {
        **(metadata or {}),
        "n_samples": n_samples,
        "seed": seed,
        "temperature": temperature,
        "bpp_threshold": bpp_threshold,
    }
    cache_path = Path(cache_path)
    if cache_path.is_file() and not force_recompute:
        try:
            cached = load_fold_cache(cache_path, expected_metadata=expected_meta)
            expected_ids = {sid for sid, _ in item_list}
            if set(cached.keys()) == expected_ids:
                return cached
        except (ValueError, KeyError, OSError, json.JSONDecodeError):
            pass

    folds = fold_sequences(
        item_list,
        n_samples=n_samples,
        seed=seed,
        temperature=temperature,
        bpp_threshold=bpp_threshold,
        n_workers=n_workers,
    )
    save_fold_cache(cache_path, folds, metadata=expected_meta)
    return folds
