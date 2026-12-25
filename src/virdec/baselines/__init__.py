"""Unified H1 baselines package for Phase 2 viral structured RNA recovery and decoy detection.

Provides fair, strong alignment-free and alignment-based baselines required by ``docs/spec.md``
and ``docs/decisions/0001-prior-art-and-novelty-bar.md``:
    1. Primary sequence: BLASTn bit-score (raw & ``log1p``) and TF-IDF nucleotide k-mers.
    2. Thermodynamic: ScanFold-style 50x Altschul-Erickson dinucleotide-shuffled MFE z-score
       and standardized 6D thermodynamic feature similarity (RBF & cosine).
    3. GraphClust / GraphClust2 NSPDK: exact Neighborhood Subgraph Pairwise Distance Kernel
       over MFE and top-5 Boltzmann-ensemble RNA graphs across ``seq_struct``, ``struct_only``,
       and ``covar_struct`` vertex labelings.
    4. Flat structural & NCD: Boltzmann abstract-shape TF-IDF, structural/covariation RLE
       token k-mer TF-IDF (MFE & Boltzmann ensemble), and parallel ``zlib``/``zstd`` Normalized
       Compression Distance across ``raw_seq``, ``mfe_dotbracket``, ``structural_tokens``, and
       ``covar_tokens``.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from virdec.baselines.flat_structural import (
    VALID_NCD_MODES,
    CompressorName,
    NCDMode,
    StructuralKmerMode,
    boltzmann_shape_similarity,
    encode_ncd_strings,
    ncd_all_decoy_scores,
    ncd_decoy_scores,
    ncd_similarity,
    structural_kmer_similarity,
)
from virdec.baselines.nspdk import (
    VALID_NSPDK_MODES,
    NSPDKMode,
    nspdk_ensemble_feature_matrix,
    nspdk_ensemble_similarity,
    nspdk_feature_matrix,
    nspdk_graph_vector,
    nspdk_rna_vector,
    nspdk_similarity,
    rna_to_graph,
    top_boltzmann_structures,
)
from virdec.baselines.sequence import (
    blastn_bitscore_similarity,
    blastn_log1p_similarity,
    blastn_similarity,
    kmer_similarity,
)
from virdec.baselines.thermodynamic import (
    DEFAULT_DEV_MFE_ZSCORE_CACHE,
    compute_mfe_zscores,
    extract_thermodynamic_features,
    mfe_feature_similarity,
    mfe_zscore_decoy_scores,
)
from virdec.benchmark.dataset import BenchmarkDataset
from virdec.representations.folding import DEFAULT_GLOBAL_SEED, FoldFeatures


def _align_folds(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    seq_ids: list[str],
) -> list[FoldFeatures]:
    if isinstance(folds, Mapping):
        return [folds[sid] for sid in seq_ids]
    by_id = {f.seq_id: f for f in folds}
    return [by_id[sid] for sid in seq_ids]


def _resolve_zscore_cache_path(
    dataset: BenchmarkDataset,
    *,
    zscore_cache_path: Path | str | None,
    n_shuffles: int,
    seed: int,
) -> Path:
    if zscore_cache_path is not None:
        return Path(zscore_cache_path)
    if n_shuffles == 50 and seed == DEFAULT_GLOBAL_SEED:
        return dataset.cache_dir / f"{dataset.split}_mfe_zscores.json.gz"
    return dataset.cache_dir / f"{dataset.split}_mfe_zscores_s{n_shuffles}_seed{seed}.json.gz"


def run_all_baselines(
    dataset: BenchmarkDataset,
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures] | None = None,
    decoy_folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures] | None = None,
    *,
    n_workers: int = 8,
    n_shuffles: int = 50,
    seed: int = DEFAULT_GLOBAL_SEED,
    zscore_cache_path: Path | str | None = None,
    include_zstd_all: bool = False,
) -> dict[str, np.ndarray]:
    """Compute all H1 pairwise ``(N, N)`` float32 similarity matrices on ``dataset``.

    When ``decoy_folds`` is provided (or when running on ``dev`` with default cache),
    both real and decoy MFE z-scores can be cached into ``data/cache/dev_mfe_zscores.json.gz``.
    """
    if folds is None:
        folds = dataset.load_folds(n_workers=n_workers)
    seq_ids = dataset.seq_ids()
    ordered_folds = _align_folds(folds, seq_ids)
    seq_strings = [rec.sequence for rec in dataset.sequences]

    cpath = _resolve_zscore_cache_path(
        dataset,
        zscore_cache_path=zscore_cache_path,
        n_shuffles=n_shuffles,
        seed=seed,
    )

    if decoy_folds is not None and len(dataset.decoys) == len(dataset.sequences):
        # Warm real + decoy z-scores together in one parallel pass
        decoy_seqs = [dec.sequence for dec in dataset.decoys]
        decoy_ids = [dec.decoy_id for dec in dataset.decoys]
        all_z = compute_mfe_zscores(
            seq_strings + decoy_seqs,
            seq_ids + decoy_ids,
            n_shuffles=n_shuffles,
            seed=seed,
            n_workers=n_workers,
            cache_path=cpath,
        )
        real_zscores = all_z[: len(seq_strings)]
    else:
        real_zscores = compute_mfe_zscores(
            seq_strings,
            seq_ids,
            n_shuffles=n_shuffles,
            seed=seed,
            n_workers=n_workers,
            cache_path=cpath,
        )

    results: dict[str, np.ndarray] = {
        # 1. Primary-sequence baselines
        "blastn_bitscore": blastn_bitscore_similarity(dataset),
        "blastn_log1p": blastn_log1p_similarity(dataset),
        "kmer_k4": kmer_similarity(seq_strings, ks=4),
        "kmer_k5": kmer_similarity(seq_strings, ks=5),
        "kmer_k6": kmer_similarity(seq_strings, ks=6),
        "kmer_k4_5_6": kmer_similarity(seq_strings, ks=(4, 5, 6)),
        # 2. Thermodynamic baselines
        "mfe_feature_rbf": mfe_feature_similarity(ordered_folds, real_zscores, metric="rbf"),
        "mfe_feature_cosine": mfe_feature_similarity(ordered_folds, real_zscores, metric="cosine"),
        # 3. GraphClust / GraphClust2 NSPDK baselines (MFE + Top-5 Boltzmann ensemble)
        "nspdk_mfe_seq_struct": nspdk_similarity(
            ordered_folds, mode="seq_struct", n_workers=n_workers
        ),
        "nspdk_mfe_struct_only": nspdk_similarity(
            ordered_folds, mode="struct_only", n_workers=n_workers
        ),
        "nspdk_mfe_covar_struct": nspdk_similarity(
            ordered_folds, mode="covar_struct", n_workers=n_workers
        ),
        "nspdk_ens_seq_struct": nspdk_ensemble_similarity(
            ordered_folds, mode="seq_struct", top_k=5, n_workers=n_workers
        ),
        "nspdk_ens_struct_only": nspdk_ensemble_similarity(
            ordered_folds, mode="struct_only", top_k=5, n_workers=n_workers
        ),
        "nspdk_ens_covar_struct": nspdk_ensemble_similarity(
            ordered_folds, mode="covar_struct", top_k=5, n_workers=n_workers
        ),
        # 4. Flat structural & NCD baselines
        "boltzmann_shapes_l5_3_1": boltzmann_shape_similarity(ordered_folds, levels=(5, 3, 1)),
        "boltzmann_shapes_l5": boltzmann_shape_similarity(ordered_folds, levels=(5,)),
        "struct_kmer_mfe": structural_kmer_similarity(
            ordered_folds, mode="structural", ks=(3, 4, 5), ensemble=False
        ),
        "struct_kmer_ens": structural_kmer_similarity(
            ordered_folds, mode="structural", ks=(3, 4, 5), ensemble=True
        ),
        "covar_kmer_mfe": structural_kmer_similarity(
            ordered_folds, mode="covar", ks=(3, 4, 5), ensemble=False
        ),
        "covar_kmer_ens": structural_kmer_similarity(
            ordered_folds, mode="covar", ks=(3, 4, 5), ensemble=True
        ),
        "ncd_zlib_raw_seq": ncd_similarity(
            ordered_folds, mode="raw_seq", compressor="zlib", n_workers=n_workers
        ),
        "ncd_zlib_mfe_dotbracket": ncd_similarity(
            ordered_folds, mode="mfe_dotbracket", compressor="zlib", n_workers=n_workers
        ),
        "ncd_zlib_structural_tokens": ncd_similarity(
            ordered_folds, mode="structural_tokens", compressor="zlib", n_workers=n_workers
        ),
        "ncd_zlib_covar_tokens": ncd_similarity(
            ordered_folds, mode="covar_tokens", compressor="zlib", n_workers=n_workers
        ),
        "ncd_zstd_covar_tokens": ncd_similarity(
            ordered_folds, mode="covar_tokens", compressor="zstd", n_workers=n_workers
        ),
    }

    if include_zstd_all:
        for ncd_mode in ("raw_seq", "mfe_dotbracket", "structural_tokens"):
            results[f"ncd_zstd_{ncd_mode}"] = ncd_similarity(
                ordered_folds, mode=ncd_mode, compressor="zstd", n_workers=n_workers
            )

    return results


def run_all_decoy_baselines(
    dataset: BenchmarkDataset,
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures] | None = None,
    decoy_folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures] | None = None,
    *,
    n_workers: int = 8,
    n_shuffles: int = 50,
    seed: int = DEFAULT_GLOBAL_SEED,
    zscore_cache_path: Path | str | None = None,
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Compute all Task 1C ``(real_scores, decoy_scores)`` baselines on ``dataset``.

    All returned score pairs follow the convention: higher score = more structured / real RNA.
    """
    if folds is None:
        folds = dataset.load_folds(n_workers=n_workers)
    if decoy_folds is None:
        decoy_folds = dataset.load_decoy_folds(n_workers=n_workers)

    real_ids = [rec.seq_id for rec in dataset.sequences]
    decoy_ids = [dec.decoy_id for dec in dataset.decoys]
    ordered_real = _align_folds(folds, real_ids)
    ordered_decoy = _align_folds(decoy_folds, decoy_ids)

    cpath = _resolve_zscore_cache_path(
        dataset,
        zscore_cache_path=zscore_cache_path,
        n_shuffles=n_shuffles,
        seed=seed,
    )
    z_real, z_decoy = mfe_zscore_decoy_scores(
        dataset,
        n_shuffles=n_shuffles,
        seed=seed,
        n_workers=n_workers,
        cache_path=cpath,
    )

    mfe_per_nt_real = np.array(
        [-f.mfe_energy / float(max(1, f.length)) for f in ordered_real],
        dtype=np.float32,
    )
    mfe_per_nt_decoy = np.array(
        [-f.mfe_energy / float(max(1, f.length)) for f in ordered_decoy],
        dtype=np.float32,
    )

    scores: dict[str, tuple[np.ndarray, np.ndarray]] = {
        "mfe_zscore": (z_real, z_decoy),
        "mfe_per_nt": (mfe_per_nt_real, mfe_per_nt_decoy),
    }

    for ncd_mode in ("raw_seq", "mfe_dotbracket", "structural_tokens", "covar_tokens"):
        both_zlib = ncd_all_decoy_scores(
            ordered_real,
            ordered_decoy,
            mode=ncd_mode,
            compressor="zlib",
        )
        scores[f"ncd_zlib_{ncd_mode}_ratio"] = both_zlib["neg_ratio"]
        scores[f"ncd_zlib_{ncd_mode}_resid"] = both_zlib["length_residual"]

    both_zstd = ncd_all_decoy_scores(
        ordered_real,
        ordered_decoy,
        mode="covar_tokens",
        compressor="zstd",
    )
    scores["ncd_zstd_covar_tokens_ratio"] = both_zstd["neg_ratio"]
    scores["ncd_zstd_covar_tokens_resid"] = both_zstd["length_residual"]

    return scores


__all__ = [
    "DEFAULT_DEV_MFE_ZSCORE_CACHE",
    "VALID_NCD_MODES",
    "VALID_NSPDK_MODES",
    "CompressorName",
    "NCDMode",
    "NSPDKMode",
    "StructuralKmerMode",
    "blastn_bitscore_similarity",
    "blastn_log1p_similarity",
    "blastn_similarity",
    "boltzmann_shape_similarity",
    "compute_mfe_zscores",
    "encode_ncd_strings",
    "extract_thermodynamic_features",
    "kmer_similarity",
    "mfe_feature_similarity",
    "mfe_zscore_decoy_scores",
    "ncd_all_decoy_scores",
    "ncd_decoy_scores",
    "ncd_similarity",
    "nspdk_ensemble_feature_matrix",
    "nspdk_ensemble_similarity",
    "nspdk_feature_matrix",
    "nspdk_graph_vector",
    "nspdk_rna_vector",
    "nspdk_similarity",
    "rna_to_graph",
    "run_all_baselines",
    "run_all_decoy_baselines",
    "structural_kmer_similarity",
    "top_boltzmann_structures",
]
