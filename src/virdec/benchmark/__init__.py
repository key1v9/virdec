"""Phase 2 H1 benchmark loader, metrics, statistical tests, and immutable run helpers.

Public API:
    - Dataset & ground-truth loader (with SHA-256 verification and held-out guard):
        ``BenchmarkDataset``, ``FamilyMeta``, ``SequenceRecord``, ``DecoyRecord``,
        ``load_split``, ``verify_split_integrity``, ``compute_low_complexity``
    - Unified evaluation metrics (Tasks 1A, 1B, 1C + family bootstrap + Wilcoxon):
        ``PairwiseResult``, ``StratumMetrics``, ``ClusteringResult``, ``DecoyResult``,
        ``evaluate_similarity_matrix``, ``evaluate_clustering``,
        ``evaluate_decoy_detection``, ``compare_methods_wilcoxon``,
        ``auroc``, ``auprc``, ``adjusted_rand_index``,
        ``adjusted_mutual_info``, ``v_measure``
    - Immutable experiment runner:
        ``ExperimentRun``, ``create_experiment_dir``
"""

from virdec.benchmark.dataset import (
    DEFAULT_CACHE_DIR,
    DEFAULT_SPLIT_JSON,
    DEFAULT_SPLIT_SHA256,
    BenchmarkDataset,
    DecoyRecord,
    FamilyMeta,
    SequenceRecord,
    compute_gc_content,
    compute_low_complexity,
    load_split,
    verify_split_integrity,
)
from virdec.benchmark.metrics import (
    ClusteringResult,
    DecoyResult,
    PairwiseResult,
    StratumMetrics,
    adjusted_mutual_info,
    adjusted_rand_index,
    auprc,
    auroc,
    compare_methods_wilcoxon,
    evaluate_clustering,
    evaluate_decoy_detection,
    evaluate_similarity_matrix,
    v_measure,
)
from virdec.benchmark.runner import (
    ExperimentRun,
    create_experiment_dir,
)

__all__ = [
    "DEFAULT_CACHE_DIR",
    "DEFAULT_SPLIT_JSON",
    "DEFAULT_SPLIT_SHA256",
    "BenchmarkDataset",
    "ClusteringResult",
    "DecoyRecord",
    "DecoyResult",
    "ExperimentRun",
    "FamilyMeta",
    "PairwiseResult",
    "SequenceRecord",
    "StratumMetrics",
    "adjusted_mutual_info",
    "adjusted_rand_index",
    "auprc",
    "auroc",
    "compare_methods_wilcoxon",
    "compute_gc_content",
    "compute_low_complexity",
    "create_experiment_dir",
    "evaluate_clustering",
    "evaluate_decoy_detection",
    "evaluate_similarity_matrix",
    "load_split",
    "v_measure",
    "verify_split_integrity",
]
