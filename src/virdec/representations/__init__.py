"""Shared RNA structural representations for alignment-free grammar induction.

Public API:
    - Abstract RNA shapes (Giegerich et al. 2004, levels 1..5):
        ``abstract_shape``, ``all_shapes``, ``parse_dot_bracket``
    - Structural & covariation-invariant token streams (BEAR/forgi-style):
        ``structural_context``, ``structural_tokens``,
        ``covariation_tokens``, ``covariation_rle_tokens``,
        ``pair_class``, ``purine_pyrimidine``
    - Canonical ordered RNA structure trees:
        ``RNATreeNode``, ``build_rna_tree``
    - Parallel ViennaRNA 2.8.0 folding, Boltzmann sampling & caching:
        ``FoldFeatures``, ``fold_sequence``, ``fold_sequences``,
        ``derive_sequence_seed``, ``save_fold_cache``, ``load_fold_cache``,
        ``load_or_compute_fold_cache``
"""

from virdec.representations.folding import (
    FoldFeatures,
    derive_sequence_seed,
    fold_sequence,
    fold_sequences,
    load_fold_cache,
    load_or_compute_fold_cache,
    save_fold_cache,
)
from virdec.representations.shapes import (
    abstract_shape,
    all_shapes,
    parse_dot_bracket,
)
from virdec.representations.tokens import (
    covariation_rle_tokens,
    covariation_tokens,
    pair_class,
    purine_pyrimidine,
    structural_context,
    structural_tokens,
)
from virdec.representations.tree import (
    RNATreeNode,
    build_rna_tree,
)

__all__ = [
    "FoldFeatures",
    "RNATreeNode",
    "abstract_shape",
    "all_shapes",
    "build_rna_tree",
    "covariation_rle_tokens",
    "covariation_tokens",
    "derive_sequence_seed",
    "fold_sequence",
    "fold_sequences",
    "load_fold_cache",
    "load_or_compute_fold_cache",
    "pair_class",
    "parse_dot_bracket",
    "purine_pyrimidine",
    "save_fold_cache",
    "structural_context",
    "structural_tokens",
]
