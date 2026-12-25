"""Grammar-induction and MDL decompiler methods for viral structured RNAs."""

from __future__ import annotations

from virdec.grammars.edit_grammar import (
    build_edit_template_matrix,
    induce_edit_grammar,
    score_sequence_ensemble_edit_mdl,
)
from virdec.grammars.repair import (
    build_rule_usage_matrix,
    induce_repair_grammar,
    pairwise_repair_mdl_similarity,
    repair_rule_similarity_matrix,
)
from virdec.grammars.sequitur import induce_sequitur_grammar
from virdec.grammars.string_decompiler import (
    DecompilerResult,
    covar_repair_decompiler,
    edit_grammar_decompiler,
    joint_multiscale_grammar_decompiler,
    raw_repair_decompiler,
    raw_sequitur_decompiler,
    score_decoy_grammar_mdl,
    shape_repair_decompiler,
    struct_repair_decompiler,
)
from virdec.grammars.tree_decompiler import (
    score_folds_tree_mdl,
    tree_dag_similarity,
    tree_decoy_scores,
    tree_edit_grammar_similarity,
    tree_mdl_distance_similarity,
    tree_repair_similarity,
)
from virdec.grammars.tree_repair import (
    OrderedTreeNode,
    TreeDAG,
    build_tree_dag,
    consolidate_tree_rules,
    induce_tree_repair,
    rna_tree_to_ordered,
)

__all__ = [
    "DecompilerResult",
    "OrderedTreeNode",
    "TreeDAG",
    "build_edit_template_matrix",
    "build_rule_usage_matrix",
    "build_tree_dag",
    "consolidate_tree_rules",
    "covar_repair_decompiler",
    "edit_grammar_decompiler",
    "induce_edit_grammar",
    "induce_repair_grammar",
    "induce_sequitur_grammar",
    "induce_tree_repair",
    "joint_multiscale_grammar_decompiler",
    "pairwise_repair_mdl_similarity",
    "raw_repair_decompiler",
    "raw_sequitur_decompiler",
    "repair_rule_similarity_matrix",
    "rna_tree_to_ordered",
    "score_decoy_grammar_mdl",
    "score_folds_tree_mdl",
    "score_sequence_ensemble_edit_mdl",
    "shape_repair_decompiler",
    "struct_repair_decompiler",
    "tree_dag_similarity",
    "tree_decoy_scores",
    "tree_edit_grammar_similarity",
    "tree_mdl_distance_similarity",
    "tree_repair_similarity",
]
