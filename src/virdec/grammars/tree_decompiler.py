"""G3: High-level Boltzmann Multi-Tree Grammar MDL Decompiler (Tasks 1A, 1B, 1C).

Exposes pairwise similarity matrices ``(N, N) float32`` and per-sequence anomaly scores
``(N,) float32`` powered by ordered RNA tree DAGs, lossless LC-RS TreeRePair (LCFTG),
and edit-MDL-consolidated soft tree grammars:

- ``tree_dag_similarity``: Boltzmann multi-tree rank-0 DAG subtree MDL similarity
  (Hellinger-pooled over Boltzmann samples, weighted by ``IDF * log1p(mdl_per_occ) * size``).
- ``tree_repair_similarity``: Full TreeRePair LCFTG hierarchical rule-activation + DAG
  TF-IDF cosine similarity pooled over all ``K`` Boltzmann sampled trees per RNA.
- ``tree_edit_grammar_similarity``: Multi-view (``coarse`` + ``topo`` + ``covar`` +
  ``bulge_collapsed``) + approximate edit-consolidated soft TreeRePair + Tree-DAG NCD
  similarity.
- ``tree_mdl_distance_similarity``: Vectorized exact Tree-DAG Compression Similarity
  ``sim(x, y) = 1 - NCD_tree(T_x, T_y)`` (exact binary DAG NCD on MFE trees and
  Cauchy-Schwarz Hellinger-Boltzmann generalization on ensembles).
- ``tree_decoy_scores`` & ``score_folds_tree_mdl``: Strictly per-sequence (zero
  cross-sequence leakage) Boltzmann multi-tree grammar MDL & consensus-entropy scores
  for Task 1C structure vs. dinucleotide-shuffled decoy detection.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix, hstack

from virdec.grammars._canonical import content_key, restore_rows
from virdec.grammars.tree_repair import (
    OrderedTreeNode,
    TreeDAG,
    build_tree_dag,
    consolidate_tree_rules,
    induce_tree_repair,
    rna_tree_to_ordered,
)
from virdec.representations.folding import FoldFeatures
from virdec.representations.tree import RNATreeNode, build_rna_tree

# ------------------------------------------------------------ Fold corpus prep


def _normalize_fold_list(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    seq_ids: Sequence[str] | None = None,
) -> list[FoldFeatures]:
    """Accept either an ordered sequence of ``FoldFeatures`` or a ``seq_id -> FoldFeatures`` mapping."""
    if isinstance(folds, Mapping):
        if seq_ids is not None:
            return [folds[sid] for sid in seq_ids]
        return list(folds.values())
    if seq_ids is not None:
        by_id = {f.seq_id: f for f in folds}
        return [by_id[sid] for sid in seq_ids]
    return list(folds)


@dataclass
class _RNAEnsembleCorpus:
    """Deduplicated per-sequence ``RNATreeNode`` ensembles ready for multi-view projection."""

    n_seqs: int
    rna_trees: list[RNATreeNode]
    order: list[int]
    # seq_entries[seq_idx] = list of (rna_tree_idx, boltzmann_prob, sample_count)
    seq_entries: list[list[tuple[int, float, int]]]


def _extract_rna_ensemble_corpus(
    fold_list: Sequence[FoldFeatures],
    *,
    ensemble: bool = True,
    include_mfe_fallback: bool = True,
) -> _RNAEnsembleCorpus:
    """Build ``RNATreeNode`` once per unique ``(sequence, dot_bracket)`` across all folds."""
    rna_trees: list[RNATreeNode] = []
    key_to_idx: dict[tuple[str, str], int] = {}
    seq_entries: list[list[tuple[int, float, int]]] = []

    def fold_key(i: int) -> tuple[str, bytes]:
        f = fold_list[i]
        return content_key((f.sequence, f.mfe_structure, f.boltzmann_structures if ensemble else ()))

    order = sorted(range(len(fold_list)), key=fold_key)
    for i in order:
        feat = fold_list[i]
        seq = feat.sequence
        if ensemble and feat.boltzmann_structures:
            counts = Counter(feat.boltzmann_structures)
            total_k = len(feat.boltzmann_structures)
            if include_mfe_fallback and feat.mfe_structure and feat.mfe_structure not in counts:
                counts[feat.mfe_structure] = 1
                total_k += 1
        else:
            counts = Counter({feat.mfe_structure: 1})
            total_k = 1

        entries: list[tuple[int, float, int]] = []
        inv_k = 1.0 / float(max(1, total_k))
        for db, cnt in counts.items():
            cache_key = (seq, db)
            t_idx = key_to_idx.get(cache_key)
            if t_idx is None:
                t_idx = len(rna_trees)
                key_to_idx[cache_key] = t_idx
                rna_trees.append(build_rna_tree(db, seq))
            entries.append((t_idx, cnt * inv_k, cnt))
        seq_entries.append(entries)

    return _RNAEnsembleCorpus(
        n_seqs=len(fold_list),
        rna_trees=rna_trees,
        order=order,
        seq_entries=seq_entries,
    )


@dataclass
class _ViewCorpus:
    """Globally deduplicated ``OrderedTreeNode`` corpus for one labeling view."""

    view: str
    n_seqs: int
    unique_trees: list[OrderedTreeNode]
    unique_mults: list[int]
    unique_weights: list[float]
    # seq_unique_entries[seq_idx] = list of (unique_tree_idx, boltzmann_prob)
    seq_unique_entries: list[list[tuple[int, float]]]


def _project_corpus_view(
    rna_corpus: _RNAEnsembleCorpus,
    view: str,
) -> _ViewCorpus:
    """Project an ``_RNAEnsembleCorpus`` into one view and deduplicate identical labeled trees."""
    projected = [rna_tree_to_ordered(t, view=view) for t in rna_corpus.rna_trees]
    brackets = [t.to_bracket_string() for t in projected]

    bracket_to_uid: dict[str, int] = {}
    unique_trees: list[OrderedTreeNode] = []
    unique_mults: list[int] = []
    unique_weights: list[float] = []
    rna_idx_to_uid: list[int] = [0] * len(projected)

    for r_idx, b in enumerate(brackets):
        uid = bracket_to_uid.get(b)
        if uid is None:
            uid = len(unique_trees)
            bracket_to_uid[b] = uid
            unique_trees.append(projected[r_idx])
            unique_mults.append(0)
            unique_weights.append(0.0)
        rna_idx_to_uid[r_idx] = uid

    seq_unique_entries: list[list[tuple[int, float]]] = []
    for entries in rna_corpus.seq_entries:
        agg_prob: dict[int, float] = {}
        agg_cnt: dict[int, int] = {}
        for r_idx, prob, cnt in entries:
            uid = rna_idx_to_uid[r_idx]
            agg_prob[uid] = agg_prob.get(uid, 0.0) + prob
            agg_cnt[uid] = agg_cnt.get(uid, 0) + cnt
        for uid, cnt in agg_cnt.items():
            unique_mults[uid] += cnt
        for uid, prob in agg_prob.items():
            unique_weights[uid] += prob
        seq_unique_entries.append(list(agg_prob.items()))

    return _ViewCorpus(
        view=view,
        n_seqs=rna_corpus.n_seqs,
        unique_trees=unique_trees,
        unique_mults=unique_mults,
        unique_weights=unique_weights,
        seq_unique_entries=restore_rows(seq_unique_entries, rna_corpus.order),
    )


# --------------------------------------------------------- Sparse linear algebra


def _l2_normalize_rows(mat: csr_matrix) -> csr_matrix:
    """Row-wise L2 normalization of a CSR matrix without divide-by-zero warnings."""
    if mat.shape[0] == 0 or mat.nnz == 0:
        return mat.astype(np.float32)
    mat64 = mat.astype(np.float64, copy=True)
    sq_norms = np.asarray(mat64.multiply(mat64).sum(axis=1)).ravel()
    norms = np.sqrt(sq_norms)
    inv_norms = np.divide(1.0, norms, out=np.zeros_like(norms), where=norms > 1e-12)
    row_lengths = np.diff(mat64.indptr)
    mat64.data *= np.repeat(inv_norms, row_lengths)
    return mat64.astype(np.float32)


def _cosine_similarity_from_features(mat: csr_matrix) -> np.ndarray:
    """Compute symmetric ``(N, N) float32`` cosine similarity matrix from CSR features."""
    n = mat.shape[0]
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)
    normed = _l2_normalize_rows(mat)
    sim = (normed @ normed.T).toarray().astype(np.float32)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    np.fill_diagonal(sim, 1.0)
    return sim


def _build_dag_feature_matrix(
    vcorp: _ViewCorpus,
    dag: TreeDAG | None = None,
    *,
    min_nodes: int = 2,
    include_leaves_fallback: bool = True,
) -> tuple[csr_matrix, TreeDAG]:
    """Build sparse ``(N, |DAG|)`` Hellinger-pooled IDF x per-occ-MDL x size feature matrix."""
    n = vcorp.n_seqs
    if dag is None:
        dag = build_tree_dag(
            vcorp.unique_trees,
            view=vcorp.view,
            tree_multiplicities=vcorp.unique_mults,
            tree_weights=vcorp.unique_weights,
        )
    n_dag = len(dag.rules)
    if n == 0 or n_dag == 0:
        return csr_matrix((n, 0), dtype=np.float32), dag

    seq_df = np.zeros(n_dag, dtype=np.int32)
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []

    for seq_idx, entries in enumerate(vcorp.seq_unique_entries):
        acc: dict[int, float] = {}
        for uid, prob in entries:
            for did, cnt in dag.tree_dag_counts[uid].items():
                rule = dag.rules[did]
                if rule.node_count < min_nodes and (
                    not include_leaves_fallback or rule.label == "ROOT"
                ):
                    continue
                acc[did] = acc.get(did, 0.0) + prob * float(cnt)
        for did, tf in acc.items():
            seq_df[did] += 1
            rows.append(seq_idx)
            cols.append(did)
            # Hellinger / Bhattacharyya sqrt transform preserves suboptimal Boltzmann states
            vals.append(math.sqrt(tf))

    if not rows:
        return csr_matrix((n, 0), dtype=np.float32), dag

    # Only recurring grammar subtrees (df >= 2) contribute to L2 norm (avoids singleton dilution)
    feat_weights = np.zeros(n_dag, dtype=np.float64)
    log_n1 = math.log(float(n + 1))
    for did, rule in enumerate(dag.rules):
        df = int(seq_df[did])
        if df < 2:
            continue
        idf = log_n1 - math.log(float(df)) + 1.0
        per_occ_mdl = rule.mdl_savings / max(1.0, float(rule.count))
        if rule.node_count >= min_nodes:
            mdl_w = 1.0 + math.log1p(max(0.0, per_occ_mdl))
            size_w = 1.0 + 0.5 * math.log2(float(rule.node_count)) + 0.25 * float(rule.height)
            feat_weights[did] = idf * mdl_w * size_w
        else:
            feat_weights[did] = 0.20 * idf

    col_arr = np.array(cols, dtype=np.int32)
    val_arr = np.array(vals, dtype=np.float64) * feat_weights[col_arr]
    mat = csr_matrix(
        (val_arr.astype(np.float32), (np.array(rows, dtype=np.int32), col_arr)),
        shape=(n, n_dag),
        dtype=np.float32,
    )
    mat.eliminate_zeros()
    return mat, dag


def _dag_ncd_similarity_from_dag(
    vcorp: _ViewCorpus,
    dag: TreeDAG,
) -> np.ndarray:
    """Vectorized Tree-DAG Compression Similarity ``1 - NCD_tree(T_x, T_y)`` from a built DAG."""
    n = vcorp.n_seqs
    n_dag = len(dag.rules)
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)
    if n_dag == 0:
        sim = np.zeros((n, n), dtype=np.float32)
        np.fill_diagonal(sim, 1.0)
        return sim

    # Exact Shannon bit-cost per DAG node u: (1 + arity(u)) * (-log2(p_corpus(u)))
    total_weighted_occ = max(sum(r.weighted_count for r in dag.rules), 1.0)
    dag_cost = np.zeros(n_dag, dtype=np.float64)
    for did, rule in enumerate(dag.rules):
        if rule.label == "ROOT" and not rule.child_ids:
            continue
        p_u = max(rule.weighted_count / total_weighted_occ, 1e-12)
        info_bits = max(0.5, -math.log2(p_u))
        dag_cost[did] = float(1 + len(rule.child_ids)) * info_bits

    # C(x) = sum_u c(u) * p_x(u), C_shared(x, y) = sum_u c(u) * sqrt(p_x(u) * p_y(u))
    # Exact binary DAG 1-NCD on MFE (p_x in {0, 1}), Cauchy-Schwarz bounded in [0, 1] on ensembles
    rows: list[int] = []
    cols: list[int] = []
    sqrt_vals: list[float] = []
    seq_cost = np.zeros(n, dtype=np.float64)

    for seq_idx, entries in enumerate(vcorp.seq_unique_entries):
        pres: dict[int, float] = {}
        for uid, prob in entries:
            for did in dag.tree_dag_counts[uid]:
                if dag_cost[did] > 0.0:
                    pres[did] = pres.get(did, 0.0) + prob
        c_sum = 0.0
        for did, p_xu in pres.items():
            p_clamped = min(1.0, p_xu)
            c_u = dag_cost[did]
            c_sum += c_u * p_clamped
            rows.append(seq_idx)
            cols.append(did)
            sqrt_vals.append(math.sqrt(c_u * p_clamped))
        seq_cost[seq_idx] = c_sum

    if not rows:
        sim = np.zeros((n, n), dtype=np.float32)
        np.fill_diagonal(sim, 1.0)
        return sim

    p_mat = csr_matrix(
        (
            np.array(sqrt_vals, dtype=np.float64),
            (np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32)),
        ),
        shape=(n, n_dag),
        dtype=np.float64,
    )
    shared = (p_mat @ p_mat.T).toarray()
    max_cost = np.maximum(seq_cost[:, None], seq_cost[None, :])
    sim64 = np.divide(
        shared,
        max_cost,
        out=np.zeros((n, n), dtype=np.float64),
        where=max_cost > 1e-12,
    )
    sim = sim64.astype(np.float32)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    np.fill_diagonal(sim, 1.0)
    return sim


def _build_repair_feature_blocks(
    vcorp: _ViewCorpus,
    *,
    max_rank: int = 4,
    min_freq: int = 2,
    max_rules: int = 8192,
    include_consolidated: bool = False,
    max_bin_diff: int = 1,
    max_edit_cost: float = 2.0,
) -> tuple[csr_matrix, csr_matrix | None]:
    """Induce TreeRePair LCFTG on ``vcorp`` and build exact + optional soft-consolidated CSR blocks."""
    n = vcorp.n_seqs
    if n == 0 or not vcorp.unique_trees:
        empty = csr_matrix((n, 0), dtype=np.float32)
        return empty, (empty if include_consolidated else None)

    grammar = induce_tree_repair(
        vcorp.unique_trees,
        view=vcorp.view,
        tree_multiplicities=vcorp.unique_mults,
        max_rank=max_rank,
        min_freq=min_freq,
        max_rules=max_rules,
        deduplicate=False,
    )
    n_rules = grammar.n_rules
    n_term = grammar.n_terminals
    if n_rules == 0:
        empty = csr_matrix((n, 0), dtype=np.float32)
        return empty, (empty if include_consolidated else None)

    uid_activations = [
        grammar.tree_rule_activations(uid) for uid in range(len(vcorp.unique_trees))
    ]

    # Exact LCFTG rule activation matrix (Hellinger-pooled, per-occurrence MDL x IDF x depth)
    rule_df = np.zeros(n_rules, dtype=np.int32)
    r_rows: list[int] = []
    r_cols: list[int] = []
    r_vals: list[float] = []

    for seq_idx, entries in enumerate(vcorp.seq_unique_entries):
        acc: dict[int, float] = {}
        for uid, prob in entries:
            for sym, cnt in uid_activations[uid].items():
                r_idx = sym - n_term
                acc[r_idx] = acc.get(r_idx, 0.0) + prob * float(cnt)
        for r_idx, tf in acc.items():
            rule_df[r_idx] += 1
            r_rows.append(seq_idx)
            r_cols.append(r_idx)
            r_vals.append(math.sqrt(tf))

    log_n1 = math.log(float(n + 1))
    rule_weights = np.zeros(n_rules, dtype=np.float64)
    for r_idx, rule in enumerate(grammar.rules):
        df = int(rule_df[r_idx])
        if df < 2:
            continue
        idf = log_n1 - math.log(float(df)) + 1.0
        per_occ_mdl = rule.mdl_savings / max(1.0, float(rule.freq))
        mdl_w = 1.0 + math.log1p(max(0.0, per_occ_mdl))
        depth_w = 1.0 + 0.35 * float(rule.depth) + 0.25 * math.log2(float(max(1, rule.expanded_nodes)))
        rule_weights[r_idx] = idf * mdl_w * depth_w

    if r_rows:
        rc_arr = np.array(r_cols, dtype=np.int32)
        rv_arr = np.array(r_vals, dtype=np.float64) * rule_weights[rc_arr]
        exact_mat = csr_matrix(
            (rv_arr.astype(np.float32), (np.array(r_rows, dtype=np.int32), rc_arr)),
            shape=(n, n_rules),
            dtype=np.float32,
        )
        exact_mat.eliminate_zeros()
    else:
        exact_mat = csr_matrix((n, n_rules), dtype=np.float32)

    if not include_consolidated:
        return exact_mat, None

    # Approximate / edit-MDL-consolidated soft tree-motif class feature matrix
    motif_classes, sym_to_class = consolidate_tree_rules(
        grammar,
        max_bin_diff=max_bin_diff,
        max_edit_cost=max_edit_cost,
    )
    n_classes = len(motif_classes)
    if n_classes == 0:
        return exact_mat, csr_matrix((n, 0), dtype=np.float32)

    cls_df = np.zeros(n_classes, dtype=np.int32)
    c_rows: list[int] = []
    c_cols: list[int] = []
    c_vals: list[float] = []

    for seq_idx, entries in enumerate(vcorp.seq_unique_entries):
        acc_c: dict[int, float] = {}
        for uid, prob in entries:
            for sym, cnt in uid_activations[uid].items():
                cid, edit_cost = sym_to_class[sym]
                edit_decay = math.exp(-0.5 * edit_cost)
                acc_c[cid] = acc_c.get(cid, 0.0) + prob * float(cnt) * edit_decay
        for cid, tf in acc_c.items():
            cls_df[cid] += 1
            c_rows.append(seq_idx)
            c_cols.append(cid)
            c_vals.append(math.sqrt(tf))

    cls_weights = np.zeros(n_classes, dtype=np.float64)
    for mc in motif_classes:
        df = int(cls_df[mc.class_id])
        if df < 2:
            continue
        idf = log_n1 - math.log(float(df)) + 1.0
        per_occ_mdl = mc.consolidated_mdl_savings / max(1.0, float(mc.total_freq))
        mdl_w = 1.0 + math.log1p(max(0.0, per_occ_mdl))
        proto_rule = grammar.rule_by_sym(mc.prototype_sym)
        depth_w = 1.0 + 0.35 * float(proto_rule.depth)
        cls_weights[mc.class_id] = idf * mdl_w * depth_w

    if c_rows:
        cc_arr = np.array(c_cols, dtype=np.int32)
        cv_arr = np.array(c_vals, dtype=np.float64) * cls_weights[cc_arr]
        soft_mat = csr_matrix(
            (cv_arr.astype(np.float32), (np.array(c_rows, dtype=np.int32), cc_arr)),
            shape=(n, n_classes),
            dtype=np.float32,
        )
        soft_mat.eliminate_zeros()
    else:
        soft_mat = csr_matrix((n, n_classes), dtype=np.float32)

    return exact_mat, soft_mat


# ------------------------------------------------------- Public Task 1A/1B APIs


def tree_dag_similarity(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    view: str = "topo",
    ensemble: bool = True,
    seq_ids: Sequence[str] | None = None,
) -> np.ndarray:
    """Boltzmann multi-tree rank-0 DAG subtree MDL similarity matrix ``(N, N) float32``."""
    fold_list = _normalize_fold_list(folds, seq_ids=seq_ids)
    rna_corpus = _extract_rna_ensemble_corpus(fold_list, ensemble=ensemble)
    vcorp = _project_corpus_view(rna_corpus, view)
    dag_mat, _ = _build_dag_feature_matrix(vcorp)
    return _cosine_similarity_from_features(dag_mat)


def tree_repair_similarity(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    view: str = "topo",
    ensemble: bool = True,
    max_rank: int = 4,
    min_freq: int = 2,
    max_rules: int = 8192,
    seq_ids: Sequence[str] | None = None,
) -> np.ndarray:
    """Full TreeRePair LCFTG hierarchical rule-activation + DAG TF-IDF similarity ``(N, N) float32``."""
    fold_list = _normalize_fold_list(folds, seq_ids=seq_ids)
    rna_corpus = _extract_rna_ensemble_corpus(fold_list, ensemble=ensemble)
    vcorp = _project_corpus_view(rna_corpus, view)

    dag_raw, _ = _build_dag_feature_matrix(vcorp)
    dag_mat = _l2_normalize_rows(dag_raw)
    repair_mat, _ = _build_repair_feature_blocks(
        vcorp,
        max_rank=max_rank,
        min_freq=min_freq,
        max_rules=max_rules,
        include_consolidated=False,
    )
    repair_norm = _l2_normalize_rows(repair_mat)

    if repair_norm.shape[1] == 0:
        return _cosine_similarity_from_features(dag_mat)
    if dag_mat.shape[1] == 0:
        return _cosine_similarity_from_features(repair_norm)

    combined = hstack([repair_norm, dag_mat * np.float32(0.85)], format="csr")
    return _cosine_similarity_from_features(combined)


def tree_edit_grammar_similarity(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    ensemble: bool = True,
    max_rank: int = 4,
    min_freq: int = 2,
    max_rules: int = 8192,
    max_bin_diff: int = 1,
    max_edit_cost: float = 2.0,
    ncd_weight: float = 0.35,
    seq_ids: Sequence[str] | None = None,
) -> np.ndarray:
    """Multi-view (``coarse`` + ``topo`` + ``covar`` + ``bulge_collapsed``) + soft edit-TreeRePair + Tree-DAG NCD similarity."""
    fold_list = _normalize_fold_list(folds, seq_ids=seq_ids)
    n = len(fold_list)
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)

    rna_corpus = _extract_rna_ensemble_corpus(fold_list, ensemble=ensemble)

    view_specs: tuple[tuple[str, float, bool], ...] = (
        ("coarse", 1.0, False),
        ("bulge_collapsed", 1.2, True),
        ("topo", 1.25, True),
        ("covar", 1.15, True),
    )

    blocks: list[csr_matrix] = []
    ncd_acc = np.zeros((n, n), dtype=np.float64)
    ncd_w_sum = 0.0

    for view, weight, do_consolidate in view_specs:
        vcorp = _project_corpus_view(rna_corpus, view)
        dag_raw, dag = _build_dag_feature_matrix(vcorp)
        dag_norm = _l2_normalize_rows(dag_raw)
        if ncd_weight > 0.0:
            ncd_acc += weight * _dag_ncd_similarity_from_dag(vcorp, dag).astype(np.float64)
            ncd_w_sum += weight

        repair_mat, soft_mat = _build_repair_feature_blocks(
            vcorp,
            max_rank=max_rank,
            min_freq=min_freq,
            max_rules=max_rules,
            include_consolidated=do_consolidate,
            max_bin_diff=max_bin_diff,
            max_edit_cost=max_edit_cost,
        )
        repair_norm = _l2_normalize_rows(repair_mat)

        view_parts: list[csr_matrix] = []
        if repair_norm.shape[1] > 0:
            view_parts.append(repair_norm)
        if dag_norm.shape[1] > 0:
            view_parts.append(dag_norm * np.float32(0.85))
        if soft_mat is not None and soft_mat.shape[1] > 0:
            soft_norm = _l2_normalize_rows(soft_mat)
            view_parts.append(soft_norm * np.float32(0.80))

        if view_parts:
            view_block = _l2_normalize_rows(hstack(view_parts, format="csr"))
            blocks.append(view_block * np.float32(weight))

    if not blocks:
        if ncd_w_sum > 0.0:
            sim_only_ncd = (ncd_acc / ncd_w_sum).astype(np.float32)
            np.fill_diagonal(sim_only_ncd, 1.0)
            return sim_only_ncd
        sim = np.zeros((n, n), dtype=np.float32)
        np.fill_diagonal(sim, 1.0)
        return sim

    sim_cos = _cosine_similarity_from_features(hstack(blocks, format="csr"))
    if ncd_weight <= 0.0 or ncd_w_sum <= 0.0:
        return sim_cos

    sim_ncd = (ncd_acc / ncd_w_sum).astype(np.float32)
    alpha = float(min(1.0, max(0.0, ncd_weight)))
    sim = ((1.0 - alpha) * sim_cos + alpha * sim_ncd).astype(np.float32)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    np.fill_diagonal(sim, 1.0)
    return sim


def tree_mdl_distance_similarity(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    view: str = "topo",
    ensemble: bool = True,
    seq_ids: Sequence[str] | None = None,
) -> np.ndarray:
    """Fast vectorized Tree-DAG Compression Similarity ``sim(x, y) = 1 - NCD_tree(T_x, T_y)``.

    Each distinct DAG subtree ``u`` has exact Shannon description length
    ``c(u) = (1 + arity(u)) * (-log2(p_corpus(u)))``.
    For each sequence ``x``, ``p_x(u) in [0, 1]`` is the Boltzmann presence probability of
    subtree ``u`` (exact indicator ``{0, 1}`` when ``ensemble=False``). Then:

        C(x)          = sum_u c(u) * p_x(u)
        C_shared(x,y) = sum_u c(u) * sqrt(p_x(u) * p_y(u))
        NCD(x, y)     = (max(C(x), C(y)) - C_shared(x, y)) / max(C(x), C(y))
        sim(x, y)     = 1 - NCD(x, y) = C_shared(x, y) / max(C(x), C(y))

    Notice that on MFE trees (``p_x in {0, 1}``), ``sqrt(p_x * p_y) = I[u in T_x cap T_y]``,
    reducing identically to classic exact DAG Normalized Compression Distance.
    """
    fold_list = _normalize_fold_list(folds, seq_ids=seq_ids)
    n = len(fold_list)
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)

    rna_corpus = _extract_rna_ensemble_corpus(fold_list, ensemble=ensemble)
    vcorp = _project_corpus_view(rna_corpus, view)
    dag = build_tree_dag(
        vcorp.unique_trees,
        view=vcorp.view,
        tree_multiplicities=vcorp.unique_mults,
        tree_weights=vcorp.unique_weights,
    )
    return _dag_ncd_similarity_from_dag(vcorp, dag)


# --------------------------------------------------------- Public Task 1C APIs


def _score_single_fold_tree_mdl(
    feat: FoldFeatures,
    *,
    view: str = "topo",
) -> tuple[float, float, float, float, float, float]:
    """Compute strictly per-sequence (zero batch leakage) Boltzmann tree-grammar metrics.

    Returns ``(dag_compression, repair_mdl_ratio, repair_bits_per_node, subtree_consensus,
    neg_tree_entropy, depth_weighted_mdl)``.
    """
    structs = feat.boltzmann_structures if feat.boltzmann_structures else [feat.mfe_structure]
    k_samples = len(structs)
    if k_samples == 0:
        return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    db_counts = Counter(structs)
    bracket_counts: dict[str, int] = {}
    unique_trees: list[OrderedTreeNode] = []
    unique_mults: list[int] = []
    bracket_to_uid: dict[str, int] = {}

    for db, cnt in db_counts.items():
        otree = rna_tree_to_ordered(build_rna_tree(db, feat.sequence), view=view)
        b = otree.to_bracket_string()
        uid = bracket_to_uid.get(b)
        if uid is None:
            uid = len(unique_trees)
            bracket_to_uid[b] = uid
            unique_trees.append(otree)
            unique_mults.append(cnt)
            bracket_counts[b] = cnt
        else:
            unique_mults[uid] += cnt
            bracket_counts[b] += cnt

    # 1) Whole-tree Boltzmann consensus certainty: 1 - H(tree) / log2(K)
    if k_samples > 1:
        ent = 0.0
        inv_k = 1.0 / float(k_samples)
        for cnt in bracket_counts.values():
            p = cnt * inv_k
            if p > 1e-12:
                ent -= p * math.log2(p)
        neg_tree_entropy = max(0.0, min(1.0, 1.0 - ent / math.log2(float(k_samples))))
    else:
        neg_tree_entropy = 1.0

    # 2) Per-sequence Boltzmann DAG compression & size-weighted subtree consensus
    dag = build_tree_dag(
        unique_trees,
        view=view,
        tree_multiplicities=unique_mults,
    )
    total_ens_syms = 0
    for uid, mult in enumerate(unique_mults):
        tree_syms = sum(
            (1 + len(dag.rules[did].child_ids)) * cnt
            for did, cnt in dag.tree_dag_counts[uid].items()
        )
        total_ens_syms += tree_syms * mult

    uniq_dag_syms = sum(1 + len(r.child_ids) for r in dag.rules)
    if total_ens_syms > 0:
        dag_compression = max(0.0, min(1.0, 1.0 - float(uniq_dag_syms) / float(total_ens_syms)))
    else:
        dag_compression = 0.0

    inv_k = 1.0 / float(k_samples)
    subtree_prob: dict[int, float] = {}
    for uid, mult in enumerate(unique_mults):
        p_t = mult * inv_k
        for did in dag.tree_dag_counts[uid]:
            subtree_prob[did] = subtree_prob.get(did, 0.0) + p_t

    num_cons = 0.0
    den_cons = 0.0
    for did, p_u in subtree_prob.items():
        rule = dag.rules[did]
        if rule.label == "ROOT":
            continue
        w = float(rule.node_count)
        p_clamped = min(1.0, p_u)
        num_cons += w * p_clamped * p_clamped
        den_cons += w * p_clamped

    subtree_consensus = (num_cons / den_cons) if den_cons > 0.0 else 0.0

    # 3) Per-sequence TreeRePair MDL compression on THIS sequence's K Boltzmann trees
    grammar = induce_tree_repair(
        unique_trees,
        view=view,
        tree_multiplicities=unique_mults,
        max_rank=4,
        min_freq=2,
        max_rules=256,
        deduplicate=False,
    )
    savings = max(0.0, grammar.initial_dl - grammar.final_dl)
    repair_mdl_ratio = (savings / grammar.initial_dl) if grammar.initial_dl > 1e-9 else 0.0
    repair_bits_per_node = savings / float(max(1, grammar.initial_nodes))

    # 4) Depth-weighted structural complexity x tree-grammar MDL
    mean_depth = (
        sum(unique_trees[uid].depth() * mult for uid, mult in enumerate(unique_mults)) * inv_k
    )
    depth_weighted_mdl = subtree_consensus * (0.5 + 0.5 * repair_mdl_ratio) * math.log1p(mean_depth)

    return (
        dag_compression,
        repair_mdl_ratio,
        repair_bits_per_node,
        subtree_consensus,
        neg_tree_entropy,
        depth_weighted_mdl,
    )


def score_folds_tree_mdl(
    folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    view: str = "topo",
    seq_ids: Sequence[str] | None = None,
) -> dict[str, np.ndarray]:
    """Compute strictly per-sequence Boltzmann tree-grammar scores for all folds.

    Returns a dictionary of ``(N,) float32`` score arrays:
      - ``dag_compression``: fraction of Boltzmann ensemble tree-DAG symbols eliminated
      - ``repair_mdl_ratio``: per-sequence TreeRePair MDL compression ratio
      - ``repair_bits_per_node``: per-sequence TreeRePair MDL bit-savings per tree node
        (empirically near-zero length & low-complexity confound!)
      - ``subtree_consensus``: size-weighted mean Boltzmann subtree support
      - ``neg_tree_entropy``: normalized Boltzmann whole-tree consensus certainty
      - ``depth_weighted_mdl``: depth-weighted structural complexity x tree-grammar consistency
      - ``combined``: unsupervised blend of ``repair_mdl_ratio`` and normalized
        ``repair_bits_per_node``
    """
    fold_list = _normalize_fold_list(folds, seq_ids=seq_ids)
    n = len(fold_list)
    dag_comp = np.zeros(n, dtype=np.float32)
    rep_ratio = np.zeros(n, dtype=np.float32)
    rep_bpn = np.zeros(n, dtype=np.float32)
    sub_cons = np.zeros(n, dtype=np.float32)
    neg_ent = np.zeros(n, dtype=np.float32)
    depth_mdl = np.zeros(n, dtype=np.float32)

    for i, feat in enumerate(fold_list):
        dc, rr, bpn, sc, ne, dm = _score_single_fold_tree_mdl(feat, view=view)
        dag_comp[i] = dc
        rep_ratio[i] = rr
        rep_bpn[i] = bpn
        sub_cons[i] = sc
        neg_ent[i] = ne
        depth_mdl[i] = dm

    bpn_norm = rep_bpn / (1.0 + rep_bpn)
    combined = (0.50 * rep_ratio + 0.50 * bpn_norm).astype(np.float32)
    return {
        "dag_compression": dag_comp,
        "repair_mdl_ratio": rep_ratio,
        "repair_bits_per_node": rep_bpn,
        "subtree_consensus": sub_cons,
        "neg_tree_entropy": neg_ent,
        "depth_weighted_mdl": depth_mdl,
        "combined": combined,
    }


def tree_decoy_scores(
    real_folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    decoy_folds: Sequence[FoldFeatures] | Mapping[str, FoldFeatures],
    *,
    view: str = "topo",
    mode: str = "combined",
    seq_ids: Sequence[str] | None = None,
    decoy_ids: Sequence[str] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute Task 1C per-sequence tree-grammar MDL scores for ``(real_folds, decoy_folds)``.

    Every sequence is scored strictly from its own Boltzmann ensemble (zero cross-sequence
    homolog leakage). Higher scores indicate stronger structured-RNA tree-grammar canalization.
    """
    real_dict = score_folds_tree_mdl(real_folds, view=view, seq_ids=seq_ids)
    decoy_dict = score_folds_tree_mdl(decoy_folds, view=view, seq_ids=decoy_ids)
    if mode not in real_dict:
        raise ValueError(
            f"Unknown tree_decoy_scores mode {mode!r}; expected one of {sorted(real_dict.keys())}"
        )
    return real_dict[mode], decoy_dict[mode]
