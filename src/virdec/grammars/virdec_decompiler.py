"""Composite VirDec grammar decompilers, fair flat comparators, repeat audit & H3 synergy.

Implements Phase 2 `bench-dev-eval` components strictly without touching `held_out`:
  1. Low-complexity / repeat rule audit (`audit_grammar_low_complexity`) across
     `raw_sequitur`, `struct_repair`, `edit_grammar`, and `tree_repair`, plus a clean
     low-complexity rule filter and ablation on `dev`.
  2. Boltzmann sequence + structural-context Sequitur (`seq_struct_boltzmann_sequitur_decompiler`)
     and filtered raw Sequitur (`raw_sequitur_filtered_decompiler`).
  3. Principled, tiny-grid composite similarity builders:
     - `VirDec-Struct`: structure-enriched (`G3_tree_edit_ens` +
       `G4_edit_both_boltz` + `G5_covar_repair_boltz`).
     - `VirDec-Full`: dual sequence + structure grammar (`G1_raw_sequitur` +
       Boltzmann seq-struct Sequitur + `VirDec-Struct`).
     - `Flat-Struct-Combined` & `Flat-Full-Combined`: fair multi-modal flat baselines
       tuned on the exact same tiny discrete grid on `dev`.
     - `BLASTn+VirDec-Struct` & `BLASTn+Flat-Struct`: BLASTn twilight-rescue checks.
  4. Frozen-threshold Task 1B clustering evaluator for locked `held_out` runs.
  5. Paired Wilcoxon + Benjamini-Hochberg FDR testing suite.
  6. Task 1C orthogonality, paired DeLong + bootstrap synergy, and per-structural-class
     H3 breakdown bridging H1 -> H2 & H3.
"""

from __future__ import annotations

import math
import re
import time
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Literal

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import squareform
from scipy.stats import norm, pearsonr, spearmanr, wilcoxon

from virdec.benchmark.dataset import BenchmarkDataset
from virdec.benchmark.metrics import (
    DEFAULT_BOOTSTRAP_REPS,
    DEFAULT_BOOTSTRAP_SEED,
    PairwiseResult,
    adjusted_mutual_info,
    adjusted_rand_index,
    auprc,
    auroc,
    compare_methods_wilcoxon,
    evaluate_similarity_matrix,
    v_measure,
)
from virdec.grammars.edit_grammar import induce_edit_grammar
from virdec.grammars.repair import induce_repair_grammar
from virdec.grammars.sequitur import induce_sequitur_grammar
from virdec.grammars.string_decompiler import (
    DecompilerResult,
    _extract_unique_boltzmann_ensembles,
)
from virdec.grammars.tree_decompiler import (
    _extract_rna_ensemble_corpus,
    _project_corpus_view,
)
from virdec.grammars.tree_repair import OrderedTreeNode, induce_tree_repair
from virdec.representations.folding import FoldFeatures
from virdec.representations.tokens import normalize_rna, structural_context

CombineMode = Literal["zscore", "raw"]


# ------------------------------------------------------------------ low-complexity audit


def shannon_entropy_bits(tokens: Sequence[str]) -> float:
    """Exact empirical Shannon entropy (bits) of a discrete token sequence."""
    n = len(tokens)
    if n == 0:
        return 0.0
    counts = Counter(tokens)
    inv_n = 1.0 / float(n)
    ent = 0.0
    for c in counts.values():
        p = c * inv_n
        if p > 0.0:
            ent -= p * math.log2(p)
    return max(0.0, ent)


def is_periodic_repeat(tokens: Sequence[str], *, max_period: int = 3) -> bool:
    """Return True if ``tokens`` is a homopolymer or exact periodic repeat (period 1..max_period).

    A single-token run (e.g., ``['U', 'U']`` or ``['A', 'A', 'A']``) is flagged for
    ``len >= 2``. Dinucleotide/trinucleotide repeats (period 2 or 3) require at least
    two full periods and ``len >= 4`` (e.g., ``AUAU``, ``ACACAC``, ``CAGCAG``).
    """
    m = len(tokens)
    if m < 2:
        return False
    if len(set(tokens)) == 1:
        return True
    for p in range(2, min(max_period, m // 2) + 1):
        if m >= max(4, 2 * p) and all(tokens[i] == tokens[i % p] for i in range(m)):
            return True
    return False


def is_low_complexity_nucleotide_rule(
    bases: Sequence[str],
    *,
    entropy_threshold: float = 1.0,
    min_len_for_entropy: int = 4,
) -> bool:
    """Clean repeat/low-complexity predicate for nucleotide grammar rules.

    Flags:
      1. Any homopolymer run of length >= 2 (``len(set(bases)) == 1``), e.g. ``UU``, ``AAA``.
      2. Any exact dinucleotide or trinucleotide periodic repeat of length >= 4 (``>= 2`` periods).
      3. Any rule of length >= ``min_len_for_entropy`` with Shannon entropy ``< entropy_threshold``
         bits (default ``1.0`` bit).
    """
    m = len(bases)
    if m < 2:
        return False
    if is_periodic_repeat(bases, max_period=3):
        return True
    return bool(m >= min_len_for_entropy and shannon_entropy_bits(bases) < entropy_threshold)


def is_low_complexity_structural_rule(
    tokens: Sequence[str],
    *,
    entropy_threshold: float = 1.0,
) -> bool:
    """Degenerate repeat/low-complexity predicate for structural/edit token rules.

    Flags single-token degenerate runs (``len(set(tokens)) == 1`` for ``len >= 2``) or
    longer rules (``len >= 3``) with Shannon entropy ``< entropy_threshold`` bits.
    """
    m = len(tokens)
    if m < 2:
        return False
    if len(set(tokens)) == 1:
        return True
    return bool(m >= 3 and shannon_entropy_bits(tokens) < entropy_threshold)


def _collect_tree_pattern_labels(node: OrderedTreeNode) -> list[str]:
    """Collect real structural node labels from an expanded TreeRePair pattern (excluding holes)."""
    labels: list[str] = []
    for cur in node.iter_preorder():
        lbl = cur.label
        if lbl == "__SEQ__" or lbl.startswith("?"):
            continue
        labels.append(lbl)
    return labels


def _summarize_top_k_audit(
    records: list[dict[str, Any]],
    *,
    top_k: int = 100,
) -> dict[str, Any]:
    """Summarize low-complexity rates across all rules, top-K by count, and top-K by weight."""
    n_total = len(records)
    if n_total == 0:
        return {
            "n_rules_total": 0,
            "top_k": top_k,
            "all_rules_lc_frac": 0.0,
            "all_rules_strict_ent_lt1_frac": 0.0,
            "top_k_by_count_lc_frac": 0.0,
            "top_k_by_count_strict_ent_lt1_frac": 0.0,
            "top_k_by_weight_lc_frac": 0.0,
            "top_k_by_weight_strict_ent_lt1_frac": 0.0,
            "top10_by_count": [],
            "top10_by_weight": [],
        }

    by_count = sorted(records, key=lambda r: (-r["count"], -r["expanded_len"], r["rule_str"]))
    by_weight = sorted(records, key=lambda r: (-r["weight"], -r["count"], r["rule_str"]))

    k_cnt = min(top_k, len(by_count))
    k_wt = min(top_k, len(by_weight))
    top_cnt = by_count[:k_cnt]
    top_wt = by_weight[:k_wt]

    return {
        "n_rules_total": n_total,
        "top_k": k_cnt,
        "all_rules_lc_frac": round(sum(1 for r in records if r["is_lc"]) / float(n_total), 6),
        "all_rules_strict_ent_lt1_frac": round(
            sum(1 for r in records if r["strict_ent_lt1"]) / float(n_total), 6
        ),
        "top_k_by_count_lc_frac": round(
            sum(1 for r in top_cnt if r["is_lc"]) / float(max(1, k_cnt)), 6
        ),
        "top_k_by_count_strict_ent_lt1_frac": round(
            sum(1 for r in top_cnt if r["strict_ent_lt1"]) / float(max(1, k_cnt)), 6
        ),
        "top_k_by_weight_lc_frac": round(
            sum(1 for r in top_wt if r["is_lc"]) / float(max(1, k_wt)), 6
        ),
        "top_k_by_weight_strict_ent_lt1_frac": round(
            sum(1 for r in top_wt if r["strict_ent_lt1"]) / float(max(1, k_wt)), 6
        ),
        "top10_by_count": top_cnt[:10],
        "top10_by_weight": top_wt[:10],
    }


def _build_sequitur_similarity_filtered(
    start_sequences: list[list[int]],
    rules: dict[int, Any],
    vocab: list[str],
    *,
    alpha_depth: float = 0.5,
    terminal_weight: float = 0.25,
    low_complexity_filter: bool = False,
    extract_base_fn: Any = None,
) -> tuple[np.ndarray, int]:
    """Compute L2-normalized TF-IDF similarity from Sequitur rules with optional LC filtering."""
    n_seqs = len(start_sequences)
    vocab_size = len(vocab)
    n_rules = len(rules)
    n_features = vocab_size + n_rules
    if n_seqs == 0:
        return np.zeros((0, 0), dtype=np.float32), 0
    if n_features == 0:
        return np.eye(n_seqs, dtype=np.float32), 0

    doc_feats: list[dict[int, float]] = []
    df = np.zeros(n_features, dtype=np.float64)
    for seq in start_sequences:
        acc: dict[int, float] = {}
        for sym in seq:
            acc[sym] = acc.get(sym, 0.0) + 1.0
            if sym >= vocab_size:
                for d_rid in rules[sym].descendant_rules:
                    acc[d_rid] = acc.get(d_rid, 0.0) + 1.0
        for col in acc:
            df[col] += 1.0
        doc_feats.append(acc)

    idf = np.log((n_seqs + 1.0) / (df + 1.0)) + 1.0
    eff_min_df = 2 if n_seqs >= 2 else 1
    col_w = np.zeros(n_features, dtype=np.float64)
    col_w[:vocab_size] = np.where(
        df[:vocab_size] >= eff_min_df, idf[:vocab_size] * terminal_weight, 0.0
    )

    n_filtered = 0
    for rid, info in rules.items():
        if df[rid] < eff_min_df:
            continue
        if low_complexity_filter:
            if extract_base_fn is not None:
                toks = [extract_base_fn(vocab[t]) for t in info.expanded_tokens]
            else:
                toks = [vocab[t] for t in info.expanded_tokens]
            if is_low_complexity_nucleotide_rule(toks):
                n_filtered += 1
                continue
        col_w[rid] = (
            idf[rid]
            * math.log1p(float(info.expanded_len))
            * (1.0 + alpha_depth * math.log1p(float(info.depth)))
        )

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    for i, acc in enumerate(doc_feats):
        r_cols: list[int] = []
        r_vals: list[float] = []
        norm_sq = 0.0
        for col, tf in acc.items():
            v = math.log1p(tf) * col_w[col]
            if v > 0.0:
                r_cols.append(col)
                r_vals.append(v)
                norm_sq += v * v
        if norm_sq > 0.0:
            inv_n = 1.0 / math.sqrt(norm_sq)
            rows.extend([i] * len(r_cols))
            cols.extend(r_cols)
            vals.extend(v * inv_n for v in r_vals)

    X = csr_matrix(
        (np.array(vals, dtype=np.float32), (rows, cols)),
        shape=(n_seqs, n_features),
        dtype=np.float32,
    )
    sim = (X @ X.T).toarray().astype(np.float32)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    np.fill_diagonal(sim, 1.0)
    return sim, n_filtered


def raw_sequitur_filtered_decompiler(
    dataset: BenchmarkDataset,
    *,
    alpha_depth: float = 0.5,
    low_complexity_filter: bool = True,
) -> DecompilerResult:
    """G1 Sequitur on raw RNA sequences with clean low-complexity repeat rule filtering."""
    t0 = time.perf_counter()
    nt_seqs = [list(normalize_rna(rec.sequence)) for rec in dataset.sequences]
    g = induce_sequitur_grammar(nt_seqs)
    sim, n_filtered = _build_sequitur_similarity_filtered(
        g.feature_sequences(),
        g.rules,
        g.vocab,
        alpha_depth=alpha_depth,
        low_complexity_filter=low_complexity_filter,
    )
    dt = time.perf_counter() - t0
    tag = "lc_filtered" if low_complexity_filter else "unfiltered"
    return DecompilerResult(
        method_name=f"g1_raw_sequitur_{tag}",
        similarity_matrix=sim,
        bits_per_symbol=g.bits_per_symbol,
        raw_bits_per_symbol=g.raw_bits_per_symbol,
        compression_gain=g.compression_gain,
        n_rules=g.n_rules,
        runtime_sec=dt,
        metadata={
            "low_complexity_filter": low_complexity_filter,
            "n_rules_filtered": n_filtered,
            "total_raw_tokens": g.total_raw_tokens,
        },
    )


def seq_struct_boltzmann_sequitur_decompiler(
    dataset: BenchmarkDataset,
    folds: Mapping[str, FoldFeatures],
    *,
    alphabet: Literal["paired", "context"] = "context",
    top_k: int = 5,
    alpha_depth: float = 0.5,
    terminal_weight: float = 0.25,
    low_complexity_filter: bool = False,
) -> DecompilerResult:
    """Boltzmann Sequence + Structural-Context Sequitur Grammar Decompiler (G1b).

    Induces a lossless multi-sequence Sequitur grammar over joint per-position tokens:
      - ``alphabet="paired"``: ``(base, paired_flag)`` in ``{A,C,G,U} x {0,1}``
      - ``alphabet="context"``: ``(base, structural_context)`` in ``{A,C,G,U} x {S,s,H,B,I,M,E}``
    pooled across the top-``top_k`` unique Boltzmann structures per RNA weighted by
    empirical Boltzmann probability.
    """
    if alphabet not in ("paired", "context"):
        raise ValueError(f"alphabet must be 'paired' or 'context', got {alphabet!r}")
    if top_k < 1:
        raise ValueError(f"top_k must be >= 1, got {top_k}")

    t0 = time.perf_counter()
    corpus: list[list[str]] = []
    seq_refs: list[list[tuple[int, float]]] = []

    for rec in dataset.sequences:
        feat = folds[rec.seq_id]
        rna = normalize_rna(rec.sequence)
        counts = (
            Counter(feat.boltzmann_structures)
            if feat.boltzmann_structures
            else Counter({feat.mfe_structure: 1})
        )
        top_items = counts.most_common(top_k)
        tot = float(max(1, sum(c for _, c in top_items)))
        refs: list[tuple[int, float]] = []
        for db, cnt in top_items:
            c_idx = len(corpus)
            if alphabet == "context":
                ctx = structural_context(db)
                corpus.append([f"{b}{ct}" for b, ct in zip(rna, ctx)])
            else:
                corpus.append([f"{b}{'1' if ch != '.' else '0'}" for b, ch in zip(rna, db)])
            refs.append((c_idx, cnt / tot))
        seq_refs.append(refs)

    g = induce_sequitur_grammar(corpus)
    starts = g.feature_sequences()
    n_seqs = len(seq_refs)
    vsz = g.vocab_size
    n_feats = vsz + g.n_rules
    vocab = g.vocab

    doc_feats: list[dict[int, float]] = []
    df = np.zeros(n_feats, dtype=np.float64)
    for refs in seq_refs:
        acc: dict[int, float] = {}
        for c_idx, prob in refs:
            for sym in starts[c_idx]:
                acc[sym] = acc.get(sym, 0.0) + prob
                if sym >= vsz:
                    for d_rid in g.rules[sym].descendant_rules:
                        acc[d_rid] = acc.get(d_rid, 0.0) + prob
        for col in acc:
            df[col] += 1.0
        doc_feats.append(acc)

    idf = np.log((n_seqs + 1.0) / (df + 1.0)) + 1.0
    eff_min_df = 2 if n_seqs >= 2 else 1
    col_w = np.zeros(n_feats, dtype=np.float64)
    col_w[:vsz] = np.where(df[:vsz] >= eff_min_df, idf[:vsz] * terminal_weight, 0.0)

    n_filtered = 0
    for rid, info in g.rules.items():
        if df[rid] < eff_min_df:
            continue
        if low_complexity_filter:
            bases = [vocab[t][0] for t in info.expanded_tokens]
            if is_low_complexity_nucleotide_rule(bases):
                n_filtered += 1
                continue
        col_w[rid] = (
            idf[rid]
            * math.log1p(float(info.expanded_len))
            * (1.0 + alpha_depth * math.log1p(float(info.depth)))
        )

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    for i, acc in enumerate(doc_feats):
        r_cols: list[int] = []
        r_vals: list[float] = []
        norm_sq = 0.0
        for col, tf in acc.items():
            v = math.log1p(tf) * col_w[col]
            if v > 0.0:
                r_cols.append(col)
                r_vals.append(v)
                norm_sq += v * v
        if norm_sq > 0.0:
            inv_n = 1.0 / math.sqrt(norm_sq)
            rows.extend([i] * len(r_cols))
            cols.extend(r_cols)
            vals.extend(v * inv_n for v in r_vals)

    if rows:
        X = csr_matrix(
            (np.array(vals, dtype=np.float32), (rows, cols)),
            shape=(n_seqs, n_feats),
            dtype=np.float32,
        )
        sim = (X @ X.T).toarray().astype(np.float32)
        sim = 0.5 * (sim + sim.T)
        np.clip(sim, 0.0, 1.0, out=sim)
        np.fill_diagonal(sim, 1.0)
    else:
        sim = np.eye(n_seqs, dtype=np.float32)

    dt = time.perf_counter() - t0
    return DecompilerResult(
        method_name=f"g1b_seq_{alphabet}_boltz{top_k}",
        similarity_matrix=sim,
        bits_per_symbol=g.bits_per_symbol,
        raw_bits_per_symbol=g.raw_bits_per_symbol,
        compression_gain=g.compression_gain,
        n_rules=g.n_rules,
        runtime_sec=dt,
        metadata={
            "alphabet": alphabet,
            "top_k": top_k,
            "low_complexity_filter": low_complexity_filter,
            "n_rules_filtered": n_filtered,
            "n_corpus_streams": len(corpus),
            "total_raw_tokens": g.total_raw_tokens,
        },
    )


def _repair_similarity_with_lc_filter(
    grammar: Any,
    parsed_ens: list[list[tuple[list[int], float]]],
    *,
    low_complexity_filter: bool = False,
    alpha_depth: float = 0.5,
    terminal_weight: float = 0.25,
) -> tuple[np.ndarray, int]:
    """Compute Re-Pair similarity matrix with optional low-complexity structural rule filtering."""
    n_seqs = len(parsed_ens)
    vsz = grammar.vocab_size
    n_rules = grammar.n_rules
    n_features = vsz + n_rules
    if n_seqs == 0:
        return np.zeros((0, 0), dtype=np.float32), 0

    rules = grammar.rules
    vocab = grammar.vocab
    doc_feats: list[dict[int, float]] = []
    df = np.zeros(n_features, dtype=np.float64)

    for members in parsed_ens:
        acc: dict[int, float] = {}
        for parsed_syms, weight in members:
            if weight <= 0.0:
                continue
            for sym in parsed_syms:
                if sym < vsz:
                    acc[sym] = acc.get(sym, 0.0) + weight
                else:
                    rule = rules[sym]
                    acc[sym] = acc.get(sym, 0.0) + weight
                    for d_rid, d_mult in rule.descendant_counts:
                        acc[d_rid] = acc.get(d_rid, 0.0) + weight * d_mult
                    for tid in rule.expanded_tokens:
                        acc[tid] = acc.get(tid, 0.0) + weight * 0.25
        for col, val in acc.items():
            if val > 0.0:
                df[col] += 1.0
        doc_feats.append(acc)

    idf = np.log((n_seqs + 1.0) / (df + 1.0)) + 1.0
    eff_min_df = 2 if n_seqs >= 2 else 1
    col_w = np.zeros(n_features, dtype=np.float64)
    col_w[:vsz] = np.where(df[:vsz] >= eff_min_df, idf[:vsz] * terminal_weight, 0.0)

    n_filtered = 0
    for rid, rule in rules.items():
        if df[rid] < eff_min_df:
            continue
        if low_complexity_filter:
            toks = [vocab[t] for t in rule.expanded_tokens]
            if is_low_complexity_structural_rule(toks):
                n_filtered += 1
                continue
        mdl_gain = math.log1p(max(0.0, rule.mdl_bits_saved))
        mdl_factor = mdl_gain if mdl_gain > 0.0 else 1.0
        col_w[rid] = idf[rid] * mdl_factor * (1.0 + alpha_depth * math.log1p(float(rule.depth)))

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    for i, acc in enumerate(doc_feats):
        rc: list[int] = []
        rv: list[float] = []
        nsq = 0.0
        for col, tf in acc.items():
            w = col_w[col]
            if w <= 0.0:
                continue
            v = math.log1p(tf) * w
            if v > 0.0:
                rc.append(col)
                rv.append(v)
                nsq += v * v
        if nsq > 0.0:
            inv = 1.0 / math.sqrt(nsq)
            rows.extend([i] * len(rc))
            cols.extend(rc)
            vals.extend(v * inv for v in rv)

    X = csr_matrix(
        (np.array(vals, dtype=np.float32), (rows, cols)),
        shape=(n_seqs, n_features),
        dtype=np.float32,
    )
    sim = (X @ X.T).toarray().astype(np.float32)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    np.fill_diagonal(sim, 1.0)
    return sim, n_filtered


def audit_grammar_low_complexity(
    dataset: BenchmarkDataset,
    folds: Mapping[str, FoldFeatures],
    *,
    top_k: int = 100,
    run_filter_ablation: bool = True,
) -> dict[str, Any]:
    """Audit top-K rules of ``raw_sequitur``, ``struct_repair``, ``edit_grammar``, and ``tree_repair``.

    Quantifies low-complexity / repeat rates by raw count AND by TF-IDF/MDL retrieval
    weight, and optionally measures Task 1A ablation of applying the clean low-complexity
    rule filter on ``dataset``.
    """
    n_seqs = dataset.n_sequences
    audit_report: dict[str, Any] = {
        "split": dataset.split,
        "n_sequences": n_seqs,
        "top_k": top_k,
        "grammars": {},
        "filter_ablation": {},
    }

    # ---- 1. raw_sequitur ----
    nt_seqs = [list(normalize_rna(rec.sequence)) for rec in dataset.sequences]
    g_seq = induce_sequitur_grammar(nt_seqs)
    seq_df: Counter[int] = Counter()
    raw_starts = g_seq.feature_sequences()
    for s in raw_starts:
        seen = set()
        for sym in s:
            if sym >= g_seq.vocab_size:
                seen.add(sym)
                seen.update(g_seq.rules[sym].descendant_rules)
        for rid in seen:
            seq_df[rid] += 1

    seq_records: list[dict[str, Any]] = []
    for rid, info in g_seq.rules.items():
        toks = [g_seq.vocab[t] for t in info.expanded_tokens]
        ent = shannon_entropy_bits(toks)
        df_r = seq_df[rid]
        wt = (
            (math.log((n_seqs + 1.0) / (df_r + 1.0)) + 1.0)
            * math.log1p(float(info.expanded_len))
            * (1.0 + 0.5 * math.log1p(float(info.depth)))
            if df_r >= 2
            else 0.0
        )
        seq_records.append(
            {
                "rule_id": rid,
                "count": info.ref_count,
                "df": df_r,
                "weight": round(wt, 4),
                "expanded_len": info.expanded_len,
                "entropy_bits": round(ent, 4),
                "is_lc": is_low_complexity_nucleotide_rule(toks),
                "strict_ent_lt1": ent < 1.0,
                "rule_str": "".join(toks)[:48],
            }
        )
    audit_report["grammars"]["raw_sequitur"] = _summarize_top_k_audit(seq_records, top_k=top_k)

    # The whole-rule predicate misses local tracts. Match the audit's displayed prefixes.
    top_raw = sorted(seq_records, key=lambda r: (-r["weight"], -r["count"], r["rule_str"]))[:top_k]
    audit_report["grammars"]["raw_sequitur"]["top_weight_prefix48_run_ge4"] = sum(
        bool(re.search(r"(.)\1{3,}", r["rule_str"])) for r in top_raw
    )

    # ---- 2. struct_repair ----
    s_corpus, _s_ens, s_refs = _extract_unique_boltzmann_ensembles(
        dataset.sequences, dict(folds), stream="structural", use_boltzmann=True
    )
    g_sr = induce_repair_grammar(s_corpus, min_count=2, use_mdl=True)
    sr_parsed = [
        [(g_sr.compressed_sequences[c_idx], prob) for c_idx, prob in seq_refs]
        for seq_refs in s_refs
    ]
    sr_df: Counter[int] = Counter()
    for members in sr_parsed:
        seen = set()
        for syms, _p in members:
            for sym in syms:
                if sym >= g_sr.vocab_size:
                    seen.add(sym)
                    for d_rid, _ in g_sr.rules[sym].descendant_counts:
                        seen.add(d_rid)
        for rid in seen:
            sr_df[rid] += 1

    sr_records: list[dict[str, Any]] = []
    for rid, rule in g_sr.rules.items():
        toks = [g_sr.vocab[t] for t in rule.expanded_tokens]
        ent = shannon_entropy_bits(toks)
        df_r = sr_df[rid]
        wt = (
            (math.log((n_seqs + 1.0) / (df_r + 1.0)) + 1.0)
            * max(1.0, math.log1p(max(0.0, rule.mdl_bits_saved)))
            * (1.0 + 0.5 * math.log1p(float(rule.depth)))
            if df_r >= 2
            else 0.0
        )
        sr_records.append(
            {
                "rule_id": rid,
                "count": rule.count,
                "df": df_r,
                "weight": round(wt, 4),
                "expanded_len": rule.expanded_len,
                "entropy_bits": round(ent, 4),
                "is_lc": is_low_complexity_structural_rule(toks),
                "strict_ent_lt1": ent < 1.0,
                "rule_str": " ".join(toks[:12]),
            }
        )
    audit_report["grammars"]["struct_repair"] = _summarize_top_k_audit(sr_records, top_k=top_k)

    # ---- 3. edit_grammar ----
    eg = induce_edit_grammar(s_corpus, max_edit_cost=2.0)
    eg_records: list[dict[str, Any]] = []
    for tpl in eg.templates:
        toks = list(tpl.canonical_rhs)
        ent = shannon_entropy_bits(toks)
        wt = math.log1p(max(0.0, tpl.mdl_bits_saved)) * (1.0 + 0.4 * math.log1p(float(len(toks))))
        eg_records.append(
            {
                "rule_id": tpl.template_id,
                "count": tpl.total_count,
                "df": tpl.n_variants,
                "weight": round(wt, 4),
                "expanded_len": len(toks),
                "entropy_bits": round(ent, 4),
                "is_lc": is_low_complexity_structural_rule(toks),
                "strict_ent_lt1": ent < 1.0,
                "rule_str": f"{tpl.skeleton}: {' '.join(toks[:12])}",
            }
        )
    audit_report["grammars"]["edit_grammar"] = _summarize_top_k_audit(eg_records, top_k=top_k)

    # ---- 4. tree_repair ----
    ordered_folds = [folds[sid] for sid in dataset.seq_ids()]
    rna_corpus = _extract_rna_ensemble_corpus(ordered_folds, ensemble=True)
    vcorp = _project_corpus_view(rna_corpus, "topo")
    g_tr = induce_tree_repair(
        vcorp.unique_trees,
        view="topo",
        tree_multiplicities=vcorp.unique_mults,
        max_rank=4,
        min_freq=2,
        max_rules=8192,
        deduplicate=False,
    )
    uid_acts = [g_tr.tree_rule_activations(uid) for uid in range(len(vcorp.unique_trees))]
    tr_df: Counter[int] = Counter()
    for entries in vcorp.seq_unique_entries:
        seen = set()
        for uid, _p in entries:
            seen.update(uid_acts[uid].keys())
        for sym in seen:
            tr_df[sym] += 1

    log_n1 = math.log(float(n_seqs + 1))
    tr_records: list[dict[str, Any]] = []
    for rule in g_tr.rules:
        pat = g_tr.expand_rule_pattern(rule.sym)
        labels = _collect_tree_pattern_labels(pat)
        ent = shannon_entropy_bits(labels)
        df_r = tr_df[rule.sym]
        per_occ = rule.mdl_savings / max(1.0, float(rule.freq))
        wt = (
            (log_n1 - math.log(float(df_r)) + 1.0)
            * (1.0 + math.log1p(max(0.0, per_occ)))
            * (1.0 + 0.35 * float(rule.depth) + 0.25 * math.log2(float(max(1, rule.expanded_nodes))))
            if df_r >= 2
            else 0.0
        )
        tr_records.append(
            {
                "rule_id": rule.sym,
                "count": rule.freq,
                "df": df_r,
                "weight": round(wt, 4),
                "expanded_len": rule.expanded_nodes,
                "entropy_bits": round(ent, 4),
                "is_lc": is_low_complexity_structural_rule(labels),
                "strict_ent_lt1": ent < 1.0,
                "rule_str": pat.to_bracket_string()[:56],
            }
        )
    audit_report["grammars"]["tree_repair"] = _summarize_top_k_audit(tr_records, top_k=top_k)

    # ---- Optional Filter Ablation ----
    if run_filter_ablation:

        def _brief(sim_mat: np.ndarray, name: str) -> dict[str, float]:
            r = evaluate_similarity_matrix(sim_mat, dataset, method_name=name, n_bootstrap=0)
            return {
                "all_pairs_auprc": round(r.strata["all_pairs"].auprc, 6),
                "twilight_lt55_auprc": round(r.strata["twilight_lt55"].auprc, 6),
                "deep_twilight_lt45_auprc": round(r.strata["deep_twilight_lt45"].auprc, 6),
                "blast_invisible_lt20_auprc": round(r.strata["blast_invisible_lt20"].auprc, 6),
                "macro_map_lt55": round(r.macro_map_lt55, 6),
            }

        sim_seq_raw, _ = _build_sequitur_similarity_filtered(
            raw_starts, g_seq.rules, g_seq.vocab, low_complexity_filter=False
        )
        sim_seq_filt, n_seq_filt = _build_sequitur_similarity_filtered(
            raw_starts, g_seq.rules, g_seq.vocab, low_complexity_filter=True
        )
        sim_sr_raw, _ = _repair_similarity_with_lc_filter(
            g_sr, sr_parsed, low_complexity_filter=False
        )
        sim_sr_filt, n_sr_filt = _repair_similarity_with_lc_filter(
            g_sr, sr_parsed, low_complexity_filter=True
        )
        res_ctx_raw = seq_struct_boltzmann_sequitur_decompiler(
            dataset, folds, alphabet="context", top_k=5, low_complexity_filter=False
        )
        res_ctx_filt = seq_struct_boltzmann_sequitur_decompiler(
            dataset, folds, alphabet="context", top_k=5, low_complexity_filter=True
        )

        audit_report["filter_ablation"] = {
            "raw_sequitur": {
                "n_rules_filtered": n_seq_filt,
                "unfiltered": _brief(sim_seq_raw, "raw_sequitur_unfiltered"),
                "filtered": _brief(sim_seq_filt, "raw_sequitur_lc_filtered"),
            },
            "seq_ctx_boltz5_sequitur": {
                "n_rules_filtered": int(res_ctx_filt.metadata.get("n_rules_filtered", 0)),
                "unfiltered": _brief(res_ctx_raw.similarity_matrix, "seq_ctx_unfiltered"),
                "filtered": _brief(res_ctx_filt.similarity_matrix, "seq_ctx_lc_filtered"),
            },
            "struct_repair_boltz": {
                "n_rules_filtered": n_sr_filt,
                "unfiltered": _brief(sim_sr_raw, "struct_repair_unfiltered"),
                "filtered": _brief(sim_sr_filt, "struct_repair_lc_filtered"),
            },
        }

    return audit_report


# ----------------------------------------------------------- composite similarity


def combine_similarity_matrices(
    matrices: Sequence[np.ndarray],
    weights: Sequence[float],
    *,
    mode: CombineMode = "zscore",
) -> np.ndarray:
    """Combine symmetric ``(N, N)`` similarity matrices via weighted raw or z-score blending.

    - ``mode="zscore"``: standardizes each matrix's off-diagonal entries to zero mean and
      unit variance (harmonizing heterogeneous scales like BLASTn bit scores and cosine
      grammars), takes the weighted sum, and affinely maps off-diagonal entries to ``[0, 1]``
      preserving exact pairwise rank order for Task 1A and bounded distances for Task 1B.
    - ``mode="raw"``: direct convex combination of ``[0, 1]`` similarity matrices.
    """
    if len(matrices) == 0 or len(matrices) != len(weights):
        raise ValueError("matrices and weights must be non-empty and of equal length")
    if mode not in ("zscore", "raw"):
        raise ValueError(f"Unsupported combine mode {mode!r}; expected 'zscore' or 'raw'")

    n = matrices[0].shape[0]
    if n == 0:
        return np.zeros((0, 0), dtype=np.float32)

    w_arr = np.asarray(weights, dtype=np.float64)
    if np.any(w_arr < 0.0) or float(np.sum(w_arr)) <= 0.0:
        raise ValueError(f"weights must be non-negative with positive sum, got {weights!r}")
    w_norm = w_arr / float(np.sum(w_arr))

    iu, ju = np.triu_indices(n, k=1)
    acc = np.zeros((n, n), dtype=np.float64)
    for mat, w in zip(matrices, w_norm):
        if w == 0.0:
            continue
        m64 = np.asarray(mat, dtype=np.float64)
        if m64.shape != (n, n):
            raise ValueError(f"Shape mismatch: expected {(n, n)}, got {m64.shape}")
        m64 = 0.5 * (m64 + m64.T)
        if mode == "zscore":
            off = np.sort(m64[iu, ju])  # identical reduction order under row permutations
            mu = float(np.mean(off)) if off.size else 0.0
            sd = float(np.std(off)) if off.size else 1.0
            sd = sd if sd > 1e-12 else 1.0
            m64 = (m64 - mu) / sd
        acc += w * m64

    acc = 0.5 * (acc + acc.T)
    if mode == "zscore":
        off_acc = acc[iu, ju]
        if off_acc.size:
            lo = float(np.min(off_acc))
            hi = float(np.max(off_acc))
            if hi - lo > 1e-12:
                acc = (acc - lo) / (hi - lo)
            else:
                acc = np.zeros((n, n), dtype=np.float64)
    np.clip(acc, 0.0, 1.0, out=acc)
    np.fill_diagonal(acc, 1.0)
    return acc.astype(np.float32)


@dataclass
class CompositeSelectionResult:
    """Result of tiny-grid composite weight selection on `dev` (or frozen replay)."""

    method_name: str
    components: list[str]
    weights: list[float]
    mode: CombineMode
    similarity_matrix: np.ndarray
    selection_score: float
    tuning_trace: list[dict[str, Any]] = field(default_factory=list)


def select_composite_on_dev(
    method_name: str,
    component_names: Sequence[str],
    component_matrices: Mapping[str, np.ndarray],
    dataset: BenchmarkDataset,
    *,
    weight_grid: Sequence[Sequence[float]],
    modes: Sequence[CombineMode] = ("zscore", "raw"),
) -> CompositeSelectionResult:
    """Select composite weights transparently on ``dev`` ONLY via a tiny discrete grid.

    Raises ``PermissionError`` if called on any split other than ``'dev'``.
    Selection objective (applied identically to VirDec and flat comparators):
        ``score = 0.5 * twilight_lt55_auprc + 0.5 * macro_map_lt55``
    """
    if dataset.split != "dev":
        raise PermissionError(
            f"Composite weight tuning is strictly forbidden on split={dataset.split!r}! "
            "Use frozen weights from locked_prereg_config.json."
        )

    mats = [component_matrices[name] for name in component_names]
    best_score = -1.0
    best_weights: list[float] = []
    best_mode: CombineMode = "zscore"
    best_mat: np.ndarray | None = None
    trace: list[dict[str, Any]] = []

    for mode in modes:
        for w_vec in weight_grid:
            w_list = [float(x) for x in w_vec]
            w_sum = sum(w_list)
            w_norm = [round(x / w_sum, 6) for x in w_list]
            sim = combine_similarity_matrices(mats, w_norm, mode=mode)
            res = evaluate_similarity_matrix(sim, dataset, method_name=method_name, n_bootstrap=0)
            twi_ap = res.strata["twilight_lt55"].auprc
            deep_ap = res.strata["deep_twilight_lt45"].auprc
            b20_ap = res.strata["blast_invisible_lt20"].auprc
            all_ap = res.strata["all_pairs"].auprc
            mmap = res.macro_map_lt55
            obj = 0.5 * twi_ap + 0.5 * mmap
            trace.append(
                {
                    "mode": mode,
                    "weights": w_norm,
                    "objective": round(obj, 6),
                    "all_pairs_auprc": round(all_ap, 6),
                    "twilight_lt55_auprc": round(twi_ap, 6),
                    "deep_twilight_lt45_auprc": round(deep_ap, 6),
                    "blast_invisible_lt20_auprc": round(b20_ap, 6),
                    "macro_map_lt55": round(mmap, 6),
                }
            )
            if obj > best_score:
                best_score = obj
                best_weights = w_norm
                best_mode = mode
                best_mat = sim

    assert best_mat is not None
    return CompositeSelectionResult(
        method_name=method_name,
        components=list(component_names),
        weights=best_weights,
        mode=best_mode,
        similarity_matrix=best_mat,
        selection_score=best_score,
        tuning_trace=trace,
    )


def build_composite_from_locked_spec(
    method_name: str,
    spec: Mapping[str, Any],
    component_matrices: Mapping[str, np.ndarray],
) -> CompositeSelectionResult:
    """Build a composite similarity matrix directly from a frozen ``locked_prereg_config`` entry."""
    comp_names = [str(c) for c in spec["components"]]
    weights = [float(w) for w in spec["weights"]]
    mode: CombineMode = spec["mode"]
    mats = [component_matrices[c] for c in comp_names]
    sim = combine_similarity_matrices(mats, weights, mode=mode)
    return CompositeSelectionResult(
        method_name=method_name,
        components=comp_names,
        weights=weights,
        mode=mode,
        similarity_matrix=sim,
        selection_score=float(spec.get("dev_selection_score", float("nan"))),
        tuning_trace=[],
    )


# Default tiny discrete grids (identical complexity for VirDec & Flat comparators)
DEFAULT_3WAY_GRID: tuple[tuple[float, float, float], ...] = (
    (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    (0.50, 0.30, 0.20),
    (0.45, 0.35, 0.20),
    (0.40, 0.40, 0.20),
    (0.50, 0.25, 0.25),
    (0.60, 0.25, 0.15),
)

DEFAULT_VIRDEC_FULL_GRID: tuple[tuple[float, float, float, float], ...] = (
    (0.50, 0.00, 0.00, 0.50),
    (0.35, 0.00, 0.25, 0.40),
    (0.25, 0.25, 0.20, 0.30),
    (0.30, 0.20, 0.20, 0.30),
    (0.25, 0.20, 0.25, 0.30),
    (0.35, 0.20, 0.15, 0.30),
)

DEFAULT_FLAT_STRUCT_4WAY_GRID: tuple[tuple[float, float, float, float], ...] = (
    (0.25, 0.25, 0.25, 0.25),
    (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 0.00),
    (0.20, 0.35, 0.35, 0.10),
    (0.25, 0.35, 0.25, 0.15),
    (0.20, 0.40, 0.40, 0.00),
    (0.30, 0.35, 0.35, 0.00),
)

DEFAULT_BLAST_RESCUE_GRID: tuple[tuple[float, float], ...] = (
    (0.50, 0.50),
    (0.60, 0.40),
    (0.40, 0.60),
)


# ---------------------------------------------- Task 1B fixed-threshold evaluation


def _score_clustering_labels(labels_true: np.ndarray, labels_pred: np.ndarray) -> dict[str, Any]:
    ari = adjusted_rand_index(labels_true, labels_pred)
    ami = adjusted_mutual_info(labels_true, labels_pred)
    vm, hom, comp = v_measure(labels_true, labels_pred)
    return {
        "ari": round(ari, 6),
        "ami": round(ami, 6),
        "v_measure": round(vm, 6),
        "homogeneity": round(hom, 6),
        "completeness": round(comp, 6),
        "n_clusters": int(np.unique(labels_pred).size),
        "n_true_families": int(np.unique(labels_true).size),
    }


def evaluate_clustering_fixed_thresholds(
    sim_matrix: np.ndarray,
    dataset: BenchmarkDataset,
    *,
    method_name: str,
    agg_threshold_overall: float,
    agg_threshold_twilight: float,
    cc_threshold_overall: float,
    cc_threshold_twilight: float,
) -> dict[str, Any]:
    """Evaluate Task 1B clustering strictly at frozen thresholds (zero sweeping on ``held_out``)."""
    n = dataset.n_sequences
    sim = np.asarray(sim_matrix, dtype=np.float64)
    sim = 0.5 * (sim + sim.T)
    true_all, fam_names = dataset.family_index_labels()
    twi_fam_ids = {
        idx
        for idx, acc in enumerate(fam_names)
        if dataset.families[acc].n_pairs_capped_lt55 > 0
    }
    twi_mask = np.array([fid in twi_fam_ids for fid in true_all], dtype=np.bool_)
    true_twi = true_all[twi_mask]

    iu, ju = np.triu_indices(n, k=1)
    off = sim[iu, ju]
    s_min = float(np.min(off)) if off.size else 0.0
    s_max = float(np.max(off)) if off.size else 1.0
    if s_max - s_min <= 1e-15:
        dist = np.ones((n, n), dtype=np.float64)
    else:
        dist = np.clip((s_max - sim) / (s_max - s_min), 0.0, 1.0)
    dist = 0.5 * (dist + dist.T)
    np.fill_diagonal(dist, 0.0)
    Z = linkage(squareform(dist, checks=False), method="average")

    pred_agg_all = fcluster(Z, t=float(agg_threshold_overall), criterion="distance")
    pred_agg_twi = fcluster(Z, t=float(agg_threshold_twilight), criterion="distance")

    def _cc_labels(tau: float) -> np.ndarray:
        mask = off >= float(tau)
        rows = iu[mask]
        cols = ju[mask]
        graph = csr_matrix((np.ones(rows.size, dtype=np.int8), (rows, cols)), shape=(n, n))
        _, labels = connected_components(graph, directed=False)
        return labels

    pred_cc_all = _cc_labels(cc_threshold_overall)
    pred_cc_twi = _cc_labels(cc_threshold_twilight)

    return {
        "method_name": method_name,
        "split": dataset.split,
        "mode": "frozen_thresholds",
        "agglomerative_overall": {
            "threshold": round(float(agg_threshold_overall), 6),
            **_score_clustering_labels(true_all, pred_agg_all),
        },
        "agglomerative_twilight": {
            "threshold": round(float(agg_threshold_twilight), 6),
            **_score_clustering_labels(true_twi, pred_agg_twi[twi_mask]),
        },
        "connected_components_overall": {
            "threshold": round(float(cc_threshold_overall), 6),
            **_score_clustering_labels(true_all, pred_cc_all),
        },
        "connected_components_twilight": {
            "threshold": round(float(cc_threshold_twilight), 6),
            **_score_clustering_labels(true_twi, pred_cc_twi[twi_mask]),
        },
    }


# -------------------------------------------- Wilcoxon + Benjamini-Hochberg FDR


def benjamini_hochberg_fdr(p_values: Sequence[float]) -> list[float]:
    """Exact Benjamini-Hochberg step-up FDR q-values in ``[0, 1]``."""
    m = len(p_values)
    if m == 0:
        return []
    p_arr = np.asarray(p_values, dtype=np.float64)
    order = np.argsort(p_arr)
    ranked = p_arr[order]
    q_sorted = np.empty(m, dtype=np.float64)
    running_min = 1.0
    for i in range(m - 1, -1, -1):
        rank = float(i + 1)
        val = ranked[i] * float(m) / rank
        running_min = min(running_min, val)
        q_sorted[i] = min(1.0, max(0.0, running_min))
    q = np.empty(m, dtype=np.float64)
    q[order] = q_sorted
    return [float(x) for x in q]


def run_wilcoxon_comparison_suite(
    pairwise_results: Mapping[str, PairwiseResult],
    comparisons: Sequence[tuple[str, str, str]],
    *,
    metric: str = "map_lt55",
    n_bootstrap: int = DEFAULT_BOOTSTRAP_REPS,
    seed: int = DEFAULT_BOOTSTRAP_SEED,
) -> list[dict[str, Any]]:
    """Run paired Wilcoxon signed-rank comparisons with Benjamini-Hochberg FDR.

    ``comparisons`` is a sequence of ``(group_name, method_a, method_b)``.
    Applies BH-FDR both within each ``group_name`` and globally across all comparisons.
    """
    rows: list[dict[str, Any]] = []
    for idx, (group, method_a, method_b) in enumerate(comparisons):
        res = compare_methods_wilcoxon(
            pairwise_results[method_a],
            pairwise_results[method_b],
            metric=metric,
            n_bootstrap=n_bootstrap,
            seed=seed + idx * 17,
        )
        rows.append(
            {
                "group": group,
                "method_a": method_a,
                "method_b": method_b,
                **res,
            }
        )

    global_q = benjamini_hochberg_fdr([r["p_value"] for r in rows])
    for r, q in zip(rows, global_q):
        r["bh_fdr_global"] = q

    # Group-wise BH-FDR
    groups = sorted({r["group"] for r in rows})
    for grp in groups:
        idxs = [i for i, r in enumerate(rows) if r["group"] == grp]
        gq = benjamini_hochberg_fdr([rows[i]["p_value"] for i in idxs])
        for i, q in zip(idxs, gq):
            rows[i]["bh_fdr_group"] = q

    return rows


# ------------------------------------ Task 1C Orthogonality, Synergy & H3 Class


def _midranks(x: np.ndarray) -> np.ndarray:
    """Compute exact 1-based midranks for DeLong structural components."""
    order = np.argsort(x, kind="mergesort")
    sorted_x = x[order]
    n = x.size
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and sorted_x[j + 1] == sorted_x[i]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        ranks[order[i : j + 1]] = avg_rank
        i = j + 1
    return ranks


def paired_delong_test(
    y_true: np.ndarray,
    score_a: np.ndarray,
    score_b: np.ndarray,
) -> dict[str, float]:
    """Exact fast Sun-Xu (2014) / DeLong (1988) two-sided test for correlated AUROCs (A - B)."""
    y = np.asarray(y_true, dtype=np.bool_)
    sa = np.asarray(score_a, dtype=np.float64)
    sb = np.asarray(score_b, dtype=np.float64)
    pos = y
    neg = ~y
    m = int(np.sum(pos))
    n = int(np.sum(neg))
    if m < 2 or n < 2:
        return {
            "auc_a": auroc(y, sa),
            "auc_b": auroc(y, sb),
            "delta_auc": float("nan"),
            "se_diff": float("nan"),
            "z_stat": float("nan"),
            "p_value": 1.0,
        }

    def _structural_components(s: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        xp = s[pos]
        yn = s[neg]
        tx = _midranks(xp)
        ty = _midranks(yn)
        tz = _midranks(np.concatenate([xp, yn]))
        v10 = (tz[:m] - tx) / float(n)
        v01 = 1.0 - (tz[m:] - ty) / float(m)
        auc_val = float(np.mean(v10))
        return auc_val, v10, v01

    auc_a, v10_a, v01_a = _structural_components(sa)
    auc_b, v10_b, v01_b = _structural_components(sb)

    diff_10 = v10_a - v10_b
    diff_01 = v01_a - v01_b
    var_10 = float(np.var(diff_10, ddof=1))
    var_01 = float(np.var(diff_01, ddof=1))
    var_diff = var_10 / float(m) + var_01 / float(n)
    delta = auc_a - auc_b
    if var_diff <= 1e-18:
        return {
            "auc_a": auc_a,
            "auc_b": auc_b,
            "delta_auc": delta,
            "se_diff": 0.0,
            "z_stat": 0.0,
            "p_value": 1.0,
        }
    se = math.sqrt(var_diff)
    z = delta / se
    p_val = float(2.0 * norm.sf(abs(z)))
    return {
        "auc_a": auc_a,
        "auc_b": auc_b,
        "delta_auc": delta,
        "se_diff": se,
        "z_stat": z,
        "p_value": p_val,
    }


def _z_standardize_pair(
    real_scores: np.ndarray,
    decoy_scores: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Unsupervised z-standardization over pooled ``(real, decoy)`` scores (zero label fitting)."""
    r = np.asarray(real_scores, dtype=np.float64)
    d = np.asarray(decoy_scores, dtype=np.float64)
    pooled = np.concatenate([r, d])
    mu = float(np.mean(pooled))
    sd = float(np.std(pooled))
    sd = sd if sd > 1e-12 else 1.0
    return ((r - mu) / sd).astype(np.float64), ((d - mu) / sd).astype(np.float64)


def _gc_residualize_pair(
    real_scores: np.ndarray,
    decoy_scores: np.ndarray,
    dataset: BenchmarkDataset,
) -> tuple[np.ndarray, np.ndarray]:
    """Unsupervised OLS residualization of scores against ``[1, gc_content]`` over pooled 2N items."""
    r = np.asarray(real_scores, dtype=np.float64)
    d = np.asarray(decoy_scores, dtype=np.float64)
    gc_r = np.array([rec.gc_content for rec in dataset.sequences], dtype=np.float64)
    gc_d = np.array([dec.gc_content for dec in dataset.decoys], dtype=np.float64)
    y = np.concatenate([r, d])
    gc = np.concatenate([gc_r, gc_d])
    X = np.column_stack([np.ones_like(gc), gc])
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    n = r.size
    return resid[:n], resid[n:]


def _paired_bootstrap_delta_auroc(
    real_a: np.ndarray,
    decoy_a: np.ndarray,
    real_b: np.ndarray,
    decoy_b: np.ndarray,
    *,
    n_boot: int = DEFAULT_BOOTSTRAP_REPS,
    seed: int = DEFAULT_BOOTSTRAP_SEED,
) -> dict[str, Any]:
    """Paired bootstrap over ``N`` real-decoy pairs for ``AUROC(A) - AUROC(B)``."""
    n = real_a.size
    rng = np.random.default_rng(seed)
    y = np.concatenate([np.ones(n, dtype=np.bool_), np.zeros(n, dtype=np.bool_)])
    obs_a = auroc(y, np.concatenate([real_a, decoy_a]))
    obs_b = auroc(y, np.concatenate([real_b, decoy_b]))
    obs_diff = obs_a - obs_b

    diffs = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        aa = auroc(y, np.concatenate([real_a[idx], decoy_a[idx]]))
        ab = auroc(y, np.concatenate([real_b[idx], decoy_b[idx]]))
        diffs[b] = aa - ab

    lo, hi = np.percentile(diffs, [2.5, 97.5])
    # Two-sided empirical bootstrap p-value
    p_le = float(np.mean(diffs <= 0.0))
    p_ge = float(np.mean(diffs >= 0.0))
    p_boot = float(min(1.0, 2.0 * min(p_le, p_ge)))
    return {
        "auc_a": round(obs_a, 6),
        "auc_b": round(obs_b, 6),
        "delta_auc": round(obs_diff, 6),
        "ci95_delta_auc": [round(float(lo), 6), round(float(hi), 6)],
        "bootstrap_p_value": p_boot,
    }


def analyze_task1c_orthogonality_and_synergy(
    dataset: BenchmarkDataset,
    decoy_scores: Mapping[str, tuple[np.ndarray, np.ndarray]],
    *,
    n_bootstrap: int = DEFAULT_BOOTSTRAP_REPS,
    seed: int = DEFAULT_BOOTSTRAP_SEED,
) -> dict[str, Any]:
    """Task 1C orthogonality, unsupervised synergy, and per-structural-class H3 breakdown.

    Expects ``decoy_scores`` to contain at least ``mfe_zscore``, ``tree_repair_bits_per_node``,
    ``tree_combined``, and ``str_covar_compression_gain``.
    """
    mz_r, mz_d = decoy_scores["mfe_zscore"]
    tb_r, tb_d = decoy_scores["tree_repair_bits_per_node"]
    tc_r, tc_d = decoy_scores["tree_combined"]
    sc_r, sc_d = decoy_scores["str_covar_compression_gain"]

    # 1. Orthogonality correlations against ScanFold-style mfe_zscore
    orthogonality: dict[str, Any] = {}
    mz_all = np.concatenate([mz_r, mz_d]).astype(np.float64)
    for key, (kr, kd) in [
        ("tree_repair_bits_per_node", (tb_r, tb_d)),
        ("tree_combined", (tc_r, tc_d)),
        ("str_covar_compression_gain", (sc_r, sc_d)),
    ]:
        kall = np.concatenate([kr, kd]).astype(np.float64)
        pr_real = pearsonr(mz_r, kr)
        sr_real = spearmanr(mz_r, kr)
        pr_all = pearsonr(mz_all, kall)
        sr_all = spearmanr(mz_all, kall)
        orthogonality[key] = {
            "real_only": {
                "pearson_r": round(float(pr_real.statistic), 6),
                "pearson_p": float(pr_real.pvalue),
                "spearman_rho": round(float(sr_real.statistic), 6),
                "spearman_p": float(sr_real.pvalue),
            },
            "pooled_real_and_decoy": {
                "pearson_r": round(float(pr_all.statistic), 6),
                "pearson_p": float(pr_all.pvalue),
                "spearman_rho": round(float(sr_all.statistic), 6),
                "spearman_p": float(sr_all.pvalue),
            },
        }

    # 2. Unsupervised z-standardized sum: mfe_zscore + tree_repair_bits_per_node
    zmz_r, zmz_d = _z_standardize_pair(mz_r, mz_d)
    ztb_r, ztb_d = _z_standardize_pair(tb_r, tb_d)
    comb_r = (zmz_r + ztb_r).astype(np.float32)
    comb_d = (zmz_d + ztb_d).astype(np.float32)

    # Also evaluate unsupervised GC-residualized tree_bpn + mfe_zscore (diagnostic ablation)
    tb_gc_r, tb_gc_d = _gc_residualize_pair(tb_r, tb_d, dataset)
    ztb_gc_r, ztb_gc_d = _z_standardize_pair(tb_gc_r, tb_gc_d)
    comb_gc_r = (zmz_r + ztb_gc_r).astype(np.float32)
    comb_gc_d = (zmz_d + ztb_gc_d).astype(np.float32)

    # And a conservative 0.25-weight ablation (still zero label fitting)
    comb_w25_r = (zmz_r + 0.25 * ztb_gc_r).astype(np.float32)
    comb_w25_d = (zmz_d + 0.25 * ztb_gc_d).astype(np.float32)

    n = dataset.n_sequences
    y_all = np.concatenate([np.ones(n, dtype=np.bool_), np.zeros(n, dtype=np.bool_)])

    def _synergy_block(
        label: str,
        cand_r: np.ndarray,
        cand_d: np.ndarray,
        boot_offset: int,
    ) -> dict[str, Any]:
        delong = paired_delong_test(
            y_all,
            np.concatenate([cand_r, cand_d]),
            np.concatenate([mz_r, mz_d]),
        )
        boot = _paired_bootstrap_delta_auroc(
            cand_r,
            cand_d,
            mz_r,
            mz_d,
            n_boot=n_bootstrap,
            seed=seed + boot_offset,
        )
        # Paired margin Wilcoxon on standardized (real_i - decoy_i) gap
        zc_r, zc_d = _z_standardize_pair(cand_r, cand_d)
        gap_cand = zc_r - zc_d
        gap_mz = zmz_r - zmz_d
        gap_diff = gap_cand - gap_mz
        if np.all(np.abs(gap_diff) <= 1e-15):
            w_p = 1.0
        else:
            w_p = float(wilcoxon(gap_diff, alternative="two-sided", zero_method="wilcox").pvalue)
        win_cand = float(
            np.mean((gap_cand > 1e-12).astype(np.float64) + 0.5 * (np.abs(gap_cand) <= 1e-12))
        )
        win_mz = float(
            np.mean((gap_mz > 1e-12).astype(np.float64) + 0.5 * (np.abs(gap_mz) <= 1e-12))
        )
        return {
            "name": label,
            "auroc": round(delong["auc_a"], 6),
            "auprc": round(auprc(y_all, np.concatenate([cand_r, cand_d])), 6),
            "paired_win_rate": round(win_cand, 6),
            "mfe_zscore_auroc": round(delong["auc_b"], 6),
            "mfe_zscore_paired_win_rate": round(win_mz, 6),
            "delta_auroc": round(delong["delta_auc"], 6),
            "delong_z": round(delong["z_stat"], 6),
            "delong_p_value": delong["p_value"],
            "paired_bootstrap": boot,
            "paired_margin_wilcoxon_p": w_p,
        }

    synergy = {
        "mfe_zscore+tree_repair_bits_per_node": _synergy_block(
            "mfe_zscore+tree_repair_bits_per_node", comb_r, comb_d, 11
        ),
        "mfe_zscore+tree_repair_bpn_gc_resid": _synergy_block(
            "mfe_zscore+tree_repair_bpn_gc_resid", comb_gc_r, comb_gc_d, 23
        ),
        "mfe_zscore+0.25*tree_repair_bpn_gc_resid": _synergy_block(
            "mfe_zscore+0.25*tree_repair_bpn_gc_resid", comb_w25_r, comb_w25_d, 37
        ),
    }

    # 3. Per-structural_class H3 breakdown
    classes = sorted({rec.structural_class for rec in dataset.sequences})
    per_class: dict[str, Any] = {}
    for cls_name in classes:
        idxs = np.array(
            [i for i, rec in enumerate(dataset.sequences) if rec.structural_class == cls_name],
            dtype=np.int32,
        )
        m_cls = int(idxs.size)
        yc = np.concatenate([np.ones(m_cls, dtype=np.bool_), np.zeros(m_cls, dtype=np.bool_)])

        def _cls_stats(
            rs: np.ndarray,
            ds_arr: np.ndarray,
            _idxs: np.ndarray = idxs,
            _yc: np.ndarray = yc,
        ) -> dict[str, float]:
            r_sub = rs[_idxs]
            d_sub = ds_arr[_idxs]
            diff = r_sub - d_sub
            win = float(np.mean((diff > 1e-12).astype(np.float64) + 0.5 * (np.abs(diff) <= 1e-12)))
            return {
                "auroc": round(auroc(_yc, np.concatenate([r_sub, d_sub])), 6),
                "paired_win_rate": round(win, 6),
            }

        mz_c = _cls_stats(mz_r, mz_d)
        tb_c = _cls_stats(tb_r, tb_d)
        tc_c = _cls_stats(tc_r, tc_d)
        sc_c = _cls_stats(sc_r, sc_d)
        cb_c = _cls_stats(comb_r, comb_d)
        cbg_c = _cls_stats(comb_gc_r, comb_gc_d)
        cb25_c = _cls_stats(comb_w25_r, comb_w25_d)
        per_class[cls_name] = {
            "n_sequences": m_cls,
            "n_families": len({dataset.sequences[int(i)].rfam_acc for i in idxs}),
            "mfe_zscore": mz_c,
            "tree_repair_bits_per_node": tb_c,
            "tree_combined": tc_c,
            "str_covar_compression_gain": sc_c,
            "mfe_zscore+tree_repair_bits_per_node": cb_c,
            "mfe_zscore+tree_repair_bpn_gc_resid": cbg_c,
            "mfe_zscore+0.25*tree_repair_bpn_gc_resid": cb25_c,
            "delta_combined_vs_mfe_auroc": round(cb_c["auroc"] - mz_c["auroc"], 6),
            "ratio_tree_to_mfe_auroc": round(
                (tb_c["auroc"] - 0.5) / max(1e-6, mz_c["auroc"] - 0.5), 4
            ),
        }

    return {
        "orthogonality": orthogonality,
        "synergy": synergy,
        "per_structural_class": per_class,
        "combined_scores": {
            "mfe_zscore+tree_repair_bits_per_node": (comb_r, comb_d),
            "mfe_zscore+tree_repair_bpn_gc_resid": (comb_gc_r, comb_gc_d),
            "mfe_zscore+0.25*tree_repair_bpn_gc_resid": (comb_w25_r, comb_w25_d),
        },
    }


__all__ = [
    "DEFAULT_3WAY_GRID",
    "DEFAULT_BLAST_RESCUE_GRID",
    "DEFAULT_FLAT_STRUCT_4WAY_GRID",
    "DEFAULT_VIRDEC_FULL_GRID",
    "CombineMode",
    "CompositeSelectionResult",
    "analyze_task1c_orthogonality_and_synergy",
    "audit_grammar_low_complexity",
    "benjamini_hochberg_fdr",
    "build_composite_from_locked_spec",
    "combine_similarity_matrices",
    "evaluate_clustering_fixed_thresholds",
    "is_low_complexity_nucleotide_rule",
    "is_low_complexity_structural_rule",
    "is_periodic_repeat",
    "paired_delong_test",
    "raw_sequitur_filtered_decompiler",
    "run_wilcoxon_comparison_suite",
    "select_composite_on_dev",
    "seq_struct_boltzmann_sequitur_decompiler",
    "shannon_entropy_bits",
]
