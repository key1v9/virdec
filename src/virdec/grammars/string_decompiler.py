"""Unified driver and ablation suite for string & edit grammar-induction MDL decompilers.

Implements clean, reproducible high-level entrypoints producing ``(N, N)`` float32
similarity matrices (Tasks 1A/1B) and ``(N,)`` anomaly scores (Task 1C):
  - G1 negative baselines: ``raw_sequitur_decompiler``, ``raw_repair_decompiler``
    (with exact raw-sequence ``bits/symbol`` replicating Cherniavsky & Ladner 2004).
  - G2 structural Re-Pair MDL: ``struct_repair_decompiler`` (MFE-only & Boltzmann K=20).
  - G2b abstract-shape Re-Pair MDL: ``shape_repair_decompiler`` (L1/L3 Boltzmann ensemble).
  - G5 covariation-invariant dual-channel Re-Pair MDL: ``covar_repair_decompiler``.
  - G4 approximate edit-grammar MDL: ``edit_grammar_decompiler`` (structural & covariation).
  - Multi-scale synthesis: ``joint_multiscale_grammar_decompiler``.
  - Task 1C decoy detection: ``score_decoy_grammar_mdl``.
"""

from __future__ import annotations

import math
import time
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.sparse import csr_matrix, hstack

from virdec.benchmark.dataset import BenchmarkDataset, DecoyRecord, SequenceRecord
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
from virdec.representations.folding import FoldFeatures
from virdec.representations.shapes import abstract_shape
from virdec.representations.tokens import (
    covariation_rle_tokens,
    normalize_rna,
    structural_tokens,
)


@dataclass
class DecompilerResult:
    """Standardized output of a string/edit grammar-induction decompiler."""

    method_name: str
    similarity_matrix: np.ndarray  # (N, N) symmetric float32
    bits_per_symbol: float
    raw_bits_per_symbol: float
    compression_gain: float
    n_rules: int
    runtime_sec: float
    metadata: dict[str, Any] = field(default_factory=dict)


def _normalize_sim(mat: np.ndarray) -> np.ndarray:
    mat = np.asarray(mat, dtype=np.float32)
    mat = 0.5 * (mat + mat.T)
    np.clip(mat, 0.0, 1.0, out=mat)
    if mat.shape[0] > 0:
        np.fill_diagonal(mat, 1.0)
    return mat


def _build_sequitur_similarity(
    start_sequences: list[list[int]],
    rules: dict[int, Any],
    vocab_size: int,
    *,
    alpha_depth: float = 0.5,
    terminal_weight: float = 0.25,
) -> np.ndarray:
    """Compute symmetric ``(N, N)`` float32 similarity from a Sequitur grammar's rule usage."""
    n_seqs = len(start_sequences)
    n_rules = len(rules)
    n_features = vocab_size + n_rules
    if n_seqs == 0:
        return np.zeros((0, 0), dtype=np.float32)
    if n_features == 0:
        return np.eye(n_seqs, dtype=np.float32)

    doc_feats: list[dict[int, float]] = []
    df = np.zeros(n_features, dtype=np.float64)

    for seq in start_sequences:
        acc: dict[int, float] = {}
        for sym in seq:
            if sym < vocab_size:
                acc[sym] = acc.get(sym, 0.0) + 1.0
            else:
                acc[sym] = acc.get(sym, 0.0) + 1.0
                for d_rid in rules[sym].descendant_rules:
                    acc[d_rid] = acc.get(d_rid, 0.0) + 1.0
        for col in acc:
            df[col] += 1.0
        doc_feats.append(acc)

    idf = np.log((n_seqs + 1.0) / (df + 1.0)) + 1.0
    eff_min_df = 2 if n_seqs >= 2 else 1
    col_w = np.zeros(n_features, dtype=np.float64)
    col_w[:vocab_size] = np.where(df[:vocab_size] >= eff_min_df, idf[:vocab_size] * terminal_weight, 0.0)
    for rid, info in rules.items():
        if df[rid] < eff_min_df:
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
    return _normalize_sim((X @ X.T).toarray())


def _extract_unique_boltzmann_ensembles(
    sequences: Sequence[SequenceRecord],
    folds: dict[str, FoldFeatures],
    *,
    stream: str,
    use_boltzmann: bool = True,
    shape_level: int = 1,
) -> tuple[list[list[str]], list[list[tuple[list[str], float]]], list[list[tuple[int, float]]]]:
    """Build deduplicated corpus token streams and per-sequence weighted ensemble references.

    Deduplicating identical Boltzmann structures within each sequence reduces corpus size
    3x-5x without losing any ensemble probability information: every unique structure
    contributes once to corpus induction and carries its exact empirical Boltzmann weight
    ``p_m = count_m / K`` during derivation pooling.
    """
    corpus_streams: list[list[str]] = []
    ensembles: list[list[tuple[list[str], float]]] = []
    # Index references into corpus_streams so we can reuse exact Re-Pair compressed output!
    ensemble_corpus_refs: list[list[tuple[int, float]]] = []

    for rec in sequences:
        feat = folds[rec.seq_id]
        rna = rec.sequence
        if use_boltzmann and feat.boltzmann_structures:
            counts = Counter(feat.boltzmann_structures)
            k_tot = float(len(feat.boltzmann_structures))
            weighted_structs = [(s, c / k_tot) for s, c in counts.items()]
        else:
            weighted_structs = [(feat.mfe_structure, 1.0)]

        seq_ens: list[tuple[list[str], float]] = []
        seq_refs: list[tuple[int, float]] = []
        for struct, prob in weighted_structs:
            if stream == "structural":
                toks = structural_tokens(struct)
            elif stream == "covariation":
                toks = covariation_rle_tokens(rna, struct)
            elif stream == "shape":
                sh = abstract_shape(struct, level=shape_level)
                toks = list(sh)
            else:
                raise ValueError(f"Unknown token stream {stream!r}")

            c_idx = len(corpus_streams)
            corpus_streams.append(toks)
            seq_ens.append((toks, prob))
            seq_refs.append((c_idx, prob))

        ensembles.append(seq_ens)
        ensemble_corpus_refs.append(seq_refs)

    return corpus_streams, ensembles, ensemble_corpus_refs


# ----------------------------------------------------------- G1: Raw nucleotide


def raw_sequitur_decompiler(
    dataset: BenchmarkDataset,
    *,
    alpha_depth: float = 0.5,
) -> DecompilerResult:
    """G1 negative baseline: exact Sequitur on raw viral RNA nucleotide sequences."""
    t0 = time.perf_counter()
    nt_seqs = [list(normalize_rna(rec.sequence)) for rec in dataset.sequences]
    g = induce_sequitur_grammar(nt_seqs)
    sim = _build_sequitur_similarity(
        g.feature_sequences(), g.rules, g.vocab_size, alpha_depth=alpha_depth
    )
    dt = time.perf_counter() - t0
    return DecompilerResult(
        method_name="g1_raw_sequitur",
        similarity_matrix=sim,
        bits_per_symbol=g.bits_per_symbol,
        raw_bits_per_symbol=g.raw_bits_per_symbol,
        compression_gain=g.compression_gain,
        n_rules=g.n_rules,
        runtime_sec=dt,
        metadata={
            "total_raw_tokens": g.total_raw_tokens,
            "raw_mdl_bits": g.raw_mdl_bits,
            "grammar_mdl_bits": g.grammar_mdl_bits,
            "fixed_width_bits_per_symbol": (
                g.fixed_width_bits / float(g.total_raw_tokens) if g.total_raw_tokens > 0 else 0.0
            ),
            "max_depth": g.metadata.get("max_depth", 0),
        },
    )


def raw_repair_decompiler(
    dataset: BenchmarkDataset,
    *,
    min_count: int = 2,
    use_mdl: bool = True,
    alpha_depth: float = 0.5,
    similarity_mode: str = "rule_tfidf",
) -> DecompilerResult:
    """G1 negative baseline: exact MDL Re-Pair on raw viral RNA nucleotide sequences."""
    t0 = time.perf_counter()
    nt_seqs = [list(normalize_rna(rec.sequence)) for rec in dataset.sequences]
    g = induce_repair_grammar(nt_seqs, min_count=min_count, use_mdl=use_mdl)
    ensembles = [[(seq, 1.0)] for seq in nt_seqs]
    parsed_ens = [[(comp, 1.0)] for comp in g.compressed_sequences]
    if similarity_mode == "pairwise_mdl":
        sim = pairwise_repair_mdl_similarity(g, ensembles, parsed_ensembles=parsed_ens)
    else:
        sim = repair_rule_similarity_matrix(
            g, ensembles, parsed_ensembles=parsed_ens, alpha_depth=alpha_depth
        )
    dt = time.perf_counter() - t0
    return DecompilerResult(
        method_name=f"g1_raw_repair_{similarity_mode}",
        similarity_matrix=sim,
        bits_per_symbol=g.bits_per_symbol,
        raw_bits_per_symbol=g.raw_bits_per_symbol,
        compression_gain=g.compression_gain,
        n_rules=g.n_rules,
        runtime_sec=dt,
        metadata={
            "total_raw_tokens": g.total_raw_tokens,
            "raw_mdl_bits": g.raw_mdl_bits,
            "grammar_mdl_bits": g.grammar_mdl_bits,
            "max_depth": g.metadata.get("max_depth", 0),
            "similarity_mode": similarity_mode,
        },
    )


# ----------------------------------------------------------- G2: Structural Re-Pair


def struct_repair_decompiler(
    dataset: BenchmarkDataset,
    folds: dict[str, FoldFeatures],
    *,
    use_boltzmann: bool = True,
    min_count: int = 2,
    use_mdl: bool = True,
    alpha_depth: float = 0.5,
    similarity_mode: str = "rule_tfidf",
    exact_top_k: int = 0,
) -> DecompilerResult:
    """G2: Re-Pair MDL on helix-aware ``structural_tokens`` (MFE-only or Boltzmann K=20)."""
    t0 = time.perf_counter()
    corpus, ensembles, refs = _extract_unique_boltzmann_ensembles(
        dataset.sequences, folds, stream="structural", use_boltzmann=use_boltzmann
    )
    g = induce_repair_grammar(corpus, min_count=min_count, use_mdl=use_mdl)
    parsed_ens = [
        [(g.compressed_sequences[c_idx], prob) for c_idx, prob in seq_refs]
        for seq_refs in refs
    ]
    if similarity_mode == "pairwise_mdl":
        sim = pairwise_repair_mdl_similarity(
            g, ensembles, parsed_ensembles=parsed_ens, exact_top_k=exact_top_k
        )
    else:
        sim = repair_rule_similarity_matrix(
            g, ensembles, parsed_ensembles=parsed_ens, alpha_depth=alpha_depth
        )
    dt = time.perf_counter() - t0
    tag = "boltz" if use_boltzmann else "mfe"
    name = f"g2_struct_repair_{tag}" + (
        "_pwmdl" if similarity_mode == "pairwise_mdl" else ""
    )
    return DecompilerResult(
        method_name=name,
        similarity_matrix=sim,
        bits_per_symbol=g.bits_per_symbol,
        raw_bits_per_symbol=g.raw_bits_per_symbol,
        compression_gain=g.compression_gain,
        n_rules=g.n_rules,
        runtime_sec=dt,
        metadata={
            "use_boltzmann": use_boltzmann,
            "n_corpus_streams": len(corpus),
            "total_raw_tokens": g.total_raw_tokens,
            "max_depth": g.metadata.get("max_depth", 0),
            "similarity_mode": similarity_mode,
        },
    )


# ----------------------------------------------------------- G2b: Abstract-shape Re-Pair


def shape_repair_decompiler(
    dataset: BenchmarkDataset,
    folds: dict[str, FoldFeatures],
    *,
    levels: Sequence[int] = (1, 3),
    use_boltzmann: bool = True,
    min_count: int = 2,
    use_mdl: bool = True,
    alpha_depth: float = 0.5,
) -> DecompilerResult:
    """G2b: Re-Pair MDL on abstract RNA shape strings (levels 1 and 3) across Boltzmann ensemble."""
    t0 = time.perf_counter()
    blocks: list[csr_matrix] = []
    total_rules = 0
    total_raw_toks = 0
    total_raw_bits = 0.0
    total_gram_bits = 0.0
    per_level_meta: dict[str, Any] = {}

    for lvl in levels:
        corpus, ensembles, refs = _extract_unique_boltzmann_ensembles(
            dataset.sequences,
            folds,
            stream="shape",
            use_boltzmann=use_boltzmann,
            shape_level=lvl,
        )
        g = induce_repair_grammar(corpus, min_count=min_count, use_mdl=use_mdl)
        parsed_ens = [
            [(g.compressed_sequences[c_idx], prob) for c_idx, prob in seq_refs]
            for seq_refs in refs
        ]
        X_lvl = build_rule_usage_matrix(
            g, ensembles, parsed_ensembles=parsed_ens, alpha_depth=alpha_depth
        )
        blocks.append(X_lvl)
        total_rules += g.n_rules
        total_raw_toks += g.total_raw_tokens
        total_raw_bits += g.raw_mdl_bits
        total_gram_bits += g.grammar_mdl_bits
        per_level_meta[f"L{lvl}"] = {
            "n_rules": g.n_rules,
            "bits_per_symbol": g.bits_per_symbol,
            "compression_gain": g.compression_gain,
            "max_depth": g.metadata.get("max_depth", 0),
        }

    # Combine L2-normalized per-level blocks with equal weight
    if len(blocks) == 1:
        X = blocks[0]
    else:
        scale = 1.0 / math.sqrt(float(len(blocks)))
        X = hstack([b * scale for b in blocks], format="csr", dtype=np.float32)

    sim = _normalize_sim((X @ X.T).toarray())
    dt = time.perf_counter() - t0
    bps = total_gram_bits / float(total_raw_toks) if total_raw_toks > 0 else 0.0
    raw_bps = total_raw_bits / float(total_raw_toks) if total_raw_toks > 0 else 0.0
    gain = 1.0 - (total_gram_bits / total_raw_bits) if total_raw_bits > 1e-12 else 0.0
    lvl_tag = "_".join(f"L{lvl}" for lvl in levels)
    return DecompilerResult(
        method_name=f"g2b_shape_repair_{lvl_tag}",
        similarity_matrix=sim,
        bits_per_symbol=bps,
        raw_bits_per_symbol=raw_bps,
        compression_gain=gain,
        n_rules=total_rules,
        runtime_sec=dt,
        metadata={
            "levels": list(levels),
            "use_boltzmann": use_boltzmann,
            "per_level": per_level_meta,
        },
    )


# ----------------------------------------------------------- G5: Covariation-invariant Re-Pair


def covar_repair_decompiler(
    dataset: BenchmarkDataset,
    folds: dict[str, FoldFeatures],
    *,
    use_boltzmann: bool = True,
    min_count: int = 2,
    use_mdl: bool = True,
    alpha_depth: float = 0.5,
    similarity_mode: str = "rule_tfidf",
) -> DecompilerResult:
    """G5: Re-Pair MDL on covariation-invariant dual-channel ``covariation_rle_tokens``."""
    t0 = time.perf_counter()
    corpus, ensembles, refs = _extract_unique_boltzmann_ensembles(
        dataset.sequences, folds, stream="covariation", use_boltzmann=use_boltzmann
    )
    g = induce_repair_grammar(corpus, min_count=min_count, use_mdl=use_mdl)
    parsed_ens = [
        [(g.compressed_sequences[c_idx], prob) for c_idx, prob in seq_refs]
        for seq_refs in refs
    ]
    if similarity_mode == "pairwise_mdl":
        sim = pairwise_repair_mdl_similarity(g, ensembles, parsed_ensembles=parsed_ens)
    else:
        sim = repair_rule_similarity_matrix(
            g, ensembles, parsed_ensembles=parsed_ens, alpha_depth=alpha_depth
        )
    dt = time.perf_counter() - t0
    tag = "boltz" if use_boltzmann else "mfe"
    return DecompilerResult(
        method_name=f"g5_covar_repair_{tag}",
        similarity_matrix=sim,
        bits_per_symbol=g.bits_per_symbol,
        raw_bits_per_symbol=g.raw_bits_per_symbol,
        compression_gain=g.compression_gain,
        n_rules=g.n_rules,
        runtime_sec=dt,
        metadata={
            "use_boltzmann": use_boltzmann,
            "n_corpus_streams": len(corpus),
            "total_raw_tokens": g.total_raw_tokens,
            "max_depth": g.metadata.get("max_depth", 0),
            "similarity_mode": similarity_mode,
        },
    )


# ----------------------------------------------------------- G4: Approximate Edit Grammar


def edit_grammar_decompiler(
    dataset: BenchmarkDataset,
    folds: dict[str, FoldFeatures],
    *,
    stream: str = "structural",
    use_boltzmann: bool = True,
    max_edit_cost: float = 2.0,
    beta: float = 0.12,
    alpha_len: float = 0.4,
    include_stage1_rules: bool = True,
    stage1_weight: float = 0.5,
) -> DecompilerResult:
    """G4: MDL-priced Approximate Edit Grammar on structural and/or covariation streams."""
    t0 = time.perf_counter()
    streams = ("structural", "covariation") if stream == "both" else (stream,)

    blocks: list[csr_matrix] = []
    total_templates = 0
    total_merged = 0
    total_raw_toks = 0
    total_raw_bits = 0.0
    total_eff_bits = 0.0
    per_stream_meta: dict[str, Any] = {}

    for st in streams:
        corpus, ensembles, _ = _extract_unique_boltzmann_ensembles(
            dataset.sequences, folds, stream=st, use_boltzmann=use_boltzmann
        )
        eg = induce_edit_grammar(corpus, max_edit_cost=max_edit_cost)
        X_st = build_edit_template_matrix(
            eg,
            ensembles,
            beta=beta,
            alpha_len=alpha_len,
            include_stage1_rules=include_stage1_rules,
            stage1_weight=stage1_weight,
        )
        blocks.append(X_st)
        s1 = eg.stage1_repair
        total_templates += eg.n_templates
        total_merged += eg.n_merged_variants
        total_raw_toks += s1.total_raw_tokens
        total_raw_bits += s1.raw_mdl_bits
        eff_bits = max(0.0, s1.grammar_mdl_bits - eg.total_merge_mdl_saved)
        total_eff_bits += eff_bits
        per_stream_meta[st] = {
            **eg.metadata,
            "stage1_bits_per_symbol": s1.bits_per_symbol,
            "stage1_compression_gain": s1.compression_gain,
        }

    if len(blocks) == 1:
        X = blocks[0]
    else:
        scale = 1.0 / math.sqrt(float(len(blocks)))
        X = hstack([b * scale for b in blocks], format="csr", dtype=np.float32)

    sim = _normalize_sim((X @ X.T).toarray())
    dt = time.perf_counter() - t0
    bps = total_eff_bits / float(total_raw_toks) if total_raw_toks > 0 else 0.0
    raw_bps = total_raw_bits / float(total_raw_toks) if total_raw_toks > 0 else 0.0
    gain = 1.0 - (total_eff_bits / total_raw_bits) if total_raw_bits > 1e-12 else 0.0
    return DecompilerResult(
        method_name=f"g4_edit_grammar_{stream}",
        similarity_matrix=sim,
        bits_per_symbol=bps,
        raw_bits_per_symbol=raw_bps,
        compression_gain=gain,
        n_rules=total_templates,
        runtime_sec=dt,
        metadata={
            "stream": stream,
            "use_boltzmann": use_boltzmann,
            "max_edit_cost": max_edit_cost,
            "beta": beta,
            "n_merged_variants": total_merged,
            "per_stream": per_stream_meta,
        },
    )


# ----------------------------------------------------------- Multi-scale Synthesis


def joint_multiscale_grammar_decompiler(
    dataset: BenchmarkDataset,
    folds: dict[str, FoldFeatures],
    *,
    use_boltzmann: bool = True,
    weights: tuple[float, float, float, float] = (0.30, 0.30, 0.25, 0.15),
    max_edit_cost: float = 2.0,
    beta: float = 0.12,
) -> DecompilerResult:
    """Principled multi-scale synthesis combining G2/G4/G5/G2b grammar representations.

    Combines L2-normalized sparse feature blocks (structural edit-grammar + Re-Pair,
    covariation-invariant edit-grammar + Re-Pair, structural hierarchical Re-Pair, and
    abstract-shape L1/L3 Re-Pair) with clean fixed prior weights ``(w_edit_struct,
    w_edit_covar, w_covar_repair, w_shape)``.
    """
    t0 = time.perf_counter()
    w_es, w_ec, w_cr, w_sh = weights
    w_sum = max(1e-12, w_es + w_ec + w_cr + w_sh)
    w_es, w_ec, w_cr, w_sh = w_es / w_sum, w_ec / w_sum, w_cr / w_sum, w_sh / w_sum

    # 1. Structural stream (shared extraction for both Stage-1 Re-Pair & Stage-2 Edit)
    s_corpus, s_ens, _s_refs = _extract_unique_boltzmann_ensembles(
        dataset.sequences, folds, stream="structural", use_boltzmann=use_boltzmann
    )
    eg_struct = induce_edit_grammar(s_corpus, max_edit_cost=max_edit_cost)
    X_edit_struct = build_edit_template_matrix(
        eg_struct, s_ens, beta=beta, include_stage1_rules=True, stage1_weight=0.6
    )

    # 2. Covariation-invariant dual-channel stream
    c_corpus, c_ens, c_refs = _extract_unique_boltzmann_ensembles(
        dataset.sequences, folds, stream="covariation", use_boltzmann=use_boltzmann
    )
    eg_covar = induce_edit_grammar(c_corpus, max_edit_cost=max_edit_cost)
    X_edit_covar = build_edit_template_matrix(
        eg_covar, c_ens, beta=beta, include_stage1_rules=True, stage1_weight=0.6
    )
    c_parsed = [
        [(eg_covar.stage1_repair.compressed_sequences[idx], p) for idx, p in refs]
        for refs in c_refs
    ]
    X_covar_repair = build_rule_usage_matrix(
        eg_covar.stage1_repair, c_ens, parsed_ensembles=c_parsed, alpha_depth=0.5
    )

    # 3. Abstract shape L1 & L3 stream
    sh1_corpus, sh1_ens, sh1_refs = _extract_unique_boltzmann_ensembles(
        dataset.sequences, folds, stream="shape", use_boltzmann=use_boltzmann, shape_level=1
    )
    g_sh1 = induce_repair_grammar(sh1_corpus, min_count=2, use_mdl=True)
    X_sh1 = build_rule_usage_matrix(
        g_sh1,
        sh1_ens,
        parsed_ensembles=[
            [(g_sh1.compressed_sequences[idx], p) for idx, p in refs] for refs in sh1_refs
        ],
    )
    sh3_corpus, sh3_ens, sh3_refs = _extract_unique_boltzmann_ensembles(
        dataset.sequences, folds, stream="shape", use_boltzmann=use_boltzmann, shape_level=3
    )
    g_sh3 = induce_repair_grammar(sh3_corpus, min_count=2, use_mdl=True)
    X_sh3 = build_rule_usage_matrix(
        g_sh3,
        sh3_ens,
        parsed_ensembles=[
            [(g_sh3.compressed_sequences[idx], p) for idx, p in refs] for refs in sh3_refs
        ],
    )
    X_shape = hstack(
        [X_sh1 * math.sqrt(0.5), X_sh3 * math.sqrt(0.5)], format="csr", dtype=np.float32
    )

    # Concatenate sqrt(weight)-scaled L2-normalized blocks => weighted sum of cosine similarities!
    X_joint = hstack(
        [
            X_edit_struct * math.sqrt(w_es),
            X_edit_covar * math.sqrt(w_ec),
            X_covar_repair * math.sqrt(w_cr),
            X_shape * math.sqrt(w_sh),
        ],
        format="csr",
        dtype=np.float32,
    )
    sim = _normalize_sim((X_joint @ X_joint.T).toarray())
    dt = time.perf_counter() - t0

    s1_s = eg_struct.stage1_repair
    s1_c = eg_covar.stage1_repair
    tot_toks = s1_s.total_raw_tokens + s1_c.total_raw_tokens + g_sh1.total_raw_tokens + g_sh3.total_raw_tokens
    tot_raw = s1_s.raw_mdl_bits + s1_c.raw_mdl_bits + g_sh1.raw_mdl_bits + g_sh3.raw_mdl_bits
    tot_eff = (
        max(0.0, s1_s.grammar_mdl_bits - eg_struct.total_merge_mdl_saved)
        + max(0.0, s1_c.grammar_mdl_bits - eg_covar.total_merge_mdl_saved)
        + g_sh1.grammar_mdl_bits
        + g_sh3.grammar_mdl_bits
    )
    return DecompilerResult(
        method_name="joint_multiscale_grammar",
        similarity_matrix=sim,
        bits_per_symbol=tot_eff / float(max(1, tot_toks)),
        raw_bits_per_symbol=tot_raw / float(max(1, tot_toks)),
        compression_gain=1.0 - (tot_eff / tot_raw) if tot_raw > 1e-12 else 0.0,
        n_rules=eg_struct.n_templates + eg_covar.n_templates + g_sh1.n_rules + g_sh3.n_rules,
        runtime_sec=dt,
        metadata={
            "weights": list(weights),
            "use_boltzmann": use_boltzmann,
            "n_edit_struct_templates": eg_struct.n_templates,
            "n_edit_covar_templates": eg_covar.n_templates,
            "n_shape_rules": g_sh1.n_rules + g_sh3.n_rules,
        },
    )


# ----------------------------------------------------------- Task 1C: Decoy Scoring


def score_decoy_grammar_mdl(
    records: Sequence[SequenceRecord | DecoyRecord],
    folds: dict[str, FoldFeatures],
    *,
    mode: str = "structural",
    max_edit_cost: float = 2.0,
) -> dict[str, np.ndarray]:
    """Compute per-sequence Task 1C MDL decoy anomaly scores (higher = more structured).

    100% self-contained per sequence (zero cross-sequence leakage; identical scoring
    function applied independently to real sequences and dinucleotide-shuffled decoys):
      - ``mode='raw'``: single-sequence raw nucleotide Re-Pair compression gain & neg bits/nt.
      - ``mode='structural'``: Boltzmann-ensemble Re-Pair MDL over ``structural_tokens``.
      - ``mode='covariation'``: Boltzmann-ensemble Re-Pair MDL over ``covariation_rle_tokens``.
      - ``mode='edit'``: Boltzmann-ensemble Re-Pair + Edit-Grammar MDL over ``structural_tokens``.

    Returns dict of 1D float64 arrays of length ``len(records)``:
      - ``neg_bits_per_token``: ``-bits_per_token`` (higher = more compressible)
      - ``compression_gain``: ``1 - DL(G) / DL(raw)``
      - ``edit_mdl_gain``: edit-consolidated compression gain
      - ``rule_reuse_density``: fraction of ensemble tokens covered by reused rules
      - ``ensemble_consistency``: ``1 - (unique_folds - 1) / (K - 1)``
    """
    n = len(records)
    neg_bpt = np.zeros(n, dtype=np.float64)
    comp_gain = np.zeros(n, dtype=np.float64)
    edit_gain = np.zeros(n, dtype=np.float64)
    reuse_dens = np.zeros(n, dtype=np.float64)
    ens_cons = np.zeros(n, dtype=np.float64)

    for i, rec in enumerate(records):
        rid = rec.seq_id if isinstance(rec, SequenceRecord) else rec.decoy_id
        rna = normalize_rna(rec.sequence)

        if mode == "raw":
            g = induce_repair_grammar([list(rna)], min_count=2, use_mdl=True)
            vsz = g.vocab_size
            cov = sum(
                g.rules[s].expanded_len
                for s in (g.compressed_sequences[0] if g.compressed_sequences else [])
                if s >= vsz
            )
            neg_bpt[i] = -g.bits_per_symbol
            comp_gain[i] = g.compression_gain
            edit_gain[i] = g.compression_gain
            reuse_dens[i] = cov / float(max(1, g.total_raw_tokens))
            ens_cons[i] = 0.0
            continue

        feat = folds[rid]
        structs = feat.boltzmann_structures if feat.boltzmann_structures else [feat.mfe_structure]
        if mode in ("structural", "edit"):
            streams = [structural_tokens(s) for s in structs]
        elif mode == "covariation":
            streams = [covariation_rle_tokens(rna, s) for s in structs]
        else:
            raise ValueError(f"Unknown decoy scoring mode {mode!r}")

        if mode == "edit":
            sc = score_sequence_ensemble_edit_mdl(streams, max_edit_cost=max_edit_cost)
            neg_bpt[i] = -sc["bits_per_token"]
            comp_gain[i] = sc["compression_gain"]
            edit_gain[i] = sc["edit_mdl_gain"]
            reuse_dens[i] = sc["rule_reuse_density"]
            ens_cons[i] = sc["ensemble_structure_consistency"]
        else:
            g = induce_repair_grammar(streams, min_count=2, use_mdl=True)
            vsz = g.vocab_size
            cov = sum(
                g.rules[s].expanded_len
                for comp in g.compressed_sequences
                for s in comp
                if s >= vsz
            )
            unique_n = len({tuple(st) for st in streams if st})
            k_n = len(streams)
            neg_bpt[i] = -g.bits_per_symbol
            comp_gain[i] = g.compression_gain
            edit_gain[i] = g.compression_gain
            reuse_dens[i] = cov / float(max(1, g.total_raw_tokens))
            ens_cons[i] = (
                1.0 - float(unique_n - 1) / float(max(1, k_n - 1)) if k_n > 1 else 1.0
            )

    return {
        "neg_bits_per_token": neg_bpt,
        "compression_gain": comp_gain,
        "edit_mdl_gain": edit_gain,
        "rule_reuse_density": reuse_dens,
        "ensemble_consistency": ens_cons,
    }
