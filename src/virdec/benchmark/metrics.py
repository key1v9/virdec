"""Unified H1 benchmark evaluation metrics (Tasks 1A, 1B, 1C) with family-level CIs.

Pure NumPy/SciPy implementation (exact tie-aware AUROC/AUPRC, exact ARI/AMI/V-measure,
family-level bootstrap 95% CIs resampling families rather than pairs, paired Wilcoxon
signed-rank comparison, and confound-correlation auditing for Task 1C).
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import squareform
from scipy.special import gammaln
from scipy.stats import pearsonr, spearmanr, wilcoxon

from virdec.benchmark.dataset import FREMIN_BLAST_BITSCORE_THRESHOLD, BenchmarkDataset

DEFAULT_BOOTSTRAP_REPS = 1000
DEFAULT_BOOTSTRAP_SEED = 20261224


# ------------------------------------------------------------------ core scores


def _tie_grouped_curves(
    y_true: np.ndarray,
    y_score: np.ndarray,
    sample_weight: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, float, float] | None:
    """Return ``(cum_tp, cum_tot, total_pos, total_neg)`` at tie-group endpoints (descending score)."""
    y = np.asarray(y_true, dtype=np.bool_)
    s = np.asarray(y_score, dtype=np.float64)
    if y.shape != s.shape or y.ndim != 1 or y.size == 0:
        return None
    if sample_weight is None:
        w = np.ones(y.size, dtype=np.float64)
    else:
        w = np.asarray(sample_weight, dtype=np.float64)
        if w.shape != y.shape:
            raise ValueError("sample_weight shape mismatch")

    order = np.argsort(-s, kind="mergesort")
    s_sorted = s[order]
    w_sorted = w[order]
    w_pos_sorted = np.where(y[order], w_sorted, 0.0)

    cum_tp_all = np.cumsum(w_pos_sorted)
    cum_tot_all = np.cumsum(w_sorted)

    total_pos = float(cum_tp_all[-1])
    total_all = float(cum_tot_all[-1])
    total_neg = total_all - total_pos
    if total_pos <= 0.0 or total_neg <= 0.0:
        return None

    # Evaluate strictly at the end of each tied score group
    change = np.flatnonzero(np.diff(s_sorted) != 0.0)
    ends = np.append(change, s_sorted.size - 1)
    return cum_tp_all[ends], cum_tot_all[ends], total_pos, total_neg


def auroc(
    y_true: np.ndarray,
    y_score: np.ndarray,
    sample_weight: np.ndarray | None = None,
) -> float:
    """Exact tie-aware AUROC (matches ``sklearn.metrics.roc_auc_score``)."""
    curves = _tie_grouped_curves(y_true, y_score, sample_weight)
    if curves is None:
        return float("nan")
    cum_tp, cum_tot, total_pos, total_neg = curves
    cum_fp = cum_tot - cum_tp
    tpr = np.concatenate(([0.0], cum_tp / total_pos))
    fpr = np.concatenate(([0.0], cum_fp / total_neg))
    return float(np.sum(0.5 * (tpr[1:] + tpr[:-1]) * (fpr[1:] - fpr[:-1])))


def auprc(
    y_true: np.ndarray,
    y_score: np.ndarray,
    sample_weight: np.ndarray | None = None,
) -> float:
    """Exact tie-aware Average Precision / AUPRC (matches ``sklearn.metrics.average_precision_score``)."""
    curves = _tie_grouped_curves(y_true, y_score, sample_weight)
    if curves is None:
        return float("nan")
    cum_tp, cum_tot, total_pos, _ = curves
    recalls = cum_tp / total_pos
    precisions = cum_tp / np.maximum(cum_tot, 1e-15)
    delta_r = np.diff(np.concatenate(([0.0], recalls)))
    return float(np.sum(delta_r * precisions))


def _expected_recall_at_k(y_true: np.ndarray, y_score: np.ndarray, k: int) -> float:
    """Order-independent, tie-aware Recall@K for one query."""
    y = np.asarray(y_true, dtype=np.bool_)
    s = np.asarray(y_score, dtype=np.float64)
    n_pos = int(np.sum(y))
    if n_pos == 0 or k <= 0:
        return float("nan")
    if k >= y.size:
        return 1.0

    # K-th highest score (0-indexed k-1 in descending order)
    s_desc = np.sort(s)[::-1]
    cutoff = s_desc[k - 1]
    strict_mask = s > cutoff
    tie_mask = s == cutoff
    n_strict = int(np.sum(strict_mask))
    hits_strict = int(np.sum(y & strict_mask))
    remaining = k - n_strict
    if remaining <= 0:
        return hits_strict / float(n_pos)
    n_tie = int(np.sum(tie_mask))
    hits_tie = int(np.sum(y & tie_mask))
    expected_hits = hits_strict + remaining * (hits_tie / float(max(1, n_tie)))
    return float(expected_hits / float(n_pos))


# ------------------------------------------------------------ clustering scores


def _contingency_matrix(labels_true: np.ndarray, labels_pred: np.ndarray) -> np.ndarray:
    _, idx_true = np.unique(labels_true, return_inverse=True)
    _, idx_pred = np.unique(labels_pred, return_inverse=True)
    r = int(idx_true.max()) + 1
    k = int(idx_pred.max()) + 1
    mat = np.zeros((r, k), dtype=np.int64)
    np.add.at(mat, (idx_true, idx_pred), 1)
    return mat


def adjusted_rand_index(labels_true: np.ndarray, labels_pred: np.ndarray) -> float:
    """Exact Hubert-Arabie Adjusted Rand Index (ARI)."""
    lt = np.asarray(labels_true)
    lp = np.asarray(labels_pred)
    n = lt.size
    if n <= 1:
        return 1.0
    c = _contingency_matrix(lt, lp)
    sum_comb_c = float(np.sum(c * (c - 1) // 2))
    a = c.sum(axis=1)
    b = c.sum(axis=0)
    sum_comb_a = float(np.sum(a * (a - 1) // 2))
    sum_comb_b = float(np.sum(b * (b - 1) // 2))
    comb_n = float(n * (n - 1) // 2)
    if comb_n == 0.0:
        return 1.0
    expected = (sum_comb_a * sum_comb_b) / comb_n
    max_idx = 0.5 * (sum_comb_a + sum_comb_b)
    denom = max_idx - expected
    if abs(denom) < 1e-15:
        return 1.0 if abs(sum_comb_c - expected) < 1e-15 else 0.0
    return float((sum_comb_c - expected) / denom)


def _entropy_from_counts(counts: np.ndarray, n: int) -> float:
    nz = counts[counts > 0].astype(np.float64)
    p = nz / float(n)
    return float(-np.sum(p * np.log(p)))


def _mutual_information(c: np.ndarray, n: int) -> float:
    a = c.sum(axis=1, keepdims=True).astype(np.float64)
    b = c.sum(axis=0, keepdims=True).astype(np.float64)
    nz = c > 0
    c_nz = c[nz].astype(np.float64)
    expected = (a @ b)[nz]
    return float(np.sum((c_nz / float(n)) * np.log((float(n) * c_nz) / expected)))


def _expected_mutual_information(a: np.ndarray, b: np.ndarray, n: int) -> float:
    """Exact Vinh, Epps & Bailey (2010) expected mutual information under hypergeometric null."""
    # Group equal row/col marginals to avoid redundant inner loops
    ua, ca = np.unique(a[a > 0], return_counts=True)
    ub, cb = np.unique(b[b > 0], return_counts=True)
    log_n = math.log(float(n))
    log_n_fact = float(gammaln(n + 1))

    emi = 0.0
    for ai, mult_a in zip(ua, ca):
        ai_int = int(ai)
        log_ai = float(gammaln(ai_int + 1))
        log_n_ai = float(gammaln(n - ai_int + 1))
        for bj, mult_b in zip(ub, cb):
            bj_int = int(bj)
            start = max(1, ai_int + bj_int - n)
            end = min(ai_int, bj_int)
            if start > end:
                continue
            nij = np.arange(start, end + 1, dtype=np.float64)
            log_term = (
                log_ai
                + float(gammaln(bj_int + 1))
                + log_n_ai
                + float(gammaln(n - bj_int + 1))
                - log_n_fact
                - gammaln(nij + 1.0)
                - gammaln(ai_int - nij + 1.0)
                - gammaln(bj_int - nij + 1.0)
                - gammaln(n - ai_int - bj_int + nij + 1.0)
            )
            mi_term = (nij / float(n)) * (log_n + np.log(nij) - math.log(float(ai_int * bj_int)))
            emi += float(mult_a * mult_b) * float(np.sum(mi_term * np.exp(log_term)))
    return emi


def adjusted_mutual_info(labels_true: np.ndarray, labels_pred: np.ndarray) -> float:
    """Exact Adjusted Mutual Information (AMI, arithmetic average normalizer)."""
    lt = np.asarray(labels_true)
    lp = np.asarray(labels_pred)
    n = lt.size
    if n <= 1:
        return 1.0
    c = _contingency_matrix(lt, lp)
    a = c.sum(axis=1)
    b = c.sum(axis=0)
    h_u = _entropy_from_counts(a, n)
    h_v = _entropy_from_counts(b, n)
    if h_u == 0.0 and h_v == 0.0:
        return 1.0
    mi = _mutual_information(c, n)
    emi = _expected_mutual_information(a, b, n)
    normalizer = 0.5 * (h_u + h_v)
    denom = normalizer - emi
    if abs(denom) < 1e-15:
        return 0.0
    return float((mi - emi) / denom)


def v_measure(labels_true: np.ndarray, labels_pred: np.ndarray) -> tuple[float, float, float]:
    """Return ``(v_measure, homogeneity, completeness)`` (Rosenberg & Hirschberg 2007)."""
    lt = np.asarray(labels_true)
    lp = np.asarray(labels_pred)
    n = lt.size
    if n == 0:
        return 1.0, 1.0, 1.0
    c = _contingency_matrix(lt, lp)
    a = c.sum(axis=1)
    b = c.sum(axis=0)
    h_u = _entropy_from_counts(a, n)
    h_v = _entropy_from_counts(b, n)
    mi = _mutual_information(c, n)
    hom = 1.0 if h_u == 0.0 else float(mi / h_u)
    comp = 1.0 if h_v == 0.0 else float(mi / h_v)
    v = 0.0 if (hom + comp) == 0.0 else float(2.0 * hom * comp / (hom + comp))
    return v, hom, comp


# ----------------------------------------------------------- family bootstrap


def _bootstrap_family_mean_ci(
    values: np.ndarray,
    *,
    n_boot: int = DEFAULT_BOOTSTRAP_REPS,
    seed: int = DEFAULT_BOOTSTRAP_SEED,
) -> tuple[float, float]:
    vals = np.asarray(values, dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return (float("nan"), float("nan"))
    if vals.size == 1 or n_boot <= 0:
        v = float(vals[0])
        return (v, v)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, vals.size, size=(n_boot, vals.size))
    means = vals[idx].mean(axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return (float(lo), float(hi))


def _bootstrap_pairwise_stratum_ci(
    scores_pos: np.ndarray,
    fam_pos: np.ndarray,
    scores_neg: np.ndarray,
    fam_neg_a: np.ndarray,
    fam_neg_b: np.ndarray,
    n_families: int,
    *,
    n_boot: int = DEFAULT_BOOTSTRAP_REPS,
    seed: int = DEFAULT_BOOTSTRAP_SEED,
    n_bins: int = 1024,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Fast family-level bootstrap 95% CIs for pooled pairwise (AUPRC, AUROC).

    Resamples ``n_families`` families with replacement (NOT individual pairs!).
    Positive pairs in family ``f`` get multiplicity ``m[f]``; negative pairs between
    families ``(u, v)`` get multiplicity ``m[u] * m[v]``.
    Uses an adaptive fine score grid concentrated in the high-score tail (exact
    whenever ``n_unique <= n_bins``) so ``B=1000`` runs in milliseconds via BLAS.
    """
    if scores_pos.size == 0 or scores_neg.size == 0 or n_families <= 1 or n_boot <= 0:
        return ((float("nan"), float("nan")), (float("nan"), float("nan")))

    all_scores = np.concatenate([scores_pos, scores_neg])
    uniq = np.unique(all_scores)
    if uniq.size <= n_bins:
        # Exact descending bin edges: bin 0 is highest unique score
        edges_asc = uniq
        pos_bin_asc = np.searchsorted(edges_asc, scores_pos)
        neg_bin_asc = np.searchsorted(edges_asc, scores_neg)
        q_bins = edges_asc.size
    else:
        # Adaptive quantile edges: dense in upper tail where AUPRC precision lives
        q_grid = np.unique(
            np.concatenate(
                [
                    np.linspace(0.0, 0.90, n_bins // 4, endpoint=False),
                    np.linspace(0.90, 0.98, n_bins // 4, endpoint=False),
                    np.linspace(0.98, 1.00, n_bins // 2),
                ]
            )
        )
        pos_q = np.quantile(scores_pos, np.linspace(0.0, 1.0, min(256, scores_pos.size)))
        edges_asc = np.unique(np.concatenate([np.quantile(all_scores, q_grid), pos_q]))
        # Bin index in [0, len(edges_asc)]
        pos_bin_asc = np.searchsorted(edges_asc, scores_pos, side="right")
        neg_bin_asc = np.searchsorted(edges_asc, scores_neg, side="right")
        q_bins = edges_asc.size + 1

    # Flip so bin 0 is HIGHEST score
    pos_bin = (q_bins - 1) - pos_bin_asc
    neg_bin = (q_bins - 1) - neg_bin_asc

    # Aggregate positive counts: (q_bins, n_families)
    pos_mat = np.zeros((q_bins, n_families), dtype=np.float32)
    np.add.at(pos_mat, (pos_bin, fam_pos), 1.0)

    # Aggregate negative counts over unordered family pairs u < v
    u_arr = np.minimum(fam_neg_a, fam_neg_b)
    v_arr = np.maximum(fam_neg_a, fam_neg_b)
    # Map (u, v) -> compact pair index for active negative family pairs
    pair_code = u_arr.astype(np.int64) * n_families + v_arr.astype(np.int64)
    uniq_codes, neg_pair_idx = np.unique(pair_code, return_inverse=True)
    n_neg_fam_pairs = uniq_codes.size
    neg_u = (uniq_codes // n_families).astype(np.int32)
    neg_v = (uniq_codes % n_families).astype(np.int32)

    neg_mat = np.zeros((q_bins, n_neg_fam_pairs), dtype=np.float32)
    np.add.at(neg_mat, (neg_bin, neg_pair_idx), 1.0)

    # Draw family multiplicities M: (n_boot, n_families)
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, n_families, size=(n_boot, n_families))
    mult = np.zeros((n_boot, n_families), dtype=np.float32)
    rows = np.repeat(np.arange(n_boot), n_families)
    np.add.at(mult, (rows, draws.ravel()), 1.0)

    # Positive & negative histograms per bootstrap replicate via BLAS
    pos_b = mult @ pos_mat.T  # (n_boot, q_bins)
    neg_weights = mult[:, neg_u] * mult[:, neg_v]  # (n_boot, n_neg_fam_pairs)
    neg_b = neg_weights @ neg_mat.T  # (n_boot, q_bins)

    cum_tp = np.cumsum(pos_b, axis=1, dtype=np.float64)
    cum_fp = np.cumsum(neg_b, axis=1, dtype=np.float64)
    total_pos = cum_tp[:, -1]
    total_neg = cum_fp[:, -1]
    valid = (total_pos > 0.0) & (total_neg > 0.0)
    if not np.any(valid):
        return ((float("nan"), float("nan")), (float("nan"), float("nan")))

    cum_tp = cum_tp[valid]
    cum_fp = cum_fp[valid]
    total_pos = total_pos[valid, None]
    total_neg = total_neg[valid, None]
    pos_b_v = pos_b[valid].astype(np.float64)

    # AUPRC across replicates
    cum_tot = cum_tp + cum_fp
    prec = np.where(cum_tot > 0.0, cum_tp / np.maximum(cum_tot, 1e-15), 0.0)
    delta_r = pos_b_v / total_pos
    ap_boot = np.sum(delta_r * prec, axis=1)

    # AUROC across replicates
    tpr = cum_tp / total_pos
    fpr = cum_fp / total_neg
    tpr_prev = np.concatenate([np.zeros((tpr.shape[0], 1)), tpr[:, :-1]], axis=1)
    fpr_prev = np.concatenate([np.zeros((fpr.shape[0], 1)), fpr[:, :-1]], axis=1)
    roc_boot = np.sum(0.5 * (tpr + tpr_prev) * (fpr - fpr_prev), axis=1)

    ap_lo, ap_hi = np.percentile(ap_boot, [2.5, 97.5])
    roc_lo, roc_hi = np.percentile(roc_boot, [2.5, 97.5])
    return ((float(ap_lo), float(ap_hi)), (float(roc_lo), float(roc_hi)))


# --------------------------------------------------------------- result schemas


@dataclass(frozen=True)
class StratumMetrics:
    """Pairwise retrieval metrics for one evaluation stratum."""

    name: str
    auprc: float
    auroc: float
    n_pos: int
    n_neg: int
    auprc_ci95: tuple[float, float] = (float("nan"), float("nan"))
    auroc_ci95: tuple[float, float] = (float("nan"), float("nan"))


@dataclass
class PairwiseResult:
    """Complete Task 1A evaluation result for a similarity matrix."""

    method_name: str
    split: str
    strata: dict[str, StratumMetrics]
    macro_map_lt55: float
    macro_recall_at_5_lt55: float
    macro_recall_at_10_lt55: float
    macro_map_lt55_ci95: tuple[float, float]
    macro_recall_at_5_lt55_ci95: tuple[float, float]
    macro_recall_at_10_lt55_ci95: tuple[float, float]
    n_twilight_families: int
    n_twilight_queries: int
    per_family_metrics: dict[str, dict[str, float]] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "method_name": self.method_name,
            "split": self.split,
            "strata": {k: asdict(v) for k, v in self.strata.items()},
            "macro_map_lt55": self.macro_map_lt55,
            "macro_recall_at_5_lt55": self.macro_recall_at_5_lt55,
            "macro_recall_at_10_lt55": self.macro_recall_at_10_lt55,
            "macro_map_lt55_ci95": list(self.macro_map_lt55_ci95),
            "macro_recall_at_5_lt55_ci95": list(self.macro_recall_at_5_lt55_ci95),
            "macro_recall_at_10_lt55_ci95": list(self.macro_recall_at_10_lt55_ci95),
            "n_twilight_families": self.n_twilight_families,
            "n_twilight_queries": self.n_twilight_queries,
            "per_family_metrics": self.per_family_metrics,
        }


@dataclass
class ClusteringResult:
    """Complete Task 1B clustering evaluation across agglomerative & connected-component sweeps."""

    method_name: str
    split: str
    agglomerative_overall: dict[str, Any]
    agglomerative_twilight: dict[str, Any]
    connected_components_overall: dict[str, Any]
    connected_components_twilight: dict[str, Any]
    agglomerative_sweep: list[dict[str, Any]] = field(default_factory=list)
    connected_components_sweep: list[dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class DecoyResult:
    """Complete Task 1C structure vs. dinucleotide-shuffled decoy evaluation."""

    method_name: str
    split: str
    n_pairs: int
    auroc: float
    auprc: float
    paired_win_rate: float
    wilcoxon_p_value: float
    real_mean: float
    decoy_mean: float
    confound_correlations_real: dict[str, dict[str, float]]
    confound_correlations_all: dict[str, dict[str, float]]
    confound_correlations_delta: dict[str, dict[str, float]]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# -------------------------------------------------------------- Task 1A eval


def _validate_similarity_matrix(sim_matrix: np.ndarray, n: int) -> np.ndarray:
    mat = np.asarray(sim_matrix, dtype=np.float64)
    if mat.shape != (n, n):
        raise ValueError(f"Expected similarity matrix of shape ({n}, {n}), got {mat.shape}")
    if not np.all(np.isfinite(mat)):
        raise ValueError("Similarity matrix contains NaN or Inf values")
    # Symmetrize so undirected pair (i, j) is invariant to transpose
    return 0.5 * (mat + mat.T)


def evaluate_similarity_matrix(
    sim_matrix: np.ndarray,
    dataset: BenchmarkDataset,
    *,
    method_name: str = "unnamed",
    n_bootstrap: int = DEFAULT_BOOTSTRAP_REPS,
    bootstrap_seed: int = DEFAULT_BOOTSTRAP_SEED,
    bootstrap_strata: tuple[str, ...] = (
        "all_pairs",
        "twilight_lt55",
        "deep_twilight_lt45",
        "blast_invisible_lt20",
    ),
) -> PairwiseResult:
    """Evaluate an ``N x N`` pairwise similarity matrix on all Task 1A strata & macro retrieval."""
    n = dataset.n_sequences
    sim = _validate_similarity_matrix(sim_matrix, n)
    fam_ids, fam_names = dataset.family_index_labels()
    n_fams = len(fam_names)
    clans = np.array([rec.clan_acc for rec in dataset.sequences], dtype=object)
    is_mirna = np.array([rec.is_mirna for rec in dataset.sequences], dtype=np.bool_)

    # Upper triangle indices (i < j)
    iu, ju = np.triu_indices(n, k=1)
    pair_scores = sim[iu, ju]
    fam_i = fam_ids[iu]
    fam_j = fam_ids[ju]
    same_fam = fam_i == fam_j
    same_clan = (clans[iu] != "") & (clans[iu] == clans[ju])
    diff_fam_diff_clan = (~same_fam) & (~same_clan)

    # Dense PID and BLASTn arrays over upper triangle (for fast masking)
    pair_pid = np.full(iu.size, np.nan, dtype=np.float64)
    pair_blast = np.zeros(iu.size, dtype=np.float64)

    # Map (i, j) -> upper-triangle flat index via exact formula
    def _triu_idx(i: int, j: int) -> int:
        return i * (2 * n - i - 1) // 2 + (j - i - 1)

    for (i, j), pid in dataset.within_family_pid.items():
        pair_pid[_triu_idx(i, j)] = pid
    for (i, j), bs in dataset.blastn_bitscore.items():
        pair_blast[_triu_idx(i, j)] = bs

    neg_mask_base = diff_fam_diff_clan
    neg_scores_base = pair_scores[neg_mask_base]
    neg_fa_base = fam_i[neg_mask_base]
    neg_fb_base = fam_j[neg_mask_base]

    def _eval_stratum(
        name: str,
        pos_mask: np.ndarray,
        neg_mask: np.ndarray,
        *,
        weights_pos: np.ndarray | None = None,
        weights_neg: np.ndarray | None = None,
        do_boot: bool = False,
        boot_offset: int = 0,
    ) -> StratumMetrics:
        sp = pair_scores[pos_mask]
        sn = pair_scores[neg_mask]
        n_pos = int(sp.size)
        n_neg = int(sn.size)
        if n_pos == 0 or n_neg == 0:
            return StratumMetrics(name=name, auprc=float("nan"), auroc=float("nan"), n_pos=n_pos, n_neg=n_neg)
        y = np.concatenate([np.ones(n_pos, dtype=np.bool_), np.zeros(n_neg, dtype=np.bool_)])
        s = np.concatenate([sp, sn])
        if weights_pos is not None or weights_neg is not None:
            wp = np.ones(n_pos, dtype=np.float64) if weights_pos is None else weights_pos
            wn = np.ones(n_neg, dtype=np.float64) if weights_neg is None else weights_neg
            w = np.concatenate([wp, wn])
        else:
            w = None
        ap = auprc(y, s, sample_weight=w)
        roc = auroc(y, s, sample_weight=w)
        ap_ci = (float("nan"), float("nan"))
        roc_ci = (float("nan"), float("nan"))
        if do_boot and n_bootstrap > 0 and weights_pos is None and weights_neg is None:
            ap_ci, roc_ci = _bootstrap_pairwise_stratum_ci(
                sp,
                fam_i[pos_mask],
                sn,
                fam_i[neg_mask],
                fam_j[neg_mask],
                n_fams,
                n_boot=n_bootstrap,
                seed=bootstrap_seed + boot_offset,
            )
        return StratumMetrics(
            name=name,
            auprc=ap,
            auroc=roc,
            n_pos=n_pos,
            n_neg=n_neg,
            auprc_ci95=ap_ci,
            auroc_ci95=roc_ci,
        )

    pos_all = same_fam
    pos_55_95 = same_fam & (pair_pid >= 55.0) & (pair_pid < 95.0)
    pos_lt55 = same_fam & (pair_pid < 55.0)
    pos_lt45 = same_fam & (pair_pid < 45.0)
    pos_blast_lt20 = same_fam & (pair_blast < FREMIN_BLAST_BITSCORE_THRESHOLD)
    pos_blast_lt20_lt55 = pos_lt55 & (pair_blast < FREMIN_BLAST_BITSCORE_THRESHOLD)
    pos_clan_fold = same_fam | same_clan

    non_mirna_pair = (~is_mirna[iu]) & (~is_mirna[ju])

    # Family weights for hcv_collapsed (collapse Triebel-2024 HCV pseudo-replicates into 1 unit)
    n_hcv_fams = sum(1 for fam in dataset.families.values() if fam.is_hcv_triebel)
    hcv_weight = (1.0 / float(n_hcv_fams)) if n_hcv_fams > 0 else 1.0
    fam_w = np.array(
        [hcv_weight if dataset.families[acc].is_hcv_triebel else 1.0 for acc in fam_names],
        dtype=np.float64,
    )
    pos_w_all = fam_w[fam_i[pos_all]]
    pos_w_lt55 = fam_w[fam_i[pos_lt55]]
    neg_w_hcv = fam_w[neg_fa_base] * fam_w[neg_fb_base]

    strata: dict[str, StratumMetrics] = {}
    stratum_specs = [
        ("all_pairs", pos_all, neg_mask_base, None, None, 1),
        ("id_55_95", pos_55_95, neg_mask_base, None, None, 2),
        ("twilight_lt55", pos_lt55, neg_mask_base, None, None, 3),
        ("deep_twilight_lt45", pos_lt45, neg_mask_base, None, None, 4),
        ("blast_invisible_lt20", pos_blast_lt20, neg_mask_base, None, None, 5),
        ("blast_invisible_lt20_twilight_lt55", pos_blast_lt20_lt55, neg_mask_base, None, None, 6),
        ("clan_fold_level", pos_clan_fold, neg_mask_base, None, None, 7),
        ("non_mirna_all", pos_all & non_mirna_pair, neg_mask_base & non_mirna_pair, None, None, 8),
        ("non_mirna_twilight_lt55", pos_lt55 & non_mirna_pair, neg_mask_base & non_mirna_pair, None, None, 9),
        ("hcv_collapsed_all", pos_all, neg_mask_base, pos_w_all, neg_w_hcv, 10),
        ("hcv_collapsed_twilight_lt55", pos_lt55, neg_mask_base, pos_w_lt55, neg_w_hcv, 11),
    ]
    for name, p_mask, n_mask, wp, wn, offset in stratum_specs:
        strata[name] = _eval_stratum(
            name,
            p_mask,
            n_mask,
            weights_pos=wp,
            weights_neg=wn,
            do_boot=(name in bootstrap_strata),
            boot_offset=offset,
        )

    # Silence unused variable warning if neg_scores_base not needed directly
    _ = neg_scores_base

    # -------- Macro per-family retrieval on <55% queries (and all-pair per-family AP) --------
    # Build dense PID matrix for quick per-query row lookup
    pid_mat = np.full((n, n), np.nan, dtype=np.float64)
    for (i, j), pid in dataset.within_family_pid.items():
        pid_mat[i, j] = pid
        pid_mat[j, i] = pid

    fam_query_ap_all: dict[str, list[float]] = {acc: [] for acc in fam_names}
    fam_query_ap_lt55: dict[str, list[float]] = {}
    fam_query_r5_lt55: dict[str, list[float]] = {}
    fam_query_r10_lt55: dict[str, list[float]] = {}
    n_twilight_queries = 0

    all_idx = np.arange(n)
    for q in range(n):
        q_fam_id = fam_ids[q]
        q_acc = fam_names[q_fam_id]
        q_clan = clans[q]
        not_self = all_idx != q
        is_same_fam = (fam_ids == q_fam_id) & not_self
        is_same_clan = (clans != "") & (clans == q_clan) & not_self
        is_neg = (~is_same_fam) & (~is_same_clan) & not_self

        # All-homolog per-query AP
        if np.any(is_same_fam) and np.any(is_neg):
            pool_all = is_same_fam | is_neg
            ap_q_all = auprc(is_same_fam[pool_all], sim[q, pool_all])
            if math.isfinite(ap_q_all):
                fam_query_ap_all[q_acc].append(ap_q_all)

        # Twilight <55% query retrieval (mask >=55% same-family & same-clan so they don't crowd top-K)
        is_twi_pos = is_same_fam & (pid_mat[q] < 55.0)
        if np.any(is_twi_pos) and np.any(is_neg):
            n_twilight_queries += 1
            pool_twi = is_twi_pos | is_neg
            y_pool = is_twi_pos[pool_twi]
            s_pool = sim[q, pool_twi]
            fam_query_ap_lt55.setdefault(q_acc, []).append(auprc(y_pool, s_pool))
            fam_query_r5_lt55.setdefault(q_acc, []).append(_expected_recall_at_k(y_pool, s_pool, 5))
            fam_query_r10_lt55.setdefault(q_acc, []).append(_expected_recall_at_k(y_pool, s_pool, 10))

    per_family_metrics: dict[str, dict[str, float]] = {}
    twi_map_vals: list[float] = []
    twi_r5_vals: list[float] = []
    twi_r10_vals: list[float] = []

    for acc in fam_names:
        entry: dict[str, float] = {}
        if fam_query_ap_all[acc]:
            entry["map_all"] = float(np.mean(fam_query_ap_all[acc]))
        if acc in fam_query_ap_lt55:
            m_ap = float(np.mean(fam_query_ap_lt55[acc]))
            m_r5 = float(np.mean(fam_query_r5_lt55[acc]))
            m_r10 = float(np.mean(fam_query_r10_lt55[acc]))
            entry["map_lt55"] = m_ap
            entry["recall_at_5_lt55"] = m_r5
            entry["recall_at_10_lt55"] = m_r10
            entry["n_twilight_queries"] = float(len(fam_query_ap_lt55[acc]))
            twi_map_vals.append(m_ap)
            twi_r5_vals.append(m_r5)
            twi_r10_vals.append(m_r10)
        per_family_metrics[acc] = entry

    twi_map_arr = np.array(twi_map_vals, dtype=np.float64)
    twi_r5_arr = np.array(twi_r5_vals, dtype=np.float64)
    twi_r10_arr = np.array(twi_r10_vals, dtype=np.float64)

    macro_map = float(np.mean(twi_map_arr)) if twi_map_arr.size else float("nan")
    macro_r5 = float(np.mean(twi_r5_arr)) if twi_r5_arr.size else float("nan")
    macro_r10 = float(np.mean(twi_r10_arr)) if twi_r10_arr.size else float("nan")

    return PairwiseResult(
        method_name=method_name,
        split=dataset.split,
        strata=strata,
        macro_map_lt55=macro_map,
        macro_recall_at_5_lt55=macro_r5,
        macro_recall_at_10_lt55=macro_r10,
        macro_map_lt55_ci95=_bootstrap_family_mean_ci(
            twi_map_arr, n_boot=n_bootstrap, seed=bootstrap_seed + 101
        ),
        macro_recall_at_5_lt55_ci95=_bootstrap_family_mean_ci(
            twi_r5_arr, n_boot=n_bootstrap, seed=bootstrap_seed + 102
        ),
        macro_recall_at_10_lt55_ci95=_bootstrap_family_mean_ci(
            twi_r10_arr, n_boot=n_bootstrap, seed=bootstrap_seed + 103
        ),
        n_twilight_families=len(twi_map_vals),
        n_twilight_queries=n_twilight_queries,
        per_family_metrics=per_family_metrics,
    )


def compare_methods_wilcoxon(
    result_a: PairwiseResult | dict[str, float],
    result_b: PairwiseResult | dict[str, float],
    *,
    metric: str = "map_lt55",
    n_bootstrap: int = DEFAULT_BOOTSTRAP_REPS,
    seed: int = DEFAULT_BOOTSTRAP_SEED,
) -> dict[str, Any]:
    """Paired two-sided Wilcoxon signed-rank test over common families (A minus B)."""
    if isinstance(result_a, PairwiseResult):
        scores_a = {
            acc: vals[metric]
            for acc, vals in result_a.per_family_metrics.items()
            if metric in vals and math.isfinite(vals[metric])
        }
    else:
        scores_a = {k: float(v) for k, v in result_a.items() if math.isfinite(v)}

    if isinstance(result_b, PairwiseResult):
        scores_b = {
            acc: vals[metric]
            for acc, vals in result_b.per_family_metrics.items()
            if metric in vals and math.isfinite(vals[metric])
        }
    else:
        scores_b = {k: float(v) for k, v in result_b.items() if math.isfinite(v)}

    common = sorted(set(scores_a.keys()) & set(scores_b.keys()))
    if not common:
        raise ValueError(f"No common families with metric {metric!r}")

    va = np.array([scores_a[acc] for acc in common], dtype=np.float64)
    vb = np.array([scores_b[acc] for acc in common], dtype=np.float64)
    diff = va - vb

    n_a_better = int(np.sum(diff > 1e-12))
    n_b_better = int(np.sum(diff < -1e-12))
    n_ties = int(diff.size - n_a_better - n_b_better)

    if np.all(np.abs(diff) <= 1e-15):
        stat, p_val = 0.0, 1.0
    else:
        res = wilcoxon(diff, alternative="two-sided", zero_method="wilcox")
        stat, p_val = float(res.statistic), float(res.pvalue)

    ci_lo, ci_hi = _bootstrap_family_mean_ci(diff, n_boot=n_bootstrap, seed=seed)
    return {
        "metric": metric,
        "n_families": len(common),
        "mean_a": float(np.mean(va)),
        "mean_b": float(np.mean(vb)),
        "mean_diff": float(np.mean(diff)),
        "median_diff": float(np.median(diff)),
        "ci95_diff": [ci_lo, ci_hi],
        "n_a_better": n_a_better,
        "n_b_better": n_b_better,
        "n_ties": n_ties,
        "statistic": stat,
        "p_value": p_val,
    }


# -------------------------------------------------------------- Task 1B eval


def _sim_to_distance(sim: np.ndarray) -> np.ndarray:
    """Convert a symmetric similarity matrix into a clean ``[0, 1]`` distance matrix with 0 diagonal."""
    n = sim.shape[0]
    iu, ju = np.triu_indices(n, k=1)
    off = sim[iu, ju]
    s_min = float(np.min(off)) if off.size else 0.0
    s_max = float(np.max(off)) if off.size else 1.0
    if s_max - s_min <= 1e-15:
        dist = np.ones((n, n), dtype=np.float64)
        np.fill_diagonal(dist, 0.0)
        return dist
    dist = (s_max - sim) / (s_max - s_min)
    dist = np.clip(dist, 0.0, 1.0)
    dist = 0.5 * (dist + dist.T)
    np.fill_diagonal(dist, 0.0)
    return dist


def _score_clustering(labels_true: np.ndarray, labels_pred: np.ndarray) -> dict[str, Any]:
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


def evaluate_clustering(
    sim_matrix: np.ndarray,
    dataset: BenchmarkDataset,
    *,
    method_name: str = "unnamed",
    n_thresholds: int = 25,
) -> ClusteringResult:
    """Task 1B: Sweep average-linkage agglomerative & connected-component clustering."""
    n = dataset.n_sequences
    sim = _validate_similarity_matrix(sim_matrix, n)
    true_all, fam_names = dataset.family_index_labels()

    # Twilight-zone families: families with >=1 capped <55% pair
    twi_fam_ids = {
        idx
        for idx, acc in enumerate(fam_names)
        if dataset.families[acc].n_pairs_capped_lt55 > 0
    }
    twi_mask = np.array([fid in twi_fam_ids for fid in true_all], dtype=np.bool_)
    true_twi = true_all[twi_mask]

    dist = _sim_to_distance(sim)
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")

    # Threshold grid spanning actual linkage merge heights
    heights = Z[:, 2]
    h_uniq = np.unique(heights)
    if h_uniq.size <= n_thresholds:
        agg_thresholds = h_uniq
    else:
        agg_thresholds = np.unique(np.quantile(h_uniq, np.linspace(0.02, 0.98, n_thresholds)))

    agg_sweep: list[dict[str, Any]] = []
    best_agg_all: dict[str, Any] = {"ari": -2.0}
    best_agg_twi: dict[str, Any] = {"ari": -2.0}

    for thresh in agg_thresholds:
        pred = fcluster(Z, t=float(thresh), criterion="distance")
        m_all = {"threshold": round(float(thresh), 6), **_score_clustering(true_all, pred)}
        m_twi = (
            {"threshold": round(float(thresh), 6), **_score_clustering(true_twi, pred[twi_mask])}
            if true_twi.size > 1
            else {"threshold": round(float(thresh), 6), "ari": float("nan"), "ami": float("nan"), "v_measure": float("nan"), "n_clusters": 0, "n_true_families": 0}
        )
        agg_sweep.append({"overall": m_all, "twilight": m_twi})
        if m_all["ari"] > best_agg_all["ari"]:
            best_agg_all = m_all
        if math.isfinite(m_twi["ari"]) and m_twi["ari"] > best_agg_twi["ari"]:
            best_agg_twi = m_twi

    # Connected-component clustering sweep over off-diagonal similarity quantiles
    iu, ju = np.triu_indices(n, k=1)
    off_sim = sim[iu, ju]
    # Focus grid on upper tail (above median up to 99.9th percentile) where sparse clusters form
    pos_off = off_sim[off_sim > np.min(off_sim)]
    if pos_off.size == 0:
        cc_thresholds = np.array([float(np.min(off_sim))])
    else:
        q_pts = np.concatenate(
            [
                np.linspace(0.50, 0.95, max(5, n_thresholds // 3), endpoint=False),
                np.linspace(0.95, 0.999, max(5, n_thresholds - n_thresholds // 3)),
            ]
        )
        cc_thresholds = np.unique(np.quantile(off_sim, q_pts))

    cc_sweep: list[dict[str, Any]] = []
    best_cc_all: dict[str, Any] = {"ari": -2.0}
    best_cc_twi: dict[str, Any] = {"ari": -2.0}

    for tau in cc_thresholds:
        adj_mask = off_sim >= float(tau)
        rows = iu[adj_mask]
        cols = ju[adj_mask]
        data = np.ones(rows.size, dtype=np.int8)
        graph = csr_matrix((data, (rows, cols)), shape=(n, n))
        _, comp_labels = connected_components(graph, directed=False)
        m_all = {"threshold": round(float(tau), 6), **_score_clustering(true_all, comp_labels)}
        m_twi = (
            {
                "threshold": round(float(tau), 6),
                **_score_clustering(true_twi, comp_labels[twi_mask]),
            }
            if true_twi.size > 1
            else {"threshold": round(float(tau), 6), "ari": float("nan"), "ami": float("nan"), "v_measure": float("nan"), "n_clusters": 0, "n_true_families": 0}
        )
        cc_sweep.append({"overall": m_all, "twilight": m_twi})
        if m_all["ari"] > best_cc_all["ari"]:
            best_cc_all = m_all
        if math.isfinite(m_twi["ari"]) and m_twi["ari"] > best_cc_twi["ari"]:
            best_cc_twi = m_twi

    return ClusteringResult(
        method_name=method_name,
        split=dataset.split,
        agglomerative_overall=best_agg_all,
        agglomerative_twilight=best_agg_twi,
        connected_components_overall=best_cc_all,
        connected_components_twilight=best_cc_twi,
        agglomerative_sweep=agg_sweep,
        connected_components_sweep=cc_sweep,
    )


# -------------------------------------------------------------- Task 1C eval


def _safe_corr(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    xv = np.asarray(x, dtype=np.float64)
    yv = np.asarray(y, dtype=np.float64)
    mask = np.isfinite(xv) & np.isfinite(yv)
    xv, yv = xv[mask], yv[mask]
    if xv.size < 3 or np.std(xv) <= 1e-15 or np.std(yv) <= 1e-15:
        return {
            "pearson_r": 0.0,
            "pearson_p": 1.0,
            "spearman_rho": 0.0,
            "spearman_p": 1.0,
        }
    pr = pearsonr(xv, yv)
    sr = spearmanr(xv, yv)
    return {
        "pearson_r": round(float(pr.statistic), 6),
        "pearson_p": float(pr.pvalue),
        "spearman_rho": round(float(sr.statistic), 6),
        "spearman_p": float(sr.pvalue),
    }


def evaluate_decoy_detection(
    real_scores: np.ndarray,
    decoy_scores: np.ndarray,
    dataset: BenchmarkDataset,
    *,
    method_name: str = "unnamed",
) -> DecoyResult:
    """Task 1C: Evaluate structure vs. dinucleotide-shuffled decoy separation + confound audit.

    Higher score should indicate a real structured viral RNA (negate MFE/z-scores if lower
    is more structured before calling).
    """
    n = dataset.n_sequences
    rs = np.asarray(real_scores, dtype=np.float64)
    ds = np.asarray(decoy_scores, dtype=np.float64)
    if rs.shape != (n,) or ds.shape != (n,):
        raise ValueError(f"Expected 1D score arrays of length {n}, got {rs.shape} and {ds.shape}")
    if not (np.all(np.isfinite(rs)) and np.all(np.isfinite(ds))):
        raise ValueError("Score arrays contain NaN or Inf values")

    y_true = np.concatenate([np.ones(n, dtype=np.bool_), np.zeros(n, dtype=np.bool_)])
    y_score = np.concatenate([rs, ds])
    roc = auroc(y_true, y_score)
    prc = auprc(y_true, y_score)

    diff = rs - ds
    paired_win = float(np.mean((diff > 1e-12).astype(np.float64) + 0.5 * (np.abs(diff) <= 1e-12)))
    if np.all(np.abs(diff) <= 1e-15):
        w_p = 1.0
    else:
        w_p = float(wilcoxon(diff, alternative="two-sided", zero_method="wilcox").pvalue)

    real_gc = np.array([rec.gc_content for rec in dataset.sequences], dtype=np.float64)
    real_len = np.array([rec.length for rec in dataset.sequences], dtype=np.float64)
    real_lc = np.array([rec.low_complexity_frac for rec in dataset.sequences], dtype=np.float64)

    decoy_gc = np.array([dec.gc_content for dec in dataset.decoys], dtype=np.float64)
    decoy_len = np.array([dec.length for dec in dataset.decoys], dtype=np.float64)
    decoy_lc = np.array([dec.low_complexity_frac for dec in dataset.decoys], dtype=np.float64)

    all_gc = np.concatenate([real_gc, decoy_gc])
    all_len = np.concatenate([real_len, decoy_len])
    all_lc = np.concatenate([real_lc, decoy_lc])

    confound_real = {
        "gc_content": _safe_corr(rs, real_gc),
        "length": _safe_corr(rs, real_len),
        "low_complexity_frac": _safe_corr(rs, real_lc),
    }
    confound_all = {
        "gc_content": _safe_corr(y_score, all_gc),
        "length": _safe_corr(y_score, all_len),
        "low_complexity_frac": _safe_corr(y_score, all_lc),
    }
    confound_delta = {
        "gc_content": _safe_corr(diff, real_gc),
        "length": _safe_corr(diff, real_len),
        "low_complexity_frac": _safe_corr(diff, real_lc),
    }

    return DecoyResult(
        method_name=method_name,
        split=dataset.split,
        n_pairs=n,
        auroc=roc,
        auprc=prc,
        paired_win_rate=paired_win,
        wilcoxon_p_value=w_p,
        real_mean=float(np.mean(rs)),
        decoy_mean=float(np.mean(ds)),
        confound_correlations_real=confound_real,
        confound_correlations_all=confound_all,
        confound_correlations_delta=confound_delta,
    )
