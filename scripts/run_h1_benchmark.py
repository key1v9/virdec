#!/usr/bin/env python3
"""Reproducible Phase 2 H1 Benchmark CLI (Tasks 1A, 1B, 1C + Repeat Audit + Pre-registration).

Enforces strict scientific split hygiene:
  - Default ``--split dev`` never touches ``held_out``.
  - ``--split held_out`` requires BOTH ``--allow-held-out`` AND ``--locked-config <json>``
    so zero hyperparameter or threshold tuning can ever occur on ``held_out``.
  - Writes every run to an immutable ``experiments/<YYYYMMDD>-<slug>/`` folder via
    ``create_experiment_dir``.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shlex
import shutil
import sys
import tempfile
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from virdec.baselines import (
    blastn_log1p_similarity,
    mfe_zscore_decoy_scores,
    run_all_baselines,
    run_all_decoy_baselines,
)
from virdec.benchmark.dataset import (
    DEFAULT_CACHE_DIR,
    DEFAULT_SPLIT_JSON,
    BenchmarkDataset,
    load_split,
    verify_split_integrity,
)
from virdec.benchmark.metrics import (
    DEFAULT_BOOTSTRAP_SEED,
    PairwiseResult,
    evaluate_clustering,
    evaluate_decoy_detection,
    evaluate_similarity_matrix,
)
from virdec.benchmark.runner import DEFAULT_EXPERIMENTS_DIR, create_experiment_dir
from virdec.grammars.string_decompiler import (
    covar_repair_decompiler,
    edit_grammar_decompiler,
    raw_repair_decompiler,
    raw_sequitur_decompiler,
    score_decoy_grammar_mdl,
    shape_repair_decompiler,
    struct_repair_decompiler,
)
from virdec.grammars.tree_decompiler import (
    score_folds_tree_mdl,
    tree_dag_similarity,
    tree_edit_grammar_similarity,
    tree_repair_similarity,
)
from virdec.grammars.virdec_decompiler import (
    DEFAULT_3WAY_GRID,
    DEFAULT_BLAST_RESCUE_GRID,
    DEFAULT_FLAT_STRUCT_4WAY_GRID,
    DEFAULT_VIRDEC_FULL_GRID,
    CompositeSelectionResult,
    analyze_task1c_orthogonality_and_synergy,
    audit_grammar_low_complexity,
    build_composite_from_locked_spec,
    evaluate_clustering_fixed_thresholds,
    run_wilcoxon_comparison_suite,
    select_composite_on_dev,
    seq_struct_boltzmann_sequitur_decompiler,
)
from virdec.representations.folding import FoldFeatures
from virdec.tools import REPO_ROOT

PRIMARY_BASELINE_KEYS: tuple[str, ...] = (
    "blastn_bitscore",
    "kmer_k4",
    "kmer_k4_5_6",
    "mfe_feature_rbf",
    "nspdk_mfe_seq_struct",
    "nspdk_ens_seq_struct",
    "nspdk_ens_struct_only",
    "nspdk_ens_covar_struct",
    "boltzmann_shapes_l5_3_1",
    "struct_kmer_ens",
    "covar_kmer_ens",
    "ncd_zlib_raw_seq",
    "ncd_zlib_structural_tokens",
    "ncd_zlib_covar_tokens",
    "ncd_zstd_covar_tokens",
)

REGISTERED_METHODS = (
    *PRIMARY_BASELINE_KEYS,
    "Flat-Struct-Combined",
    "Flat-Full-Combined",
    "G1_raw_sequitur",
    "G1_raw_repair",
    "G1b_seq_paired_boltz3",
    "G1b_seq_ctx_boltz5",
    "G2_struct_repair_boltz",
    "G2b_shape_repair",
    "G3_tree_dag_ens",
    "G3_tree_repair_ens",
    "G3_tree_edit_ens",
    "G4_edit_struct_boltz",
    "G4_edit_both_boltz",
    "G5_covar_repair_boltz",
    "VirDec-Struct",
    "VirDec-Full",
    "BLASTn+Flat-Struct",
    "BLASTn+VirDec-Struct",
)

GRAMMAR_SETTINGS = {
    "G1b_seq_paired_boltz3": {
        "alphabet": "paired",
        "top_k": 3,
        "low_complexity_filter": False,
    },
    "G1b_seq_ctx_boltz5": {
        "alphabet": "context",
        "top_k": 5,
        "low_complexity_filter": False,
    },
    "G3_tree_edit_ens": {"ensemble": True, "ncd_weight": 0.35},
    "G4_edit_both_boltz": {"stream": "both", "use_boltzmann": True, "max_edit_cost": 2.0},
    "G5_covar_repair_boltz": {"use_boltzmann": True},
}

COMPOSITE_INPUTS = {
    "Flat-Struct-Combined": (
        "nspdk_ens_struct_only",
        "struct_kmer_ens",
        "ncd_zstd_covar_tokens",
        "boltzmann_shapes_l5_3_1",
    ),
    "Flat-Full-Combined": ("kmer_k4_5_6", "nspdk_mfe_seq_struct", "struct_kmer_ens"),
    "VirDec-Struct": ("G3_tree_edit_ens", "G4_edit_both_boltz", "G5_covar_repair_boltz"),
    "VirDec-Full": (
        "G1_raw_sequitur",
        "G1b_seq_paired_boltz3",
        "G1b_seq_ctx_boltz5",
        "VirDec-Struct",
    ),
    "BLASTn+Flat-Struct": ("blastn_log1p", "Flat-Struct-Combined"),
    "BLASTn+VirDec-Struct": ("blastn_log1p", "VirDec-Struct"),
}

BOOTSTRAP_STRATA: tuple[str, ...] = (
    "all_pairs",
    "id_55_95",
    "twilight_lt55",
    "deep_twilight_lt45",
    "blast_invisible_lt20",
    "clan_fold_level",
    "non_mirna_twilight_lt55",
)

WILCOXON_COMPARISONS: tuple[tuple[str, str, str], ...] = (
    # Structure-enriched
    ("structure_enriched", "VirDec-Struct", "nspdk_ens_struct_only"),
    ("structure_enriched", "VirDec-Struct", "struct_kmer_ens"),
    ("structure_enriched", "VirDec-Struct", "ncd_zstd_covar_tokens"),
    ("structure_enriched", "VirDec-Struct", "Flat-Struct-Combined"),
    # Full multimodal (sequence + structure)
    ("full_multimodal", "VirDec-Full", "blastn_bitscore"),
    ("full_multimodal", "VirDec-Full", "kmer_k4"),
    ("full_multimodal", "VirDec-Full", "kmer_k4_5_6"),
    ("full_multimodal", "VirDec-Full", "nspdk_mfe_seq_struct"),
    ("full_multimodal", "VirDec-Full", "Flat-Full-Combined"),
    # BLASTn twilight rescue
    ("blast_rescue", "BLASTn+VirDec-Struct", "blastn_bitscore"),
    ("blast_rescue", "BLASTn+VirDec-Struct", "BLASTn+Flat-Struct"),
)


def _fmt_float(val: float, digits: int = 6) -> str:
    if val is None or not math.isfinite(float(val)):
        return ""
    return f"{float(val):.{digits}f}"


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _build_task1a_rows(
    method_order: list[str],
    categories: dict[str, str],
    results: dict[str, PairwiseResult],
) -> tuple[list[str], list[dict[str, Any]]]:
    fields = [
        "method",
        "category",
        "all_pairs_auprc",
        "all_pairs_ci_lo",
        "all_pairs_ci_hi",
        "id_55_95_auprc",
        "twilight_lt55_auprc",
        "twilight_lt55_ci_lo",
        "twilight_lt55_ci_hi",
        "twilight_lt55_auroc",
        "deep_twilight_lt45_auprc",
        "deep_twilight_lt45_ci_lo",
        "deep_twilight_lt45_ci_hi",
        "blast_invisible_lt20_auprc",
        "blast_invisible_lt20_ci_lo",
        "blast_invisible_lt20_ci_hi",
        "clan_fold_level_auprc",
        "non_mirna_all_auprc",
        "non_mirna_twilight_lt55_auprc",
        "hcv_collapsed_all_auprc",
        "hcv_collapsed_twilight_lt55_auprc",
        "macro_map_lt55",
        "macro_map_lt55_ci_lo",
        "macro_map_lt55_ci_hi",
        "macro_recall_at_5_lt55",
        "macro_recall_at_5_lt55_ci_lo",
        "macro_recall_at_5_lt55_ci_hi",
        "macro_recall_at_10_lt55",
        "macro_recall_at_10_lt55_ci_lo",
        "macro_recall_at_10_lt55_ci_hi",
    ]
    rows: list[dict[str, Any]] = []
    for name in method_order:
        r = results[name]
        st = r.strata
        rows.append(
            {
                "method": name,
                "category": categories.get(name, "other"),
                "all_pairs_auprc": _fmt_float(st["all_pairs"].auprc),
                "all_pairs_ci_lo": _fmt_float(st["all_pairs"].auprc_ci95[0]),
                "all_pairs_ci_hi": _fmt_float(st["all_pairs"].auprc_ci95[1]),
                "id_55_95_auprc": _fmt_float(st["id_55_95"].auprc),
                "twilight_lt55_auprc": _fmt_float(st["twilight_lt55"].auprc),
                "twilight_lt55_ci_lo": _fmt_float(st["twilight_lt55"].auprc_ci95[0]),
                "twilight_lt55_ci_hi": _fmt_float(st["twilight_lt55"].auprc_ci95[1]),
                "twilight_lt55_auroc": _fmt_float(st["twilight_lt55"].auroc),
                "deep_twilight_lt45_auprc": _fmt_float(st["deep_twilight_lt45"].auprc),
                "deep_twilight_lt45_ci_lo": _fmt_float(st["deep_twilight_lt45"].auprc_ci95[0]),
                "deep_twilight_lt45_ci_hi": _fmt_float(st["deep_twilight_lt45"].auprc_ci95[1]),
                "blast_invisible_lt20_auprc": _fmt_float(st["blast_invisible_lt20"].auprc),
                "blast_invisible_lt20_ci_lo": _fmt_float(
                    st["blast_invisible_lt20"].auprc_ci95[0]
                ),
                "blast_invisible_lt20_ci_hi": _fmt_float(
                    st["blast_invisible_lt20"].auprc_ci95[1]
                ),
                "clan_fold_level_auprc": _fmt_float(st["clan_fold_level"].auprc),
                "non_mirna_all_auprc": _fmt_float(st["non_mirna_all"].auprc),
                "non_mirna_twilight_lt55_auprc": _fmt_float(
                    st["non_mirna_twilight_lt55"].auprc
                ),
                "hcv_collapsed_all_auprc": _fmt_float(st["hcv_collapsed_all"].auprc),
                "hcv_collapsed_twilight_lt55_auprc": _fmt_float(
                    st["hcv_collapsed_twilight_lt55"].auprc
                ),
                "macro_map_lt55": _fmt_float(r.macro_map_lt55),
                "macro_map_lt55_ci_lo": _fmt_float(r.macro_map_lt55_ci95[0]),
                "macro_map_lt55_ci_hi": _fmt_float(r.macro_map_lt55_ci95[1]),
                "macro_recall_at_5_lt55": _fmt_float(r.macro_recall_at_5_lt55),
                "macro_recall_at_5_lt55_ci_lo": _fmt_float(r.macro_recall_at_5_lt55_ci95[0]),
                "macro_recall_at_5_lt55_ci_hi": _fmt_float(r.macro_recall_at_5_lt55_ci95[1]),
                "macro_recall_at_10_lt55": _fmt_float(r.macro_recall_at_10_lt55),
                "macro_recall_at_10_lt55_ci_lo": _fmt_float(r.macro_recall_at_10_lt55_ci95[0]),
                "macro_recall_at_10_lt55_ci_hi": _fmt_float(r.macro_recall_at_10_lt55_ci95[1]),
            }
        )
    return fields, rows


def _build_task1b_rows(
    method_order: list[str],
    categories: dict[str, str],
    clustering_results: dict[str, dict[str, Any]],
) -> tuple[list[str], list[dict[str, Any]]]:
    fields = [
        "method",
        "category",
        "agg_all_ari",
        "agg_all_ami",
        "agg_all_v",
        "agg_all_n_clusters",
        "agg_all_threshold",
        "agg_twi_ari",
        "agg_twi_ami",
        "agg_twi_v",
        "agg_twi_threshold",
        "cc_all_ari",
        "cc_all_ami",
        "cc_all_v",
        "cc_all_threshold",
        "cc_twi_ari",
        "cc_twi_ami",
        "cc_twi_v",
        "cc_twi_threshold",
    ]
    rows: list[dict[str, Any]] = []
    for name in method_order:
        cr = clustering_results[name]
        ao = cr["agglomerative_overall"]
        at = cr["agglomerative_twilight"]
        co = cr["connected_components_overall"]
        ct = cr["connected_components_twilight"]
        rows.append(
            {
                "method": name,
                "category": categories.get(name, "other"),
                "agg_all_ari": _fmt_float(ao["ari"]),
                "agg_all_ami": _fmt_float(ao["ami"]),
                "agg_all_v": _fmt_float(ao["v_measure"]),
                "agg_all_n_clusters": ao["n_clusters"],
                "agg_all_threshold": _fmt_float(ao["threshold"]),
                "agg_twi_ari": _fmt_float(at["ari"]),
                "agg_twi_ami": _fmt_float(at["ami"]),
                "agg_twi_v": _fmt_float(at["v_measure"]),
                "agg_twi_threshold": _fmt_float(at["threshold"]),
                "cc_all_ari": _fmt_float(co["ari"]),
                "cc_all_ami": _fmt_float(co["ami"]),
                "cc_all_v": _fmt_float(co["v_measure"]),
                "cc_all_threshold": _fmt_float(co["threshold"]),
                "cc_twi_ari": _fmt_float(ct["ari"]),
                "cc_twi_ami": _fmt_float(ct["ami"]),
                "cc_twi_v": _fmt_float(ct["v_measure"]),
                "cc_twi_threshold": _fmt_float(ct["threshold"]),
            }
        )
    return fields, rows


def _build_task1c_rows(
    decoy_evals: dict[str, dict[str, Any]],
) -> tuple[list[str], list[dict[str, Any]]]:
    fields = [
        "method",
        "auroc",
        "auprc",
        "paired_win_rate",
        "wilcoxon_p_value",
        "real_mean",
        "decoy_mean",
        "all_pearson_gc",
        "all_pearson_length",
        "all_pearson_low_complexity",
        "real_pearson_gc",
        "real_pearson_length",
        "real_pearson_low_complexity",
    ]
    rows: list[dict[str, Any]] = []
    for name, d in decoy_evals.items():
        ca = d["confound_correlations_all"]
        cr = d["confound_correlations_real"]
        rows.append(
            {
                "method": name,
                "auroc": _fmt_float(d["auroc"]),
                "auprc": _fmt_float(d["auprc"]),
                "paired_win_rate": _fmt_float(d["paired_win_rate"]),
                "wilcoxon_p_value": f"{d['wilcoxon_p_value']:.4e}",
                "real_mean": _fmt_float(d["real_mean"]),
                "decoy_mean": _fmt_float(d["decoy_mean"]),
                "all_pearson_gc": _fmt_float(ca["gc_content"]["pearson_r"], 4),
                "all_pearson_length": _fmt_float(ca["length"]["pearson_r"], 4),
                "all_pearson_low_complexity": _fmt_float(
                    ca["low_complexity_frac"]["pearson_r"], 4
                ),
                "real_pearson_gc": _fmt_float(cr["gc_content"]["pearson_r"], 4),
                "real_pearson_length": _fmt_float(cr["length"]["pearson_r"], 4),
                "real_pearson_low_complexity": _fmt_float(
                    cr["low_complexity_frac"]["pearson_r"], 4
                ),
            }
        )
    return fields, rows


def _render_notes_markdown(
    *,
    split: str,
    split_sha256: str,
    n_sequences: int,
    n_families: int,
    n_bootstrap: int,
    locked_config_path: str | None,
    method_order: list[str],
    task1a: dict[str, PairwiseResult],
    task1b: dict[str, dict[str, Any]],
    wilcoxon_map_lt55: list[dict[str, Any]],
    task1c_evals: dict[str, dict[str, Any]],
    task1c_analysis: dict[str, Any],
    lc_audit: dict[str, Any],
    composites: dict[str, CompositeSelectionResult],
    total_runtime_sec: float,
) -> str:
    lines: list[str] = [
        f"# H1 Benchmark Run Summary (`split={split}`)",
        "",
        f"- **Split:** `{split}` (`SHA-256: {split_sha256}`, {n_sequences} sequences across {n_families} families)",
        f"- **Bootstrap reps:** `{n_bootstrap}` (family-level resampling)",
        f"- **Locked config mode:** `{locked_config_path or 'none (dev selection + prereg freeze)'}`",
        f"- **Total runtime:** `{total_runtime_sec:.1f}s`",
        "",
        "## Task 1A Summary (Pairwise & Twilight Retrieval)",
        "",
        "| Method | all_pairs | twilight <55% (95% CI) | deep <45% | BLAST<20 | macro mAP <55% | hcv_coll <55% |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for name in method_order:
        r = task1a[name]
        st = r.strata
        tw = st["twilight_lt55"]
        tw_ci = (
            f"{tw.auprc:.4f} ({tw.auprc_ci95[0]:.4f}–{tw.auprc_ci95[1]:.4f})"
            if math.isfinite(tw.auprc_ci95[0])
            else f"{tw.auprc:.4f}"
        )
        lines.append(
            f"| `{name}` | {st['all_pairs'].auprc:.4f} | {tw_ci} | "
            f"{st['deep_twilight_lt45'].auprc:.4f} | {st['blast_invisible_lt20'].auprc:.4f} | "
            f"{r.macro_map_lt55:.4f} | {st['hcv_collapsed_twilight_lt55'].auprc:.4f} |"
        )

    lines.extend(
        [
            "",
            "## Paired Wilcoxon Signed-Rank Tests (`map_lt55`, Benjamini-Hochberg FDR)",
            "",
            "| Group | Method A | Method B | Mean Diff | Wins | p-value | BH-FDR (group) | BH-FDR (global) |",
            "|---|---|---|---:|---:|---:|---:|---:|",
        ]
    )
    for row in wilcoxon_map_lt55:
        lines.append(
            f"| {row['group']} | `{row['method_a']}` | `{row['method_b']}` | "
            f"{row['mean_diff']:+.4f} | {row['n_a_better']}/{row['n_families']} | "
            f"{row['p_value']:.4g} | {row['bh_fdr_group']:.4g} | {row['bh_fdr_global']:.4g} |"
        )

    lines.extend(
        [
            "",
            "## Task 1B Clustering Highlights (Agglomerative ARI / AMI)",
            "",
            "| Method | Overall ARI | Overall AMI | Twilight ARI | Twilight AMI | Agg Thresh (all) |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for name, cr in task1b.items():
        ao = cr["agglomerative_overall"]
        at = cr["agglomerative_twilight"]
        lines.append(
            f"| `{name}` | {ao['ari']:.4f} | {ao['ami']:.4f} | "
            f"{at['ari']:.4f} | {at['ami']:.4f} | {ao['threshold']:.4f} |"
        )

    lines.extend(
        [
            "",
            "## Task 1C Decoy Detection & Orthogonality / H3 Breakdown",
            "",
            "| Method | AUROC | AUPRC | Paired Win | r(GC) | r(Len) | r(LC) |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for name, d in task1c_evals.items():
        ca = d["confound_correlations_all"]
        lines.append(
            f"| `{name}` | {d['auroc']:.4f} | {d['auprc']:.4f} | {d['paired_win_rate']:.4f} | "
            f"{ca['gc_content']['pearson_r']:+.3f} | {ca['length']['pearson_r']:+.3f} | "
            f"{ca['low_complexity_frac']['pearson_r']:+.3f} |"
        )

    lines.extend(["", "### Composite Weights Used", ""])
    for cname, comp in composites.items():
        lines.append(
            f"- `{cname}` (`mode={comp.mode}`): "
            + ", ".join(f"{k}={w:.4f}" for k, w in zip(comp.components, comp.weights))
        )

    lines.extend(["", "### Low-Complexity / Repeat Audit (Top-100 Rules)", ""])
    for gname, ginfo in lc_audit["grammars"].items():
        lines.append(
            f"- `{gname}` ({ginfo['n_rules_total']} rules): "
            f"top-{ginfo['top_k']} by count LC={ginfo['top_k_by_count_lc_frac']*100:.1f}% "
            f"(strict H<1: {ginfo['top_k_by_count_strict_ent_lt1_frac']*100:.1f}%), "
            f"by TF-IDF/MDL weight LC={ginfo['top_k_by_weight_lc_frac']*100:.1f}% "
            f"(strict H<1: {ginfo['top_k_by_weight_strict_ent_lt1_frac']*100:.1f}%)"
        )

    return "\n".join(lines) + "\n"


def _grammar_matrices(
    dataset: BenchmarkDataset,
    folds: dict[str, FoldFeatures],
    *,
    full_only: bool = False,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Use identical feature extraction for the experiment and permutation checks."""
    seq_ids = dataset.seq_ids()
    grammar_mats: dict[str, np.ndarray] = {}
    grammar_meta: dict[str, dict[str, Any]] = {}

    def _record_decompiler(key: str, res: Any) -> None:
        grammar_mats[key] = res.similarity_matrix
        grammar_meta[key] = {
            "bits_per_symbol": round(res.bits_per_symbol, 6),
            "raw_bits_per_symbol": round(res.raw_bits_per_symbol, 6),
            "compression_gain": round(res.compression_gain, 6),
            "n_rules": res.n_rules,
            "runtime_sec": round(res.runtime_sec, 4),
            "metadata": res.metadata,
        }

    _record_decompiler("G1_raw_sequitur", raw_sequitur_decompiler(dataset))
    _record_decompiler(
        "G1b_seq_paired_boltz3",
        seq_struct_boltzmann_sequitur_decompiler(
            dataset, folds, **GRAMMAR_SETTINGS["G1b_seq_paired_boltz3"]
        ),
    )
    _record_decompiler(
        "G1b_seq_ctx_boltz5",
        seq_struct_boltzmann_sequitur_decompiler(
            dataset, folds, **GRAMMAR_SETTINGS["G1b_seq_ctx_boltz5"]
        ),
    )
    grammar_mats["G3_tree_edit_ens"] = tree_edit_grammar_similarity(
        folds, seq_ids=seq_ids, **GRAMMAR_SETTINGS["G3_tree_edit_ens"]
    )
    _record_decompiler(
        "G4_edit_both_boltz",
        edit_grammar_decompiler(dataset, folds, **GRAMMAR_SETTINGS["G4_edit_both_boltz"]),
    )
    _record_decompiler(
        "G5_covar_repair_boltz",
        covar_repair_decompiler(dataset, folds, **GRAMMAR_SETTINGS["G5_covar_repair_boltz"]),
    )
    if not full_only:
        _record_decompiler("G1_raw_repair", raw_repair_decompiler(dataset))
        _record_decompiler(
            "G2_struct_repair_boltz",
            struct_repair_decompiler(dataset, folds, use_boltzmann=True),
        )
        _record_decompiler(
            "G2b_shape_repair",
            shape_repair_decompiler(dataset, folds, levels=(1, 3), use_boltzmann=True),
        )
        grammar_mats["G3_tree_dag_ens"] = tree_dag_similarity(
            folds, view="topo", ensemble=True, seq_ids=seq_ids
        )
        grammar_mats["G3_tree_repair_ens"] = tree_repair_similarity(
            folds, view="topo", ensemble=True, seq_ids=seq_ids
        )
        _record_decompiler(
            "G4_edit_struct_boltz",
            edit_grammar_decompiler(dataset, folds, stream="structural", use_boltzmann=True),
        )
    return grammar_mats, grammar_meta


def _confound_baselines(dataset: BenchmarkDataset) -> dict[str, np.ndarray]:
    """Untrained Task 1A diagnostics. ADR-0002 has no clustering cuts for these."""
    lengths = np.array([r.length for r in dataset.sequences], dtype=float)
    gc = np.array([r.gc_content for r in dataset.sequences])
    length = 1 - np.abs(lengths[:, None] - lengths) / np.maximum(lengths[:, None], lengths)
    gc_sim = 1 - np.abs(gc[:, None] - gc)
    return {"length_only": length, "length_plus_gc": (length + gc_sim) / 2}


def _validate_lock(lock: dict[str, Any]) -> None:
    """Reject partial or incompatible specifications before opening the split."""
    if not isinstance(lock, dict) or lock.get("source_split") != "dev":
        raise ValueError("Expected a dev lock")
    if lock.get("schema_version") != "1.0.0":
        raise ValueError("Unsupported lock schema")
    if lock.get("source_split_sha256") != verify_split_integrity():
        raise ValueError("Locked split digest mismatch")
    if lock.get("grammar_hyperparameters") != GRAMMAR_SETTINGS:
        raise ValueError("Incompatible locked grammar settings")
    try:
        for name, expected in COMPOSITE_INPUTS.items():
            spec = lock["composites"][name]
            weights = spec["weights"]
            if (
                tuple(spec["components"]) != expected
                or spec["mode"] not in ("raw", "zscore")
                or len(weights) != len(expected)
                or not all(math.isfinite(w) and w >= 0 for w in weights)
                or sum(weights) <= 0
            ):
                raise ValueError(f"Invalid locked composite {name}")
        for name in REGISTERED_METHODS:
            thresholds = lock["clustering_thresholds"][name]
            for field in (
                "agglomerative_overall",
                "agglomerative_twilight",
                "connected_components_overall",
                "connected_components_twilight",
            ):
                if not math.isfinite(thresholds[field]):
                    raise ValueError(f"Invalid locked threshold {name}.{field}")
    except (KeyError, TypeError) as exc:
        raise ValueError(f"Incomplete or invalid locked config for {name}: {exc}") from exc


def _check_full_permutations(
    dataset: BenchmarkDataset,
    folds: dict[str, FoldFeatures],
    lock: dict[str, Any],
    reference: np.ndarray,
) -> dict[str, float]:
    """Re-induce all six leaf channels. Never evaluate labels or select a permutation."""
    diffs = {}
    for seed in (101, 202):
        perm = np.random.default_rng(seed).permutation(dataset.n_sequences)
        shuffled = replace(dataset, sequences=[dataset.sequences[i] for i in perm])
        pool, _ = _grammar_matrices(shuffled, folds, full_only=True)
        for name in ("VirDec-Struct", "VirDec-Full"):
            spec = lock["composites"][name]
            pool[name] = build_composite_from_locked_spec(name, spec, pool).similarity_matrix
        inv = perm.argsort()
        restored = pool["VirDec-Full"][np.ix_(inv, inv)]
        diff = float(np.max(np.abs(reference - restored)))
        print(f"[virdec] VirDec-Full permutation {seed} max_abs_diff={diff}", flush=True)
        if not diff < 1e-5:
            raise ValueError(f"Permutation check failed at seed {seed}: {diff}")
        diffs[str(seed)] = diff
    return diffs


def run_benchmark(
    *,
    split: str = "dev",
    allow_held_out: bool = False,
    slug: str = "h1-dev-full",
    n_bootstrap: int = 1000,
    locked_config_path: Path | None = None,
    n_workers: int = 8,
    base_dir: Path = DEFAULT_EXPERIMENTS_DIR,
    date_str: str | None = None,
    command_str: str | None = None,
    diagnostic_cache: Path | None = None,
) -> Path:
    """Execute the full H1 benchmark pipeline and write an immutable experiment folder."""
    if split == "held_out":
        if not allow_held_out:
            raise PermissionError(
                "Refusing to run on 'held_out' without explicit --allow-held-out flag."
            )
        if locked_config_path is None:
            raise PermissionError(
                "Running on 'held_out' REQUIRES --locked-config <path/to/locked_prereg_config.json> "
                "from a frozen dev run so zero hyperparameters or thresholds are tuned on held_out."
            )

    lock_bytes = None
    locked_cfg: dict[str, Any] | None = None
    if locked_config_path is not None:
        lock_bytes = Path(locked_config_path).read_bytes()
        locked_cfg = json.loads(lock_bytes)
        _validate_lock(locked_cfg)

    source_paths = [Path(__file__).resolve(), *sorted((REPO_ROOT / "src/virdec").rglob("*.py"))]
    source_hashes = {
        str(path.relative_to(REPO_ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in source_paths
    }
    t_start = time.perf_counter()
    diagnostic = diagnostic_cache is not None
    if diagnostic and (split != "held_out" or locked_cfg is None):
        raise ValueError("Post-audit diagnostic requires locked held_out")
    cache_dir = diagnostic_cache or DEFAULT_CACHE_DIR
    cache_inputs = {}
    if diagnostic:
        if hashlib.sha256(lock_bytes).hexdigest() != (
            "bfb2afd0b1b1647b7076c709a6e6eb8b7baca0eb5205ab970e5c31ce3a44054d"
        ):
            raise ValueError("Post-audit diagnostic requires the original ADR-0002 lock")
        for path in DEFAULT_CACHE_DIR.glob("held_out_*"):
            copy = Path(shutil.copy2(path, cache_dir))
            cache_inputs[path.name] = (
                copy.stat().st_mtime_ns,
                hashlib.sha256(copy.read_bytes()).hexdigest(),
            )

    dataset = load_split(split=split, allow_held_out=allow_held_out, cache_dir=cache_dir)
    fold_start = time.perf_counter()
    folds = dataset.load_folds(n_workers=n_workers)
    decoy_folds = dataset.load_decoy_folds(n_workers=n_workers)
    seq_ids = dataset.seq_ids()
    timings = {"folds_and_decoys_sec": time.perf_counter() - fold_start}
    if diagnostic:
        z_start = time.perf_counter()
        mfe_zscore_decoy_scores(dataset, n_workers=n_workers)
        timings["mfe_zscores_sec"] = time.perf_counter() - z_start
        if cache_inputs != {
            p.name: (p.stat().st_mtime_ns, hashlib.sha256(p.read_bytes()).hexdigest())
            for p in cache_dir.glob("held_out_*")
        }:
            raise ValueError("Diagnostic requires warm caches")
        print(f"[virdec] Warm cache reload {timings}", flush=True)

    print(
        f"[virdec] Loaded split={split!r}: {dataset.n_sequences} seqs, "
        f"{dataset.n_families} families (SHA-256: {dataset.split_sha256[:12]}...)",
        flush=True,
    )

    # 1. Compute all baseline similarity matrices
    t0 = time.perf_counter()
    all_base = run_all_baselines(dataset, folds, decoy_folds, n_workers=n_workers)
    blastn_log1p = blastn_log1p_similarity(dataset)
    print(f"[virdec] Computed baselines in {time.perf_counter() - t0:.2f}s", flush=True)

    # 2. Compute all individual grammar prototype similarity matrices
    t1 = time.perf_counter()
    grammar_mats, grammar_meta = _grammar_matrices(dataset, folds)
    print(f"[virdec] Computed grammar prototypes in {time.perf_counter() - t1:.2f}s", flush=True)

    # 3. Build composite VirDec & fair Flat combined comparators
    t2 = time.perf_counter()
    pool: dict[str, np.ndarray] = {
        **{k: all_base[k] for k in PRIMARY_BASELINE_KEYS},
        "blastn_log1p": blastn_log1p,
        **grammar_mats,
    }
    composites: dict[str, CompositeSelectionResult] = {}

    if locked_cfg is not None:
        comp_specs = locked_cfg["composites"]
        for cname in COMPOSITE_INPUTS:
            res_c = build_composite_from_locked_spec(cname, comp_specs[cname], pool)
            composites[cname] = res_c
            pool[cname] = res_c.similarity_matrix
    else:
        composites["Flat-Struct-Combined"] = select_composite_on_dev(
            "Flat-Struct-Combined",
            COMPOSITE_INPUTS["Flat-Struct-Combined"],
            pool,
            dataset,
            weight_grid=DEFAULT_FLAT_STRUCT_4WAY_GRID,
            modes=("zscore", "raw"),
        )
        pool["Flat-Struct-Combined"] = composites["Flat-Struct-Combined"].similarity_matrix

        composites["Flat-Full-Combined"] = select_composite_on_dev(
            "Flat-Full-Combined",
            COMPOSITE_INPUTS["Flat-Full-Combined"],
            pool,
            dataset,
            weight_grid=DEFAULT_3WAY_GRID,
            modes=("zscore", "raw"),
        )
        pool["Flat-Full-Combined"] = composites["Flat-Full-Combined"].similarity_matrix

        composites["VirDec-Struct"] = select_composite_on_dev(
            "VirDec-Struct",
            COMPOSITE_INPUTS["VirDec-Struct"],
            pool,
            dataset,
            weight_grid=DEFAULT_3WAY_GRID,
            modes=("zscore", "raw"),
        )
        pool["VirDec-Struct"] = composites["VirDec-Struct"].similarity_matrix

        composites["VirDec-Full"] = select_composite_on_dev(
            "VirDec-Full",
            COMPOSITE_INPUTS["VirDec-Full"],
            pool,
            dataset,
            weight_grid=DEFAULT_VIRDEC_FULL_GRID,
            modes=("zscore", "raw"),
        )
        pool["VirDec-Full"] = composites["VirDec-Full"].similarity_matrix

        composites["BLASTn+Flat-Struct"] = select_composite_on_dev(
            "BLASTn+Flat-Struct",
            COMPOSITE_INPUTS["BLASTn+Flat-Struct"],
            pool,
            dataset,
            weight_grid=DEFAULT_BLAST_RESCUE_GRID,
            modes=("zscore",),
        )
        pool["BLASTn+Flat-Struct"] = composites["BLASTn+Flat-Struct"].similarity_matrix

        composites["BLASTn+VirDec-Struct"] = select_composite_on_dev(
            "BLASTn+VirDec-Struct",
            COMPOSITE_INPUTS["BLASTn+VirDec-Struct"],
            pool,
            dataset,
            weight_grid=DEFAULT_BLAST_RESCUE_GRID,
            modes=("zscore",),
        )
        pool["BLASTn+VirDec-Struct"] = composites["BLASTn+VirDec-Struct"].similarity_matrix

    print(f"[virdec] Built composites in {time.perf_counter() - t2:.2f}s", flush=True)

    # Assemble ordered evaluation registry
    confounds = _confound_baselines(dataset)
    pool.update(confounds)
    method_order = [*REGISTERED_METHODS, *confounds]
    categories: dict[str, str] = {}
    for k in confounds:
        categories[k] = "confound_only"
    for k in PRIMARY_BASELINE_KEYS:
        categories[k] = "baseline"
    categories["Flat-Struct-Combined"] = "baseline_combined"
    categories["Flat-Full-Combined"] = "baseline_combined"
    for k in grammar_mats:
        categories[k] = "grammar_prototype"
    categories["VirDec-Struct"] = "virdec_composite"
    categories["VirDec-Full"] = "virdec_composite"
    categories["BLASTn+Flat-Struct"] = "blast_rescue"
    categories["BLASTn+VirDec-Struct"] = "blast_rescue"

    permutation_diffs = {}
    if diagnostic:
        permutation_diffs = _check_full_permutations(dataset, folds, locked_cfg, pool["VirDec-Full"])

    # 4. Task 1A evaluation with family-level bootstrap CIs
    t3 = time.perf_counter()
    task1a_results: dict[str, PairwiseResult] = {}
    for idx, name in enumerate(method_order):
        task1a_results[name] = evaluate_similarity_matrix(
            pool[name],
            dataset,
            method_name=name,
            n_bootstrap=n_bootstrap,
            bootstrap_seed=DEFAULT_BOOTSTRAP_SEED + idx * 13,
            bootstrap_strata=BOOTSTRAP_STRATA,
        )
    print(
        f"[virdec] Evaluated Task 1A ({len(method_order)} methods, B={n_bootstrap}) "
        f"in {time.perf_counter() - t3:.2f}s",
        flush=True,
    )

    # 5. Paired Wilcoxon + Benjamini-Hochberg FDR
    wilcoxon_report = {
        "map_lt55": run_wilcoxon_comparison_suite(
            task1a_results,
            WILCOXON_COMPARISONS,
            metric="map_lt55",
            n_bootstrap=n_bootstrap,
            seed=DEFAULT_BOOTSTRAP_SEED + 501,
        ),
        "recall_at_5_lt55": run_wilcoxon_comparison_suite(
            task1a_results,
            WILCOXON_COMPARISONS,
            metric="recall_at_5_lt55",
            n_bootstrap=n_bootstrap,
            seed=DEFAULT_BOOTSTRAP_SEED + 701,
        ),
        "map_all": run_wilcoxon_comparison_suite(
            task1a_results,
            WILCOXON_COMPARISONS,
            metric="map_all",
            n_bootstrap=n_bootstrap,
            seed=DEFAULT_BOOTSTRAP_SEED + 901,
        ),
    }

    # W4 sensitivity: each atomic split component contributes one mean family MAP
    # difference. This is descriptive and separate from the preregistered tests.
    component_tests = []
    if diagnostic:
        from scipy.stats import false_discovery_control, wilcoxon

        for _, a, b in WILCOXON_COMPARISONS:
            by_component: dict[str, list[float]] = {}
            for acc, row in task1a_results[a].per_family_metrics.items():
                if "map_lt55" in row:
                    other = task1a_results[b].per_family_metrics[acc]["map_lt55"]
                    component = dataset.families[acc].component_id
                    by_component.setdefault(component, []).append(row["map_lt55"] - other)
            means = {key: float(np.mean(vals)) for key, vals in by_component.items()}
            p = float(wilcoxon(list(means.values())).pvalue)
            component_tests.append({"method_a": a, "method_b": b, "mean_diffs": means, "p": p})
        adjusted = false_discovery_control([row["p"] for row in component_tests])
        for row, q in zip(component_tests, adjusted, strict=True):
            row["bh_fdr"] = float(q)

    # 6. Task 1B clustering (sweep on dev, frozen thresholds if locked_cfg provided)
    t4 = time.perf_counter()
    task1b_results: dict[str, dict[str, Any]] = {}
    locked_clustering_thresholds: dict[str, dict[str, float]] = {}

    for name in REGISTERED_METHODS:
        if locked_cfg is not None:
            th = locked_cfg["clustering_thresholds"][name]
            cr_dict = evaluate_clustering_fixed_thresholds(
                pool[name],
                dataset,
                method_name=name,
                agg_threshold_overall=float(th["agglomerative_overall"]),
                agg_threshold_twilight=float(th["agglomerative_twilight"]),
                cc_threshold_overall=float(th["connected_components_overall"]),
                cc_threshold_twilight=float(th["connected_components_twilight"]),
            )
            task1b_results[name] = cr_dict
            locked_clustering_thresholds[name] = dict(th)
        else:
            cr = evaluate_clustering(pool[name], dataset, method_name=name, n_thresholds=25)
            task1b_results[name] = {
                "method_name": cr.method_name,
                "split": cr.split,
                "mode": "dev_sweep",
                "agglomerative_overall": cr.agglomerative_overall,
                "agglomerative_twilight": cr.agglomerative_twilight,
                "connected_components_overall": cr.connected_components_overall,
                "connected_components_twilight": cr.connected_components_twilight,
            }
            locked_clustering_thresholds[name] = {
                "agglomerative_overall": float(cr.agglomerative_overall["threshold"]),
                "agglomerative_twilight": float(cr.agglomerative_twilight["threshold"]),
                "connected_components_overall": float(
                    cr.connected_components_overall["threshold"]
                ),
                "connected_components_twilight": float(
                    cr.connected_components_twilight["threshold"]
                ),
            }
    print(f"[virdec] Evaluated Task 1B clustering in {time.perf_counter() - t4:.2f}s", flush=True)

    # 7. Task 1C decoy detection + orthogonality + synergy + H3 class breakdown
    t5 = time.perf_counter()
    decoy_base = run_all_decoy_baselines(dataset, folds, decoy_folds, n_workers=n_workers)
    tree_real = score_folds_tree_mdl(folds, view="topo", seq_ids=seq_ids)
    tree_decoy = score_folds_tree_mdl(
        decoy_folds, view="topo", seq_ids=[d.decoy_id for d in dataset.decoys]
    )
    str_cov_real = score_decoy_grammar_mdl(dataset.sequences, folds, mode="covariation")
    str_cov_decoy = score_decoy_grammar_mdl(dataset.decoys, decoy_folds, mode="covariation")

    decoy_score_map: dict[str, tuple[np.ndarray, np.ndarray]] = {
        "mfe_zscore": decoy_base["mfe_zscore"],
        "mfe_per_nt": decoy_base["mfe_per_nt"],
        "ncd_zstd_covar_resid": decoy_base["ncd_zstd_covar_tokens_resid"],
        "tree_repair_bits_per_node": (
            tree_real["repair_bits_per_node"],
            tree_decoy["repair_bits_per_node"],
        ),
        "tree_combined": (tree_real["combined"], tree_decoy["combined"]),
        "str_covar_compression_gain": (
            str_cov_real["compression_gain"],
            str_cov_decoy["compression_gain"],
        ),
    }
    task1c_analysis = analyze_task1c_orthogonality_and_synergy(
        dataset,
        decoy_score_map,
        n_bootstrap=n_bootstrap,
        seed=DEFAULT_BOOTSTRAP_SEED + 1103,
    )
    for comb_name, pair_scores in task1c_analysis["combined_scores"].items():
        decoy_score_map[comb_name] = pair_scores

    task1c_evals: dict[str, dict[str, Any]] = {}
    for name, (rs, ds_arr) in decoy_score_map.items():
        task1c_evals[name] = evaluate_decoy_detection(
            rs, ds_arr, dataset, method_name=name
        ).to_dict()

    task1c_analysis_json = {
        "orthogonality": task1c_analysis["orthogonality"],
        "synergy": task1c_analysis["synergy"],
        "per_structural_class": task1c_analysis["per_structural_class"],
    }
    print(f"[virdec] Evaluated Task 1C & H3 breakdown in {time.perf_counter() - t5:.2f}s", flush=True)

    # 8. Low-complexity / repeat audit across grammar families
    t6 = time.perf_counter()
    lc_audit = audit_grammar_low_complexity(
        dataset,
        folds,
        top_k=100,
        run_filter_ablation=(split == "dev"),
    )
    print(f"[virdec] Completed low-complexity repeat audit in {time.perf_counter() - t6:.2f}s", flush=True)

    # 9. Build frozen pre-registration config
    locked_prereg = locked_cfg if locked_cfg is not None else {
        "schema_version": "1.0.0",
        "source_split": split,
        "source_split_sha256": dataset.split_sha256,
        "selection_objective": "0.5 * twilight_lt55_auprc + 0.5 * macro_map_lt55",
        "composites": {
            cname: {
                "components": comp.components,
                "weights": comp.weights,
                "mode": comp.mode,
                "dev_selection_score": round(comp.selection_score, 6)
                if math.isfinite(comp.selection_score)
                else None,
            }
            for cname, comp in composites.items()
        },
        "clustering_thresholds": locked_clustering_thresholds,
        "grammar_hyperparameters": GRAMMAR_SETTINGS,
    }

    # 10. Persist immutable experiment directory
    total_runtime = time.perf_counter() - t_start
    cmd_final = command_str or ("uv run python " + " ".join(shlex.quote(a) for a in sys.argv))
    exp_run = create_experiment_dir(
        slug=slug,
        config={
            "split": split,
            "n_bootstrap": n_bootstrap,
            "n_workers": n_workers,
            "locked_config": str(locked_config_path) if locked_config_path else None,
            "split_json": str(DEFAULT_SPLIT_JSON),
            "n_methods": len(method_order),
            "evaluated_split": split,
            "input_locked_config_sha256": hashlib.sha256(lock_bytes).hexdigest() if lock_bytes else None,
            "bootstrap_seed": DEFAULT_BOOTSTRAP_SEED,
            "exploratory_post_audit": diagnostic,
            "cache_sha256": {name: val[1] for name, val in cache_inputs.items()},
            "source_sha256": source_hashes,
        },
        command=cmd_final,
        split=split,
        base_dir=base_dir,
        date_str=date_str,
    )

    out_dir = exp_run.run_dir / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)

    f1a, r1a = _build_task1a_rows(method_order, categories, task1a_results)
    _write_csv(out_dir / "task1a_table.csv", f1a, r1a)

    f1b, r1b = _build_task1b_rows(list(REGISTERED_METHODS), categories, task1b_results)
    _write_csv(out_dir / "task1b_table.csv", f1b, r1b)

    f1c, r1c = _build_task1c_rows(task1c_evals)
    _write_csv(out_dir / "task1c_table.csv", f1c, r1c)

    exp_run.save_json("outputs/wilcoxon_tests.json", wilcoxon_report)
    if lock_bytes is None:
        exp_run.save_json("outputs/locked_prereg_config.json", locked_prereg)
    else:
        with (out_dir / "locked_prereg_config.json").open("xb") as out:
            out.write(lock_bytes)
    exp_run.save_json("outputs/low_complexity_audit.json", lc_audit)

    metrics_payload: dict[str, Any] = {
        "split": split,
        "split_sha256": dataset.split_sha256,
        "n_sequences": dataset.n_sequences,
        "n_families": dataset.n_families,
        "n_bootstrap": n_bootstrap,
        "runtime_sec": round(total_runtime, 2),
        "fremin_report": dataset.fremin_report,
        "task1a": {
            name: {
                **task1a_results[name].to_dict(),
                "per_family_metrics": task1a_results[name].per_family_metrics,
            }
            for name in method_order
        },
        "task1b": task1b_results,
        "task1c": {
            "methods": task1c_evals,
            **task1c_analysis_json,
        },
        "wilcoxon_tests": wilcoxon_report,
        "composites": {
            cname: {
                "components": comp.components,
                "weights": comp.weights,
                "mode": comp.mode,
                "selection_score": comp.selection_score
                if math.isfinite(comp.selection_score)
                else None,
                "tuning_trace": comp.tuning_trace,
            }
            for cname, comp in composites.items()
        },
        "grammar_metadata": grammar_meta,
        "component_map_lt55_sensitivity": component_tests,
        "input_timings": timings,
        "virdec_full_permutation_max_abs_diff": permutation_diffs,
    }
    exp_run.save_metrics(metrics_payload)

    notes_md = _render_notes_markdown(
        split=split,
        split_sha256=dataset.split_sha256,
        n_sequences=dataset.n_sequences,
        n_families=dataset.n_families,
        n_bootstrap=n_bootstrap,
        locked_config_path=str(locked_config_path) if locked_config_path else None,
        method_order=method_order,
        task1a=task1a_results,
        task1b=task1b_results,
        wilcoxon_map_lt55=wilcoxon_report["map_lt55"],
        task1c_evals=task1c_evals,
        task1c_analysis=task1c_analysis_json,
        lc_audit=lc_audit,
        composites=composites,
        total_runtime_sec=total_runtime,
    )
    if diagnostic:
        notes_md = (
            "**EXPLORATORY POST-AUDIT DIAGNOSTIC (NOT A NEW BLIND CONFIRMATORY RUN)**\n\n"
            "The holdout was previously evaluated. Length and length plus GC are retrieval-only "
            "controls without registered clustering thresholds.\n\n" + notes_md
        )
    exp_run.save_notes(notes_md)

    print(f"[virdec] Saved immutable experiment run to: {exp_run.run_dir}", flush=True)
    return exp_run.run_dir


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run reproducible Phase 2 H1 viral structured RNA benchmark."
    )
    parser.add_argument(
        "--split",
        choices=("dev", "held_out"),
        default="dev",
        help="Benchmark split to evaluate (default: dev).",
    )
    parser.add_argument(
        "--allow-held-out",
        action="store_true",
        help="Required explicit confirmation when --split held_out is requested.",
    )
    parser.add_argument(
        "--slug",
        default="h1-dev-full",
        help="Immutable experiment folder slug (default: h1-dev-full).",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=1000,
        help="Number of family-level bootstrap replicates for 95%% CIs (default: 1000).",
    )
    parser.add_argument(
        "--locked-config",
        type=Path,
        default=None,
        help="Path to frozen locked_prereg_config.json (required for held_out).",
    )
    parser.add_argument(
        "--n-workers",
        type=int,
        default=8,
        help="Worker processes for parallel folding/NSPDK/NCD (default: 8).",
    )
    parser.add_argument("--exploratory-post-audit", action="store_true",
                        help="Replay using isolated warm cache copies and check two row permutations.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    kwargs = {
        "split": args.split,
        "allow_held_out": bool(args.allow_held_out),
        "slug": args.slug,
        "n_bootstrap": int(args.n_bootstrap),
        "locked_config_path": args.locked_config,
        "n_workers": int(args.n_workers),
    }
    if args.exploratory_post_audit:
        with tempfile.TemporaryDirectory(prefix="virdec-audit-") as tmp:
            run_benchmark(**kwargs, diagnostic_cache=Path(tmp))
    else:
        run_benchmark(**kwargs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
