"""Unit and scientific-guardrail tests for VirDec composite decompilers & H1 CLI.

Strictly avoids touching ``held_out`` data — uses synthetic in-memory fixtures and
verifies that ``held_out`` lockouts raise ``PermissionError``.
"""

from __future__ import annotations

import importlib.util
import math
import sys

import numpy as np
import pytest

from virdec.benchmark.dataset import (
    BenchmarkDataset,
    DecoyRecord,
    FamilyMeta,
    SequenceRecord,
    compute_gc_content,
    compute_low_complexity,
)
from virdec.grammars.virdec_decompiler import (
    analyze_task1c_orthogonality_and_synergy,
    audit_grammar_low_complexity,
    benjamini_hochberg_fdr,
    build_composite_from_locked_spec,
    combine_similarity_matrices,
    evaluate_clustering_fixed_thresholds,
    is_low_complexity_nucleotide_rule,
    is_low_complexity_structural_rule,
    is_periodic_repeat,
    paired_delong_test,
    raw_sequitur_filtered_decompiler,
    select_composite_on_dev,
    seq_struct_boltzmann_sequitur_decompiler,
    shannon_entropy_bits,
)
from virdec.representations.folding import FoldFeatures, fold_sequence
from virdec.tools import REPO_ROOT


def _make_synthetic_dataset(split: str = "dev") -> tuple[BenchmarkDataset, dict[str, FoldFeatures]]:
    """Build a small 2-family synthetic dataset (10 seqs) with realistic hairpins & twilight pairs."""
    fam1_seqs = [
        "GGGCUAUAGCCCAAACCCUUUGGG",
        "GGGCCAUAGCCCAAACCCUUUGGG",
        "CCCGUAUACGGGAAAGGGAAACCC",
        "CCCGAUUACGGGAAAGGGAAACCC",
        "GGGAUUCAGCCCAAACCCUUUGGG",
    ]
    fam2_seqs = [
        "AAUGGGAAACCCUUUGGGAAACCCUU",
        "AAUGGGUUUCCCUUUGGGAAACCCUU",
        "UUACCCAAAGGGAAACCCAAAGGGAA",
        "UUACCCUUUGGGAAACCCAAAGGGAA",
        "AAUGCGAAACGCUUUGCGAAACGCUU",
    ]
    raw_specs = [
        ("RF90001", "Cis-reg", fam1_seqs),
        ("RF90002", "phage", fam2_seqs),
    ]
    families: dict[str, FamilyMeta] = {}
    sequences: list[SequenceRecord] = []
    decoys: list[DecoyRecord] = []
    within_pid: dict[tuple[int, int], float] = {}
    folds: dict[str, FoldFeatures] = {}

    for acc, sclass, seqs in raw_specs:
        names = tuple(f"{acc}_s{k}" for k in range(len(seqs)))
        families[acc] = FamilyMeta(
            rfam_acc=acc,
            rfam_id=f"SYN_{acc}",
            description="Synthetic test family",
            type=sclass,
            structural_class=sclass,
            is_mirna=False,
            viral_category="viral",
            clan_acc="",
            viral_family=f"TestViridae_{acc}",
            num_seed=len(seqs),
            num_nonredundant_95=len(seqs),
            seed_length=len(seqs[0]),
            num_bp_ss_cons=6,
            avg_pid=52.0,
            capped_nr95_seq_count=len(seqs),
            capped_nr95_seq_names=names,
            n_pairs_capped_total=len(seqs) * (len(seqs) - 1) // 2,
            n_pairs_capped_lt55=4,
            n_pairs_capped_lt70=6,
            component_id=acc,
            split=split,
            is_hcv_triebel=False,
        )
        start_idx = len(sequences)
        for k, (sname, rna) in enumerate(zip(names, seqs)):
            idx = len(sequences)
            sid = f"{acc}|{sname}"
            sequences.append(
                SequenceRecord(
                    index=idx,
                    seq_id=sid,
                    rfam_acc=acc,
                    seq_name=sname,
                    sequence=rna,
                    length=len(rna),
                    gc_content=compute_gc_content(rna),
                    low_complexity_frac=compute_low_complexity(rna),
                    clan_acc="",
                    structural_class=sclass,
                    is_mirna=False,
                    is_hcv_triebel=False,
                    viral_family=f"TestViridae_{acc}",
                )
            )
            # Deterministic reversed/rotated decoy
            dec_rna = rna[::-1]
            decoys.append(
                DecoyRecord(
                    index=idx,
                    decoy_id=f"DECOY|{sid}",
                    source_seq_id=sid,
                    rfam_acc=acc,
                    sequence=dec_rna,
                    length=len(dec_rna),
                    gc_content=compute_gc_content(dec_rna),
                    low_complexity_frac=compute_low_complexity(dec_rna),
                )
            )
            folds[sid] = fold_sequence(rna, seq_id=sid, n_samples=10, seed=42 + idx)

        for a in range(len(seqs)):
            for b in range(a + 1, len(seqs)):
                i, j = start_idx + a, start_idx + b
                # Mark cross-subclade pairs as twilight <55%
                pid = 42.0 if (a < 2) != (b < 2) else 80.0
                within_pid[(i, j)] = pid

    ds = BenchmarkDataset(
        split=split,
        split_sha256="0" * 64,
        families=families,
        sequences=sequences,
        decoys=decoys,
        within_family_pid=within_pid,
        blastn_bitscore={},
        fremin_report={},
    )
    return ds, folds


def test_low_complexity_predicates() -> None:
    assert shannon_entropy_bits(list("AAAA")) == 0.0
    assert math.isclose(shannon_entropy_bits(list("ACGU")), 2.0, abs_tol=1e-9)

    assert is_periodic_repeat(list("UU"))
    assert is_periodic_repeat(list("AUAUAU"))
    assert is_periodic_repeat(list("CAGCAG"))
    assert not is_periodic_repeat(list("AGG"))
    assert not is_periodic_repeat(list("GCUAUGCC"))

    assert is_low_complexity_nucleotide_rule(list("UUUU"))
    assert is_low_complexity_nucleotide_rule(list("AUAUAU"))
    assert is_low_complexity_nucleotide_rule(list("AAAAU"))  # len 5, H=0.72 < 1.0
    assert not is_low_complexity_nucleotide_rule(list("AGG"))  # short non-homopolymer
    assert not is_low_complexity_nucleotide_rule(list("GCUAGCUACCGA"))

    assert is_low_complexity_structural_rule(["E1", "E1"])
    assert is_low_complexity_structural_rule(["S2", "S2", "S2"])
    assert not is_low_complexity_structural_rule(["S2", "H2", "s2"])


def test_seq_struct_boltzmann_and_filtered_sequitur() -> None:
    ds, folds = _make_synthetic_dataset(split="dev")
    r_filt = raw_sequitur_filtered_decompiler(ds, low_complexity_filter=True)
    r_pair = seq_struct_boltzmann_sequitur_decompiler(ds, folds, alphabet="paired", top_k=3)
    r_ctx = seq_struct_boltzmann_sequitur_decompiler(
        ds, folds, alphabet="context", top_k=5, low_complexity_filter=True
    )

    for res in (r_filt, r_pair, r_ctx):
        mat = res.similarity_matrix
        assert mat.shape == (ds.n_sequences, ds.n_sequences)
        assert mat.dtype == np.float32
        assert np.allclose(mat, mat.T, atol=1e-6)
        assert np.allclose(np.diag(mat), 1.0, atol=1e-6)
        assert float(mat.min()) >= 0.0 and float(mat.max()) <= 1.0


def test_low_complexity_audit_structure() -> None:
    ds, folds = _make_synthetic_dataset(split="dev")
    rep = audit_grammar_low_complexity(ds, folds, top_k=20, run_filter_ablation=True)
    assert rep["split"] == "dev"
    for gname in ("raw_sequitur", "struct_repair", "edit_grammar", "tree_repair"):
        assert gname in rep["grammars"]
        g = rep["grammars"][gname]
        assert 0.0 <= g["top_k_by_count_lc_frac"] <= 1.0
        assert 0.0 <= g["top_k_by_weight_lc_frac"] <= 1.0
    assert "raw_sequitur" in rep["filter_ablation"]
    assert "struct_repair_boltz" in rep["filter_ablation"]


def test_combine_and_dev_only_selection_guard() -> None:
    ds_dev, _ = _make_synthetic_dataset(split="dev")
    ds_ho, _ = _make_synthetic_dataset(split="held_out")
    rng = np.random.default_rng(7)
    n = ds_dev.n_sequences
    m1 = rng.uniform(0.0, 1.0, size=(n, n)).astype(np.float32)
    m1 = 0.5 * (m1 + m1.T)
    np.fill_diagonal(m1, 1.0)
    m2 = rng.uniform(0.0, 50.0, size=(n, n)).astype(np.float32)
    m2 = 0.5 * (m2 + m2.T)
    np.fill_diagonal(m2, 100.0)

    comb_z = combine_similarity_matrices([m1, m2], [0.5, 0.5], mode="zscore")
    assert comb_z.shape == (n, n)
    assert np.allclose(comb_z, comb_z.T, atol=1e-6)
    assert np.allclose(np.diag(comb_z), 1.0, atol=1e-6)
    assert float(comb_z.min()) >= 0.0 and float(comb_z.max()) <= 1.0

    sel = select_composite_on_dev(
        "TestComp",
        ("a", "b"),
        {"a": m1, "b": m2},
        ds_dev,
        weight_grid=[(0.5, 0.5), (0.7, 0.3)],
        modes=("zscore",),
    )
    assert len(sel.tuning_trace) == 2
    assert math.isclose(sum(sel.weights), 1.0, abs_tol=1e-5)

    # Replay from locked spec must match identically
    replayed = build_composite_from_locked_spec(
        "TestComp",
        {"components": sel.components, "weights": sel.weights, "mode": sel.mode},
        {"a": m1, "b": m2},
    )
    assert np.allclose(replayed.similarity_matrix, sel.similarity_matrix, atol=1e-6)

    # Tuning on held_out MUST raise PermissionError
    with pytest.raises(PermissionError):
        select_composite_on_dev(
            "Forbidden",
            ("a", "b"),
            {"a": m1, "b": m2},
            ds_ho,
            weight_grid=[(0.5, 0.5)],
        )


def test_fixed_threshold_clustering_and_bh_fdr() -> None:
    ds, _ = _make_synthetic_dataset(split="dev")
    n = ds.n_sequences
    # Perfect block-diagonal similarity for the 2 synthetic families
    sim = np.zeros((n, n), dtype=np.float32)
    sim[:5, :5] = 0.9
    sim[5:, 5:] = 0.9
    np.fill_diagonal(sim, 1.0)

    res = evaluate_clustering_fixed_thresholds(
        sim,
        ds,
        method_name="perfect",
        agg_threshold_overall=0.5,
        agg_threshold_twilight=0.5,
        cc_threshold_overall=0.5,
        cc_threshold_twilight=0.5,
    )
    assert res["agglomerative_overall"]["ari"] == 1.0
    assert res["connected_components_overall"]["ari"] == 1.0

    # Exact BH-FDR verification
    q = benjamini_hochberg_fdr([0.001, 0.02, 0.04, 0.5])
    assert math.isclose(q[0], 0.004, abs_tol=1e-9)
    assert math.isclose(q[1], 0.04, abs_tol=1e-9)
    assert math.isclose(q[2], 0.0533333333, abs_tol=1e-6)
    assert math.isclose(q[3], 0.5, abs_tol=1e-9)


def test_paired_delong_and_task1c_synergy() -> None:
    rng = np.random.default_rng(123)
    y = np.array([1] * 40 + [0] * 40, dtype=np.bool_)
    sa = np.concatenate([rng.normal(1.2, 1.0, 40), rng.normal(0.0, 1.0, 40)])
    sb = np.concatenate([rng.normal(0.2, 1.0, 40), rng.normal(0.0, 1.0, 40)])
    dl = paired_delong_test(y, sa, sb)
    assert dl["auc_a"] > dl["auc_b"]
    assert 0.0 <= dl["p_value"] <= 1.0
    assert dl["p_value"] < 0.05

    ds, _ = _make_synthetic_dataset(split="dev")
    n = ds.n_sequences
    scores = {
        "mfe_zscore": (np.linspace(1.0, 2.0, n), np.linspace(0.0, 1.0, n)),
        "tree_repair_bits_per_node": (np.linspace(0.5, 1.5, n), np.linspace(0.1, 0.6, n)),
        "tree_combined": (np.linspace(0.4, 1.2, n), np.linspace(0.1, 0.5, n)),
        "str_covar_compression_gain": (np.linspace(0.3, 0.9, n), np.linspace(0.0, 0.4, n)),
    }
    ana = analyze_task1c_orthogonality_and_synergy(ds, scores, n_bootstrap=50, seed=7)
    assert "tree_repair_bits_per_node" in ana["orthogonality"]
    assert "mfe_zscore+tree_repair_bits_per_node" in ana["synergy"]
    assert "Cis-reg" in ana["per_structural_class"]
    assert "phage" in ana["per_structural_class"]


def test_cli_refuses_held_out_without_guards() -> None:
    script_path = REPO_ROOT / "scripts" / "run_h1_benchmark.py"
    spec = importlib.util.spec_from_file_location("run_h1_benchmark_mod", script_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["run_h1_benchmark_mod"] = mod
    spec.loader.exec_module(mod)

    with pytest.raises(PermissionError):
        mod.run_benchmark(split="held_out", allow_held_out=False)

    with pytest.raises(PermissionError):
        mod.run_benchmark(split="held_out", allow_held_out=True, locked_config_path=None)
