from __future__ import annotations

import math

import numpy as np
import pytest

from virdec.benchmark.dataset import load_split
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
    binarize_lcrs,
    build_tree_dag,
    collapse_minor_bulges,
    consolidate_tree_rules,
    expand_tree,
    induce_tree_repair,
    rna_tree_to_ordered,
    unbinarize_lcrs,
)
from virdec.representations.folding import FoldFeatures, fold_sequence
from virdec.representations.tree import build_rna_tree


def _make_synthetic_fold(seq_id: str, sequence: str, dot_bracket: str) -> FoldFeatures:
    """Create a deterministic single-conformation FoldFeatures for controlled invariance tests."""
    n = len(sequence)
    return FoldFeatures(
        seq_id=seq_id,
        sequence=sequence,
        length=n,
        mfe_structure=dot_bracket,
        mfe_energy=-10.0,
        ensemble_energy=-10.2,
        mfe_prob=0.85,
        ensemble_diversity=0.5,
        p_left=[0.0] * n,
        p_right=[0.0] * n,
        p_unpaired=[1.0] * n,
        bpp_entropy=0.1,
        sparse_bpp=[],
        boltzmann_structures=[dot_bracket] * 20,
        mfe_shape_l5="[]",
        mfe_shape_l3="[]",
        mfe_shape_l1="[]",
        boltzmann_shapes_l5=[("[]", 1.0)],
        boltzmann_shapes_l3=[("[]", 1.0)],
        boltzmann_shapes_l1=[("[]", 1.0)],
    )


# ------------------------------------------------ LC-RS binarization & views


COMPLEX_STRUCTS: list[tuple[str, str]] = [
    # Empty / unpaired
    (".....", "AUGCA"),
    # Simple hairpin
    ("(((....)))", "GGGAUAACCC"),
    # Left bulge + right bulge nested inside stems
    ("(((..((((((...)))..))))))", "GGGAA" + "CCCUUUGGG" + "AAUUU" + "CCCAAA"[:0] + "UUCCC"[:0]),
    # Internal loop wrapping a 3-way cloverleaf multiloop
    (
        "((((..(((...(((...)))..(((....)))..(((...)))...)))..))))",
        "GGGGAA"
        + "CCCAAA"
        + "GGGUUUCCC"
        + "AA"
        + "CCCUUUUGGG"
        + "AA"
        + "AAAUUUUUU"
        + "AAA"
        + "GGG"
        + "AA"
        + "CCCC",
    ),
    # 4-way multiloop with left bulge, right bulge, internal loop, and tandem exterior stem
    (
        "(((..(((...)))..(((..(((...))))))..((((((...)))..)))..(((..(((...)))..)))..)))..((((....))))",
        "A" * 92,
    ),
]


def test_lcrs_binarization_lossless_round_trip() -> None:
    structs = [
        ".....",
        "(((....)))",
        "(((..(((...))))))",
        "((((((...)))..)))",
        "(((..(((...)))..)))",
        "((((..(((...)))..(((....)))..(((...)))..))))",
        "(((..(((...)))..(((..(((...))))))..((((((...)))..)))..(((..(((...)))..)))..)))..((((....))))",
    ]
    for view in ("coarse", "topo", "covar", "bulge_collapsed"):
        for db in structs:
            seq = "G" * len(db)
            rna_tree = build_rna_tree(db, seq)
            otree = rna_tree_to_ordered(rna_tree, view=view)
            btree = binarize_lcrs(otree)
            recovered = unbinarize_lcrs(btree)
            assert recovered == otree
            assert recovered.to_bracket_string() == otree.to_bracket_string()


def test_collapse_minor_bulges_merges_split_helix() -> None:
    # 3 bp outer stem + 1 nt left bulge + 3 bp inner stem -> merged 6 bp stem (len_bin=3)
    bulged = build_rna_tree("(((.(((....))))))")
    unbulged = build_rna_tree("((((((....))))))")
    assert rna_tree_to_ordered(bulged, view="topo") != rna_tree_to_ordered(unbulged, view="topo")
    collapsed = collapse_minor_bulges(bulged, max_bulge_len=2)
    assert collapsed.to_bracket_string() == unbulged.to_bracket_string()
    assert rna_tree_to_ordered(bulged, view="bulge_collapsed") == rna_tree_to_ordered(
        unbulged, view="topo"
    )


# --------------------------------------- Exact lossless DAG & TreeRePair tests


def test_tree_dag_lossless_round_trip_and_recurring_rules() -> None:
    dbs = [
        "((((..(((...)))..(((....)))..(((...)))..))))",
        "((((..(((...)))..(((....)))..(((...)))..))))",
        "((((..(((...)))..(((...)))..(((...)))..))))",
        "(((..(((...))))))..(((..(((...))))))",
        ".....",
    ]
    trees = [rna_tree_to_ordered(build_rna_tree(db), view="topo") for db in dbs]
    dag = build_tree_dag(trees, view="topo")

    for i, orig in enumerate(trees):
        assert dag.expand_tree(i) == orig

    recurring = dag.recurring_rules(min_count=2, min_nodes=2)
    assert len(recurring) > 0
    for rule in recurring:
        assert rule.count >= 2
        assert rule.node_count >= 2
        assert rule.mdl_savings >= 0.0


@pytest.mark.parametrize("deduplicate", [True, False])
@pytest.mark.parametrize("view", ["coarse", "topo", "covar", "bulge_collapsed"])
def test_tree_repair_lossless_expansion_and_monotonic_mdl(
    deduplicate: bool,
    view: str,
) -> None:
    # Include cloverleafs, tandem hairpins (testing self-chaining A==B sibling chains!),
    # bulges, internal loops, and empty trees
    dbs = [
        "((((..(((...)))..(((....)))..(((...)))..))))",
        "((((..(((...)))..(((....)))..(((...)))..))))",
        "((((..(((...)))..(((....)))..(((...)))..))))",
        "(((...)))..(((...)))..(((...)))..(((...)))..(((...)))",
        "(((...)))..(((...)))..(((...)))..(((...)))..(((...)))",
        "(((..(((...))))))..((((((...)))..)))",
        "(((..(((...))))))..((((((...)))..)))",
        "(((..(((...)))..)))",
        "(((..(((...)))..)))",
        ".....",
    ]
    trees = [
        rna_tree_to_ordered(build_rna_tree(db, "G" * len(db)), view=view)
        for db in dbs
    ]
    grammar = induce_tree_repair(
        trees,
        view=view,
        max_rank=4,
        min_freq=2,
        max_rules=256,
        deduplicate=deduplicate,
    )

    # 1) Must induce rules with strictly negative delta_dl & monotonically decreasing DL trace
    assert grammar.n_rules > 0
    assert grammar.final_dl < grammar.initial_dl
    assert grammar.final_nodes < grammar.initial_nodes
    for rule in grammar.rules:
        assert rule.delta_dl < 0.0
        assert rule.mdl_savings > 0.0
        assert 0 <= rule.rank <= 4
        assert rule.expanded_nodes >= 2
    for prev_dl, next_dl in zip(grammar.dl_trace, grammar.dl_trace[1:]):
        assert next_dl < prev_dl

    # 2) Exact 100% lossless round-trip expansion for EVERY input tree
    for idx, orig in enumerate(trees):
        reconstructed = expand_tree(grammar, idx)
        assert reconstructed == orig
        assert reconstructed.to_bracket_string() == orig.to_bracket_string()

    # 3) Every expanded rule pattern must be valid OrderedTreeNode
    for rule in grammar.rules:
        pat = grammar.expand_rule_pattern(rule.sym)
        assert isinstance(pat, OrderedTreeNode)
        assert pat.size() >= 2


def test_consolidate_tree_rules_merges_bin_shift_variants() -> None:
    # Two sets of stems differing by +/-1 stem bin (len_bin 2 vs 3) wrapping identical hairpins
    dbs = [
        "(((....)))..(((....)))..(((....)))",  # STEM:2(HAIRPIN:2) x3
        "(((....)))..(((....)))..(((....)))",
        "(((....)))..(((....)))..(((....)))",
        "(((((....)))))..(((((....)))))..(((((....)))))",  # STEM:3(HAIRPIN:2) x3
        "(((((....)))))..(((((....)))))..(((((....)))))",
        "(((((....)))))..(((((....)))))..(((((....)))))",
    ]
    trees = [rna_tree_to_ordered(build_rna_tree(db), view="topo") for db in dbs]
    grammar = induce_tree_repair(trees, view="topo", min_freq=2, max_rules=64)
    assert grammar.n_rules >= 2

    motif_classes, sym_to_class = consolidate_tree_rules(
        grammar,
        max_bin_diff=1,
        max_edit_cost=2.0,
    )
    assert len(sym_to_class) == grammar.n_rules
    # At least one motif class should consolidate > 1 distinct +/-1-shifted rules
    assert any(len(mc.member_syms) >= 2 for mc in motif_classes)
    for mc in motif_classes:
        assert mc.prototype_sym in mc.member_syms
        assert mc.member_edit_costs[mc.prototype_sym] == 0.0


# --------------------------------- Twilight-zone 0%-identity structural invariance


def test_twilight_zero_identity_structural_invariance() -> None:
    # Classic cloverleaf 3-way multiloop structure (44 nt)
    clover_db = "((((..(((...)))..(((....)))..(((...)))..))))"
    # Construct two sequences with 0% primary sequence identity (every position differs!)
    # while preserving 100% canonical Watson-Crick pairing and purine/pyrimidine loop classes
    # Positions:
    #  0-3:   outer stem 5' (4 bp)      paired with 43-40
    #  4-5:   multiloop unpaired (2)
    #  6-8:   arm1 5' (3 bp)            paired with 14-12
    #  9-11:  arm1 hairpin (3)
    #  15-16: multiloop unpaired (2)
    #  17-19: arm2 5' (3 bp)            paired with 26-24
    #  20-23: arm2 hairpin (4)
    #  27-28: multiloop unpaired (2)
    #  29-31: arm3 5' (3 bp)            paired with 37-35
    #  32-34: arm3 hairpin (3)
    #  38-39: multiloop unpaired (2)
    seq_clover_a = (
        "ACGU" + "AA" + "ACG" + "AAA" + "CGU" + "CC" + "GCA" + "AAGG" + "UGC" + "UU" + "AUC" + "GGG" + "GAU" + "AA" + "ACGU"
    )
    seq_clover_b = (
        "UGCA" + "GG" + "UGC" + "GGG" + "GCA" + "UU" + "CGU" + "GGAA" + "ACG" + "CC" + "UAG" + "AAA" + "CUA" + "GG" + "UGCA"
    )
    assert len(seq_clover_a) == len(clover_db) == len(seq_clover_b)
    # Verify strictly 0% primary sequence identity!
    pid = sum(a == b for a, b in zip(seq_clover_a, seq_clover_b)) / float(len(clover_db))
    assert pid == 0.0

    # A third cloverleaf with slight +/-1 stem length drift (5 bp outer stem instead of 4 bp)
    clover_drift_db = "(((((..(((...)))..(((....)))..(((...)))..)))))"
    seq_clover_c = (
        "GUGCA" + "GG" + "UGC" + "GGG" + "GCA" + "UU" + "CGU" + "GGAA" + "ACG" + "CC" + "UAG" + "AAA" + "CUA" + "GG" + "UGCAC"
    )
    assert len(seq_clover_c) == len(clover_drift_db)

    # Structurally distinct RNAs: single long hairpins & internal-loop rod (no multiloop!)
    hp_db = "((((((((((......))))))))))"
    seq_hp_1 = "GCGCGCGCGCAAAAAA" + "GCGCGCGCGC"
    seq_hp_2 = "AUAUAUAUAUGGGGGG" + "UAUAUAUAUA"
    rod_db = "((((..((((..(((....)))..))))..))))"
    seq_rod = "GGGGAA" + "CCCCAA" + "GGGAAAA" + "CCCAA" + "GGGGAA" + "CCCC"
    assert len(seq_rod) == len(rod_db)

    # Duplicate background slightly so TreeRePair has frequency >= 2 for both structural classes
    folds = [
        _make_synthetic_fold("clover_a", seq_clover_a, clover_db),
        _make_synthetic_fold("clover_b", seq_clover_b, clover_db),
        _make_synthetic_fold("clover_c", seq_clover_c, clover_drift_db),
        _make_synthetic_fold("hp_1", seq_hp_1, hp_db),
        _make_synthetic_fold("hp_2", seq_hp_2, hp_db),
        _make_synthetic_fold("rod_1", seq_rod, rod_db),
        _make_synthetic_fold("rod_2", seq_rod, rod_db),
    ]

    for sim_fn in (
        lambda fs: tree_dag_similarity(fs, view="topo", ensemble=True),
        lambda fs: tree_repair_similarity(fs, view="topo", ensemble=True),
        lambda fs: tree_repair_similarity(fs, view="covar", ensemble=True),
        lambda fs: tree_edit_grammar_similarity(fs, ensemble=True),
        lambda fs: tree_mdl_distance_similarity(fs, view="topo", ensemble=True),
    ):
        sim = sim_fn(folds)
        assert sim.shape == (len(folds), len(folds))
        assert sim.dtype == np.float32
        assert np.all(np.isfinite(sim))
        assert np.allclose(sim, sim.T, atol=1e-6)
        assert np.allclose(np.diag(sim), 1.0, atol=1e-6)
        # 0%-identity homologous cloverleafs must achieve high similarity (> 0.8)
        assert sim[0, 1] > 0.80
        # Cloverleaf vs single hairpin must have low similarity (< 0.25)
        assert sim[0, 3] < 0.25
        assert sim[1, 3] < 0.25
        # Cloverleaf vs unbranched internal-loop rod must be much lower than cloverleaf pair
        assert sim[0, 1] > sim[0, 5] + 0.40


# ----------------------------------------- Task 1C per-sequence independence


def test_tree_decoy_scores_strictly_per_sequence_and_finite() -> None:
    # Strongly canalized hairpin vs shuffled sequence
    f_strong = fold_sequence("GGGGCCCCUUUUGGGGCCCC", seq_id="strong", n_samples=20, seed=42)
    f_weak = fold_sequence("ACGUUGCAACGUUGCAACGU", seq_id="weak", n_samples=20, seed=42)

    # Scoring individually must equal scoring in a batch (zero cross-sequence leakage!)
    solo_strong = score_folds_tree_mdl([f_strong], view="topo")
    batch = score_folds_tree_mdl([f_strong, f_weak], view="topo")
    for key in solo_strong:
        assert math.isclose(float(solo_strong[key][0]), float(batch[key][0]), rel_tol=1e-6, abs_tol=1e-6)
        assert np.all(np.isfinite(batch[key]))

    rs, ds = tree_decoy_scores([f_strong, f_weak], [f_weak, f_strong], view="topo")
    assert rs.shape == (2,)
    assert ds.shape == (2,)
    assert rs.dtype == np.float32
    assert ds.dtype == np.float32
    assert math.isclose(float(rs[0]), float(ds[1]), rel_tol=1e-6, abs_tol=1e-6)


# -------------------------------------------------- Fast smoke test on dev subset


def test_dev_subset_smoke() -> None:
    ds = load_split("dev", compute_pairs=False)
    all_folds = ds.load_folds()
    # Select a small deterministic subset of 30 dev sequences across multiple families
    subset_ids = [rec.seq_id for rec in ds.sequences[:30]]
    subset_folds = [all_folds[sid] for sid in subset_ids]

    sim_dag = tree_dag_similarity(subset_folds, view="topo", ensemble=True)
    sim_rep = tree_repair_similarity(subset_folds, view="topo", ensemble=True)
    sim_edit = tree_edit_grammar_similarity(subset_folds, ensemble=True)
    sim_ncd = tree_mdl_distance_similarity(subset_folds, view="topo", ensemble=True)

    for sim in (sim_dag, sim_rep, sim_edit, sim_ncd):
        assert sim.shape == (30, 30)
        assert sim.dtype == np.float32
        assert np.all(np.isfinite(sim))
        assert np.all(sim >= 0.0) and np.all(sim <= 1.0 + 1e-6)
        assert np.allclose(sim, sim.T, atol=1e-6)
        assert np.allclose(np.diag(sim), 1.0, atol=1e-6)

    # Also smoke-test dict input with seq_ids
    sim_from_dict = tree_dag_similarity(all_folds, view="coarse", ensemble=False, seq_ids=subset_ids)
    assert sim_from_dict.shape == (30, 30)
    assert np.all(np.isfinite(sim_from_dict))
