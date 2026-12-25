from __future__ import annotations

import math
from pathlib import Path

import pytest

from virdec.representations import (
    abstract_shape,
    all_shapes,
    build_rna_tree,
    covariation_rle_tokens,
    covariation_tokens,
    fold_sequence,
    fold_sequences,
    load_fold_cache,
    pair_class,
    parse_dot_bracket,
    purine_pyrimidine,
    save_fold_cache,
    structural_context,
    structural_tokens,
)

# --------------------------------------------------------------- RNAshapes tests


@pytest.mark.parametrize(
    ("dot_bracket", "expected_l5", "expected_l3", "expected_l1"),
    [
        # Empty & all-unpaired
        ("", "", "", ""),
        (".......", "_", "_", "_"),
        # Simple hairpin (with & without exterior flanking bases)
        ("(((...)))", "[]", "[]", "[]"),
        ("..(((...)))..", "[]", "[]", "_[]_"),
        # Tandem hairpins
        ("(((...)))..(((...)))", "[][]", "[][]", "[]_[]"),
        ("(((...)))(((...)))", "[][]", "[][]", "[][]"),
        # Left bulge & right bulge: L5 collapses, L3 nests, L1 preserves bulge '_'
        ("(((..(((...))))))", "[]", "[[]]", "[_[]]"),
        ("((((((...)))..)))", "[]", "[[]]", "[[]_]"),
        # Internal loop: L5 collapses, L3 nests, L1 preserves both '_'
        ("(((..(((...)))..)))", "[]", "[[]]", "[_[]_]"),
        ("..((..((...))..))..", "[]", "[[]]", "_[_[]_]_"),
        # Multiloop (2 stems)
        ("(((..(((...))).(((...)))..)))", "[[][]]", "[[][]]", "[_[]_[]_]"),
        ("((((((...)))(((...))))))", "[[][]]", "[[][]]", "[[][]]"),
        # Outer stem -> internal loop -> inner stem -> multiloop (2 stems)
        ("((..((..(((...)))..(((...)))..))..))", "[[][]]", "[[[][]]]", "[_[_[]_[]_]_]"),
        # Classic tRNA cloverleaf (3 stems inside a multiloop)
        (
            "((((...(((...)))..(((...)))..(((...)))...))))",
            "[[][][]]",
            "[[][][]]",
            "[_[]_[]_[]_]",
        ),
    ],
)
def test_abstract_shapes_giegerich_examples(
    dot_bracket: str,
    expected_l5: str,
    expected_l3: str,
    expected_l1: str,
) -> None:
    assert abstract_shape(dot_bracket, level=5) == expected_l5
    assert abstract_shape(dot_bracket, level=3) == expected_l3
    assert abstract_shape(dot_bracket, level=1) == expected_l1
    assert all_shapes(dot_bracket) == {5: expected_l5, 3: expected_l3, 1: expected_l1}


def test_abstract_shapes_level2_and_level4_distinctions() -> None:
    # Level 4 collapses bulges but retains internal loops
    left_bulge = "..(((..(((...)))))).."
    internal = "..(((..(((...)))..))).."
    multiloop = "..(((..(((...))).(((...)))..))).."

    assert abstract_shape(left_bulge, level=4) == "[]"
    assert abstract_shape(internal, level=4) == "[[]]"
    assert abstract_shape(multiloop, level=4) == "[[][]]"

    # Level 2 drops exterior/multiloop '_' but retains bulge/internal '_'
    assert abstract_shape(left_bulge, level=2) == "[_[]]"
    assert abstract_shape(internal, level=2) == "[_[]_]"
    assert abstract_shape(multiloop, level=2) == "[[][]]"


@pytest.mark.parametrize("bad_struct", ["((...)", "((...)))", "((.[..))", ")("])
def test_parse_dot_bracket_rejects_invalid(bad_struct: str) -> None:
    with pytest.raises(ValueError):
        parse_dot_bracket(bad_struct)


def test_abstract_shape_invalid_level() -> None:
    with pytest.raises(ValueError):
        abstract_shape("((...))", level=6)


# ------------------------------------------------------------------ Tokens tests


def test_structural_context_all_seven_states() -> None:
    # Exterior, outer stem, multiloop, left-bulge stem, internal-loop stem, hairpins
    db = "..((.((.((...)))).((..((...))..)).)).."
    ctx = structural_context(db)
    assert len(ctx) == len(db)
    # Check every symbol is present
    assert set(ctx) == {"E", "S", "s", "M", "B", "I", "H"}
    assert ctx[:2] == "EE"
    assert ctx[-2:] == "EE"
    assert ctx[2:4] == "SS"
    assert ctx[4] == "M"
    assert ctx[7] == "B"
    assert ctx[10:13] == "HHH"
    assert ctx[20:22] == "II"
    assert ctx[29:31] == "II"


def test_structural_tokens_balances_stems_across_bulge() -> None:
    # Outer 3-bp stem + inner 3-bp stem separated by 2-nt right bulge
    db = "((((((...)))..)))"
    toks = structural_tokens(db, split_helices=True)
    assert toks == ["S2", "S2", "H1", "s2", "B2", "s2"]
    # Without helix splitting, opening stems merge into a single 6-bp run (S3)
    toks_merged = structural_tokens(db, split_helices=False)
    assert toks_merged == ["S3", "H1", "s2", "B2", "s2"]


def test_covariation_tokens_invariant_to_compensatory_mutations() -> None:
    db = "..((((...)))).."
    # Two sequences with 0% stem sequence identity (every stem pair mutated AU<->GC<->CG<->UA)
    # and purine/pyrimidine-preserving loop mutations (A<->G, C<->U)
    seq_a = "AC" + "AUGC" + "AGA" + "GCAU" + "CU"
    seq_b = "GU" + "GCUA" + "GAG" + "UAGC" + "UC"

    tok_a = covariation_tokens(seq_a, db)
    tok_b = covariation_tokens(seq_b, db)
    assert tok_a == tok_b
    assert tok_a == [
        "ER", "EY",
        "SW", "SW", "SW", "SW",
        "HR", "HR", "HR",
        "sW", "sW", "sW", "sW",
        "EY", "EY",
    ]
    assert covariation_rle_tokens(seq_a, db) == covariation_rle_tokens(seq_b, db)
    assert covariation_rle_tokens(seq_a, db) == ["ER1", "EY1", "SW2", "HR1", "sW2", "EY2"]


def test_covariation_pair_classes_and_ambiguity() -> None:
    assert pair_class("A", "U") == "W"
    assert pair_class("A", "T") == "W"
    assert pair_class("G", "C") == "W"
    assert pair_class("G", "U") == "O"
    assert pair_class("U", "G") == "O"
    assert pair_class("A", "C") == "X"
    assert pair_class("N", "U") == "X"

    assert purine_pyrimidine("A") == "R"
    assert purine_pyrimidine("G") == "R"
    assert purine_pyrimidine("R") == "R"
    assert purine_pyrimidine("C") == "Y"
    assert purine_pyrimidine("T") == "Y"
    assert purine_pyrimidine("N") == "N"

    db = "(((...)))"
    seq = "GGA" + "ANu" + "CUC"  # (G,C)=W, (G,U)=O, (A,C)=X; hairpin A=R, N=N, u=Y
    assert covariation_tokens(seq, db) == ["SW", "SO", "SX", "HR", "HN", "HY", "sX", "sO", "sW"]


def test_covariation_tokens_length_mismatch() -> None:
    with pytest.raises(ValueError):
        covariation_tokens("AUGCA", "(..)")


# -------------------------------------------------------------------- Tree tests


def test_build_rna_tree_topologies_and_serialization() -> None:
    # Hairpin
    t_hp = build_rna_tree("(((....)))", "GGGAUAACCC")
    assert t_hp.to_bracket_string() == "ROOT(STEM:2(HAIRPIN:2))"
    assert t_hp.size() == 3
    assert t_hp.depth() == 2
    stem = t_hp.children[0]
    assert stem.gc_bin == "H"
    assert stem.wc_frac == 1.0
    assert stem.children[0].purine_frac == 0.75
    assert "STEM:2:H:W" in t_hp.to_bracket_string(include_seq_features=True)

    # Left vs right bulge ordering
    t_lb = build_rna_tree("(((..(((...))))))")
    t_rb = build_rna_tree("((((((...)))..)))")
    assert t_lb.to_bracket_string() == "ROOT(STEM:2(BULGE:L:2,STEM:2(HAIRPIN:1)))"
    assert t_rb.to_bracket_string() == "ROOT(STEM:2(STEM:2(HAIRPIN:1),BULGE:R:2))"

    # Internal loop
    t_int = build_rna_tree("(((..(((...)))...)))")
    assert t_int.to_bracket_string() == "ROOT(STEM:2(INTERNAL:2:2(STEM:2(HAIRPIN:1))))"

    # Cloverleaf multiloop (degree 3)
    t_trna = build_rna_tree("((((..(((...)))..(((....)))..(((...)))..))))")
    assert t_trna.to_bracket_string() == (
        "ROOT(STEM:2(MULTILOOP:3(STEM:2(HAIRPIN:1),STEM:2(HAIRPIN:2),STEM:2(HAIRPIN:1))))"
    )
    assert len(list(t_trna.iter_preorder())) == t_trna.size()
    assert len(list(t_trna.iter_postorder())) == t_trna.size()
    assert len(t_trna.subtree_signatures()) == t_trna.size()
    assert t_trna.to_dict()["kind"] == "ROOT"

    # Unpaired & empty
    assert build_rna_tree(".....").to_bracket_string() == "ROOT"
    assert build_rna_tree("").to_bracket_string() == "ROOT"


# ----------------------------------------------------------------- Folding tests


def test_fold_sequence_and_iupac_handling() -> None:
    seq = "GGGCCCUUUAAAGGGCCC"
    feat = fold_sequence(seq, seq_id="hp1", n_samples=15, seed=12345)
    assert feat.length == len(seq)
    assert len(feat.mfe_structure) == len(seq)
    assert feat.ensemble_energy <= feat.mfe_energy + 1e-3
    assert 0.0 <= feat.mfe_prob <= 1.0
    assert feat.ensemble_diversity >= 0.0
    assert len(feat.boltzmann_structures) == 15
    assert math.isclose(sum(p for _, p in feat.boltzmann_shapes_l5), 1.0, abs_tol=1e-4)
    for pl, pr, pu in zip(feat.p_left, feat.p_right, feat.p_unpaired):
        assert math.isclose(pl + pr + pu, 1.0, abs_tol=1e-3)

    # IUPAC ambiguity codes should fold cleanly without crashing
    iupac_feat = fold_sequence("GGGCCNRUAAAGGGCCC", seq_id="iupac1", n_samples=5, seed=12345)
    assert iupac_feat.length == 17
    assert len(iupac_feat.boltzmann_structures) == 5


def test_fold_sequences_multiprocessing_determinism_and_cache(tmp_path: Path) -> None:
    batch = [
        ("s1", "GGGCCCUUUAAAGGGCCC"),
        ("s2", "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCA"),
        ("s3", "CCCCAAAGGGGAAAACCCCUUUUGGGG"),
        ("s4", "AUCGAUCGAUCGAUCGAUCG"),
        ("s5", "GGGGAAAACCCCGGGGAAAACCCC"),
    ]
    res_single = fold_sequences(batch, n_samples=10, seed=20261224, n_workers=1)
    res_multi = fold_sequences(batch, n_samples=10, seed=20261224, n_workers=4)
    assert res_single == res_multi

    cache_file = tmp_path / "folds.json.gz"
    save_fold_cache(cache_file, res_single, metadata={"split": "unit"})
    loaded = load_fold_cache(cache_file, expected_metadata={"split": "unit"})
    assert loaded == res_single

    with pytest.raises(ValueError):
        load_fold_cache(cache_file, expected_metadata={"split": "wrong"})
