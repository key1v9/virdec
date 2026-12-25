"""Rigorous unit and smoke tests for string & approximate edit grammar decompilers."""

from __future__ import annotations

import math
import random
import time

import numpy as np

from virdec.benchmark.dataset import BenchmarkDataset, load_split
from virdec.grammars.edit_grammar import (
    bounded_rna_edit_alignment,
    collapsed_structural_skeleton,
    edit_grammar_similarity_matrix,
    induce_edit_grammar,
    score_sequence_ensemble_edit_mdl,
    token_dist,
)
from virdec.grammars.repair import (
    exact_pairwise_repair_ncd,
    induce_repair_grammar,
    pairwise_repair_mdl_similarity,
    repair_rule_similarity_matrix,
)
from virdec.grammars.sequitur import (
    induce_sequitur_grammar,
    kt_universal_code_bits,
    sequitur_bits_per_symbol,
)
from virdec.grammars.string_decompiler import (
    covar_repair_decompiler,
    edit_grammar_decompiler,
    joint_multiscale_grammar_decompiler,
    raw_repair_decompiler,
    raw_sequitur_decompiler,
    score_decoy_grammar_mdl,
    shape_repair_decompiler,
    struct_repair_decompiler,
)
from virdec.representations.tokens import covariation_rle_tokens

# ----------------------------------------------------------- 1. Lossless round-trip & invariants


def test_sequitur_lossless_and_invariants_edge_cases() -> None:
    corpus = [
        list("aaaaaaaa"),
        list("abababababab"),
        list("abcabcabcabc"),
        list("x"),
        [],
        list("aaabbbcccdddaaabbbcccddd"),
        list("GCAUGCAUGCAUGCAU"),
    ]
    g = induce_sequitur_grammar(corpus)
    assert g.decompress() == corpus
    inv = g.verify_invariants()
    assert inv["ok"], f"Sequitur invariants violated: {inv}"
    assert g.n_rules > 0
    assert g.bits_per_symbol > 0.0
    assert math.isfinite(g.grammar_mdl_bits)


def test_sequitur_random_multi_sequence_roundtrip_and_boundaries() -> None:
    rng = random.Random(42)
    alphabet = ["A", "C", "G", "U"]
    corpus = [
        [rng.choice(alphabet) for _ in range(rng.randint(0, 60))]
        for _ in range(40)
    ]
    # Add identical repeated motifs across sequences to exercise cross-sequence rules
    motif = list("GCGCAAAGCGC")
    corpus[5] = motif + corpus[5] + motif
    corpus[12] = motif + list("UUU") + motif

    g = induce_sequitur_grammar(corpus)
    assert g.decompress() == corpus
    inv = g.verify_invariants()
    assert inv["ok"], f"Sequitur invariants violated on random corpus: {inv}"
    assert inv["boundary_violations"] == 0

    stats = sequitur_bits_per_symbol(["".join(s) for s in corpus if s])
    # On short random 4-letter DNA, Sequitur expands slightly (>2.0 bits/nt, cf. Cherniavsky & Ladner 2004)
    assert stats["bits_per_symbol"] > 1.5
    assert stats["bits_per_symbol"] < 4.5


def test_repair_lossless_roundtrip_and_boundary_integrity() -> None:
    corpus = [
        ["S3", "H2", "s3", "E1", "S3", "H2", "s3"],
        ["S3", "H2", "s3", "S3", "H2", "s3"],
        ["A", "A", "A", "A", "A", "A", "A", "A", "A"],
        [],
        ["E4"],
        ["S2", "B1", "S3", "H2", "s3", "s2"] * 4,
    ]
    g = induce_repair_grammar(corpus, min_count=2, use_mdl=True)
    assert g.decompress() == corpus
    assert g.n_rules > 0

    # Verify no rule contains negative sentinel or crosses boundaries
    for rule in g.rules.values():
        assert all(t >= 0 for t in rule.rhs)
        assert all(t >= 0 for t in rule.expanded_tokens)
        assert rule.expanded_len == len(rule.expanded_tokens)
        assert rule.depth >= 1

    # Verify parse_sequence reproduces lossless expansion for every sequence
    for orig in corpus:
        parsed = g.parse_sequence(orig)
        expanded: list[str] = []
        for sym in parsed:
            if sym < g.vocab_size:
                expanded.append(g.vocab[sym])
            else:
                expanded.extend(g.vocab[t] for t in g.rules[sym].expanded_tokens)
        assert expanded == orig


# ----------------------------------------------------------- 2. Exact MDL monotonicity


def test_repair_strict_mdl_monotonic_improvement() -> None:
    rng = random.Random(123)
    motifs = [
        ["S3", "H2", "s3"],
        ["S2", "I1", "S2", "H1", "s2", "I1", "s2"],
        ["S4", "M1", "S2", "H2", "s2", "S2", "H2", "s2", "s4"],
    ]
    corpus = []
    for _ in range(50):
        seq: list[str] = ["E1"]
        for _ in range(4):
            seq.extend(rng.choice(motifs))
            seq.append("E1")
        corpus.append(seq)

    g = induce_repair_grammar(corpus, min_count=2, use_mdl=True)
    assert g.decompress() == corpus
    assert g.n_rules >= 3

    # Every minted rule must strictly decrease exact KT MDL (mdl_bits_saved > 0)
    for rid in g.rule_order:
        rule = g.rules[rid]
        assert rule.mdl_bits_saved > 0.0, f"Rule {rid} did not improve MDL: {rule}"

    # Global MDL strictly improves and incremental KT tracking matches exact KT formula!
    assert g.grammar_mdl_bits < g.raw_mdl_bits
    assert g.compression_gain > 0.0
    inc_bits = g.metadata["incremental_mdl_bits"]
    assert abs(inc_bits - g.grammar_mdl_bits) < 1e-6
    recomputed = kt_universal_code_bits(g.symbol_counts, g.vocab_size + g.n_rules)
    assert abs(recomputed - g.grammar_mdl_bits) < 1e-6


def test_pairwise_repair_mdl_properties() -> None:
    a = ["S3", "H2", "s3", "E1", "S4", "H1", "s4"] * 4
    b = ["S3", "H2", "s3", "E1", "S4", "H1", "s4"] * 4
    c = ["M3", "B2", "I3", "E4", "M2", "B1", "I2"] * 4

    assert exact_pairwise_repair_ncd(a, b) > 0.65
    assert exact_pairwise_repair_ncd(a, c) < exact_pairwise_repair_ncd(a, b)

    corpus = [a, b, c, a]
    g = induce_repair_grammar(corpus, min_count=2, use_mdl=True)
    ens = [[(seq, 1.0)] for seq in corpus]
    sim = pairwise_repair_mdl_similarity(g, ens)
    assert sim.shape == (4, 4)
    assert sim.dtype == np.float32
    assert np.allclose(sim, sim.T, atol=1e-6)
    assert np.allclose(np.diag(sim), 1.0, atol=1e-6)
    assert sim[0, 1] > 0.99
    assert sim[0, 2] < 0.1


# ----------------------------------------------------------- 3. Edit-Grammar (G4) tests


def test_token_dist_and_bounded_alignment() -> None:
    assert token_dist("S3", "S3") == 0.0
    assert token_dist("S3", "S4") == 0.5
    assert token_dist("H2", "H3") == 0.5
    assert token_dist("SW3", "SO3") == 0.5
    assert token_dist("HR2", "HY2") == 0.5
    assert math.isinf(token_dist("H2", "S2"))
    assert math.isinf(token_dist("S3", "s3"))
    assert math.isinf(token_dist("S1", "S5"))

    # Adjacent stem-length bin shift
    al1 = bounded_rna_edit_alignment(("S3", "H2", "s3"), ("S4", "H2", "s4"), max_cost=2.0)
    assert al1 is not None
    cost1, ops1 = al1
    assert abs(cost1 - 1.0) < 1e-9
    assert len(ops1) == 2

    # 1-token bulge insertion splitting stem S5 -> S3 B1 S2
    al2 = bounded_rna_edit_alignment(
        ("S5", "H2", "s5"), ("S3", "B1", "S2", "H2", "s5"), max_cost=2.0
    )
    assert al2 is not None
    cost2, ops2 = al2
    assert abs(cost2 - 1.0) < 1e-9
    assert len(ops2) == 1
    assert ops2[0].op == "split"

    # Collapsed skeletons match cleanly
    assert collapsed_structural_skeleton(("S3", "H2", "s3")) == "SHs"
    assert collapsed_structural_skeleton(("S4", "H2", "s4")) == "SHs"
    assert collapsed_structural_skeleton(("S3", "B1", "S2", "H2", "s5")) == "SHs"


def test_edit_grammar_merges_stem_bin_shift_and_beats_exact_repair() -> None:
    # Family A homologs differ by +-1 stem-length bin (S3 H2 s3 vs S4 H2 s4)
    # Family B background sequences provide a realistic corpus vocabulary
    seq_a1 = ["S3", "H2", "s3", "E1", "S3", "H2", "s3", "E1", "S3", "H2", "s3"]
    seq_a2 = ["S4", "H2", "s4", "E1", "S4", "H2", "s4", "E1", "S4", "H2", "s4"]
    bg1 = ["S1", "M2", "S2", "H1", "s2", "S2", "H1", "s2", "s1"] * 2
    bg2 = ["S2", "I2", "S1", "H3", "s1", "I2", "s2"] * 2
    bg3 = ["S5", "H4", "s5", "E3", "S5", "H4", "s5"]
    corpus = [seq_a1, seq_a2, bg1, bg2, bg3]
    ensembles = [[(s, 1.0)] for s in corpus]

    # Exact Re-Pair treats S3 H2 s3 and S4 H2 s4 as disjoint rules
    g_exact = induce_repair_grammar(corpus, min_count=2, use_mdl=True)
    sim_exact = repair_rule_similarity_matrix(
        g_exact, ensembles, include_terminals=False
    )

    # Approximate Edit Grammar merges S3 H2 s3 & S4 H2 s4 into one MDL template!
    eg = induce_edit_grammar(corpus, max_edit_cost=2.0)
    assert eg.n_merged_variants >= 1
    assert eg.total_merge_mdl_saved > 0.0

    # Verify (S3, H2, s3) and (S4, H2, s4) share a template!
    tids_1 = {tid for tid, _, _ in eg.variant_to_templates.get(("S3", "H2", "s3"), [])}
    tids_2 = {tid for tid, _, _ in eg.variant_to_templates.get(("S4", "H2", "s4"), [])}
    assert tids_1 & tids_2, "Expected S3 H2 s3 and S4 H2 s4 to merge into a shared edit template"

    sim_edit = edit_grammar_similarity_matrix(eg, ensembles, include_stage1_rules=False)
    assert sim_edit[0, 1] > sim_exact[0, 1] + 0.15
    assert sim_edit[0, 1] > sim_edit[0, 2]
    assert sim_edit[0, 1] > sim_edit[0, 3]


def test_edit_grammar_merges_bulge_insertion_and_beats_exact_repair() -> None:
    # Two homologous viral stem-loops differing by a 1-token bulge insertion:
    # S5 H2 s5 vs S3 B1 S2 H2 s5 (each occurring once in its sequence, like real viral RNAs)
    seq_b1 = ["E1", "S5", "H2", "s5", "E2", "S2", "H1", "s2", "E1"]
    seq_b2 = ["E2", "S3", "B1", "S2", "H2", "s5", "E1", "S3", "H1", "s3", "E2"]
    bg1 = ["S1", "M2", "S2", "H4", "s2", "S2", "H4", "s2", "s1"] * 2
    bg2 = ["S2", "I2", "S1", "H3", "s1", "I2", "s2"] * 2
    bg3 = ["S4", "M1", "S1", "H3", "s1", "S1", "H3", "s1", "s4"] * 2
    corpus = [seq_b1, seq_b2, bg1, bg2, bg3]
    ensembles = [[(s, 1.0)] for s in corpus]

    g_exact = induce_repair_grammar(corpus, min_count=2, use_mdl=True)
    sim_exact = repair_rule_similarity_matrix(
        g_exact, ensembles, include_terminals=False
    )

    eg = induce_edit_grammar(corpus, max_edit_cost=2.0)
    tids_1 = {tid for tid, _, _ in eg.variant_to_templates.get(("S5", "H2", "s5"), [])}
    tids_2 = {
        tid for tid, _, _ in eg.variant_to_templates.get(("S3", "B1", "S2", "H2", "s5"), [])
    }
    assert tids_1 & tids_2, (
        "Expected S5 H2 s5 and S3 B1 S2 H2 s5 to merge into a shared edit template"
    )

    sim_edit = edit_grammar_similarity_matrix(eg, ensembles, include_stage1_rules=False)
    assert sim_edit[0, 1] > sim_exact[0, 1] + 0.15
    assert sim_edit[0, 1] > sim_edit[0, 2]
    assert sim_edit[0, 1] > sim_edit[0, 3]
    assert sim_edit[0, 1] > sim_edit[0, 4]


# ----------------------------------------------------------- 4. Covariation invariance (G5)


def test_covariation_repair_invariance_zero_stem_identity() -> None:
    # Two tandem hairpins with 0% stem sequence identity:
    # seq1 stems: GGGG/CCCC (100% GC), loop AAA
    # seq2 stems: AAAA/UUUU (100% AU), loop AAA
    unit1 = "GGGGAAACCCC"
    unit2 = "AAAAAAAUUUU"
    db_unit = "((((...))))"

    # Verify 0% stem identity between unit1 and unit2
    stem_positions = [0, 1, 2, 3, 7, 8, 9, 10]
    assert all(unit1[p] != unit2[p] for p in stem_positions)

    seq1 = unit1 * 4
    seq2 = unit2 * 4
    db = db_unit * 4

    toks1 = covariation_rle_tokens(seq1, db)
    toks2 = covariation_rle_tokens(seq2, db)
    assert toks1 == toks2

    # Induce Re-Pair on covariation tokens -> identical rules and similarity == 1.0
    bg_seq = "GCAUGCAUGCAUGCAUGCAU"
    bg_db = "...................."
    toks_bg = covariation_rle_tokens(bg_seq, bg_db)

    g_cov = induce_repair_grammar([toks1, toks2, toks_bg], min_count=2, use_mdl=True)
    assert g_cov.n_rules > 0
    assert g_cov.compressed_sequences[0] == g_cov.compressed_sequences[1]

    ens_cov = [[(toks1, 1.0)], [(toks2, 1.0)], [(toks_bg, 1.0)]]
    sim_cov = repair_rule_similarity_matrix(g_cov, ens_cov)
    assert abs(float(sim_cov[0, 1]) - 1.0) < 1e-6
    assert sim_cov[0, 1] > sim_cov[0, 2] + 0.5

    # Contrast with raw nucleotide Re-Pair: near-zero similarity between 0%-stem-identity homologs
    g_raw = induce_repair_grammar([list(seq1), list(seq2), list(bg_seq)], min_count=2, use_mdl=True)
    sim_raw = repair_rule_similarity_matrix(
        g_raw,
        [[(list(seq1), 1.0)], [(list(seq2), 1.0)], [(list(bg_seq), 1.0)]],
        include_terminals=False,
    )
    assert sim_cov[0, 1] > sim_raw[0, 1] + 0.5


# ----------------------------------------------------------- 5. Dev subset smoke test


def test_dev_subset_all_decompilers_smoke_and_speed() -> None:
    """Smoke test on a 40-sequence subset of locked `dev` (NEVER touches `held_out`)."""
    ds_full = load_split("dev", compute_pairs=False)
    folds_full = ds_full.load_folds()

    # Select first 40 sequences across multiple dev families
    sub_seqs = ds_full.sequences[:40]
    sub_decoys = ds_full.decoys[:40]
    sub_fams = {rec.rfam_acc: ds_full.families[rec.rfam_acc] for rec in sub_seqs}
    sub_ds = BenchmarkDataset(
        split="dev",
        split_sha256=ds_full.split_sha256,
        families=sub_fams,
        sequences=sub_seqs,
        decoys=sub_decoys,
        within_family_pid={},
        blastn_bitscore={},
        fremin_report={},
        cache_dir=ds_full.cache_dir,
    )
    sub_folds = {rec.seq_id: folds_full[rec.seq_id] for rec in sub_seqs}

    t0 = time.perf_counter()
    results = [
        raw_sequitur_decompiler(sub_ds),
        raw_repair_decompiler(sub_ds),
        struct_repair_decompiler(sub_ds, sub_folds, use_boltzmann=False),
        struct_repair_decompiler(sub_ds, sub_folds, use_boltzmann=True),
        struct_repair_decompiler(
            sub_ds, sub_folds, use_boltzmann=True, similarity_mode="pairwise_mdl"
        ),
        shape_repair_decompiler(sub_ds, sub_folds, levels=(1, 3), use_boltzmann=True),
        covar_repair_decompiler(sub_ds, sub_folds, use_boltzmann=True),
        edit_grammar_decompiler(sub_ds, sub_folds, stream="structural", use_boltzmann=True),
        edit_grammar_decompiler(sub_ds, sub_folds, stream="covariation", use_boltzmann=True),
        joint_multiscale_grammar_decompiler(sub_ds, sub_folds, use_boltzmann=True),
    ]
    elapsed = time.perf_counter() - t0
    assert elapsed < 30.0, f"Dev-40 smoke suite too slow: {elapsed:.2f}s"

    n = len(sub_seqs)
    for res in results:
        sim = res.similarity_matrix
        assert sim.shape == (n, n), res.method_name
        assert sim.dtype == np.float32, res.method_name
        assert np.all(np.isfinite(sim)), res.method_name
        assert np.allclose(sim, sim.T, atol=1e-6), res.method_name
        assert np.allclose(np.diag(sim), 1.0, atol=1e-6), res.method_name
        assert res.bits_per_symbol >= 0.0
        assert math.isfinite(res.bits_per_symbol)

    # Task 1C per-sequence decoy scoring smoke check (structural & edit modes)
    dec_scores_s = score_decoy_grammar_mdl(sub_seqs[:10], sub_folds, mode="structural")
    dec_scores_e = score_decoy_grammar_mdl(sub_seqs[:10], sub_folds, mode="edit")
    for scores_dict in (dec_scores_s, dec_scores_e):
        for key, arr in scores_dict.items():
            assert arr.shape == (10,), key
            assert np.all(np.isfinite(arr)), key

    # Standalone ensemble edit MDL check on a single sequence
    ens_toks = [
        ["S3", "H2", "s3"],
        ["S3", "H2", "s3"],
        ["S4", "H2", "s4"],
        ["S3", "H2", "s3"],
    ]
    sc = score_sequence_ensemble_edit_mdl(ens_toks)
    assert sc["compression_gain"] >= 0.0
    assert sc["edit_mdl_gain"] >= sc["compression_gain"] - 1e-9
