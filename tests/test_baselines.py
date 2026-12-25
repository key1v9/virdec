from __future__ import annotations

import hashlib
import math
import random
from pathlib import Path

import numpy as np
import pytest

from virdec.baselines import (
    blastn_bitscore_similarity,
    blastn_log1p_similarity,
    blastn_similarity,
    boltzmann_shape_similarity,
    compute_mfe_zscores,
    encode_ncd_strings,
    kmer_similarity,
    mfe_feature_similarity,
    ncd_decoy_scores,
    ncd_similarity,
    nspdk_ensemble_similarity,
    nspdk_graph_vector,
    nspdk_similarity,
    rna_to_graph,
    run_all_baselines,
    run_all_decoy_baselines,
    structural_kmer_similarity,
    top_boltzmann_structures,
)
from virdec.benchmark import (
    DEFAULT_CACHE_DIR,
    BenchmarkDataset,
    evaluate_decoy_detection,
    evaluate_similarity_matrix,
    load_split,
)
from virdec.representations import fold_sequences

# --------------------------------------------------------------- Helper checks


def _assert_valid_normalized_similarity(sim: np.ndarray, n: int) -> None:
    assert isinstance(sim, np.ndarray)
    assert sim.dtype == np.float32
    assert sim.shape == (n, n)
    assert np.all(np.isfinite(sim))
    assert np.allclose(sim, sim.T, atol=1e-6)
    assert np.allclose(np.diag(sim), 1.0, atol=1e-5)
    assert float(sim.min()) >= -1e-6
    assert float(sim.max()) <= 1.0 + 1e-6


# ------------------------------------------------------- Primary sequence tests


def test_kmer_similarity_invariants_and_ambiguity_filtering() -> None:
    seqs = [
        "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGAC",
        "GCGGAUUTAGCTCAGTTGGGAGAGCGCCAGAC",  # DNA T->U identical to seq 0
        "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA",  # poly-A disjoint from poly-C
        "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC",  # poly-C
        "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN",  # IUPAC N-run should not match other N-runs
        "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN",
    ]
    for ks in [4, 5, 6, (4, 5, 6)]:
        sim = kmer_similarity(seqs, ks=ks)
        _assert_valid_normalized_similarity(sim, len(seqs))
        assert math.isclose(float(sim[0, 1]), 1.0, abs_tol=1e-5)
        assert math.isclose(float(sim[2, 3]), 0.0, abs_tol=1e-6)
        # Ambiguous N-only sequences have zero canonical k-mer overlap off-diagonal
        assert math.isclose(float(sim[4, 5]), 0.0, abs_tol=1e-6)

    with pytest.raises(ValueError):
        kmer_similarity(seqs, ks=0)


# -------------------------------------------------------- Thermodynamic tests


def test_compute_mfe_zscores_negative_for_stable_hairpins_and_caching(tmp_path: Path) -> None:
    # Engineered ultra-stable 12-bp GC-rich viral-like stem-loop vs unstructured AC-repeat
    stable_hairpin = "GGGCGCGCGCGCUUCGGCGCGCGCGCCC"
    another_hairpin = "CCCGCGCGCGCGGAAAGCGCGCGCGGGG"
    unstructured = "ACACACACACACACACACACACACACAC"

    seqs = [stable_hairpin, another_hairpin, unstructured]
    ids = ["hp_1", "hp_2", "unstruct_1"]
    cache_file = tmp_path / "unit_zscores.json.gz"

    z_w1 = compute_mfe_zscores(
        seqs, ids, n_shuffles=40, seed=20261224, n_workers=1, cache_path=cache_file
    )
    z_w2 = compute_mfe_zscores(
        seqs, ids, n_shuffles=40, seed=20261224, n_workers=2, force_recompute=True
    )

    assert z_w1.shape == (3,)
    assert z_w1.dtype == np.float32
    assert np.allclose(z_w1, z_w2, atol=1e-6)
    assert cache_file.is_file()

    # Stable hairpins must have strongly negative MFE z-scores
    assert float(z_w1[0]) < -2.0
    assert float(z_w1[1]) < -2.0
    # Alternating AC homodinucleotide graph has identical shuffles -> z == 0.0
    assert abs(float(z_w1[2])) < 0.25

    # Incremental cache hit + append new sequence
    seqs_ext = [*seqs, "GGGGCCCCAAAAGGGGCCCC"]
    ids_ext = [*ids, "hp_3"]
    z_ext = compute_mfe_zscores(
        seqs_ext, ids_ext, n_shuffles=40, seed=20261224, n_workers=2, cache_path=cache_file
    )
    assert np.allclose(z_ext[:3], z_w1, atol=1e-6)
    assert float(z_ext[3]) < -1.0

    # Negated positive-class anomaly score flips sign cleanly
    pos_scores = compute_mfe_zscores(
        seqs, ids, n_shuffles=40, seed=20261224, cache_path=cache_file, negate=True
    )
    assert np.allclose(pos_scores, -z_w1, atol=1e-6)
    assert float(pos_scores[0]) > 2.0

    # Thermodynamic feature similarity (both RBF and cosine)
    folds = fold_sequences(list(zip(ids, seqs)), n_samples=10, n_workers=1)
    for metric in ("rbf", "cosine"):
        sim_th = mfe_feature_similarity(folds, z_w1, seq_ids=ids, metric=metric)
        _assert_valid_normalized_similarity(sim_th, 3)
        assert float(sim_th[0, 1]) > float(sim_th[0, 2])


# ---------------------------------------------------------------- NSPDK tests


def test_nspdk_exact_graph_isomorphism_invariance() -> None:
    # Complex multiloop + bulge + internal loop RNA graph
    db = "..((.((.((...)))).((..((...))..)).)).."
    seq = "AUGCGCAUGCAAAUUGCAUGCAUGAAAGCAUGCAUGCU"
    assert len(seq) == len(db)

    for mode in ("seq_struct", "struct_only", "covar_struct"):
        v_labels, edges = rna_to_graph(seq, db, mode=mode)
        idx_ref, val_ref = nspdk_graph_vector(v_labels, edges)
        assert idx_ref.size > 20
        assert math.isclose(float(np.linalg.norm(val_ref)), 1.0, abs_tol=1e-5)

        # Apply 5 random vertex index bijections pi and random edge-list shuffles
        rng = random.Random(1337)
        n = len(v_labels)
        for _ in range(5):
            perm = list(range(n))
            rng.shuffle(perm)
            inv_perm = [0] * n
            for old_i, new_i in enumerate(perm):
                inv_perm[new_i] = old_i

            perm_v = [v_labels[inv_perm[new_i]] for new_i in range(n)]
            perm_edges = [
                (perm[v], perm[u], elab) if rng.random() < 0.5 else (perm[u], perm[v], elab)
                for u, v, elab in edges
            ]
            rng.shuffle(perm_edges)

            idx_p, val_p = nspdk_graph_vector(perm_v, perm_edges)
            assert np.array_equal(idx_ref, idx_p)
            assert np.allclose(val_ref, val_p, atol=1e-6)


def test_nspdk_compensatory_mutation_ablation_across_modes() -> None:
    db = "..((((...)))).."
    # seq_a and seq_b have 0% stem sequence identity (every WC pair mutated: AU/UG/GC/CA <-> GC/CU/UA/AG)
    # and purine/pyrimidine-preserving mutations in exterior & hairpin loops
    seq_a = "AC" + "AUGC" + "AGA" + "GCAU" + "CU"
    seq_b = "GU" + "GCUA" + "GAG" + "UAGC" + "UC"
    # seq_wobble introduces GU wobble pairs in the stem (W -> O)
    seq_wobble = "AC" + "GGGG" + "AGA" + "UUUU" + "CU"
    # Different topology (tandem hairpins of same length 15)
    db_tandem = "((...)).((...))"
    seq_tandem = "GGAAACCUGGAAACU"

    inputs = [
        (seq_a, db),
        (seq_a, db),  # exact duplicate
        (seq_b, db),  # compensatory WC + R/Y loop mutant
        (seq_wobble, db),  # wobble stem mutant
        (seq_tandem, db_tandem),  # distinct graph topology
    ]

    sim_seq = nspdk_similarity(inputs, mode="seq_struct", n_workers=1)
    sim_str = nspdk_similarity(inputs, mode="struct_only", n_workers=1)
    sim_cov = nspdk_similarity(inputs, mode="covar_struct", n_workers=1)

    for sim in (sim_seq, sim_str, sim_cov):
        _assert_valid_normalized_similarity(sim, len(inputs))
        # Identical (seq, structure) graph always gives similarity 1.0
        assert math.isclose(float(sim[0, 1]), 1.0, abs_tol=1e-5)
        # Distinct topology has similarity strictly < 1.0
        assert float(sim[0, 4]) < 0.75

    # Compensatory WC mutation: 1.0 under covar_struct and struct_only, strictly < 1.0 under seq_struct!
    assert math.isclose(float(sim_cov[0, 2]), 1.0, abs_tol=1e-5)
    assert math.isclose(float(sim_str[0, 2]), 1.0, abs_tol=1e-5)
    assert float(sim_seq[0, 2]) < 0.50

    # Wobble GU stem mutation: still 1.0 under pure struct_only, but < 1.0 under covar_struct (W != O)
    assert math.isclose(float(sim_str[0, 3]), 1.0, abs_tol=1e-5)
    assert float(sim_cov[0, 3]) < 0.85


def test_nspdk_ensemble_similarity_and_boltzmann_weights() -> None:
    batch = [
        ("s1", "AUAUAUAUGGAAACAUAUAUAU"),  # AU-stem hairpin with purine loop
        ("s2", "GCGCGCGCGGAAACGCGCGCGC"),  # GC-stem compensatory hairpin with purine loop
        ("s3", "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCA"),
        ("s4", "CCCCAAAGGGGAAAACCCCUUUUGGGG"),
    ]
    ids = [sid for sid, _ in batch]
    folds = fold_sequences(batch, n_samples=20, seed=20261224, n_workers=1)

    top_s = top_boltzmann_structures(folds["s3"], top_k=5)
    assert 1 <= len(top_s) <= 5
    weights = [w for _, w in top_s]
    assert math.isclose(sum(weights), 1.0, abs_tol=1e-6)
    assert weights == sorted(weights, reverse=True)

    for mode in ("seq_struct", "struct_only", "covar_struct"):
        sim_w1 = nspdk_ensemble_similarity(folds, mode=mode, top_k=5, n_workers=1, seq_ids=ids)
        _assert_valid_normalized_similarity(sim_w1, 4)

    # Compensatory hairpins s1 (AU-stem) and s2 (GC-stem) share high covar_struct similarity
    # despite near-zero stem primary-sequence overlap
    sim_ens_cov = nspdk_ensemble_similarity(folds, mode="covar_struct", n_workers=1, seq_ids=ids)
    sim_ens_seq = nspdk_ensemble_similarity(folds, mode="seq_struct", n_workers=1, seq_ids=ids)
    assert float(sim_ens_cov[0, 1]) > 0.85
    assert float(sim_ens_seq[0, 1]) < 0.35
    assert float(sim_ens_cov[0, 1]) > float(sim_ens_seq[0, 1]) + 0.50


# ------------------------------------------------ Flat structural & NCD tests


def test_boltzmann_shapes_and_structural_kmers() -> None:
    batch = [
        ("trna_1", "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCA"),
        ("trna_2", "GGCUCCGUAGCUCAGUGGUUAGAGCGCACCCCUGAUAAGGGUGAGGUCGCUGAUUCGAAUUCAGACGGAGCCCA"),
        ("hp_1", "GGGCGCGCGCGCUUCGGCGCGCGCGCCC"),
        ("unfolded", "AAAAAAAAAAAAAAAAAAAAAAAA"),
    ]
    ids = [sid for sid, _ in batch]
    folds = fold_sequences(batch, n_samples=20, seed=20261224, n_workers=1)

    sim_shapes = boltzmann_shape_similarity(folds, levels=(5, 3, 1), seq_ids=ids)
    _assert_valid_normalized_similarity(sim_shapes, 4)
    assert float(sim_shapes[0, 1]) > float(sim_shapes[0, 3])

    for mode in ("structural", "covar"):
        for ens in (False, True):
            sim_sk = structural_kmer_similarity(
                folds, mode=mode, ks=(3, 4, 5), ensemble=ens, seq_ids=ids
            )
            _assert_valid_normalized_similarity(sim_sk, 4)


def test_ncd_similarity_identity_triangle_and_modes() -> None:
    s_base = "ERSWSWSWSWHRHRHRsWsWsWsWEYERSWSWSWHYsWsWsWEY" * 2
    s_copy = str(s_base)
    s_near = s_base[:-4] + "HRHY"
    s_far = "EYEYEYMRSWsWMYSOsOMRIRIYIRsOsOEYEY" * 3

    strs = [s_base, s_copy, s_near, s_far]
    for comp in ("zlib", "zstd"):
        sim_w1 = ncd_similarity(strs, compressor=comp, n_workers=1)
        sim_w2 = ncd_similarity(strs, compressor=comp, n_workers=2)
        _assert_valid_normalized_similarity(sim_w1, 4)
        assert np.allclose(sim_w1, sim_w2, atol=1e-6)

        # Off-diagonal identical string > 1-mutation string > unrelated string
        assert float(sim_w1[0, 1]) >= float(sim_w1[0, 2]) > float(sim_w1[0, 3])
        assert float(sim_w1[0, 1]) > 0.75

        # Distance d = 1 - sim satisfies approximate triangle inequality across all triples
        dist = 1.0 - sim_w1
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    assert float(dist[i, k]) <= float(dist[i, j] + dist[j, k]) + 0.15

    # Test all 4 FoldFeatures NCD encoding modes
    batch = [
        ("a", "GGGCGCGCGCGCUUCGGCGCGCGCGCCC"),
        ("b", "CCCGCGCGCGCGGAAAGCGCGCGCGGGG"),
        ("c", "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCA"),
    ]
    folds = fold_sequences(batch, n_samples=5, seed=20261224, n_workers=1)
    for mode in ("raw_seq", "mfe_dotbracket", "structural_tokens", "covar_tokens"):
        encoded = encode_ncd_strings(folds, mode=mode, seq_ids=["a", "b", "c"])
        assert len(encoded) == 3 and all(len(x) > 0 for x in encoded)
        sim_m = ncd_similarity(folds, mode=mode, compressor="zlib", n_workers=1, seq_ids=["a", "b", "c"])
        _assert_valid_normalized_similarity(sim_m, 3)


def test_ncd_decoy_scores_ratio_and_length_residualization() -> None:
    rng = random.Random(20261224)
    real_strs: list[str] = []
    decoy_strs: list[str] = []
    lengths: list[int] = []

    #Vary lengths from 32 to 240 so container-header 8/L bias is prominent in raw ratios
    alphabet = "ACGU"
    for mult in range(2, 16):
        motif = "SW" * 4 + "HR" * 2 + "sW" * 4 + "EY" * 2  # 24 chars per repeat
        real_s = motif * mult
        # Random incompressible string of the exact same byte length
        decoy_s = "".join(rng.choice(alphabet) for _ in range(len(real_s)))
        real_strs.append(real_s)
        decoy_strs.append(decoy_s)
        lengths.append(len(real_s))

    r_rat, d_rat = ncd_decoy_scores(real_strs, decoy_strs, compressor="zlib", residualize=False)
    r_res, d_res = ncd_decoy_scores(real_strs, decoy_strs, compressor="zlib", residualize=True)

    assert r_rat.shape == (len(real_strs),)
    assert np.all(r_rat < 0.0) and np.all(d_rat < 0.0)
    assert np.all(r_rat > d_rat)
    assert np.all(r_res > d_res)

    # Pooled residualized scores must eliminate mean length correlation (|r| << raw ratio |r|)
    all_lens = np.array(lengths + lengths, dtype=np.float64)
    all_res = np.concatenate([r_res, d_res]).astype(np.float64)
    corr_res = float(np.corrcoef(all_lens, all_res)[0, 1])
    assert abs(corr_res) < 1e-4


# ---------------------------------------------- Dev subset end-to-end smoke test


def test_dev_subset_all_baselines_and_held_out_untouched(tmp_path: Path) -> None:
    def held_out_snapshot():
        return {
            path.name: (
                path.stat().st_size,
                path.stat().st_mtime_ns,
                hashlib.sha256(path.read_bytes()).hexdigest(),
            )
            for path in DEFAULT_CACHE_DIR.glob("held_out*")
        }

    before = held_out_snapshot()
    full_dev = load_split("dev")
    assert held_out_snapshot() == before
    all_folds = full_dev.load_folds()

    # Select first 24 sequences spanning multiple dev families
    n_sub = 24
    sub_seqs = [
        rec.__class__(
            index=i,
            seq_id=rec.seq_id,
            rfam_acc=rec.rfam_acc,
            seq_name=rec.seq_name,
            sequence=rec.sequence,
            length=rec.length,
            gc_content=rec.gc_content,
            low_complexity_frac=rec.low_complexity_frac,
            clan_acc=rec.clan_acc,
            structural_class=rec.structural_class,
            is_mirna=rec.is_mirna,
            is_hcv_triebel=rec.is_hcv_triebel,
            viral_family=rec.viral_family,
        )
        for i, rec in enumerate(full_dev.sequences[:n_sub])
    ]
    sub_decoys = [
        dec.__class__(
            index=i,
            decoy_id=dec.decoy_id,
            source_seq_id=dec.source_seq_id,
            rfam_acc=dec.rfam_acc,
            sequence=dec.sequence,
            length=dec.length,
            gc_content=dec.gc_content,
            low_complexity_frac=dec.low_complexity_frac,
        )
        for i, dec in enumerate(full_dev.decoys[:n_sub])
    ]
    sub_fams = {
        rec.rfam_acc: full_dev.families[rec.rfam_acc]
        for rec in sub_seqs
    }
    sub_pid = {
        (i, j): pid
        for (i, j), pid in full_dev.within_family_pid.items()
        if i < n_sub and j < n_sub
    }
    sub_blast = {
        (i, j): bs
        for (i, j), bs in full_dev.blastn_bitscore.items()
        if i < n_sub and j < n_sub
    }
    sub_ds = BenchmarkDataset(
        split="dev",
        split_sha256=full_dev.split_sha256,
        families=sub_fams,
        sequences=sub_seqs,
        decoys=sub_decoys,
        within_family_pid=sub_pid,
        blastn_bitscore=sub_blast,
        fremin_report={},
        cache_dir=tmp_path,
    )

    sub_folds = {rec.seq_id: all_folds[rec.seq_id] for rec in sub_seqs}
    sub_decoy_folds = fold_sequences(
        [(dec.decoy_id, dec.sequence) for dec in sub_decoys],
        n_samples=5,
        seed=20261224,
        n_workers=2,
    )

    # Check BLASTn raw vs log1p invariance
    b_raw = blastn_bitscore_similarity(sub_ds)
    b_log = blastn_log1p_similarity(sub_ds)
    assert np.allclose(b_log, np.log1p(b_raw), atol=1e-6)
    assert np.allclose(b_raw, blastn_similarity(sub_ds, log1p=False))

    z_cache = tmp_path / "sub_zscores.json.gz"
    mats = run_all_baselines(
        sub_ds,
        sub_folds,
        sub_decoy_folds,
        n_workers=2,
        n_shuffles=8,
        zscore_cache_path=z_cache,
    )
    assert len(mats) >= 24

    for name, mat in mats.items():
        assert mat.shape == (n_sub, n_sub), name
        assert mat.dtype == np.float32, name
        assert np.all(np.isfinite(mat)), name
        assert np.allclose(mat, mat.T, atol=1e-6), name
        if not name.startswith("blastn_"):
            _assert_valid_normalized_similarity(mat, n_sub)
        res_1a = evaluate_similarity_matrix(mat, sub_ds, method_name=name, n_bootstrap=0)
        assert 0.0 <= res_1a.strata["all_pairs"].auroc <= 1.0

    decoy_scores = run_all_decoy_baselines(
        sub_ds,
        sub_folds,
        sub_decoy_folds,
        n_workers=2,
        n_shuffles=8,
        zscore_cache_path=z_cache,
    )
    assert "mfe_zscore" in decoy_scores
    for name, (r_sc, d_sc) in decoy_scores.items():
        res_1c = evaluate_decoy_detection(r_sc, d_sc, sub_ds, method_name=name)
        assert 0.0 <= res_1c.auroc <= 1.0

    # Check multiprocessing equivalence on 48 cached dev folds (>= 48 threshold triggers worker pool)
    ids48 = [rec.seq_id for rec in full_dev.sequences[:48]]
    folds48 = [all_folds[sid] for sid in ids48]
    nspdk_1 = nspdk_similarity(folds48, mode="covar_struct", n_workers=1)
    nspdk_2 = nspdk_similarity(folds48, mode="covar_struct", n_workers=2)
    assert np.allclose(nspdk_1, nspdk_2, atol=1e-6)

    assert held_out_snapshot() == before
