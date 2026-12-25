from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from virdec.benchmark import (
    DEFAULT_CACHE_DIR,
    DEFAULT_SPLIT_JSON,
    DEFAULT_SPLIT_SHA256,
    adjusted_mutual_info,
    adjusted_rand_index,
    auprc,
    auroc,
    compare_methods_wilcoxon,
    compute_gc_content,
    compute_low_complexity,
    create_experiment_dir,
    evaluate_clustering,
    evaluate_decoy_detection,
    evaluate_similarity_matrix,
    load_split,
    v_measure,
    verify_split_integrity,
)
from virdec.tools import dinucleotide_counts

# --------------------------------------------------------- Leakage & SHA-256 guards


def test_held_out_permission_guard_blocks_access() -> None:
    with pytest.raises(PermissionError):
        load_split("held_out")
    with pytest.raises(PermissionError):
        load_split("held_out", allow_held_out=False)
    with pytest.raises(ValueError):
        load_split("invalid_split")


def test_split_sha256_verification_catches_tampering(tmp_path: Path) -> None:
    digest = verify_split_integrity()
    assert len(digest) == 64

    tampered = tmp_path / "tampered_split.json"
    tampered.write_text(DEFAULT_SPLIT_JSON.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(RuntimeError, match="SHA-256 mismatch"):
        verify_split_integrity(split_path=tampered, sha256_path=DEFAULT_SPLIT_SHA256)


def test_no_held_out_cache_created_on_cold_dev_load(tmp_path: Path) -> None:
    load_split("dev", cache_dir=tmp_path)
    assert (tmp_path / "dev_capped_nr95_ground_truth.json.gz").is_file()
    assert not list(tmp_path.glob("held_out*"))


# ----------------------------------------------------------- Core metric exactness


def test_auroc_and_auprc_exact_with_ties_and_permutation_invariance() -> None:
    y = np.array([1, 0, 1, 0], dtype=bool)
    s = np.array([0.9, 0.5, 0.5, 0.1], dtype=float)
    # Hand-calculated exact values:
    # AUROC: ranks [4, 2.5, 2.5, 1] -> (6.5 - 3) / 4 = 0.875
    # AUPRC: (0.5 * 1.0) + (0.5 * 2/3) = 5/6
    assert math.isclose(auroc(y, s), 0.875, abs_tol=1e-12)
    assert math.isclose(auprc(y, s), 5.0 / 6.0, abs_tol=1e-12)

    # Permuting tied elements must NOT change either metric
    perm = np.array([0, 2, 1, 3])
    assert math.isclose(auroc(y[perm], s[perm]), 0.875, abs_tol=1e-12)
    assert math.isclose(auprc(y[perm], s[perm]), 5.0 / 6.0, abs_tol=1e-12)

    # All-tied constant predictor: AUROC == 0.5, AUPRC == prevalence (0.5)
    const = np.zeros_like(s)
    assert math.isclose(auroc(y, const), 0.5, abs_tol=1e-12)
    assert math.isclose(auprc(y, const), 0.5, abs_tol=1e-12)


def test_clustering_metrics_exactness() -> None:
    t = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2])
    # Exact match under arbitrary label relabeling
    p_perfect = np.array([7, 7, 7, 2, 2, 2, 5, 5, 5])
    assert math.isclose(adjusted_rand_index(t, p_perfect), 1.0, abs_tol=1e-12)
    assert math.isclose(adjusted_mutual_info(t, p_perfect), 1.0, abs_tol=1e-12)
    vm, hom, comp = v_measure(t, p_perfect)
    assert math.isclose(vm, 1.0, abs_tol=1e-12)
    assert math.isclose(hom, 1.0, abs_tol=1e-12)
    assert math.isclose(comp, 1.0, abs_tol=1e-12)

    # Single-cluster collapse
    p_single = np.zeros_like(t)
    assert math.isclose(adjusted_rand_index(t, p_single), 0.0, abs_tol=1e-12)
    assert math.isclose(adjusted_mutual_info(t, p_single), 0.0, abs_tol=1e-12)
    vm_s, hom_s, comp_s = v_measure(t, p_single)
    assert math.isclose(vm_s, 0.0, abs_tol=1e-12)
    assert math.isclose(hom_s, 0.0, abs_tol=1e-12)
    assert math.isclose(comp_s, 1.0, abs_tol=1e-12)


def test_sequence_confound_helpers() -> None:
    assert math.isclose(compute_gc_content("GGCCAAUU"), 0.5, abs_tol=1e-6)
    assert math.isclose(compute_low_complexity("AAAAAAAAAAAAAAAAAAAA"), 1.0, abs_tol=1e-6)
    assert compute_low_complexity("ACGUACGUCGAUUGCAGCUAGCUAGCUGACGU") < 0.35


# ----------------------------------------------------------- dev dataset & cache


@pytest.fixture(scope="module")
def dev_dataset():
    return load_split("dev")


def test_dev_dataset_and_cache_integrity(dev_dataset) -> None:
    ds = dev_dataset
    assert ds.split == "dev"
    assert ds.n_families == 86
    assert ds.n_sequences == 1337
    assert len(ds.decoys) == 1337
    assert len(ds.within_family_pid) == 14805
    assert sum(1 for p in ds.within_family_pid.values() if p < 55.0) == 2979

    # Verify exact 1:1 dinucleotide-matched decoys
    for rec, dec in zip(ds.sequences[:50], ds.decoys[:50]):
        assert dec.source_seq_id == rec.seq_id
        assert dec.length == rec.length
        assert dec.sequence[0] == rec.sequence[0]
        assert dec.sequence[-1] == rec.sequence[-1]
        assert dinucleotide_counts(dec.sequence) == dinucleotide_counts(rec.sequence)

    # Verify Fremin-2023 report & cache files exist
    rep = ds.fremin_report
    assert rep["all_true_pairs"]["n_pairs"] == 14805
    assert rep["twilight_lt55_pairs"]["n_pairs"] == 2979
    assert 0.0 < rep["all_true_pairs"]["frac_blast_lt20"] < 1.0
    assert rep["twilight_lt55_pairs"]["frac_blast_lt20"] > rep["all_true_pairs"]["frac_blast_lt20"]
    assert (DEFAULT_CACHE_DIR / "dev_fremin_blast_report.json").is_file()
    assert (DEFAULT_CACHE_DIR / "dev_capped_nr95_ground_truth.json.gz").is_file()

    # Verify precomputed dev folds cache loads cleanly with all 1,337 sequences
    fold_cache_path = DEFAULT_CACHE_DIR / "dev_capped_nr95_folds.json.gz"
    assert fold_cache_path.is_file()
    folds = ds.load_folds()
    assert len(folds) == 1337
    sample_feat = folds[ds.sequences[0].seq_id]
    assert sample_feat.length == ds.sequences[0].length
    assert len(sample_feat.boltzmann_structures) == 20
    assert len(sample_feat.boltzmann_shapes_l5) >= 1


def test_harness_end_to_end_and_bootstrap_ci_sanity(dev_dataset) -> None:
    ds = dev_dataset
    n = ds.n_sequences
    fam_ids, _ = ds.family_index_labels()

    # Construct noisy block-diagonal similarity: true homologs ~ N(1.0, 0.5), negatives ~ N(0.0, 0.5)
    rng = np.random.default_rng(42)
    noise = rng.normal(0.0, 0.5, size=(n, n))
    noise = 0.5 * (noise + noise.T)
    same_fam = (fam_ids[:, None] == fam_ids[None, :]).astype(np.float64)
    sim_strong = same_fam * 1.2 + noise
    sim_weak = same_fam * 0.4 + noise
    np.fill_diagonal(sim_strong, 2.0)
    np.fill_diagonal(sim_weak, 2.0)

    res_strong = evaluate_similarity_matrix(
        sim_strong, ds, method_name="synth_strong", n_bootstrap=200, bootstrap_seed=7
    )
    res_weak = evaluate_similarity_matrix(
        sim_weak, ds, method_name="synth_weak", n_bootstrap=200, bootstrap_seed=7
    )

    assert res_strong.n_twilight_families == 31
    assert "twilight_lt55" in res_strong.strata
    assert "blast_invisible_lt20" in res_strong.strata
    assert "clan_fold_level" in res_strong.strata
    assert "hcv_collapsed_twilight_lt55" in res_strong.strata
    assert "non_mirna_twilight_lt55" in res_strong.strata

    # Family-level bootstrap CI must bracket the point estimate and have positive width
    st_twi = res_strong.strata["twilight_lt55"]
    assert st_twi.auprc_ci95[0] < st_twi.auprc < st_twi.auprc_ci95[1]
    assert st_twi.auroc_ci95[0] < st_twi.auroc < st_twi.auroc_ci95[1]
    assert res_strong.macro_map_lt55_ci95[0] < res_strong.macro_map_lt55 < res_strong.macro_map_lt55_ci95[1]

    # Paired Wilcoxon test detects strong > weak cleanly
    w = compare_methods_wilcoxon(res_strong, res_weak, metric="map_lt55", n_bootstrap=200)
    assert w["n_families"] == 31
    assert w["mean_diff"] > 0.1
    assert w["p_value"] < 1e-4

    # Identical comparison yields p == 1.0
    w_same = compare_methods_wilcoxon(res_strong, res_strong, metric="map_lt55", n_bootstrap=50)
    assert w_same["p_value"] == 1.0

    # Clustering evaluation
    cl = evaluate_clustering(sim_strong, ds, method_name="synth_strong", n_thresholds=10)
    assert cl.agglomerative_overall["ari"] > 0.3
    assert cl.connected_components_overall["ari"] > 0.0

    # Task 1C decoy detection & confound audit: GC-confounded score must flag high r with gc_content
    real_gc = np.array([rec.gc_content for rec in ds.sequences])
    decoy_gc = np.array([dec.gc_content for dec in ds.decoys])
    dec_res = evaluate_decoy_detection(
        real_gc + 0.15, decoy_gc, ds, method_name="gc_confounded"
    )
    assert dec_res.auroc > 0.8
    assert dec_res.paired_win_rate == 1.0
    assert dec_res.confound_correlations_real["gc_content"]["pearson_r"] > 0.99


# ------------------------------------------------------- Immutable runner tests


def test_create_experiment_dir_immutable(tmp_path: Path) -> None:
    run = create_experiment_dir(
        slug="unit-harness-check",
        config={"seed": 42, "method": "test"},
        command=["uv", "run", "pytest"],
        split="dev",
        base_dir=tmp_path,
        date_str="20261224",
    )
    assert run.run_dir == tmp_path / "20261224-unit-harness-check"
    cfg = json.loads(run.config_path.read_text(encoding="utf-8"))
    assert cfg["split"] == "dev"
    assert len(cfg["split_sha256"]) == 64
    assert cfg["config"]["seed"] == 42
    assert run.command_path.read_text(encoding="utf-8").strip() == "uv run pytest"

    run.save_metrics({"auprc": 0.42})
    run.save_notes("# Notes\nAll good.")
    assert json.loads(run.metrics_path.read_text(encoding="utf-8")) == {"auprc": 0.42}

    # Refuses to overwrite existing run dir or immutable outputs
    with pytest.raises(FileExistsError):
        create_experiment_dir(
            slug="unit-harness-check",
            config={"seed": 42},
            command="echo hi",
            base_dir=tmp_path,
            date_str="20261224",
        )
    with pytest.raises(FileExistsError):
        run.save_metrics({"auprc": 0.99})
    with pytest.raises(FileExistsError):
        run.save_notes("overwrite")
