"""Regression checks for the fixed-length H3 scanner and experiment design."""

from __future__ import annotations

import csv
import gzip
import math
import runpy
from collections import Counter
from itertools import pairwise
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from virdec.discover import window_scanner as scanner
from virdec.tools import dinucleotide_counts, dinucleotide_shuffle


def test_cds_union_and_exact_region_thresholds():
    cds = scanner.merge_intervals([
        (0, 12), (8, 20), (20, 23), (120, 144), (240, 336), (360, 455),
    ])
    assert cds == [(0, 23), (120, 144), (240, 336), (360, 455)]
    windows = scanner.grid_windows("toy", "ACGU" * 120, cds)
    primary = [w for w in windows if w.idx % 2 == 0]
    assert [(w.cds_overlap_bp, w.region_type) for w in primary] == [
        (23, "utr_intergenic"), (24, "boundary"), (96, "in_orf"), (95, "boundary"),
    ]


def test_ambiguity_keeps_original_grid_parity():
    sequence = "A" * 60 + "N" + "C" * 360
    windows = scanner.grid_windows("toy", sequence, [])
    assert [window.idx for window in windows] == [2, 3, 4, 5]
    assert all(window.end - window.start == 120 for window in windows)
    assert [(w.idx, w.start) for w in scanner.sample_windows(windows)] == [
        (2, 120), (3, 180), (4, 240), (5, 300),
    ]


def test_sampling_cap_prioritizes_utr_and_never_overlaps_in_primary():
    windows = scanner.grid_windows("toy", "ACGU" * 1800, [(360, 7200)])
    chosen = scanner.sample_windows(windows)
    assert chosen == scanner.sample_windows(windows)
    even = [w for w in chosen if w.idx % 2 == 0]
    even_ids = {w.idx for w in even}
    assert len(even) == scanner.MAX_PRIMARY
    assert [w.idx for w in even if w.region_type == "utr_intergenic"] == [0, 2, 4]
    assert all(right.start >= left.end for left, right in pairwise(even))
    assert all(w.idx - 1 in even_ids for w in chosen if w.idx % 2)
    odd_ids = {w.idx for w in chosen if w.idx % 2}
    grid_ids = {w.idx for w in windows}
    assert odd_ids == {idx + 1 for idx in even_ids} & grid_ids
    assert windows[-1].idx % 2 == 0
    assert windows[-1].idx + 1 not in odd_ids


def test_sampling_cap_also_applies_when_utr_exceeds_cap():
    windows = scanner.grid_windows("toy", "ACGU" * 1500, [(3600, 6000)])
    chosen = scanner.sample_windows(windows)
    even = [w for w in chosen if w.idx % 2 == 0]
    assert len(even) == scanner.MAX_PRIMARY
    assert {w.region_type for w in even} == {"utr_intergenic"}


def test_panel_is_family_balanced_and_uses_distinct_taxa(tmp_path):
    index = tmp_path / "toy.tsv.gz"
    records = []
    for group_idx, (group, (baltimore, families)) in enumerate(scanner.RNA_GROUPS.items()):
        for family_idx, family in enumerate(families.split()[:2]):
            for replica in ("a", "b"):
                records.append({
                    "accession": f"{group}-{family}-{replica}",
                    "taxid": f"{group_idx}-{family_idx}",
                    "realm": "Riboviria",
                    "family": family,
                    "baltimore_group": baltimore,
                    "tier1_category": "riboviria_rna",
                    "length_bp": 120 * 23,
                    "cds_count": 1,
                })
    for i, (baltimore, realm) in enumerate((
        ("II (ssDNA)", "Floreoviria"), ("I (dsDNA)", "Duplodnaviria"),
    )):
        records.append({
            "accession": f"dna-{i}", "taxid": f"dna-{i}", "realm": realm,
            "family": f"Toyviridae{i}", "baltimore_group": baltimore,
            "tier1_category": "small_dna_phage_other", "length_bp": 5000, "cds_count": 1,
        })

    def write_index(rows):
        with gzip.open(index, "wt") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

    write_index(records)
    panel = scanner.sample_panel(index, per_group=2)
    write_index(reversed(records))
    assert panel == scanner.sample_panel(index, per_group=2)
    assert Counter(g.group for g in panel) == dict.fromkeys(scanner.GROUPS, 2)
    assert len({g.taxid for g in panel}) == 10
    assert len({g.viral_family for g in panel}) == 10


def test_infernal_cms_keep_hmm_filters_and_tblout_uses_half_open_coordinates(tmp_path, monkeypatch):
    monkeypatch.setattr(scanner, "RFAM_MODELS", 1)
    models = tmp_path / "toy.cm.gz"
    families = tmp_path / "families.tsv"
    output = tmp_path / "subset.cm"
    wanted = b"INFERNAL1/a\nNAME  test\nACC  RF00001\n//\nHMMER3/f\nACC  RF00001\n//\n"
    other = b"INFERNAL1/a\nNAME  control\nACC  RF00002\n//\nHMMER3/f\nACC  RF00002\n//\n"
    with gzip.open(models, "wb") as handle:
        handle.write(other + wanted)
    families.write_text("rfam_acc\trfam_id\nRF00001\ttest\n")
    scanner.extract_rfam_cms(models, families, output)
    assert output.read_bytes() == wanted
    forward = "acc - test RF00001 cm 1 20 120 150 + no 1 0.50 0.0 25.0 0.01 ! synthetic"
    reverse = "acc - test RF00001 cm 1 20 160 131 - no 1 0.50 0.0 25.0 0.001 ! synthetic"
    weak = reverse.replace("0.001", "0.011")
    hits = scanner.parse_cmsearch(["# header", forward, reverse, weak])
    assert [(hit.start, hit.end, hit.strand) for hit in hits] == [(119, 150, "+"), (130, 160, "-")]


def test_exact_dinucleotide_controls_and_reproducible_scores(monkeypatch):
    window = scanner.Window("toy", 0, 0, 120, "GGGAAACCCAUCGGUUAGUA" * 6, 120, "in_orf")
    draws = []

    def spy(rna, rng):
        control = dinucleotide_shuffle(rna, rng)
        draws.append(control)
        return control

    monkeypatch.setattr(scanner, "dinucleotide_shuffle", spy)
    scores = scanner.score_window(window)
    first_draws = draws.copy()
    draws.clear()
    assert scores == scanner.score_window(window)
    assert draws == first_draws
    assert len(draws) == 1 + scanner.N_MFE_NULL
    assert all(dinucleotide_counts(s) == dinucleotide_counts(window.sequence) for s in draws)
    for covariate in ("gc_content", "cpg_oe", "upa_oe"):
        assert scores[covariate] == scores[f"shuf_{covariate}"]
    assert scores["mfe_zscore"] == pytest.approx(
        (scores["mfe_per_nt"] * scanner.WINDOW - scores["mfe_null_mean"]) / scores["mfe_null_sd"],
    )
    assert scores["zstd_covar_bits_per_token"] == pytest.approx(16 * scores["zstd_covar_ratio"])
    assert scores["delta_tree_bpn"] == pytest.approx(
        scores["tree_repair_bits_per_node"] - scores["shuf_tree_repair_bits_per_node"],
    )


def test_zero_mfe_null_variance_remains_missing():
    window = scanner.Window("toy", 0, 0, 120, "A" * 120, 0, "utr_intergenic")
    result = scanner.score_window(window)
    assert result["is_low_complexity"]
    assert result["shuffle_identical_to_real"]
    assert result["mfe_null_sd"] == 0.0
    assert math.isnan(result["mfe_zscore"])
    assert math.isnan(result["shuf_mfe_zscore"])


def test_scoring_rejects_noncanonical_or_short_windows():
    for seq in ("A" * 119, "A" * 119 + "N"):
        with pytest.raises(ValueError, match="120 unambiguous RNA bases"):
            scanner.score_window(scanner.Window("toy", 0, 0, 120, seq, 0, "utr_intergenic"))


@pytest.fixture(scope="module")
def profile_functions():
    script = Path(__file__).resolve().parents[1] / "scripts/run_h3_profile.py"
    return runpy.run_path(str(script))


def test_paired_effects_and_bh_include_unestimable_comparisons(profile_functions):
    paired = profile_functions["paired_test"]
    result = paired(np.array([1.0, 2.0, 3.0, 4.0]))
    assert result["rank_biserial_r"] == 1.0
    assert result["cohen_dz"] == pytest.approx(2.5 / np.std([1, 2, 3, 4], ddof=1))
    assert paired(np.zeros(4))["p_value"] == 1.0
    table = profile_functions["with_fdr"]([{"p_value": 0.01}, {"p_value": math.nan}])
    assert table["q_bh"].iloc[0] == pytest.approx(0.02)
    assert math.isnan(table["q_bh"].iloc[1])


def test_family_fold_without_training_positives_is_not_scored(profile_functions):
    predict = profile_functions["predict_oof"]
    design = np.arange(8, dtype=float).reshape(-1, 1)
    y = np.array([True, False, False, False, False, False, False, False])
    folds = np.repeat([0, 1], 4)
    prediction = predict(design, y, folds, np.ones(len(y)))
    assert np.isnan(prediction[:4]).all()
    assert np.isfinite(prediction[4:]).all()


def test_region_contrast_weights_accessions_equally(profile_functions):
    rows = []
    for accession, utr_value, utr_windows in (("a", 1, 1), ("b", 5, 8), ("c", 99, 4)):
        regions = [("utr_intergenic", utr_value)] * utr_windows
        if accession != "c":
            regions += [("in_orf", 0)]
        for region, value in regions:
            rows.append({
                "accession": accession, "group": scanner.GROUPS[0], "region_type": region,
                **dict.fromkeys(profile_functions["COVARIATES"], 0.5),
                **dict.fromkeys(profile_functions["REGION_METRICS"], value),
            })
    table = profile_functions["region_summary"](pd.DataFrame(rows))
    result = table.loc[(table["group"] == scanner.GROUPS[0]) & (table["metric"] == "mfe_zscore")].iloc[0]
    assert result["n_paired_accessions"] == 2
    assert result["n_utr_matched"] == 9
    assert result["within_accession_utr_minus_orf"] == pytest.approx(3)
    assert result["adjusted_utr_minus_orf"] == pytest.approx(3)


def test_known_scores_use_accession_weights_and_report_missing_cv(profile_functions):
    rows = []
    for accession, positive, n_windows in (("a", True, 1), ("b", False, 8)):
        for _ in range(n_windows):
            rows.append({
                "accession": accession, "group": scanner.GROUPS[0], "region_type": "in_orf",
                "viral_family": accession, "is_known_rfam": positive, "is_known_fremin": False,
                **dict.fromkeys(profile_functions["COVARIATES"], 0.5),
                **dict.fromkeys(profile_functions["CLASSIFIER_METRICS"], 0.5),
            })
    scores = profile_functions["known_summary"](pd.DataFrame(rows), {"a": 0, "b": 1})
    known = scores[scores["label_set"] == "any"].set_index("method")
    assert known.loc["mfe_zscore", "auprc"] == pytest.approx(0.5)
    assert known.loc["mfe_zscore", "positive_prevalence"] == pytest.approx(1 / 9)
    assert math.isnan(known.loc["covariates_mfe_grammar_cv", "delta_auprc_q_bh"])
