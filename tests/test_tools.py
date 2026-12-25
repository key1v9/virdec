"""Tests for external bioinformatics toolchain discovery and wrappers."""

from __future__ import annotations

import random

from virdec.tools import (
    TOOLS,
    dinucleotide_counts,
    dinucleotide_shuffle,
    esl_dinucleotide_shuffle,
    fold,
    inspect_tools,
    run_rscape,
    tools_dir,
)

TEST_RNA = "CGAGGCCACGCGGAGUACGAUCGAGGGUACAGUGAAUAAUGCU"


def test_all_required_tools_discovered() -> None:
    info = inspect_tools()
    assert set(info.keys()) == set(TOOLS.keys())
    for name, meta in info.items():
        assert meta["path"], f"missing path for {name}"
        assert meta["version"], f"missing version for {name}"


def test_viennarna_fold() -> None:
    res = fold(TEST_RNA)
    assert len(res.structure) == len(res.sequence)
    assert res.mfe < -5.0
    assert res.ensemble_energy <= res.mfe + 1e-6
    assert 0.0 < res.mfe_probability <= 1.0


def test_dinucleotide_shuffles_preserve_counts() -> None:
    orig = dinucleotide_counts(TEST_RNA)
    shuf = dinucleotide_shuffle(TEST_RNA, random.Random(123))
    assert dinucleotide_counts(shuf) == orig
    assert shuf[0] == TEST_RNA[0] and shuf[-1] == TEST_RNA[-1]

    esl = esl_dinucleotide_shuffle(TEST_RNA, n=3, seed=123)
    assert len(esl) == 3
    for s in esl:
        assert dinucleotide_counts(s) == orig


def test_rscape_on_tutorial_alignment(tmp_path) -> None:
    tut = tools_dir() / "rscape" / "share" / "tutorial" / "RF00050.sto"
    assert tut.exists(), f"missing R-scape tutorial file: {tut}"
    res = run_rscape(tut, tmp_path, cacofold=True, two_set=True, evalue=0.05, seed=42, timeout=120)
    assert res.given.basepairs > 0
    assert res.given.observed_covarying > 0
    assert res.cacofold is not None
    assert res.cacofold.observed_covarying > 0
    assert res.cacofold_stockholm and "#=GC SS_cons" in res.cacofold_stockholm
