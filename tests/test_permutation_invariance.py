"""C1 and W1 regression checks. Never load the held-out split here."""

from __future__ import annotations

import importlib.util
import json
from collections import defaultdict
from dataclasses import replace

import numpy as np
import pytest

from virdec.baselines import (
    kmer_similarity,
    ncd_similarity,
    nspdk_similarity,
    structural_kmer_similarity,
)
from virdec.benchmark.dataset import load_split
from virdec.grammars.edit_grammar import induce_edit_grammar
from virdec.grammars.repair import induce_repair_grammar
from virdec.grammars.sequitur import induce_sequitur_grammar
from virdec.grammars.tree_decompiler import tree_mdl_distance_similarity
from virdec.grammars.tree_repair import OrderedTreeNode, build_tree_dag, induce_tree_repair
from virdec.grammars.virdec_decompiler import build_composite_from_locked_spec
from virdec.tools import REPO_ROOT

LOCK = REPO_ROOT / "experiments/20261225-h1-dev-full/outputs/locked_prereg_config.json"


@pytest.fixture(scope="module")
def driver():
    spec = importlib.util.spec_from_file_location("h1", REPO_ROOT / "scripts/run_h1_benchmark.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize(
    "missing",
    [
        ("composites", "VirDec-Full"),
        ("composites", "VirDec-Struct", "weights"),
        ("clustering_thresholds", "G3_tree_edit_ens"),
        ("clustering_thresholds", "kmer_k4", "connected_components_twilight"),
    ],
)
def test_incomplete_lock_fails_before_loading_data(driver, tmp_path, monkeypatch, missing):
    lock = json.loads(LOCK.read_bytes())
    driver._validate_lock(lock)
    entry = lock
    for key in missing[:-1]:
        entry = entry[key]
    del entry[missing[-1]]
    path = tmp_path / "incomplete.json"
    path.write_text(json.dumps(lock))
    monkeypatch.setattr(driver, "load_split", lambda **kw: pytest.fail("loaded split"))
    with pytest.raises(ValueError, match="locked config"):
        driver.run_benchmark(locked_config_path=path)


def _matrices(driver, dataset, folds):
    mats, _ = driver._grammar_matrices(dataset, folds)
    specs = json.loads(LOCK.read_bytes())["composites"]
    for name in ("VirDec-Struct", "VirDec-Full"):
        mats[name] = build_composite_from_locked_spec(name, specs[name], mats).similarity_matrix
    expected = {k for k in driver.REGISTERED_METHODS if k.startswith(("G", "VirDec-"))}
    assert set(mats) == expected and len(mats) == 14
    ordered = [folds[rec.seq_id] for rec in dataset.sequences]
    mats["tree_mdl_distance"] = tree_mdl_distance_similarity(ordered)
    mats["kmer_k4_5_6"] = kmer_similarity([f.sequence for f in ordered], ks=(4, 5, 6))
    mats["nspdk_mfe_seq_struct"] = nspdk_similarity(ordered, mode="seq_struct", n_workers=1)
    mats["struct_kmer_ens"] = structural_kmer_similarity(
        ordered, mode="structural", ks=(3, 4, 5), ensemble=True
    )
    mats["ncd_zstd_covar_tokens"] = ncd_similarity(
        ordered, mode="covar_tokens", compressor="zstd", n_workers=1
    )
    mats.update(driver._confound_baselines(dataset))
    return mats


def test_dev_permutation_and_record_label_invariance(driver):
    dev = load_split("dev")
    folds = dev.load_folds()
    groups = defaultdict(list)
    for rec in dev.sequences:
        groups[rec.rfam_acc].append(rec)
    families = [rows[:6] for rows in groups.values() if len(rows) >= 6][:6]
    rows = [rec for group in families for rec in group]
    assert len(rows) == 36
    subset = replace(dev, sequences=rows, decoys=[], within_family_pid={}, blastn_bitscore={})
    reference = _matrices(driver, subset, folds)
    for seed in (101, 202):
        perm = np.random.default_rng(seed).permutation(len(rows))
        shuffled = [rows[i] for i in perm]
        # Also replace all lookup keys and labels in the second trial, keeping folds fixed.
        trial_folds = folds
        if seed == 202:
            trial_folds = {}
            for i, original in enumerate(shuffled):
                sid = f"record-{i}"
                shuffled[i] = replace(
                    original,
                    index=i,
                    seq_id=sid,
                    seq_name=sid,
                    rfam_acc="masked",
                    clan_acc="",
                    viral_family="",
                    structural_class="",
                )
                trial_folds[sid] = replace(folds[original.seq_id], seq_id=sid)
        trial = _matrices(driver, replace(subset, sequences=shuffled, families={}), trial_folds)
        inv = perm.argsort()
        for name, baseline in reference.items():
            restored = trial[name][np.ix_(inv, inv)]
            np.testing.assert_allclose(
                restored, baseline, atol=1e-5, rtol=0, err_msg=f"{name} {seed}"
            )


def test_tied_patterns_and_duplicate_streams():
    rows = [["S3", "H2", "s3"] * 5, ["S4", "H3", "s4"] * 5, ["S2", "H1", "s2"] * 5]
    for fn in (induce_repair_grammar, induce_sequitur_grammar):
        a, b = fn(rows), fn(rows[::-1])
        assert a.vocab == b.vocab and a.rules == b.rules
        assert a.decompress() == b.decompress()[::-1] == rows
    assert induce_edit_grammar(rows).templates == induce_edit_grammar(rows[::-1]).templates
    # Short reproducer for two different valid online parses of the same stream.
    streams = [list("ABCCB"), list("BBCBB")]
    grammar = induce_sequitur_grammar([*streams, streams[1]])
    assert grammar.decompress() == [*streams, streams[1]]
    assert grammar.start_sequences[1] != grammar.start_sequences[2]
    assert grammar.feature_sequences()[1] == grammar.feature_sequences()[2]
    trees = [OrderedTreeNode("root", (OrderedTreeNode(x),)) for x in "ABAC"]
    for fn in (induce_tree_repair, build_tree_dag):
        a = fn(trees, tree_multiplicities=[20, 40, 20, 40])
        b = fn(trees[::-1], tree_multiplicities=[40, 20, 40, 20])
        assert a.rules and a.rules == b.rules


def test_dag_doc_frequency_handles_noncontiguous_document_ids():
    leaf = OrderedTreeNode("shared")
    trees = [OrderedTreeNode(label, (leaf,)) for label in "ABCA"]
    dag = build_tree_dag(trees, tree_doc_ids=[1, 2, 1, 2])
    assert next(r for r in dag.rules if r.label == "shared").doc_freq == 2
    assert [dag.expand_tree(i) for i in range(len(trees))] == trees
