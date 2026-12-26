"""Independent invariants for the frozen Phase 4 panel."""

import json
from collections import Counter
from itertools import pairwise

import numpy as np
import pytest
from Bio.Seq import translate

from virdec.falsify import covariation as cov
from virdec.falsify import nulls


@pytest.fixture(scope="module")
def rows():
    return cov.eligibility()


def test_dinucleotide_stream(rows):
    r = rows[0]
    s = r["seq"]

    def randomize(rep):
        return nulls.dinuc(s, nulls.stream(r["id"], r["locus"], "dinuc", rep))

    draws = [randomize(i) for i in range(50)]
    assert len(set(draws)) == 50
    assert draws[::-1] == [randomize(i) for i in reversed(range(50))]
    for t in draws:
        assert len(s) == len(t)
        assert Counter(pairwise(s)) == Counter(pairwise(t))
        assert (t[0], t[-1]) == (s[0], s[-1])


@pytest.mark.parametrize("offset", [0, 1, 2])
def test_exact_coding_draws(rows, offset):
    r = next(x for x in rows if x["clean"] and x["offset"] == offset)
    s = r["seq"]
    sampler = nulls.Conditional(s, offset, r["table"])
    end = len(s) - (len(s) - offset) % 3

    def draw(i):
        return sampler.draw(nulls.stream(r["id"], r["locus"], "syncodon", i))

    draws = [draw(i) for i in range(500)]
    assert len(set(draws)) >= 10
    assert draws[133] == draw(133)
    for t in draws:
        assert len(t) == len(s)
        assert t[:offset] == s[:offset] and t[end:] == s[end:]
        assert translate(t[offset:end], table=r["table"]) == translate(
            s[offset:end], table=r["table"]
        )
        assert Counter(t[i : i + 3] for i in range(offset, end, 3)) == Counter(
            s[i : i + 3] for i in range(offset, end, 3)
        )
        assert t.count("CG") == s.count("CG") and t.count("TA") == s.count("TA")
    with pytest.raises(ValueError):
        sampler.verify(s[:-1])


def test_no_variation():
    c = nulls.Conditional("AATGATGATGTT", 1, 1)
    assert c.draw(nulls.stream("g", "1", "syncodon", 9)) == c.seq
    assert nulls.endpoint([1.0], np.ones((1, 500)), 1, True)["status"] == "ZERO_SD"
    assert nulls.endpoint([], [], 1, True)["p"] == 1.0


def test_exact_h2_parity():
    items = cov.catalog()
    for f in cov.PRIMARY:
        for r in items[f]["members"][:2]:
            assert nulls.h2_score(r["seq"]) == (r["mfe"], r["tree_repair_bits_per_node"])


def test_full_union_and_frame(rows):
    assert len(rows) == 1001
    assert [sum(r["id"] == f and bool(r["seeds"]) for r in rows) for f in cov.PRIMARY] == [
        26,
        14,
        8,
        8,
        10,
    ]
    assert all(not r["seeds"] and r["clean"] for r in rows if r["clean_non_seed"])
    assert all(not r["partial"] and not r["stage1"] for r in rows if r["clean"])
    assert all((r["start"] + r["offset"] - r["cds_start"]) % 3 == 0 for r in rows)
    assert any(r["seeds"] == "A131" and r["clean"] and not r["clean_non_seed"] for r in rows)


def test_fixed_and_realigned():
    ref = {"a": "A-CG-U", "b": "A-CG-U", "c": "--CG-U"}
    dest = {"a": "AC-GU", "b": "AC-GU", "c": "-C-GU"}
    assert cov.pairs("<.<>.>") == [(1, 6), (3, 4)]
    fixed, log = cov.fixed(ref, [(1, 6), (3, 4), (2, 5)])
    assert fixed["a"] == "ACGU" and log[-1]["status"] == "LOST"
    mapped = cov.project(ref, dest, [(1, 6), (3, 4)])
    assert [(p["left"], p["right"], p["votes"]) for p in mapped] == [(1, 5, 2), (2, 4, 3)]
    assert cov.structure(5, [(1, 5), (2, 4)]) == "<<.>>"
    with pytest.raises(ValueError):
        cov.project(ref, {**dest, "b": "AC-GA"}, [(1, 6)])


def test_projection_tie_and_collision():
    src = {"a": "A-U", "b": "A-U"}
    dst = {"a": "AU-", "b": "A-U"}
    assert cov.project(src, dst, [(1, 3)])[0]["status"] == "UNMAPPED"
    src = {"a": "A--U", "b": "-CG-"}
    dst = {"a": "AU", "b": "CG"}
    assert all(r["status"] == "UNMAPPED_COLLISION" for r in cov.project(src, dst, [(1, 4), (2, 3)]))


def test_reinsert_frames_and_pid():
    msa = {"a": "A-CG-U", "b": "A-UGCU"}
    assert cov.reinsert(msa["a"], "TGAG") == "U-GA-G"
    assert cov.statistics(msa)["pid"] == 0.75
    meta = {k: {"start": 5, "cds_start": 3, "codon_start": 1} for k in msa}
    assert json.loads(cov.frame_counts(msa, meta, 1, 6)) == {"3:3": 1, "3:1": 1}


def test_one_set(tmp_path):
    msa, ss = cov.read_alignment((cov.H2 / "alignments/A424.sto").read_text())
    info, sig, _ = cov.rscape(msa, ss, tmp_path)
    assert info["expected_cov"] == 2.1 and info["qualifying"] == 1
    assert (sig[0]["left"], sig[0]["right"]) == (33, 93)
    assert "#tests = 0 (base pairs)" in (tmp_path / "x.cov").read_text()


def test_empirical_direction_and_conjunction():
    d = np.arange(500, dtype=float).reshape(1, -1)
    assert nulls.endpoint([499], d, 1, True)["p"] == 2 / 501
    assert nulls.endpoint([-1], d, -1, True)["p"] == 1 / 501
    assert nulls.endpoint([-1], d, -1, False)["p"] == 1
    data = {
        f: [
            {
                "subset": "clean",
                "null": n,
                "score": s,
                "status": "OK",
                "p": 1 / 501 if not i or s == "mfe" else 1.0,
            }
            for n in nulls.NULLS
            for s in nulls.SCORES
        ]
        for i, f in enumerate(cov.ALL)
    }
    results = nulls.adjust(data, cov.PRIMARY)
    assert results[0]["p_conj"] == 1 / 501
    assert results[0]["bh"] == pytest.approx(5 / 501)
    assert results[0]["by"] == pytest.approx(5 / 501 * sum(1 / i for i in range(1, 6)))
    assert results[0]["status"] == "BH_ONLY_DEPENDENCE_SENSITIVE"
    assert results[1]["p_conj"] == 1
    assert all(x["bh"] is None for x in results[5:])


def test_frozen_search_spaces():
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "phase4", cov.ROOT / "scripts/run_phase4_falsification.py"
    )
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    hits, targets, _ = runner.raw_hits()
    assert len(targets) == 1338
    assert Counter(r["source"] for r in hits) == {"batch": 361, "standalone": 714}
    assert all(h["id"] == "A107" for h in hits if h["cluster_id"] == "A131")
    for h in hits:
        size = 4336 if h["library"] == "rfam" else 10006
        if h["source"] == "batch":
            assert float(h["e_lib"]) == pytest.approx(
                float(h["e_batch"]) * int(h["cluster_bp"]) / 231408 * size
            )
        else:
            assert h["e_batch"] is None
            assert h["e_lib"] == pytest.approx(float(h["e_standalone"]) * size)


def test_per_replicate_locus_weighting():
    draws = np.stack([np.arange(500), np.arange(500) * 3])
    test = nulls.endpoint([100, 200], draws, 1, True)
    assert test["observed"] == 150 and test["mean"] == 499
    assert test["sd"] == pytest.approx(np.std(2 * np.arange(500)))
    assert test["exceed"] == 425 and test["p"] == 426 / 501
    assert test["z"] < 0 and test["normal_tail"] > 0.5
    with pytest.raises(ValueError):
        nulls.endpoint([0, 1], draws[:, :-1], 1, True)
