"""Offline replay and integrity tests for the frozen paper evidence."""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
SCRIPT = PAPER / "scripts/build_paper_artifacts.py"
MANIFEST = json.loads((PAPER / "manifest.json").read_bytes())


def run(*args, check=True, **env):
    return subprocess.run(
        [sys.executable, SCRIPT, *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=check,
        env={**os.environ, **env},
    )


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_verify():
    run("--verify")
    for name, expected in MANIFEST["inputs"].items():
        assert checksum(ROOT / name) == expected, name
    assert sum(name.endswith(".npz") for name in MANIFEST["inputs"]) == 147
    assert len(MANIFEST["outputs"]) == 22


def test_clean_replay_and_tamper_detection(tmp_path):
    out = tmp_path / "replay"
    run(
        "--output-dir",
        out,
        MPLCONFIGDIR=str(tmp_path / "mpl"),
        PYTHONHASHSEED="7321",
        SOURCE_DATE_EPOCH="1000000000",
    )
    expected = {**MANIFEST["outputs"], "manifest.json": checksum(PAPER / "manifest.json")}
    actual = {p.relative_to(out).as_posix(): checksum(p) for p in out.rglob("*") if p.is_file()}
    assert actual == expected
    for name in expected:
        assert (out / name).read_bytes() == (PAPER / name).read_bytes(), name
    run("--output-dir", out, "--verify")
    (out / "tables/paper_numbers.json").write_text("{}")
    failed = run("--output-dir", out, "--verify", check=False)
    assert failed.returncode != 0
    assert "tables/paper_numbers.json" in failed.stderr
    assert (out / "tables/paper_numbers.json").read_text() == "{}"


def test_paper_numbers():
    n = json.loads((PAPER / "tables/paper_numbers.json").read_bytes())
    assert n["discoveries"] == n["h2_grammar_rejected"] == 0
    assert n["h2_folded_windows"] == 179414
    assert n["h2_z30_pass"] == n["h2_grammar_pass"] == 50906
    assert n["h1_vird_full_exploratory_ap55"] == 0.273521
    assert n["h1_vird_full_exploratory_map55"] == 0.385922
    assert n["h1_vird_full_retracted_map55"] == 0.499963
    assert "RETRACTED" in n["h1_retracted"]["status"]
    assert n["h3_auroc_base"] == pytest.approx(0.83571145)
    assert n["h3_auroc_grammar"] == pytest.approx(0.83265252)
    assert (n["h3_known_union"], n["h3_reverse_only"], n["h3_retained"]) == (186, 51, 4444)
    assert n["h3_region_adjusted_significant"] == 0
    assert n["a107_clean_non_seed_pairs"] == 3
    assert n["a107_clean_pairs"] == 4
    assert n["a107_a238_shared_clean_accessions"] == 145
    assert n["a107_mfe_observed"] == pytest.approx(-51.00612237)
    assert n["a107_tree_observed"] == pytest.approx(1.86760529)
    assert [r["mean"] for r in n["a107_nulls"]] == pytest.approx(
        [-33.2991344, 1.1343848, -35.6859295, 1.2364941]
    )
    assert len(n["h2_matrix"]) == 9
    assert [r["id"] for r in n["h2_matrix"] if r["verdict"] == "BLOCKED"] == n["h2_primary"]
    phylo = [r for r in n["h2_alignment_nulls"] if r["null"] == "rscape_phylo_null" and r["n"]]
    assert len(phylo) == 10
    assert all(
        r["changed_gap_draws"] == r["n"] and r["status"] == "MASK_MISMATCH_INCONCLUSIVE"
        for r in phylo
    )
    assert len(n["h2_prior_art"]) == 30
    assert {r["novelty_status"] for r in n["h2_prior_art"]} == {"UNRESOLVED"}


def test_alignment_scope():
    folder = PAPER / "exploratory_alignments"
    assert {p.name for p in folder.iterdir()} == {
        "README.md",
        "A107_clean_fixed.sto",
        "A107_clean_non_seed_denovo.sto",
    }
    assert (
        "BLOCKED EXPLORATORY OBSERVATION — NOT CONFIRMED H2 DISCOVERY, NOT RFAM-READY"
        in (folder / "README.md").read_text()
    )
    for p in folder.glob("*.sto"):
        assert (
            p.read_bytes()
            == (
                ROOT / "experiments/20261226-phase4-falsification/outputs/alignments" / p.name
            ).read_bytes()
        )


def test_rendered_figures():
    pngs = sorted((PAPER / "figures").glob("*.png"))
    assert len(pngs) == 4
    for path in pngs:
        with Image.open(path) as img:
            assert img.size == (4200, 2280)
            assert img.info["dpi"] == pytest.approx((300, 300), abs=0.01)
            assert img.convert("L").getextrema()[0] < 80
        svg = path.with_suffix(".svg").read_text()
        assert "<path" in svg and "<dc:date>" not in svg
