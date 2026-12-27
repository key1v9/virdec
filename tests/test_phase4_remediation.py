"""Independent regression checks for the audit correction and offline replay."""

import csv
import hashlib
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "experiments/20261226-phase4-novelty-v2"
OUT = RUN / "outputs"
NOVELTY = ROOT / "experiments/20261226-phase4-novelty/outputs"
FALSIFY = ROOT / "experiments/20261226-phase4-falsification/outputs"
BUILD = "scripts/build_phase4_remediation.py"
PRIMARY = {"A107", "A238", "A424", "A462", "A602"}


def read(path):
    return json.loads(path.read_text())


def table(name):
    with (OUT / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command(*args, check=True):
    return subprocess.run(
        [sys.executable, *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=check,
        env={**os.environ, "PYTHONHASHSEED": "2718"},
    )


def test_repeat_definitions():
    rows = {r["family"]: r for r in table("repeat_screen_v2.tsv")}
    fields = ("nr98", "literal_adr0005", "period_ge2_no_span_floor", "exploratory_trf_style")
    assert {f: tuple(int(r[k]) for k in fields) for f, r in rows.items()} == {
        "A107": (160, 160, 59, 22),
        "A238": (339, 336, 115, 40),
        "A424": (19, 19, 3, 0),
        "A462": (14, 14, 4, 2),
        "A602": (11, 11, 5, 0),
        "A118": (44, 44, 5, 1),
        "A418": (13, 13, 5, 0),
        "A144": (204, 204, 131, 35),
        "A152": (197, 197, 66, 11),
    }
    assert all(r["dust_masked_nt"] == r["homopolymer_ge6"] == "0" for r in rows.values())
    assert sum(int(r["adapter"]) for r in rows.values()) == 7
    assert len(table("repeat_loci_v2.tsv")) == 1001
    keys = (
        "exact_homotriplet",
        "exploratory_trf_style_sequence",
        "partial_cds",
        "exploratory_trf_style_union_partial",
    )
    assert [int(rows["A107"][k]) for k in keys] == [159, 24, 13, 35]
    for f in PRIMARY:
        assert rows[f]["artifact_clearance_status"] == "UNRESOLVED_REPEAT_DEFINITION_SENSITIVE"
        assert "unpreregistered" in rows[f]["cutoff"]


def test_descriptive_only():
    rows = table("a107_flag_excluded_rscape.tsv")
    assert all(r["analysis"] == "DESCRIPTIVE_EXPLORATORY" for r in rows)
    assert {(r["exclusion"], r["subset"]): (int(r["n"]), int(r["qualifying"])) for r in rows} == {
        ("union", "clean_fixed"): (125, 4),
        ("union", "clean_denovo"): (125, 2),
        ("union", "clean_non_seed_denovo"): (102, 2),
        ("adapters_only", "full_fixed"): (158, 4),
        ("adapters_only", "clean_fixed"): (145, 4),
        ("adapters_only", "clean_denovo"): (145, 4),
        ("adapters_only", "clean_non_seed_denovo"): (119, 3),
    }
    assert read(RUN / "metrics.json")["discoveries"] == 0


def test_prior_art_coverage():
    rows = table("prior_art_coverage_v2.tsv")
    by_pair = {(r["family"], r["comparator"].split()[0]): r for r in rows}
    assert len(rows) == 30
    assert by_pair.keys() == {
        (f, c)
        for f in PRIMARY
        for c in ("Rfam", "Fremin", "Firth", "RNAStructuromeDB", "Canonical", "2023–2026")
    }
    for r in rows:
        assert r["novelty_status"] == "UNRESOLVED"
        assert r["identity_adjudication"] in {"UNRESOLVED", "RAW_ONLY_UNRESOLVED"}
        assert r["coverage_status"] in {"CHECKED", "PARTIAL_COVERAGE", "NOT_COVERED_OR_UNAVAILABLE"}
        assert r["evidence"]
    for f in PRIMARY:
        for c in ("Firth", "RNAStructuromeDB"):
            assert by_pair[f, c]["check_status"].startswith("NOT_TESTED_NO_LOCAL_DB")
    a = by_pair["A107", "Fremin"]["evidence"]
    for text in ("0.371024", "0.370222", "E=0.001", "A107::s14", "5.39e-6", "6.85e-7"):
        assert text in a
    b = by_pair["A238", "Fremin"]["evidence"]
    assert b.count("A238::h255") == 2 and "4/6" in b and "h221" in b
    audit = read(OUT / "comparator_coverage_audit.json")
    assert len(audit["accessions"]) == 361
    assert audit["components"]["A238"]["by_2014"] == ["NC_001426.1", "NC_008294.1", "NC_019922.1"]
    assert audit["literature"]["crossref_rows"] == [75] * 8
    assert (audit["literature"]["keyed"], audit["literature"]["doi_or_id"]) == (175, 173)


def test_novelty_guard_and_archive_formats(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    import run_phase4_novelty as runner

    p = tmp_path / "archive.json"
    for saved in ({"archive": {"x": 1}}, {"x": 1}):
        p.write_text(json.dumps(saved))
        assert runner.load_offline_archive(p) == {"x": 1}
    with pytest.raises(FileExistsError):
        runner.run(tmp_path)
    assert list(tmp_path.iterdir()) == [p]


def test_wrapped_offline_replay(tmp_path):
    archive = NOVELTY / "literature_queries.json"
    run = tmp_path / "offline replay"
    args = [
        "scripts/run_phase4_novelty.py",
        "--run-dir",
        str(run),
        "--offline-archive",
        str(archive),
    ]
    command(*args)
    config = read(run / "config.json")
    assert config["argv"][1:] == args
    assert shlex.split((run / "command.txt").read_text().splitlines()[1]) == config["argv"]
    assert config["source"] == {
        p: sha(ROOT / p)
        for p in ("scripts/run_phase4_novelty.py", "src/virdec/falsify/artifacts.py")
    }
    for name in ("tier1_genomes.fna", "viral.1.genomic.gbff.gz"):
        with (ROOT / "data/raw/refseq_viral" / name).open("rb") as f:
            assert config["input_sha256"][name] == hashlib.file_digest(f, "sha256").hexdigest()
    assert config["input_sha256"]["offline_archive"] == sha(archive)
    assert read(run / "outputs" / archive.name)["archive"] == read(archive)["archive"]
    for name in ("artifact_locus_flags.tsv", "artifact_screen_summary.tsv"):
        assert sha(run / "outputs" / name) == sha(NOVELTY / name)


def test_rebuild_and_verification(tmp_path):
    run = tmp_path / "replay"
    args = (BUILD, "--output-dir", run)
    command(*args)
    rebuilt = run / "outputs"
    assert {p.relative_to(rebuilt): p.read_bytes() for p in rebuilt.rglob("*") if p.is_file()} == {
        p.relative_to(OUT): p.read_bytes() for p in OUT.rglob("*") if p.is_file()
    }
    assert "FileExistsError" in command(*args, check=False).stderr
    command(*args, "--verify")
    (rebuilt / "repeat_screen_v2.tsv").write_text("changed")
    assert command(*args, "--verify", check=False).returncode != 0


def test_frozen_manifests_and_source_gap():
    for folder, expected in (
        (FALSIFY, "ccc9261341b61dcfa55a5e18f9ba8d6815729abe2c8b69a92aecdf8d3dacf12b"),
        (NOVELTY, "3a05cf4e2e766e8962e069a2de83f1c46d2a53a46dcd05060adb69505ee277c2"),
    ):
        manifest = folder / "checksums.json"
        assert sha(manifest) == expected
        assert read(manifest) == {
            str(p.relative_to(folder)): sha(p)
            for p in folder.rglob("*")
            if p.is_file() and p != manifest
        }
    runner = "scripts/run_phase4_falsification.py"
    assert "668b0529" in command(runner, "verify").stderr
    strict = command(runner, "verify", "--check-sources", check=False)
    assert strict.returncode != 0 and "Source checksum mismatch" in strict.stderr
