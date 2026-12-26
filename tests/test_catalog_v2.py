"""Check the saved evidence independently of the v2 summarizers."""

import csv
import hashlib
import json
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

import pytest

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "experiments/20261226-h2-catalog-v2"
OUT = RUN / "outputs"
H2 = ROOT / "experiments/20261226-h2-discover-candidates"


def table(name):
    with (OUT / name).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def catalog():
    return {row["id"]: row for row in json.loads((OUT / "candidate_catalog_v2.json").read_text())}


def test_rebuild(tmp_path):
    rebuilt = tmp_path / "replay"
    subprocess.run(
        [sys.executable, "scripts/build_catalog_v2.py", "--output-dir", str(rebuilt)],
        env={**os.environ, "PYTHONHASHSEED": "2718"},
        cwd=ROOT,
        check=True,
    )

    def contents(path):
        return {p.relative_to(path): p.read_bytes() for p in path.rglob("*") if p.is_file()}

    assert contents(rebuilt) == contents(RUN)


def test_checksums():
    manifest = json.loads((OUT / "checksums.json").read_text())
    assert manifest == {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in OUT.iterdir()
        if p.name != "checksums.json"
    }
    for name, digest in json.loads((RUN / "config.json").read_text())["source_sha256"].items():
        assert hashlib.sha256((H2 / name).read_bytes()).hexdigest() == digest
    with ZipFile(OUT / "h2_evidence.zip") as archive:
        pins = json.loads((H2 / "outputs/checksums.json").read_text())
        assert sum(key.endswith(".py") for key in archive.namelist()) == 23
        for key in archive.namelist():
            if key.startswith("outputs/"):
                assert (
                    hashlib.sha256(archive.read(key)).hexdigest()
                    == pins[key.removeprefix("outputs/")]
                )


def test_dual_screens():
    cat = catalog()
    assert len(cat) == 21
    assert len(table("cluster_evidence.tsv")) == 22
    negative = {i for i, r in cat.items() if r["component_passes_elib_and_ga"]}
    assert {i for i in negative if not cat[i]["passes_strict_raw_rfam_e001"]} == {
        "A107",
        "A118",
        "A238",
        "B040",
    }
    assert {i for i in negative if cat[i]["passes_strict_raw_rfam_e001"]} == {
        "A424",
        "A462",
        "A602",
        "A346",
        "A418",
        "A457",
        "A473",
        "C238",
    }
    assert {i for i in negative if cat[i]["rscape_supplied_cov_pairs"]} == {
        "A107",
        "A238",
        "A424",
        "A462",
        "A602",
    }
    merged = cat["A107"]
    assert merged["strict_raw_rfam_e001_hits"] == 4
    assert merged["component_rfam_raw_e001_hits"] == 7
    assert merged["component_rfam_min_elib_model"] == "IRES_Bip"
    assert merged["component_rfam_min_elib_label"].startswith("A131::")
    assert merged["component_rfam_min_elib"] == pytest.approx(0.044869, abs=1e-6)
    r = cat["A238"]
    assert (r["fremin_modal_model"], r["fremin_modal_hits"]) == ("RNAVirus_630", 6)
    assert r["fremin_modal_min_elib"] == pytest.approx(0.040953, abs=1e-6)
    assert (r["fremin_min_elib_model"], r["fremin_min_elib_strand"]) == ("DNAVirus_4811", "-")
    assert r["fremin_min_elib"] == pytest.approx(0.014743, abs=1e-6)
    for row in table("candidate_catalog_v2.tsv"):
        assert row == {
            k: (",".join(v) if isinstance(v, list) else "" if v is None else str(v))
            for k, v in cat[row["id"]].items()
        }


def test_batch_evidence():
    rows = table("batched_cmsearch_hits.tsv")
    assert Counter(r["library"] for r in rows) == {"rfam": 43, "fremin": 495}
    with ZipFile(OUT / "h2_evidence.zip") as archive:
        for lib in ("rfam", "rfam_ga", "fremin"):
            raw = archive.read(f"outputs/searches/all_recruited.{lib}.tbl").decode()
            assert raw.rstrip().endswith("# [ok]")
            fields = [
                line.split() for line in raw.splitlines() if line and not line.startswith("#")
            ]
            assert fields == [list(r.values())[2:20] for r in rows if r["library"] == lib]
    for r in catalog().values():
        for lib, m in (("rfam", 4336), ("fremin", 10006)):
            component = [
                h for h in rows if h["cluster_id"] in r["cluster_ids"] and h["library"] == lib
            ]
            raw = sum(float(h["e_batch"]) < 0.01 for h in component)
            adjusted = [m * float(h["e_batch"]) * int(h["cluster_bp"]) / 231408 for h in component]
            assert r[f"component_{lib}_raw_e001_hits"] == raw
            assert r[f"component_passes_strict_raw_{lib}_e001"] is (raw == 0)
            assert r[f"component_{lib}_elib_hits"] == sum(e < 0.01 for e in adjusted)
            if adjusted:
                assert r[f"component_{lib}_min_elib"] == pytest.approx(min(adjusted))
            else:
                assert r[f"component_{lib}_min_elib"] is None


def test_stage1():
    cat = catalog()
    assert json.loads((RUN / "metrics.json").read_text())["stage1_boundary_rows"] == 1
    for cid, n, pairs in (
        ("A107", 0, 0),
        ("A238", 11, 12),
        ("A424", 2, 3),
        ("A462", 0, 0),
        ("A602", 0, 0),
    ):
        row = cat[cid]
        assert not row["stage1_uncovered_accessions"]
        for group in ("raw", "nr98"):
            assert row[f"stage1_fremin_{group}_overlaps"] == n
            assert row[f"stage1_fremin_{group}_intersections"] == pairs
            assert row[f"stage1_rfam_{group}_overlaps"] == 0
    rows = table("stage1_recruit_overlaps.tsv")
    assert len(rows) == 196
    assert any(h["strand"] != h["mask_strand"] for h in rows)
    for h in rows:
        assert (
            int(h["overlap_nt"])
            == min(int(h["end"]), int(h["mask_end"])) - max(int(h["start"]), int(h["mask_start"]))
            > 0
        )


def test_supplied_and_off_structure():
    cat = catalog()
    assert cat["A238"]["rscape_supplied_min_evalue"] == 5.72088e-6
    assert cat["A238"]["rscape_offstruct_min_evalue"] == 7.89014e-28
    assert cat["A238"]["rscape_offstruct_suspect_sl_pairs"] == 19
    assert cat["A107"]["rscape_offstruct_suspect_sl_pairs"] == 11
    rows = table("rscape_significant_pairs.tsv")
    assert len(rows) == 98
    assert sum(r["in_supplied"] == "True" for r in rows) == 23
    for r in rows:
        assert int(r["d"]) == int(r["right"]) - int(r["left"])
        assert r["suspect_sl_flag"] == str(int(r["d"]) <= 3 or float(r["canonical_pct"]) < 50)
        assert float(r["E-value"]) < 0.05
    for i, row in cat.items():
        for group, flag in (("supplied", "True"), ("offstruct", "False")):
            es = [float(r["E-value"]) for r in rows if r["id"] == i and r["in_supplied"] == flag]
            assert row[f"rscape_{group}_cov_pairs"] == len(es)
            assert row[f"rscape_{group}_min_evalue"] == min(es, default=None)


def test_grammar_productions():
    grammar = json.loads((OUT / "grammar_rules_catalog.json").read_text())
    h2 = json.loads((H2 / "outputs/candidate_catalog.json").read_text())
    scopes = {r["id"]: {r["id"] + "::" + key for key in r["nr98"]} for r in h2}
    assert grammar["families"].keys() == scopes.keys() == catalog().keys()
    scopes["corpus"] = set.union(*scopes.values())
    summary = table("grammar_rules_summary.tsv")
    for cid, data in {**grammar["families"], "corpus": grammar["corpus"]}.items():
        assert data["loci"].keys() == scopes[cid]
        for method in ("tree_repair", "structural_repair"):
            rules = data[method]
            df = Counter(k for locus in data["loci"].values() for k in locus[method])
            assert df == {r["rule"]: r["document_frequency"] for r in rules}
            assert all(
                " -> " in r["production"]
                and r["depth"] >= 1
                and r["expanded_length"] >= 2
                and r["expanded"]
                and isinstance(r["mdl_bits_saved"], float)
                for r in rules
            )
            top = [r for r in summary if r["id"] == cid and r["grammar"] == method]
            assert top and top[0]["production"] == rules[0]["production"]
            assert int(top[0]["document_frequency"]) >= 2
