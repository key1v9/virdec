from __future__ import annotations

import hashlib
import json
import re
import tarfile
import tempfile
from pathlib import Path

import pytest

from virdec.tools import run_tool

REPO_ROOT = Path(__file__).resolve().parents[1]
MANIFEST_PATH = REPO_ROOT / "data" / "manifests" / "fremin2023_manifest.json"
RAW_FREMIN_DIR = REPO_ROOT / "data" / "raw" / "fremin2023"

SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
MD5_RE = re.compile(r"^[0-9a-f]{32}$")


def _hashes(path: Path) -> tuple[str, str]:
    sha = hashlib.sha256()
    md5 = hashlib.md5()
    with path.open("rb") as f:
        while chunk := f.read(1024 * 1024):
            sha.update(chunk)
            md5.update(chunk)
    return sha.hexdigest(), md5.hexdigest()


def test_fremin2023_manifest_schema_and_counts() -> None:
    assert MANIFEST_PATH.is_file(), f"Missing {MANIFEST_PATH}"
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))

    assert "Fremin" in manifest["dataset"]
    assert manifest["doi"] == "10.1016/j.csbj.2023.11.010"
    assert manifest["pmid"] == 38047235
    assert manifest["pmcid"] == "PMC10690425"
    assert manifest["source_base_url"].startswith(
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC10690425."
    )
    assert manifest["fallback_europe_pmc_url"].startswith(
        "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10690425/"
    )

    cm = manifest["cm_summary"]
    assert cm["dnavirus_cms"] == 8_495
    assert cm["rnavirus_cms"] == 1_511
    assert cm["total_cms"] == 10_006
    assert cm["dnavirus_cms"] + cm["rnavirus_cms"] == cm["total_cms"]
    assert cm["dnavirus_stockholm_alignments"] == 8_495
    assert cm["rnavirus_stockholm_alignments"] == 1_511
    assert cm["all_calibrated"] is True
    assert cm["needs_cmcalibrate"] is False

    dna = cm["dnavirus"]
    assert dna["model_count"] == dna["unique_names"] == 8_495
    assert dna["name_prefix"] == "DNAVirus_"
    assert dna["all_calibrated"] is True
    assert dna["needs_cmcalibrate"] is False
    assert dna["calibration_lines"] == {
        "ECMLC": 8_495,
        "ECMGC": 8_495,
        "ECMLI": 8_495,
        "ECMGI": 8_495,
    }
    assert dna["cmstat_e001_verified_models"] == 8_495

    rna = cm["rnavirus"]
    assert rna["model_count"] == rna["unique_names"] == 1_511
    assert rna["name_prefix"] == "RNAVirus_"
    assert rna["all_calibrated"] is True
    assert rna["needs_cmcalibrate"] is False
    assert rna["calibration_lines"] == {
        "ECMLC": 1_511,
        "ECMGC": 1_511,
        "ECMLI": 1_511,
        "ECMGI": 1_511,
    }
    assert rna["cmstat_e001_verified_models"] == 1_511

    tables = manifest["metadata_tables_summary"]["mmc6_supplementary_table_1_nonempty_rows"]
    assert tables["DNAVirusCharacteristics"] == 8_496  # 1 header + 8,495 csRNAs
    assert tables["RNAVirusCharateristics"] == 1_512  # 1 header + 1,511 csRNAs

    smoke = manifest["cmsearch_smoke_test"]
    assert smoke["status"] == "passed"
    assert str(smoke["infernal_version"]).startswith("1.1.")
    assert smoke["rnavirus_full_db_test"]["expected_model"] == "RNAVirus_1000"
    assert smoke["rnavirus_full_db_test"]["hit_evalue"] < 1e-10
    assert smoke["dnavirus_subset_test"]["expected_model"] == "DNAVirus_1"
    assert smoke["dnavirus_subset_test"]["hit_evalue"] < 1e-10

    assert len(manifest["raw_downloads"]) >= 7
    for entry in manifest["raw_downloads"]:
        assert entry["url"].startswith("https://")
        assert entry["size_bytes"] > 0
        assert SHA256_RE.match(entry["sha256"]), f"Invalid sha256 in {entry}"
        assert MD5_RE.match(entry["md5"]), f"Invalid md5 in {entry}"

    derived_by_path = {d["relative_path"]: d for d in manifest["derived_files"]}
    assert {
        "data/raw/fremin2023/DNAVirus.cm",
        "data/raw/fremin2023/RNAVirus.cm",
        "data/raw/fremin2023/fremin2023_all.cm",
    }.issubset(derived_by_path)
    for entry in manifest["derived_files"]:
        assert entry["size_bytes"] > 0
        assert SHA256_RE.match(entry["sha256"]), f"Invalid sha256 in {entry}"
        assert entry["all_calibrated"] is True

    assert (
        derived_by_path["data/raw/fremin2023/DNAVirus.cm"]["size_bytes"]
        + derived_by_path["data/raw/fremin2023/RNAVirus.cm"]["size_bytes"]
        == derived_by_path["data/raw/fremin2023/fremin2023_all.cm"]["size_bytes"]
    )

    disk = manifest["disk_usage_summary"]
    assert disk["raw_downloads_bytes"] == sum(d["size_bytes"] for d in manifest["raw_downloads"])
    assert disk["derived_cm_files_bytes"] == sum(d["size_bytes"] for d in manifest["derived_files"])
    assert disk["total_bytes"] == disk["raw_downloads_bytes"] + disk["derived_cm_files_bytes"]


def test_raw_fremin2023_files_match_manifest_and_cmsearch() -> None:
    if not RAW_FREMIN_DIR.is_dir():
        pytest.skip("data/raw/fremin2023 not present locally (gitignored raw cache)")

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))

    for entry in manifest["raw_downloads"]:
        path = REPO_ROOT / entry["relative_path"]
        assert path.is_file(), f"Missing raw file {path}"
        assert path.stat().st_size == entry["size_bytes"], f"Size mismatch for {path}"
        sha256_hex, md5_hex = _hashes(path)
        assert sha256_hex == entry["sha256"], f"SHA-256 mismatch for {path}"
        assert md5_hex == entry["md5"], f"MD5 mismatch for {path}"

    for entry in manifest["derived_files"]:
        path = REPO_ROOT / entry["relative_path"]
        assert path.is_file(), f"Missing derived CM file {path}"
        assert path.stat().st_size == entry["size_bytes"], f"Size mismatch for {path}"
        sha256_hex, _ = _hashes(path)
        assert sha256_hex == entry["sha256"], f"SHA-256 mismatch for {path}"

        cm_blocks = 0
        with path.open("rb") as f:
            for line in f:
                if line.startswith(b"INFERNAL1/a"):
                    cm_blocks += 1
        assert cm_blocks == entry["cm_count"], f"CM block count mismatch in {path}"

    # Independent live cmsearch check using Infernal 1.1.5 via virdec.tools.run_tool
    with tarfile.open(RAW_FREMIN_DIR / "mmc4.zip", "r:gz") as tf:
        sto_file = tf.extractfile("FileforPaper/RNAVirus_1000.sto")
        assert sto_file is not None
        sto_lines = sto_file.read().decode("utf-8").splitlines()

    query_seq = ""
    for line in sto_lines:
        if line and not line.startswith(("#", "//")):
            parts = line.split()
            if len(parts) == 2:
                candidate = parts[1].replace("-", "").replace(".", "").upper()
                if len(candidate) >= 25:
                    query_seq = candidate
                    break
    assert len(query_seq) >= 25

    with tempfile.TemporaryDirectory() as tmp_str:
        tmp = Path(tmp_str)
        sub_cm = tmp / "rnavirus_first3.cm"
        kept: list[str] = []
        slashes = 0
        with (RAW_FREMIN_DIR / "RNAVirus.cm").open("r", encoding="utf-8") as f:
            for line in f:
                kept.append(line)
                if line.strip() == "//":
                    slashes += 1
                    if slashes == 6:  # 3 CMs (CM block + filter p7 HMM block each)
                        break
        sub_cm.write_text("".join(kept), encoding="utf-8")

        fa = tmp / "q.fa"
        tbl = tmp / "hits.tbl"
        fa.write_text(f">q_rnavirus_1000\n{query_seq}\n", encoding="utf-8")
        proc = run_tool(
            "cmsearch", "--cpu", "2", "--noali", "-E", "0.01", "--tblout", tbl, sub_cm, fa
        )
        assert proc.returncode == 0
        hits = [
            ln.split()
            for ln in tbl.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.startswith("#")
        ]
        assert any(h[2] == "RNAVirus_1000" and float(h[15]) < 1e-10 for h in hits)
