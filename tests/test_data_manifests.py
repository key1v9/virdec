from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
MANIFEST_DIR = REPO_ROOT / "data" / "manifests"
RAW_DIR = REPO_ROOT / "data" / "raw"

SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
RFAM_ACC_RE = re.compile(r"^RF[0-9]{5}$")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def test_rfam_manifest_and_viral_table() -> None:
    manifest_path = MANIFEST_DIR / "rfam_manifest.json"
    tsv_path = MANIFEST_DIR / "rfam_viral_families.tsv"
    assert manifest_path.is_file(), f"Missing {manifest_path}"
    assert tsv_path.is_file(), f"Missing {tsv_path}"

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["dataset"] == "Rfam"
    assert str(manifest["release_version"]).startswith("15.")
    assert manifest["source_base_url"].startswith("https://ftp.ebi.ac.uk/pub/databases/Rfam/")
    assert manifest["total_rfam_families"] >= 4000

    for entry in [*manifest["raw_downloads"], *manifest["derived_files"]]:
        assert entry["size_bytes"] > 0
        assert SHA256_RE.match(entry["sha256"]), f"Invalid sha256 in {entry}"

    tsv_entry = next(
        d
        for d in manifest["derived_files"]
        if d["relative_path"] == "data/manifests/rfam_viral_families.tsv"
    )
    assert tsv_path.stat().st_size == tsv_entry["size_bytes"]
    assert _sha256(tsv_path) == tsv_entry["sha256"]

    with tsv_path.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    summary = manifest["viral_families_summary"]
    assert len(rows) == summary["total_included"] == tsv_entry["rows"]
    assert len(rows) >= 200

    required_cols = {
        "rfam_acc",
        "rfam_id",
        "description",
        "type",
        "clan_acc",
        "num_seed",
        "seed_length",
        "avg_pid",
        "tax_lineage",
        "ambiguous_flag",
    }
    assert required_cols.issubset(rows[0].keys())

    accs = [r["rfam_acc"] for r in rows]
    assert len(accs) == len(set(accs)), "Duplicate rfam_acc entries found"
    for r in rows:
        assert RFAM_ACC_RE.match(r["rfam_acc"])
        assert int(r["num_seed"]) >= 1
        assert int(r["seed_length"]) >= 10
        pid = float(r["avg_pid"])
        assert 0.0 < pid <= 100.0
        assert r["tax_lineage"].strip() != ""
        assert r["ambiguous_flag"] in {"true", "false"}

    acc_set = set(accs)
    # Must include landmark viral & phage positive-control families across diverse classes
    for expected_acc in ("RF00061", "RF00164", "RF00220", "RF00507", "RF00525", "RF02359"):
        assert expected_acc in acc_set, f"Missing landmark viral Rfam family {expected_acc}"

    # Must exclude non-viral host/universal traps
    for excluded_acc in ("RF00001", "RF00005", "RF01992", "RF02682"):
        assert excluded_acc not in acc_set, f"Non-viral family {excluded_acc} leaked into table"


def test_refseq_viral_manifest_and_tier1_index() -> None:
    manifest_path = MANIFEST_DIR / "refseq_viral_manifest.json"
    index_path = MANIFEST_DIR / "refseq_tier1_index.tsv.gz"
    assert manifest_path.is_file(), f"Missing {manifest_path}"
    assert index_path.is_file(), f"Missing {index_path}"

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["dataset"] == "NCBI RefSeq Viral"
    assert int(manifest["release_number"]) >= 200
    assert manifest["release_date"] != "unknown"

    for entry in [*manifest["raw_downloads"], *manifest["derived_files"]]:
        assert entry["size_bytes"] > 0
        assert SHA256_RE.match(entry["sha256"]), f"Invalid sha256 in {entry}"

    idx_entry = next(
        d
        for d in manifest["derived_files"]
        if d["relative_path"] == "data/manifests/refseq_tier1_index.tsv.gz"
    )
    assert index_path.stat().st_size == idx_entry["size_bytes"]
    assert _sha256(index_path) == idx_entry["sha256"]

    with gzip.open(index_path, "rt", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    t1 = manifest["tier1_summary"]
    assert len(rows) == t1["total_genomes"] == idx_entry["rows"]
    assert t1["total_coding_bp"] + t1["total_noncoding_bp"] == t1["total_bp"]
    assert sum(v["genomes"] for v in t1["counts_by_realm"].values()) == t1["total_genomes"]
    assert sum(v["total_bp"] for v in t1["counts_by_realm"].values()) == t1["total_bp"]

    accs = [r["accession"] for r in rows]
    assert len(accs) == len(set(accs)), "Duplicate RefSeq accessions in Tier 1 index"

    total_bp = 0
    total_cds = 0
    categories = set()
    for r in rows:
        length_bp = int(r["length_bp"])
        coding_bp = int(r["coding_bp"])
        cds_count = int(r["cds_count"])
        assert length_bp > 0
        assert 0 <= coding_bp <= length_bp
        assert cds_count >= 0
        if r["realm"] != "Riboviria":
            assert length_bp < 15_000, f"Non-Riboviria Tier 1 genome {r['accession']} >= 15 kb"
        total_bp += length_bp
        total_cds += cds_count
        categories.add(r["tier1_category"])

    assert total_bp == t1["total_bp"]
    assert total_cds == t1["total_cds_features"]
    assert {"riboviria_rna", "ssrna_phage", "small_ssdna_phage"}.issubset(categories)


def test_raw_rfam_files_match_manifest() -> None:
    rfam_raw = RAW_DIR / "rfam"
    if not rfam_raw.is_dir():
        pytest.skip("data/raw/rfam not present locally (gitignored raw cache)")

    manifest = json.loads((MANIFEST_DIR / "rfam_manifest.json").read_text(encoding="utf-8"))
    for entry in [*manifest["raw_downloads"], *manifest["derived_files"]]:
        path = REPO_ROOT / entry["relative_path"]
        assert path.is_file(), f"Missing file {path}"
        assert path.stat().st_size == entry["size_bytes"], f"Size mismatch for {path}"
        assert _sha256(path) == entry["sha256"], f"SHA-256 mismatch for {path}"

    viral_seed = rfam_raw / "rfam_viral.seed"
    ac_count = 0
    with viral_seed.open("rb") as f:
        for line in f:
            if line.startswith(b"#=GF AC"):
                ac_count += 1
    assert ac_count == manifest["viral_families_summary"]["total_included"]


def test_raw_refseq_viral_files_match_manifest() -> None:
    refseq_raw = RAW_DIR / "refseq_viral"
    if not refseq_raw.is_dir():
        pytest.skip("data/raw/refseq_viral not present locally (gitignored raw cache)")

    manifest = json.loads((MANIFEST_DIR / "refseq_viral_manifest.json").read_text(encoding="utf-8"))
    for entry in [*manifest["raw_downloads"], *manifest["derived_files"]]:
        path = REPO_ROOT / entry["relative_path"]
        assert path.is_file(), f"Missing file {path}"
        assert path.stat().st_size == entry["size_bytes"], f"Size mismatch for {path}"
        assert _sha256(path) == entry["sha256"], f"SHA-256 mismatch for {path}"

    t1 = manifest["tier1_summary"]
    fna_headers = 0
    with (refseq_raw / "tier1_genomes.fna").open("r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                fna_headers += 1
    assert fna_headers == t1["total_genomes"]

    bed_intervals = 0
    with (refseq_raw / "tier1_cds.bed").open("r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            assert int(parts[0 + 1]) < int(parts[0 + 2])
            bed_intervals += 1
    assert bed_intervals == t1["total_cds_intervals"]
