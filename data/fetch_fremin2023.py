#!/usr/bin/env python3
"""Deterministic, idempotent fetcher and validator for Fremin, Bhatt & Kyrpides (2023) csRNAs.

Downloads the supplementary covariance models, Stockholm alignments, genomic BED coordinates,
and Excel metadata tables for the 10,006 viral and phage candidate structured RNAs (csRNAs)
from Fremin, Bhatt & Kyrpides (2023), *Comput Struct Biotechnol J* 21:5630-5639
(DOI: 10.1016/j.csbj.2023.11.010, PMID: 38047235, PMCID: PMC10690425) via the pinned
NIH/NCBI PMC Cloud Service AWS Open Data bucket (``PMC10690425.1``) into
``data/raw/fremin2023/`` (gitignored), extracts ready-to-search Infernal CM databases
(``DNAVirus.cm``, ``RNAVirus.cm``, and combined ``fremin2023_all.cm``), verifies CM counts,
calibration headers (``ECMLC``/``ECMGC``/``ECMLI``/``ECMGI``), ``cmstat -E 0.01``, and a live
``cmsearch`` smoke test via ``virdec.tools.run_tool``, and writes
``data/manifests/fremin2023_manifest.json``.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import shutil
import statistics
import sys
import tarfile
import tempfile
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any

from virdec.tools import run_tool, tool_version

PMCID = "PMC10690425"
PMC_VERSION = "1"
PMID = 38047235
DOI = "10.1016/j.csbj.2023.11.010"
GITHUB_REPO_URL = "https://github.com/bfremin-lbl/csRNAs-in-Viruses-and-Phage"
DEFAULT_PMC_S3_BASE_URL = f"https://pmc-oa-opendata.s3.amazonaws.com/{PMCID}.{PMC_VERSION}"
EUROPE_PMC_FALLBACK_ZIP_URL = (
    f"https://www.ebi.ac.uk/europepmc/webservices/rest/{PMCID}/supplementaryFiles"
)

EXPECTED_DNA_CMS = 8_495
EXPECTED_RNA_CMS = 1_511
EXPECTED_TOTAL_CMS = EXPECTED_DNA_CMS + EXPECTED_RNA_CMS

# Note on publisher JATS XML packaging quirk:
# In PMC10690425.1.xml, Elsevier prepended Supplementary Fig. 1 to the caption list, shifting
# XML captions off by one relative to mmc1..mmc9, and gave gzipped POSIX tarballs (.tar.gz) a
# `.zip` extension (`mime-subtype="gzip"`). Actual verified contents of each file:
RAW_FILE_SPECS: tuple[dict[str, Any], ...] = (
    {
        "filename": "PMC10690425.1.json",
        "role": "PMC Open Data version metadata and official NLM MD5 inventory",
        "actual_format": "json",
    },
    {
        "filename": "mmc2.zip",
        "role": (
            "Supplementary File 2: 8,495 IMG/VR DNA virus/phage Stockholm alignments "
            "(alignments/DNAVirus_*) and calibrated Infernal CM file (alignments/DNAVirus.cm)"
        ),
        "actual_format": "tar.gz (named .zip by publisher)",
    },
    {
        "filename": "mmc4.zip",
        "role": (
            "Supplementary File 4: 1,511 RNA virus Stockholm alignments "
            "(FileforPaper/RNAVirus_*.sto) and calibrated Infernal CM file "
            "(FileforPaper/covaryingall.cm)"
        ),
        "actual_format": "tar.gz (named .zip by publisher)",
    },
    {
        "filename": "mmc5.zip",
        "role": (
            "Supplementary File 5: BED file (allcombined.bed) of identified csRNA positions "
            "across IMG/VR"
        ),
        "actual_format": "tar.gz (named .zip by publisher)",
    },
    {
        "filename": "mmc6.xlsx",
        "role": (
            "Supplementary Table 1: General characterizations of the 8,495 DNAVirus and "
            "1,511 RNAVirus csRNAs, known Rfam/HMP2 overlaps, RNA-seq RPKM, and source DOIs"
        ),
        "actual_format": "xlsx",
    },
    {
        "filename": "mmc7.xlsx",
        "role": (
            "Supplementary Table 2: BLASTx results (FinalblastX) for csRNAs sharing "
            "similarity (E < 0.05) with nr protein database"
        ),
        "actual_format": "xlsx",
    },
    {
        "filename": "mmc8.xlsx",
        "role": (
            "Supplementary Table 3: Likely cis-regulatory csRNAs within 25 bp upstream of "
            "genes, palindromic csRNAs, and opposing-strand overlapping pairs"
        ),
        "actual_format": "xlsx",
    },
    {
        "filename": "mmc9.docx",
        "role": "Supplemental Information captions for Supplementary Tables 1-3 and Files 1-5",
        "actual_format": "docx",
    },
)

SKIPPED_DIAGRAM_PDFS: tuple[dict[str, Any], ...] = (
    {
        "filename": "mmc1.pdf",
        "url": f"{DEFAULT_PMC_S3_BASE_URL}/mmc1.pdf",
        "size_bytes": 109_252_403,
        "role": "Supplementary File 1: PDF structure diagrams of IMG/VR DNAVirus candidates",
        "reason_skipped": "Visual PDF figure bundle (109.3 MB); non-essential for cmsearch masking",
    },
    {
        "filename": "mmc3.pdf",
        "url": f"{DEFAULT_PMC_S3_BASE_URL}/mmc3.pdf",
        "size_bytes": 17_280_577,
        "role": "Supplementary File 3: PDF structure diagrams of RNAVirus candidates",
        "reason_skipped": "Visual PDF figure bundle (17.3 MB); non-essential for cmsearch masking",
    },
)


def _hash_file(path: Path) -> tuple[str, str]:
    """Return ``(sha256_hex, md5_hex)`` of ``path`` in a single streaming pass."""
    sha = hashlib.sha256()
    md5 = hashlib.md5()
    with path.open("rb") as f:
        while chunk := f.read(1024 * 1024):
            sha.update(chunk)
            md5.update(chunk)
    return sha.hexdigest(), md5.hexdigest()


def sha256_file(path: Path) -> str:
    return _hash_file(path)[0]


def download_file(url: str, dest: Path, force: bool = False) -> bool:
    """Download ``url`` to ``dest`` atomically if missing or ``force=True``."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return False
    part = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "virdec-fetch-fremin2023/0.1"})
    with urllib.request.urlopen(req, timeout=300) as resp, part.open("wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    if part.stat().st_size == 0:
        part.unlink(missing_ok=True)
        raise RuntimeError(f"Downloaded empty file from {url}")
    part.replace(dest)
    return True


def _download_from_europe_pmc_fallback(raw_dir: Path, needed_files: list[str]) -> None:
    """Fallback extractor via Europe PMC supplementaryFiles ZIP bundle if S3 is unreachable."""
    bundle_part = raw_dir / "PMC10690425_SupplementaryFiles.zip.part"
    req = urllib.request.Request(
        EUROPE_PMC_FALLBACK_ZIP_URL, headers={"User-Agent": "virdec-fetch-fremin2023/0.1"}
    )
    with urllib.request.urlopen(req, timeout=900) as resp, bundle_part.open("wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    try:
        with zipfile.ZipFile(bundle_part) as zf:
            available = set(zf.namelist())
            for fname in needed_files:
                if fname not in available:
                    continue
                target = raw_dir / fname
                part = target.with_suffix(target.suffix + ".part")
                with zf.open(fname) as src, part.open("wb") as dst:
                    shutil.copyfileobj(src, dst, length=1024 * 1024)
                part.replace(target)
    finally:
        bundle_part.unlink(missing_ok=True)


def _extract_tar_member(
    archive_path: Path,
    member_name: str,
    dest_path: Path,
    *,
    force: bool = False,
) -> tuple[bool, int]:
    """Extract a single member from a ``.tar.gz`` archive atomically if missing or forced.

    Also counts non-CM regular files in the archive in the same metadata scan.
    """
    with tarfile.open(archive_path, "r:gz") as tf:
        members = tf.getmembers()
        target_member = next((m for m in members if m.name == member_name), None)
        if target_member is None:
            raise RuntimeError(f"Member {member_name!r} not found in {archive_path}")
        other_files = sum(1 for m in members if m.isfile() and m.name != member_name)
        if dest_path.exists() and dest_path.stat().st_size == target_member.size and not force:
            return False, other_files
        src = tf.extractfile(target_member)
        if src is None:
            raise RuntimeError(f"Could not read {member_name!r} from {archive_path}")
        part = dest_path.with_suffix(dest_path.suffix + ".part")
        with src, part.open("wb") as out:
            shutil.copyfileobj(src, out, length=1024 * 1024)
        if part.stat().st_size != target_member.size:
            part.unlink(missing_ok=True)
            raise RuntimeError(
                f"Size mismatch extracting {member_name}: "
                f"{part.stat().st_size} != {target_member.size}"
            )
        part.replace(dest_path)
        return True, other_files


def _build_combined_cm(
    dna_cm_path: Path, rna_cm_path: Path, combined_path: Path, *, force: bool = False
) -> bool:
    expected_size = dna_cm_path.stat().st_size + rna_cm_path.stat().st_size
    if combined_path.exists() and combined_path.stat().st_size == expected_size and not force:
        return False
    part = combined_path.with_suffix(combined_path.suffix + ".part")
    with part.open("wb") as out:
        for src_path in (dna_cm_path, rna_cm_path):
            with src_path.open("rb") as src:
                shutil.copyfileobj(src, out, length=1024 * 1024)
    if part.stat().st_size != expected_size:
        part.unlink(missing_ok=True)
        raise RuntimeError(f"Combined CM size mismatch: {part.stat().st_size} != {expected_size}")
    part.replace(combined_path)
    return True


def inspect_cm_file(cm_path: Path, expected_prefix: str) -> tuple[dict[str, Any], set[str]]:
    """Parse ``INFERNAL1/a`` blocks, calibration tags, and verify ``cmstat -E 0.01``."""
    model_count = 0
    format_headers: Counter[str] = Counter()
    cm_names: list[str] = []
    clens: list[int] = []
    nseqs: list[int] = []
    cal_counts: Counter[str] = Counter()
    uncalibrated_models: list[str] = []

    in_cm_header = False
    cur_name: str | None = None
    cur_cal_modes: set[str] = set()

    with cm_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("INFERNAL1/a"):
                if cur_name is not None and len(cur_cal_modes) < 4:
                    uncalibrated_models.append(cur_name)
                model_count += 1
                format_headers[line.strip()] += 1
                in_cm_header = True
                cur_name = None
                cur_cal_modes = set()
            elif line.startswith("HMMER3/f"):
                in_cm_header = False
            elif in_cm_header:
                if line.startswith("NAME "):
                    cur_name = line.split()[1]
                    cm_names.append(cur_name)
                elif line.startswith("CLEN "):
                    clens.append(int(line.split()[1]))
                elif line.startswith("NSEQ "):
                    nseqs.append(int(line.split()[1]))
                elif line.startswith(("ECMLC ", "ECMGC ", "ECMLI ", "ECMGI ")):
                    tag = line.split()[0]
                    cal_counts[tag] += 1
                    cur_cal_modes.add(tag)
                elif line.startswith("CM"):
                    in_cm_header = False

    if cur_name is not None and len(cur_cal_modes) < 4:
        uncalibrated_models.append(cur_name)

    name_set = set(cm_names)
    if len(cm_names) != model_count or len(name_set) != model_count:
        raise RuntimeError(
            f"{cm_path}: model_count={model_count}, names={len(cm_names)}, unique={len(name_set)}"
        )
    bad_prefix = [n for n in cm_names if not n.startswith(expected_prefix)]
    if bad_prefix:
        raise RuntimeError(
            f"{cm_path}: found {len(bad_prefix)} CMs without prefix {expected_prefix!r}: "
            f"{bad_prefix[:5]}"
        )
    if uncalibrated_models:
        raise RuntimeError(
            f"{cm_path}: {len(uncalibrated_models)} uncalibrated CMs: {uncalibrated_models[:5]}"
        )

    # Verify structural stats via plain cmstat and E-value calibration via cmstat -E 0.01
    proc_stat = run_tool("cmstat", cm_path, timeout=120)
    stat_rows = [
        ln.split() for ln in proc_stat.stdout.splitlines() if ln.strip() and not ln.startswith("#")
    ]
    if len(stat_rows) != model_count:
        raise RuntimeError(
            f"cmstat returned {len(stat_rows)} rows for {cm_path}, expected {model_count}"
        )
    bps = [int(r[7]) for r in stat_rows]
    bifs = [int(r[8]) for r in stat_rows]

    proc_eval = run_tool("cmstat", "--nohmmonly", "-E", "0.01", cm_path, timeout=120)
    eval_rows = [
        ln.split() for ln in proc_eval.stdout.splitlines() if ln.strip() and not ln.startswith("#")
    ]
    if len(eval_rows) != model_count:
        raise RuntimeError(
            f"cmstat -E 0.01 returned {len(eval_rows)} rows for {cm_path}, expected {model_count}"
        )
    # Ensure every row has valid finite bit-score thresholds for all 4 calibrated CM search modes
    for r in eval_rows:
        for col in (3, 4, 5, 6):
            float(r[col])

    zero_bp_models = [r[1] for r in stat_rows if int(r[7]) == 0]

    summary = {
        "model_count": model_count,
        "unique_names": len(name_set),
        "name_prefix": expected_prefix,
        "infernal_format_headers": dict(format_headers),
        "all_calibrated": True,
        "needs_cmcalibrate": False,
        "calibration_lines": {
            "ECMLC": cal_counts["ECMLC"],
            "ECMGC": cal_counts["ECMGC"],
            "ECMLI": cal_counts["ECMLI"],
            "ECMGI": cal_counts["ECMGI"],
        },
        "cmstat_e001_verified_models": len(eval_rows),
        "zero_basepair_models": zero_bp_models,
        "clen_min": min(clens),
        "clen_median": statistics.median(clens),
        "clen_max": max(clens),
        "basepairs_min": min(bps),
        "basepairs_median": statistics.median(bps),
        "basepairs_max": max(bps),
        "bifurcations_max": max(bifs),
        "nseq_min": min(nseqs),
        "nseq_median": statistics.median(nseqs),
        "nseq_max": max(nseqs),
    }
    return summary, name_set


def _verify_stockholm_names(
    archive_path: Path, expected_names: set[str], *, strip_suffix: str = ""
) -> int:
    with tarfile.open(archive_path, "r:gz") as tf:
        sto_names = {
            Path(m.name).name.removesuffix(strip_suffix)
            for m in tf.getmembers()
            if m.isfile() and not m.name.endswith(".cm")
        }
    if sto_names != expected_names:
        missing = len(expected_names - sto_names)
        extra = len(sto_names - expected_names)
        raise RuntimeError(
            f"Stockholm/CM name mismatch in {archive_path}: missing={missing}, extra={extra}"
        )
    return len(sto_names)


def _inspect_xlsx_sheets(xlsx_path: Path) -> dict[str, int]:
    """Count non-empty rows (including header) per worksheet in an ``.xlsx`` file."""
    counts: dict[str, int] = {}
    with zipfile.ZipFile(xlsx_path) as zf:
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        for sh in wb.iter():
            if not sh.tag.endswith("sheet"):
                continue
            name = sh.attrib["name"]
            rid = next(v for k, v in sh.attrib.items() if k.endswith("id"))
            target = "xl/" + rid_to_target[rid].lstrip("/")
            root = ET.fromstring(zf.read(target))
            nonempty_rows = sum(
                1
                for row in root.iter()
                if row.tag.endswith("}row") and any(any(True for _ in cell) for cell in row)
            )
            counts[name] = nonempty_rows
    return counts


def _extract_first_ungapped_seq_from_sto(archive_path: Path, member_name: str) -> tuple[str, str]:
    with tarfile.open(archive_path, "r:gz") as tf:
        f = tf.extractfile(member_name)
        if f is None:
            raise RuntimeError(f"Missing {member_name} in {archive_path}")
        text = f.read().decode("utf-8", errors="replace")
    for line in text.splitlines():
        if not line or line.startswith(("#", "//")):
            continue
        parts = line.split()
        if len(parts) == 2:
            seq = parts[1].replace("-", "").replace(".", "").upper()
            if len(seq) >= 25:
                return parts[0], seq
    raise RuntimeError(f"No valid sequence found in {member_name} of {archive_path}")


def _run_cmsearch_smoke_tests(
    *,
    rna_cm_path: Path,
    dna_cm_path: Path,
    mmc4_path: Path,
    mmc2_path: Path,
) -> dict[str, Any]:
    """Verify Infernal 1.1.5 ``cmsearch`` searches both RNAVirus and DNAVirus CMs cleanly."""
    infernal_ver = tool_version("cmsearch")
    rna_seq_id, rna_seq = _extract_first_ungapped_seq_from_sto(
        mmc4_path, "FileforPaper/RNAVirus_1000.sto"
    )
    dna_seq_id, dna_seq = _extract_first_ungapped_seq_from_sto(mmc2_path, "alignments/DNAVirus_1")

    with tempfile.TemporaryDirectory() as tmp_str:
        tmp = Path(tmp_str)

        # 1. Full 1,511-model RNAVirus.cm search
        rna_fa = tmp / "rna_query.fa"
        rna_tbl = tmp / "rna_hits.tbl"
        rna_fa.write_text(f">{rna_seq_id}\n{rna_seq}\n", encoding="utf-8")
        run_tool(
            "cmsearch",
            "--cpu",
            "4",
            "--noali",
            "-E",
            "0.01",
            "--tblout",
            rna_tbl,
            rna_cm_path,
            rna_fa,
            timeout=120,
        )
        rna_hits = [
            ln.split()
            for ln in rna_tbl.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.startswith("#")
        ]
        rna_top = next((h for h in rna_hits if h[2] == "RNAVirus_1000"), None)
        if rna_top is None or float(rna_top[15]) >= 1e-10:
            raise RuntimeError(
                f"cmsearch smoke test failed to recover RNAVirus_1000 cleanly: {rna_hits[:3]}"
            )

        # 2. 5-model prefix subset of DNAVirus.cm search (keeps smoke test sub-second)
        dna_sub_cm = tmp / "dna_subset5.cm"
        lines: list[str] = []
        terminators = 0
        with dna_cm_path.open("r", encoding="utf-8", errors="replace") as f:
            for line in f:
                lines.append(line)
                if line.strip() == "//":
                    terminators += 1
                    if terminators == 10:  # 5 CMs * 2 blocks (INFERNAL1/a + HMMER3/f)
                        break
        dna_sub_cm.write_text("".join(lines), encoding="utf-8")

        dna_fa = tmp / "dna_query.fa"
        dna_tbl = tmp / "dna_hits.tbl"
        dna_fa.write_text(f">{dna_seq_id}\n{dna_seq}\n", encoding="utf-8")
        run_tool(
            "cmsearch",
            "--cpu",
            "2",
            "--noali",
            "-E",
            "0.01",
            "--tblout",
            dna_tbl,
            dna_sub_cm,
            dna_fa,
            timeout=60,
        )
        dna_hits = [
            ln.split()
            for ln in dna_tbl.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.startswith("#")
        ]
        dna_top = next((h for h in dna_hits if h[2] == "DNAVirus_1"), None)
        if dna_top is None or float(dna_top[15]) >= 1e-10:
            raise RuntimeError(
                f"cmsearch smoke test failed to recover DNAVirus_1 cleanly: {dna_hits[:3]}"
            )

    return {
        "infernal_version": infernal_ver,
        "status": "passed",
        "rnavirus_full_db_test": {
            "models_searched": EXPECTED_RNA_CMS,
            "query_source": "FileforPaper/RNAVirus_1000.sto",
            "query_seq_len": len(rna_seq),
            "expected_model": "RNAVirus_1000",
            "hit_score_bits": float(rna_top[14]),
            "hit_evalue": float(rna_top[15]),
        },
        "dnavirus_subset_test": {
            "models_searched": 5,
            "query_source": "alignments/DNAVirus_1",
            "query_seq_len": len(dna_seq),
            "expected_model": "DNAVirus_1",
            "hit_score_bits": float(dna_top[14]),
            "hit_evalue": float(dna_top[15]),
        },
    }


def run_fetch_fremin2023(
    *,
    raw_dir: Path,
    manifest_dir: Path,
    base_url: str = DEFAULT_PMC_S3_BASE_URL,
    force: bool = False,
    skip_smoke_test: bool = False,
) -> dict[str, Any]:
    repo_root = Path(__file__).resolve().parents[1]
    raw_dir.mkdir(parents=True, exist_ok=True)
    manifest_dir.mkdir(parents=True, exist_ok=True)

    resolved_base = base_url.rstrip("/")
    downloaded_status: dict[str, bool] = {}

    try:
        for spec in RAW_FILE_SPECS:
            fname = spec["filename"]
            url = f"{resolved_base}/{fname}"
            dest = raw_dir / fname
            downloaded_status[fname] = download_file(url, dest, force=force)
    except urllib.error.URLError:
        missing = [
            s["filename"]
            for s in RAW_FILE_SPECS
            if s["filename"] != "PMC10690425.1.json"
            and (force or not (raw_dir / s["filename"]).exists())
        ]
        if not missing:
            raise
        _download_from_europe_pmc_fallback(raw_dir, missing)
        for fname in missing:
            downloaded_status[fname] = True

    # Cross-check official NLM MD5 checksums when PMC10690425.1.json is available
    expected_md5s: dict[str, str] = {}
    pmc_json_path = raw_dir / "PMC10690425.1.json"
    if pmc_json_path.is_file():
        pmc_meta = json.loads(pmc_json_path.read_text(encoding="utf-8"))
        for s3_url in pmc_meta.get("media_urls", []):
            if "?md5=" in s3_url:
                path_part, md5_val = s3_url.split("?md5=", 1)
                expected_md5s[path_part.rsplit("/", 1)[-1]] = md5_val

    raw_downloads: list[dict[str, Any]] = []
    for spec in RAW_FILE_SPECS:
        fname = spec["filename"]
        fpath = raw_dir / fname
        if not fpath.is_file():
            raise RuntimeError(f"Missing required Fremin 2023 raw file: {fpath}")
        sha256_hex, md5_hex = _hash_file(fpath)
        if fname in expected_md5s and md5_hex != expected_md5s[fname]:
            raise RuntimeError(
                f"MD5 mismatch for {fname}: got {md5_hex}, expected {expected_md5s[fname]}"
            )
        try:
            rel_path = str(fpath.resolve().relative_to(repo_root))
        except ValueError:
            rel_path = str(fpath)
        raw_downloads.append(
            {
                "relative_path": rel_path,
                "url": f"{resolved_base}/{fname}",
                "size_bytes": fpath.stat().st_size,
                "sha256": sha256_hex,
                "md5": md5_hex,
                "actual_format": spec["actual_format"],
                "role": spec["role"],
                "downloaded_in_run": downloaded_status.get(fname, False),
            }
        )

    # Extract clean top-level CM databases and combined all-10,006 CM database
    dna_cm_path = raw_dir / "DNAVirus.cm"
    rna_cm_path = raw_dir / "RNAVirus.cm"
    all_cm_path = raw_dir / "fremin2023_all.cm"

    _, dna_sto_count_tar = _extract_tar_member(
        raw_dir / "mmc2.zip", "alignments/DNAVirus.cm", dna_cm_path, force=force
    )
    _, rna_sto_count_tar = _extract_tar_member(
        raw_dir / "mmc4.zip", "FileforPaper/covaryingall.cm", rna_cm_path, force=force
    )
    _build_combined_cm(dna_cm_path, rna_cm_path, all_cm_path, force=force)

    dna_summary, dna_names = inspect_cm_file(dna_cm_path, "DNAVirus_")
    rna_summary, rna_names = inspect_cm_file(rna_cm_path, "RNAVirus_")

    if dna_summary["model_count"] != EXPECTED_DNA_CMS:
        raise RuntimeError(
            f"Expected {EXPECTED_DNA_CMS} DNAVirus CMs, got {dna_summary['model_count']}"
        )
    if rna_summary["model_count"] != EXPECTED_RNA_CMS:
        raise RuntimeError(
            f"Expected {EXPECTED_RNA_CMS} RNAVirus CMs, got {rna_summary['model_count']}"
        )
    if dna_names & rna_names:
        raise RuntimeError("Unexpected name collision between DNAVirus and RNAVirus CMs")

    dna_sto_verified = _verify_stockholm_names(raw_dir / "mmc2.zip", dna_names)
    rna_sto_verified = _verify_stockholm_names(raw_dir / "mmc4.zip", rna_names, strip_suffix=".sto")
    if dna_sto_verified != dna_sto_count_tar or rna_sto_verified != rna_sto_count_tar:
        raise RuntimeError("Unexpected extra non-alignment files in mmc2.zip or mmc4.zip")

    # Inspect metadata Excel sheets
    table1_sheets = _inspect_xlsx_sheets(raw_dir / "mmc6.xlsx")
    table2_sheets = _inspect_xlsx_sheets(raw_dir / "mmc7.xlsx")
    table3_sheets = _inspect_xlsx_sheets(raw_dir / "mmc8.xlsx")

    if table1_sheets.get("DNAVirusCharacteristics", 0) - 1 != EXPECTED_DNA_CMS:
        raise RuntimeError(
            f"Supplementary Table 1 DNAVirusCharacteristics data rows mismatch: {table1_sheets}"
        )
    if table1_sheets.get("RNAVirusCharateristics", 0) - 1 != EXPECTED_RNA_CMS:
        raise RuntimeError(
            f"Supplementary Table 1 RNAVirusCharateristics data rows mismatch: {table1_sheets}"
        )

    smoke_test = (
        {"status": "skipped"}
        if skip_smoke_test
        else _run_cmsearch_smoke_tests(
            rna_cm_path=rna_cm_path,
            dna_cm_path=dna_cm_path,
            mmc4_path=raw_dir / "mmc4.zip",
            mmc2_path=raw_dir / "mmc2.zip",
        )
    )

    derived_files: list[dict[str, Any]] = []
    for path, count, src_desc in (
        (
            dna_cm_path,
            EXPECTED_DNA_CMS,
            "Extracted verbatim from mmc2.zip member alignments/DNAVirus.cm",
        ),
        (
            rna_cm_path,
            EXPECTED_RNA_CMS,
            "Extracted verbatim from mmc4.zip member FileforPaper/covaryingall.cm",
        ),
        (
            all_cm_path,
            EXPECTED_TOTAL_CMS,
            "Concatenated DNAVirus.cm + RNAVirus.cm (all 10,006 calibrated Fremin 2023 CMs)",
        ),
    ):
        try:
            rel_path = str(path.resolve().relative_to(repo_root))
        except ValueError:
            rel_path = str(path)
        derived_files.append(
            {
                "relative_path": rel_path,
                "size_bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "cm_count": count,
                "all_calibrated": True,
                "description": src_desc,
            }
        )

    raw_bytes = sum(d["size_bytes"] for d in raw_downloads)
    derived_bytes = sum(d["size_bytes"] for d in derived_files)
    total_bytes = raw_bytes + derived_bytes

    manifest: dict[str, Any] = {
        "dataset": "Fremin, Bhatt & Kyrpides (2023) Viral & Phage csRNAs",
        "citation": (
            "Fremin BJ, Bhatt AS, Kyrpides NC (2023). Identification of over ten thousand "
            "candidate structured RNAs in viruses and phages. Comput Struct Biotechnol J "
            "21:5630-5639."
        ),
        "doi": DOI,
        "pmid": PMID,
        "pmcid": PMCID,
        "pmc_version": PMC_VERSION,
        "license": "CC BY-NC-ND",
        "source_base_url": resolved_base,
        "fallback_europe_pmc_url": EUROPE_PMC_FALLBACK_ZIP_URL,
        "github_repo_url": GITHUB_REPO_URL,
        "generated_at_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "cm_summary": {
            "total_cms": EXPECTED_TOTAL_CMS,
            "dnavirus_cms": EXPECTED_DNA_CMS,
            "rnavirus_cms": EXPECTED_RNA_CMS,
            "dnavirus_stockholm_alignments": dna_sto_verified,
            "rnavirus_stockholm_alignments": rna_sto_verified,
            "all_calibrated": True,
            "needs_cmcalibrate": False,
            "dnavirus": dna_summary,
            "rnavirus": rna_summary,
        },
        "metadata_tables_summary": {
            "mmc6_supplementary_table_1_nonempty_rows": table1_sheets,
            "mmc7_supplementary_table_2_nonempty_rows": table2_sheets,
            "mmc8_supplementary_table_3_nonempty_rows": table3_sheets,
        },
        "cmsearch_smoke_test": smoke_test,
        "disk_usage_summary": {
            "raw_downloads_bytes": raw_bytes,
            "derived_cm_files_bytes": derived_bytes,
            "total_bytes": total_bytes,
            "total_mb": round(total_bytes / (1024 * 1024), 2),
        },
        "endpoint_notes": {
            "primary_pmc_aws_opendata": (
                "Official NIH/NLM NCBI PMC Cloud Service bucket (arn:aws:s3:::pmc-oa-opendata) "
                "serves individual versioned files over unauthenticated HTTPS at full S3 speed."
            ),
            "europe_pmc_rest_api": (
                "HTTP 200 application/zip dynamically streaming PMC10690425_SupplementaryFiles.zip "
                "(requires IPv4 on hosts with broken IPv6 routes to www.ebi.ac.uk; severely "
                "throttled over HTTP/2)."
            ),
            "github_repo": (
                "bfremin-lbl/csRNAs-in-Viruses-and-Phage contains only a single 1,671-byte "
                "pipeline outline (`Predict csRNAs`) and does not host the CM or alignment files."
            ),
            "publisher_packaging_quirk": (
                "In PMC10690425.1 JATS XML, captions are shifted by one item due to "
                "Supplementary Fig. 1 (`mmc1.pdf`), and `mmc2.zip`, `mmc4.zip`, `mmc5.zip` are "
                "gzipped POSIX tar archives (`.tar.gz`) given a `.zip` filename suffix."
            ),
        },
        "raw_downloads": raw_downloads,
        "derived_files": derived_files,
        "skipped_diagram_pdfs": list(SKIPPED_DIAGRAM_PDFS),
    }

    manifest_path = manifest_dir / "fremin2023_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=False) + "\n", encoding="utf-8"
    )
    return manifest


def main(argv: list[str] | None = None) -> int:
    repo_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base-url",
        default=DEFAULT_PMC_S3_BASE_URL,
        help=f"Base URL for PMC10690425.1 files (default: {DEFAULT_PMC_S3_BASE_URL})",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=repo_root / "data" / "raw" / "fremin2023",
        help="Target directory for raw and extracted Fremin 2023 files",
    )
    parser.add_argument(
        "--manifest-dir",
        type=Path,
        default=repo_root / "data" / "manifests",
        help="Target directory for committed manifests",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-download and re-extract files even if already present locally",
    )
    parser.add_argument(
        "--skip-smoke-test",
        action="store_true",
        help="Skip the Infernal cmsearch smoke test",
    )
    args = parser.parse_args(argv)

    manifest = run_fetch_fremin2023(
        raw_dir=args.raw_dir,
        manifest_dir=args.manifest_dir,
        base_url=args.base_url,
        force=args.force,
        skip_smoke_test=args.skip_smoke_test,
    )
    cm = manifest["cm_summary"]
    disk = manifest["disk_usage_summary"]
    print(
        f"Fremin et al. (2023) [{manifest['pmcid']}.{manifest['pmc_version']}]: "
        f"{cm['total_cms']} total CMs ({cm['dnavirus_cms']} DNAVirus + "
        f"{cm['rnavirus_cms']} RNAVirus), all_calibrated={cm['all_calibrated']}, "
        f"cmsearch_smoke_test={manifest['cmsearch_smoke_test']['status']}, "
        f"disk={disk['total_mb']} MB."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
