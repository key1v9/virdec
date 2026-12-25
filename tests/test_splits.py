from __future__ import annotations

import csv
import hashlib
import json
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import pytest

from virdec.tools import find_tool, run_tool

REPO_ROOT = Path(__file__).resolve().parents[1]
SPLIT_JSON_PATH = REPO_ROOT / "data" / "splits" / "rfam_viral_split.json"
SPLIT_SHA256_PATH = REPO_ROOT / "data" / "manifests" / "splits_sha256.txt"
RFAM_TSV_PATH = REPO_ROOT / "data" / "manifests" / "rfam_viral_families.tsv"
RFAM_MANIFEST_PATH = REPO_ROOT / "data" / "manifests" / "rfam_manifest.json"
RFAM_SEED_PATH = REPO_ROOT / "data" / "raw" / "rfam" / "rfam_viral.seed"

SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
RFAM_ACC_RE = re.compile(r"^RF[0-9]{5}$")

REQUIRED_FAMILY_FIELDS = {
    "rfam_acc",
    "rfam_id",
    "description",
    "type",
    "structural_class",
    "is_mirna",
    "viral_category",
    "clan_acc",
    "viral_family",
    "tax_lineage",
    "num_seed",
    "num_nonredundant_95",
    "seed_length",
    "num_bp_ss_cons",
    "avg_pid",
    "n_pairs_total",
    "n_pairs_lt55",
    "n_pairs_lt70",
    "capped_nr95_seq_count",
    "capped_nr95_seq_names",
    "n_pairs_capped_total",
    "n_pairs_capped_lt55",
    "n_pairs_capped_lt70",
    "component_id",
    "split",
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


@pytest.fixture(scope="module")
def split_data() -> dict:
    assert SPLIT_JSON_PATH.is_file(), f"Missing {SPLIT_JSON_PATH}"
    return json.loads(SPLIT_JSON_PATH.read_text(encoding="utf-8"))


def test_split_file_exists_and_matches_frozen_sha256() -> None:
    assert SPLIT_JSON_PATH.is_file(), f"Missing {SPLIT_JSON_PATH}"
    assert SPLIT_SHA256_PATH.is_file(), f"Missing {SPLIT_SHA256_PATH}"

    lines = [
        line.strip()
        for line in SPLIT_SHA256_PATH.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    assert len(lines) == 1, f"Expected single checksum line in {SPLIT_SHA256_PATH}"
    parts = lines[0].split()
    assert len(parts) == 2
    expected_sha, rel_path = parts
    assert SHA256_RE.match(expected_sha), f"Invalid SHA-256: {expected_sha}"
    assert rel_path == "data/splits/rfam_viral_split.json"
    assert _sha256(SPLIT_JSON_PATH) == expected_sha, (
        "Locked split file SHA-256 does not match data/manifests/splits_sha256.txt!"
    )


def test_source_manifest_references_match(split_data: dict) -> None:
    src = split_data["source_manifest"]
    assert src["dataset"] == "Rfam"
    assert str(src["release_version"]).startswith("15.")
    assert src["rfam_manifest_sha256"] == _sha256(RFAM_MANIFEST_PATH)
    assert src["rfam_viral_families_tsv_sha256"] == _sha256(RFAM_TSV_PATH)
    if RFAM_SEED_PATH.is_file():
        assert src["rfam_viral_seed_sha256"] == _sha256(RFAM_SEED_PATH)


def test_split_schema_inclusion_and_consistency(split_data: dict) -> None:
    with RFAM_TSV_PATH.open("r", encoding="utf-8") as f:
        tsv_rows = {r["rfam_acc"]: r for r in csv.DictReader(f, delimiter="\t")}

    dev = split_data["splits"]["dev"]
    held = split_data["splits"]["held_out"]
    assert len(dev) > 0 and len(held) > 0

    dev_accs = [r["rfam_acc"] for r in dev]
    held_accs = [r["rfam_acc"] for r in held]
    assert len(dev_accs) == len(set(dev_accs))
    assert len(held_accs) == len(set(held_accs))
    assert set(dev_accs).isdisjoint(set(held_accs))

    inc = split_data["inclusion_criteria"]
    min_seed = inc["min_num_seed"]
    min_bp = inc["min_ss_cons_basepairs"]
    assert min_seed >= 4
    assert min_bp >= 1
    assert len(dev) + len(held) == inc["included_families_count"]

    for split_name, records in (("dev", dev), ("held_out", held)):
        for rec in records:
            assert REQUIRED_FAMILY_FIELDS.issubset(rec.keys())
            acc = rec["rfam_acc"]
            assert RFAM_ACC_RE.match(acc)
            assert rec["split"] == split_name
            assert acc in tsv_rows
            tsv_row = tsv_rows[acc]
            assert tsv_row["ambiguous_flag"] == "false", (
                f"Ambiguous family {acc} leaked into {split_name}"
            )
            assert rec["clan_acc"] == tsv_row["clan_acc"].strip()
            assert rec["num_seed"] == int(tsv_row["num_seed"]) >= min_seed
            assert 1 <= rec["num_nonredundant_95"] <= rec["num_seed"]
            assert rec["capped_nr95_seq_count"] == len(rec["capped_nr95_seq_names"])
            assert rec["capped_nr95_seq_count"] <= inc["capped_nr95_max_seqs"]
            assert rec["num_bp_ss_cons"] >= min_bp
            assert rec["seed_length"] >= 15
            assert 0.0 < rec["avg_pid"] <= 100.0
            expected_pairs = rec["num_seed"] * (rec["num_seed"] - 1) // 2
            assert rec["n_pairs_total"] == expected_pairs
            assert 0 <= rec["n_pairs_lt55"] <= rec["n_pairs_lt70"] <= rec["n_pairs_total"]
            expected_cap_pairs = (
                rec["capped_nr95_seq_count"] * (rec["capped_nr95_seq_count"] - 1) // 2
            )
            assert rec["n_pairs_capped_total"] == expected_cap_pairs
            assert (
                0
                <= rec["n_pairs_capped_lt55"]
                <= rec["n_pairs_capped_lt70"]
                <= rec["n_pairs_capped_total"]
            )
            assert rec["viral_family"].strip() not in {"", "Viruses"}

    # Verify summary counts match per-family records
    for key, records in (("dev", dev), ("held_out", held), ("overall", [*dev, *held])):
        s = split_data["summary"][key]
        assert s["n_families"] == len(records)
        assert s["n_seed_sequences"] == sum(r["num_seed"] for r in records)
        assert s["n_pairs_total"] == sum(r["n_pairs_total"] for r in records)
        assert s["n_pairs_lt55"] == sum(r["n_pairs_lt55"] for r in records)
        assert s["n_pairs_capped_lt55"] == sum(r["n_pairs_capped_lt55"] for r in records)
        assert s["n_families_with_lt55_pairs"] == sum(
            1 for r in records if r["n_pairs_lt55"] > 0
        )


def test_zero_clan_taxon_and_component_leakage(split_data: dict) -> None:
    dev = split_data["splits"]["dev"]
    held = split_data["splits"]["held_out"]

    dev_clans = {r["clan_acc"] for r in dev if r["clan_acc"]}
    held_clans = {r["clan_acc"] for r in held if r["clan_acc"]}
    assert dev_clans.isdisjoint(held_clans), f"Shared clans: {dev_clans & held_clans}"

    dev_vfs = {r["viral_family"] for r in dev}
    held_vfs = {r["viral_family"] for r in held}
    assert dev_vfs.isdisjoint(held_vfs), f"Shared viral families: {dev_vfs & held_vfs}"

    # Verify every connected component sits entirely in one split
    fam_to_split = {
        r["rfam_acc"]: r["split"] for r in [*dev, *held]
    }
    comp_members_all: list[str] = []
    for comp in split_data["connected_components"]:
        member_splits = {fam_to_split[m] for m in comp["members"]}
        assert member_splits == {comp["split"]}, (
            f"Component {comp['component_id']} spans splits: {member_splits}"
        )
        comp_members_all.extend(comp["members"])
    assert set(comp_members_all) == set(fam_to_split)
    assert len(comp_members_all) == len(fam_to_split)

    # Recorded audit proof gate must be all zeros
    audit = split_data["leakage_audit"]
    assert audit["passed"] is True
    assert audit["shared_clans_count"] == 0
    assert audit["shared_viral_families_count"] == 0
    assert audit["cross_split_blastn_all_vs_all_hits"] == 0
    assert audit["cross_split_blastn_dev_vs_held_out_hits"] == 0
    assert audit["cross_split_blastn_held_out_vs_dev_hits"] == 0
    assert audit["cross_split_cmsearch_dev_cms_vs_held_out_seqs_hits"] == 0
    assert audit["cross_split_cmsearch_held_out_cms_vs_dev_seqs_hits"] == 0


def test_split_balance_and_twilight_zone_richness(split_data: dict) -> None:
    ov = split_data["summary"]["overall"]
    dv = split_data["summary"]["dev"]
    ho = split_data["summary"]["held_out"]

    # Family fraction ~55-60% dev / ~40-45% held_out
    dev_fam_frac = dv["n_families"] / ov["n_families"]
    assert 0.50 <= dev_fam_frac <= 0.62, f"Unexpected dev family fraction: {dev_fam_frac:.3f}"

    # Rich twilight-zone (<55% identity) coverage in BOTH splits
    assert dv["n_families_with_lt55_pairs"] >= 18
    assert ho["n_families_with_lt55_pairs"] >= 18
    assert dv["n_pairs_lt55"] >= 25_000
    assert ho["n_pairs_lt55"] >= 25_000

    # Family-balanced capped-NR95 <55% pairs well balanced (40-60%)
    dev_cap55_frac = dv["n_pairs_capped_lt55"] / ov["n_pairs_capped_lt55"]
    assert 0.45 <= dev_cap55_frac <= 0.60, (
        f"Unexpected dev capped <55% pair fraction: {dev_cap55_frac:.3f}"
    )

    # Every major functional/structural class represented in BOTH splits
    dev_cls = Counter(dv["counts_by_structural_class"])
    held_cls = Counter(ho["counts_by_structural_class"])
    for cls in ("Cis-reg", "IRES", "frameshift_element", "ribozyme", "phage", "miRNA_sRNA"):
        assert dev_cls[cls] >= 1, f"Missing {cls} in dev"
        assert held_cls[cls] >= 1, f"Missing {cls} in held_out"


def test_empirical_zero_cross_split_blastn_leakage(split_data: dict) -> None:
    if not RFAM_SEED_PATH.is_file():
        pytest.skip("data/raw/rfam/rfam_viral.seed not present locally")
    find_tool("blastn")
    find_tool("makeblastdb")

    dev_accs = {r["rfam_acc"] for r in split_data["splits"]["dev"]}
    held_accs = {r["rfam_acc"] for r in split_data["splits"]["held_out"]}
    all_accs = dev_accs | held_accs

    # Parse degapped DNA seed sequences from rfam_viral.seed
    fam_seqs: dict[str, list[tuple[str, str]]] = defaultdict(list)
    cur_acc: str | None = None
    chunks: dict[str, list[str]] = defaultdict(list)
    order: list[str] = []
    with RFAM_SEED_PATH.open("r", encoding="latin-1") as f:
        for line in f:
            if line.startswith("#=GF AC"):
                cur_acc = line.split()[2].strip()
            elif line.startswith("//"):
                if cur_acc in all_accs:
                    for name in order:
                        seq = (
                            "".join(chunks[name])
                            .replace("-", "")
                            .replace(".", "")
                            .upper()
                            .replace("U", "T")
                        )
                        fam_seqs[cur_acc].append((name, seq))
                cur_acc = None
                chunks = defaultdict(list)
                order = []
            elif not line.startswith("#") and line.strip():
                parts = line.split()
                if len(parts) >= 2:
                    name, s = parts[0], parts[1]
                    if name not in chunks:
                        order.append(name)
                    chunks[name].append(s)

    assert set(fam_seqs) == all_accs

    with tempfile.TemporaryDirectory(prefix="virdec_test_blast_") as tmp_str:
        tmp = Path(tmp_str)
        dev_fa = tmp / "dev.fa"
        held_fa = tmp / "held_out.fa"
        for path, accs in ((dev_fa, dev_accs), (held_fa, held_accs)):
            with path.open("w", encoding="utf-8") as out:
                for acc in sorted(accs):
                    for idx, (name, seq) in enumerate(fam_seqs[acc]):
                        out.write(f">{acc}|{idx}|{name}\n{seq}\n")

        for tag, query_fa, db_fa in (
            ("dev_vs_held", dev_fa, held_fa),
            ("held_vs_dev", held_fa, dev_fa),
        ):
            db_prefix = tmp / f"{tag}_db"
            run_tool("makeblastdb", "-in", db_fa, "-dbtype", "nucl", "-out", db_prefix)
            res = run_tool(
                "blastn",
                "-task",
                "blastn",
                "-query",
                query_fa,
                "-db",
                db_prefix,
                "-evalue",
                "1e-3",
                "-word_size",
                "7",
                "-outfmt",
                "6 qseqid sseqid pident length evalue bitscore",
                "-num_threads",
                "4",
            )
            leaks = []
            for line in res.stdout.splitlines():
                if not line.strip():
                    continue
                qid, sid, pident, length, evalue, bitscore = line.split("\t")
                if int(length) >= 20 and float(evalue) < 1e-3:
                    leaks.append((qid, sid, float(pident), int(length), float(evalue)))
            assert leaks == [], f"Cross-split BLASTn leakage ({tag}): {leaks[:5]}"
