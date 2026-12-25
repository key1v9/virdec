"""Benchmark split loader, leakage guard, ground-truth pairs, BLASTn blind-spot & Task 1C decoys.

Enforces two non-negotiable scientific invariants:
1. Every load verifies the SHA-256 of ``data/splits/rfam_viral_split.json`` against
   ``data/manifests/splits_sha256.txt``.
2. ``load_split(split="held_out", allow_held_out=False)`` raises ``PermissionError``
   so no development or tuning code can accidentally inspect ``held_out``.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import random
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from virdec.representations.folding import (
    DEFAULT_BOLTZMANN_SAMPLES,
    DEFAULT_BPP_THRESHOLD,
    DEFAULT_GLOBAL_SEED,
    DEFAULT_TEMPERATURE,
    FoldFeatures,
    load_or_compute_fold_cache,
)
from virdec.representations.tokens import normalize_rna
from virdec.tools import REPO_ROOT, dinucleotide_shuffle, run_tool

DEFAULT_SPLIT_JSON = REPO_ROOT / "data" / "splits" / "rfam_viral_split.json"
DEFAULT_SPLIT_SHA256 = REPO_ROOT / "data" / "manifests" / "splits_sha256.txt"
DEFAULT_RFAM_SEED = REPO_ROOT / "data" / "raw" / "rfam" / "rfam_viral.seed"
DEFAULT_CACHE_DIR = REPO_ROOT / "data" / "cache"

DECOY_SEED = 20261224
FREMIN_BLAST_BITSCORE_THRESHOLD = 20.0
GROUND_TRUTH_CACHE_SCHEMA = "1.0.0"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def verify_split_integrity(
    split_path: Path = DEFAULT_SPLIT_JSON,
    sha256_path: Path = DEFAULT_SPLIT_SHA256,
) -> str:
    """Verify ``rfam_viral_split.json`` SHA-256 against ``splits_sha256.txt``.

    Returns the verified 64-char hex digest. Raises ``FileNotFoundError`` or
    ``RuntimeError`` on any missing file or checksum mismatch.
    """
    split_path = Path(split_path)
    sha256_path = Path(sha256_path)
    if not split_path.is_file():
        raise FileNotFoundError(f"Split file not found: {split_path}")
    if not sha256_path.is_file():
        raise FileNotFoundError(f"Split SHA-256 manifest not found: {sha256_path}")

    lines = [
        ln.strip()
        for ln in sha256_path.read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    if len(lines) != 1:
        raise RuntimeError(f"Expected 1 checksum entry in {sha256_path}, found {len(lines)}")
    parts = lines[0].split()
    if len(parts) < 2:
        raise RuntimeError(f"Malformed checksum line in {sha256_path}: {lines[0]!r}")
    expected_sha = parts[0].lower()
    actual_sha = _sha256_file(split_path).lower()
    if actual_sha != expected_sha:
        raise RuntimeError(
            f"Locked split SHA-256 mismatch for {split_path}: "
            f"actual={actual_sha}, expected={expected_sha}"
        )
    return actual_sha


def compute_gc_content(sequence: str) -> float:
    """GC fraction among canonical A/C/G/U bases (falls back to total length if none)."""
    rna = normalize_rna(sequence)
    if not rna:
        return 0.0
    gc = sum(1 for ch in rna if ch in ("G", "C"))
    canon = sum(1 for ch in rna if ch in ("A", "C", "G", "U"))
    denom = canon if canon > 0 else len(rna)
    return round(gc / float(denom), 6)


def compute_low_complexity(sequence: str) -> float:
    """Normalized trinucleotide Shannon entropy deficit in ``[0.0, 1.0]``.

    ``0.0`` corresponds to maximally uniform/complex trinucleotide usage;
    ``1.0`` corresponds to a homopolymer (single repeated trinucleotide).
    Normalizing by ``log2(min(64, n_3mers))`` avoids short-sequence length bias.
    """
    rna = normalize_rna(sequence)
    n = len(rna)
    if n < 4:
        return 0.0
    kmers = [rna[i : i + 3] for i in range(n - 2)]
    m = len(kmers)
    max_states = min(64, m)
    if max_states <= 1:
        return 0.0
    counts = Counter(kmers)
    entropy = 0.0
    for c in counts.values():
        p = c / float(m)
        entropy -= p * math.log2(p)
    deficit = 1.0 - entropy / math.log2(float(max_states))
    return round(float(min(1.0, max(0.0, deficit))), 6)


def is_hcv_triebel_2024(rfam_id: str, num_seed: int) -> bool:
    """Identify Triebel et al. (2024) 57-genome HCV pseudo-replicate families."""
    return int(num_seed) == 57 and "HCV" in rfam_id.upper()


@dataclass(frozen=True)
class FamilyMeta:
    """Metadata for one Rfam 15.2 viral family in a locked benchmark split."""

    rfam_acc: str
    rfam_id: str
    description: str
    type: str
    structural_class: str
    is_mirna: bool
    viral_category: str
    clan_acc: str
    viral_family: str
    num_seed: int
    num_nonredundant_95: int
    seed_length: int
    num_bp_ss_cons: int
    avg_pid: float
    capped_nr95_seq_count: int
    capped_nr95_seq_names: tuple[str, ...]
    n_pairs_capped_total: int
    n_pairs_capped_lt55: int
    n_pairs_capped_lt70: int
    component_id: str
    split: str
    is_hcv_triebel: bool


@dataclass(frozen=True)
class SequenceRecord:
    """One capped-NR95 benchmark RNA sequence with family/clan and confound metadata."""

    index: int
    seq_id: str  # "{rfam_acc}|{seq_name}" (globally unique)
    rfam_acc: str
    seq_name: str
    sequence: str  # degapped RNA uppercase (T -> U)
    length: int
    gc_content: float
    low_complexity_frac: float
    clan_acc: str
    structural_class: str
    is_mirna: bool
    is_hcv_triebel: bool
    viral_family: str


@dataclass(frozen=True)
class DecoyRecord:
    """One 1:1 dinucleotide-matched Altschul-Erickson shuffled decoy for Task 1C."""

    index: int
    decoy_id: str
    source_seq_id: str
    rfam_acc: str
    sequence: str
    length: int
    gc_content: float
    low_complexity_frac: float


@dataclass
class BenchmarkDataset:
    """Loaded benchmark split with sequences, Task 1C decoys, PIDs, and BLASTn scores."""

    split: str
    split_sha256: str
    families: dict[str, FamilyMeta]
    sequences: list[SequenceRecord]
    decoys: list[DecoyRecord]
    within_family_pid: dict[tuple[int, int], float]
    blastn_bitscore: dict[tuple[int, int], float]
    fremin_report: dict[str, Any]
    cache_dir: Path = DEFAULT_CACHE_DIR

    @property
    def n_sequences(self) -> int:
        return len(self.sequences)

    @property
    def n_families(self) -> int:
        return len(self.families)

    def seq_ids(self) -> list[str]:
        return [rec.seq_id for rec in self.sequences]

    def family_labels(self) -> np.ndarray:
        """Return array of ``rfam_acc`` strings aligned with ``self.sequences``."""
        return np.array([rec.rfam_acc for rec in self.sequences], dtype=object)

    def family_index_labels(self) -> tuple[np.ndarray, list[str]]:
        """Return integer family IDs (0..F-1) and sorted list of ``rfam_acc`` names."""
        fam_names = sorted(self.families.keys())
        fam_to_idx = {acc: i for i, acc in enumerate(fam_names)}
        labels = np.array([fam_to_idx[rec.rfam_acc] for rec in self.sequences], dtype=np.int32)
        return labels, fam_names

    def get_blastn_matrix(self) -> np.ndarray:
        """Dense symmetric ``N x N`` matrix of all-vs-all BLASTn bit scores (0.0 if no hit)."""
        n = len(self.sequences)
        mat = np.zeros((n, n), dtype=np.float32)
        for (i, j), score in self.blastn_bitscore.items():
            mat[i, j] = score
            mat[j, i] = score
        return mat

    def load_folds(
        self,
        *,
        n_samples: int = DEFAULT_BOLTZMANN_SAMPLES,
        seed: int = DEFAULT_GLOBAL_SEED,
        temperature: float = DEFAULT_TEMPERATURE,
        bpp_threshold: float = DEFAULT_BPP_THRESHOLD,
        n_workers: int | None = None,
        cache_dir: Path | None = None,
        force_recompute: bool = False,
    ) -> dict[str, FoldFeatures]:
        """Load (or compute & cache) ViennaRNA fold features for all sequences in this split."""
        cdir = Path(cache_dir) if cache_dir is not None else self.cache_dir
        cache_path = cdir / f"{self.split}_capped_nr95_folds.json.gz"
        items = [(rec.seq_id, rec.sequence) for rec in self.sequences]
        return load_or_compute_fold_cache(
            cache_path,
            items,
            n_samples=n_samples,
            seed=seed,
            temperature=temperature,
            bpp_threshold=bpp_threshold,
            n_workers=n_workers,
            metadata={
                "split": self.split,
                "split_sha256": self.split_sha256,
                "kind": "real",
            },
            force_recompute=force_recompute,
        )

    def load_decoy_folds(
        self,
        *,
        n_samples: int = DEFAULT_BOLTZMANN_SAMPLES,
        seed: int = DEFAULT_GLOBAL_SEED,
        temperature: float = DEFAULT_TEMPERATURE,
        bpp_threshold: float = DEFAULT_BPP_THRESHOLD,
        n_workers: int | None = None,
        cache_dir: Path | None = None,
        force_recompute: bool = False,
    ) -> dict[str, FoldFeatures]:
        """Load (or compute & cache) ViennaRNA fold features for Task 1C dinucleotide decoys."""
        cdir = Path(cache_dir) if cache_dir is not None else self.cache_dir
        cache_path = cdir / f"{self.split}_capped_nr95_decoy_folds.json.gz"
        items = [(dec.decoy_id, dec.sequence) for dec in self.decoys]
        return load_or_compute_fold_cache(
            cache_path,
            items,
            n_samples=n_samples,
            seed=seed,
            temperature=temperature,
            bpp_threshold=bpp_threshold,
            n_workers=n_workers,
            metadata={
                "split": self.split,
                "split_sha256": self.split_sha256,
                "decoy_seed": DECOY_SEED,
                "kind": "decoy",
            },
            force_recompute=force_recompute,
        )


def _extract_stockholm_blocks(seed_path: Path, target_accs: set[str]) -> dict[str, str]:
    """Extract raw Stockholm blocks ONLY for ``target_accs``."""
    blocks: dict[str, str] = {}
    cur_lines: list[str] = []
    cur_acc: str | None = None
    with seed_path.open("r", encoding="latin-1") as fh:
        for line in fh:
            cur_lines.append(line)
            if line.startswith("#=GF AC"):
                cur_acc = line.split()[2].strip()
            elif line.startswith("//"):
                if cur_acc in target_accs:
                    blocks[cur_acc] = "".join(cur_lines)
                cur_lines = []
                cur_acc = None
    missing = target_accs - set(blocks.keys())
    if missing:
        raise ValueError(f"Missing Rfam Stockholm blocks in {seed_path}: {sorted(missing)[:5]}")
    return blocks


def _parse_block_degapped_rna(block: str) -> dict[str, str]:
    chunks: dict[str, list[str]] = defaultdict(list)
    for line in block.splitlines():
        if not line.strip() or line.startswith(("#", "//")):
            continue
        parts = line.split()
        if len(parts) >= 2:
            chunks[parts[0]].append(parts[1])
    return {
        name: normalize_rna("".join(seg).replace("-", "").replace(".", ""))
        for name, seg in chunks.items()
    }


def _compute_within_family_pids(
    families: dict[str, FamilyMeta],
    blocks: dict[str, str],
    seq_index_map: dict[str, int],
) -> dict[tuple[int, int], float]:
    """Compute exact within-family pairwise PIDs via ``esl-alipid`` on each family's seed MSA."""
    within_pid: dict[tuple[int, int], float] = {}
    with tempfile.TemporaryDirectory(prefix="virdec_alipid_") as tmp:
        tmp_dir = Path(tmp)
        for acc in sorted(families.keys()):
            fam = families[acc]
            capped_set = set(fam.capped_nr95_seq_names)
            sto_path = tmp_dir / f"{acc}.sto"
            sto_path.write_text(blocks[acc], encoding="latin-1")
            out = run_tool("esl-alipid", sto_path).stdout
            for line in out.splitlines():
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.split()
                if len(parts) < 3:
                    continue
                s1, s2, pid = parts[0], parts[1], float(parts[2])
                if s1 in capped_set and s2 in capped_set:
                    i = seq_index_map[f"{acc}|{s1}"]
                    j = seq_index_map[f"{acc}|{s2}"]
                    if i != j:
                        key = (i, j) if i < j else (j, i)
                        within_pid[key] = pid
    return within_pid


def _compute_all_vs_all_blastn(
    sequences: list[SequenceRecord],
    *,
    num_threads: int | None = None,
) -> dict[tuple[int, int], float]:
    """Run all-vs-all ``blastn -task blastn -word_size 7 -evalue 10`` and return symmetric max bit scores."""
    n = len(sequences)
    if n < 2:
        return {}
    if num_threads is None:
        num_threads = max(1, min(os.cpu_count() or 1, 8))
    max_targets = max(2000, n + 50)

    bitscores: dict[tuple[int, int], float] = {}
    with tempfile.TemporaryDirectory(prefix="virdec_blastn_") as tmp:
        tmp_dir = Path(tmp)
        fasta_path = tmp_dir / "seqs.fa"
        db_prefix = tmp_dir / "seqs_db"
        with fasta_path.open("w", encoding="utf-8") as fh:
            for rec in sequences:
                dna = rec.sequence.replace("U", "T")
                fh.write(f">{rec.index}\n{dna}\n")

        run_tool(
            "makeblastdb",
            "-in",
            fasta_path,
            "-dbtype",
            "nucl",
            "-out",
            db_prefix,
        )
        proc = run_tool(
            "blastn",
            "-task",
            "blastn",
            "-query",
            fasta_path,
            "-db",
            db_prefix,
            "-word_size",
            7,
            "-evalue",
            10,
            "-max_target_seqs",
            max_targets,
            "-num_threads",
            num_threads,
            "-outfmt",
            "6 qseqid sseqid pident length evalue bitscore",
        )
        for line in proc.stdout.splitlines():
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 6:
                continue
            q = int(parts[0])
            s = int(parts[1])
            if q == s:
                continue
            bs = float(parts[5])
            key = (q, s) if q < s else (s, q)
            prev = bitscores.get(key)
            if prev is None or bs > prev:
                bitscores[key] = bs
    return bitscores


def _build_fremin_report(
    sequences: list[SequenceRecord],
    within_family_pid: dict[tuple[int, int], float],
    blastn_bitscore: dict[tuple[int, int], float],
    *,
    threshold: float = FREMIN_BLAST_BITSCORE_THRESHOLD,
) -> dict[str, Any]:
    """Measure the exact Fremin-2023 addressable market (true homolog pairs with BLASTn < 20)."""

    def _summarize_pairs(pair_keys: list[tuple[int, int]]) -> dict[str, Any]:
        total = len(pair_keys)
        if total == 0:
            return {
                "n_pairs": 0,
                "n_blast_lt20": 0,
                "frac_blast_lt20": 0.0,
                "n_blast_zero": 0,
                "frac_blast_zero": 0.0,
                "median_bitscore": 0.0,
            }
        scores = np.array([blastn_bitscore.get(k, 0.0) for k in pair_keys], dtype=np.float64)
        n_lt20 = int(np.sum(scores < threshold))
        n_zero = int(np.sum(scores == 0.0))
        return {
            "n_pairs": total,
            "n_blast_lt20": n_lt20,
            "frac_blast_lt20": round(n_lt20 / float(total), 6),
            "n_blast_zero": n_zero,
            "frac_blast_zero": round(n_zero / float(total), 6),
            "median_bitscore": round(float(np.median(scores)), 4),
        }

    all_keys = list(within_family_pid.keys())
    id_55_95_keys = [k for k, p in within_family_pid.items() if 55.0 <= p < 95.0]
    lt55_keys = [k for k, p in within_family_pid.items() if p < 55.0]
    lt45_keys = [k for k, p in within_family_pid.items() if p < 45.0]

    # Per-family breakdown
    fam_all_pairs: dict[str, list[tuple[int, int]]] = defaultdict(list)
    fam_lt55_pairs: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for k, pid in within_family_pid.items():
        acc = sequences[k[0]].rfam_acc
        fam_all_pairs[acc].append(k)
        if pid < 55.0:
            fam_lt55_pairs[acc].append(k)

    fam_all_fracs = [
        sum(1 for k in ks if blastn_bitscore.get(k, 0.0) < threshold) / float(len(ks))
        for ks in fam_all_pairs.values()
        if ks
    ]
    fam_lt55_fracs = [
        sum(1 for k in ks if blastn_bitscore.get(k, 0.0) < threshold) / float(len(ks))
        for ks in fam_lt55_pairs.values()
        if ks
    ]

    n_families_total = len({rec.rfam_acc for rec in sequences})
    return {
        "blastn_command": "blastn -task blastn -word_size 7 -evalue 10",
        "bitscore_threshold": threshold,
        "all_true_pairs": _summarize_pairs(all_keys),
        "id_55_95_pairs": _summarize_pairs(id_55_95_keys),
        "twilight_lt55_pairs": _summarize_pairs(lt55_keys),
        "deep_twilight_lt45_pairs": _summarize_pairs(lt45_keys),
        "n_families_total": n_families_total,
        "n_families_with_pairs": len(fam_all_pairs),
        "n_families_with_any_blast_lt20": sum(1 for f in fam_all_fracs if f > 0.0),
        "n_twilight_families": len(fam_lt55_pairs),
        "n_twilight_families_with_blast_lt20": sum(1 for f in fam_lt55_fracs if f > 0.0),
        "macro_frac_blast_lt20_all_families": round(
            sum(fam_all_fracs) / float(len(fam_all_fracs)) if fam_all_fracs else 0.0, 6
        ),
        "macro_frac_blast_lt20_twilight_families": round(
            sum(fam_lt55_fracs) / float(len(fam_lt55_fracs)) if fam_lt55_fracs else 0.0, 6
        ),
    }


def _build_decoys(sequences: list[SequenceRecord], seed: int = DECOY_SEED) -> list[DecoyRecord]:
    """Generate deterministic 1:1 Altschul-Erickson dinucleotide-matched decoys."""
    decoys: list[DecoyRecord] = []
    for rec in sequences:
        rng = random.Random(f"{seed}:decoy:{rec.seq_id}")
        shuf = dinucleotide_shuffle(rec.sequence, rng)
        decoys.append(
            DecoyRecord(
                index=rec.index,
                decoy_id=f"DECOY|{rec.seq_id}",
                source_seq_id=rec.seq_id,
                rfam_acc=rec.rfam_acc,
                sequence=shuf,
                length=len(shuf),
                gc_content=compute_gc_content(shuf),
                low_complexity_frac=compute_low_complexity(shuf),
            )
        )
    return decoys


def _save_ground_truth_cache(
    cache_path: Path,
    report_path: Path,
    *,
    split: str,
    split_sha256: str,
    within_family_pid: dict[tuple[int, int], float],
    blastn_bitscore: dict[tuple[int, int], float],
    fremin_report: dict[str, Any],
) -> None:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": GROUND_TRUTH_CACHE_SCHEMA,
        "split": split,
        "split_sha256": split_sha256,
        "within_family_pid": [[i, j, pid] for (i, j), pid in sorted(within_family_pid.items())],
        "blastn_bitscore": [[i, j, bs] for (i, j), bs in sorted(blastn_bitscore.items())],
        "fremin_report": fremin_report,
    }
    tmp_path = cache_path.with_suffix(cache_path.suffix + ".tmp")
    with gzip.open(tmp_path, "wt", encoding="utf-8", compresslevel=6) as fh:
        json.dump(payload, fh, separators=(",", ":"))
    tmp_path.replace(cache_path)
    report_path.write_text(json.dumps(fremin_report, indent=2) + "\n", encoding="utf-8")


def _load_ground_truth_cache(
    cache_path: Path,
    *,
    split: str,
    split_sha256: str,
) -> tuple[dict[tuple[int, int], float], dict[tuple[int, int], float], dict[str, Any]] | None:
    if not cache_path.is_file():
        return None
    try:
        with gzip.open(cache_path, "rt", encoding="utf-8") as fh:
            payload = json.load(fh)
        if (
            payload.get("schema_version") != GROUND_TRUTH_CACHE_SCHEMA
            or payload.get("split") != split
            or payload.get("split_sha256") != split_sha256
        ):
            return None
        within_pid = {(int(i), int(j)): float(p) for i, j, p in payload["within_family_pid"]}
        blastn_bs = {(int(i), int(j)): float(bs) for i, j, bs in payload["blastn_bitscore"]}
        return within_pid, blastn_bs, dict(payload["fremin_report"])
    except (ValueError, KeyError, OSError, json.JSONDecodeError):
        return None


def load_split(
    split: str = "dev",
    *,
    allow_held_out: bool = False,
    compute_pairs: bool = True,
    split_path: Path = DEFAULT_SPLIT_JSON,
    sha256_path: Path = DEFAULT_SPLIT_SHA256,
    rfam_seed_path: Path = DEFAULT_RFAM_SEED,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    force_recompute: bool = False,
    blast_threads: int | None = None,
) -> BenchmarkDataset:
    """Load the locked Rfam 15.2 viral benchmark split (capped-NR95 subset).

    Verifies the split file's SHA-256 against ``data/manifests/splits_sha256.txt``
    on every call and raises ``PermissionError`` if ``split == "held_out"`` without
    ``allow_held_out=True``.
    """
    if split not in ("dev", "held_out"):
        raise ValueError(f"split must be 'dev' or 'held_out', got {split!r}")
    if split == "held_out" and not allow_held_out:
        raise PermissionError(
            "Access to 'held_out' split is locked during Phase 2 development. "
            "Pass allow_held_out=True ONLY for the single frozen final H1 evaluation."
        )

    split_sha256 = verify_split_integrity(split_path=split_path, sha256_path=sha256_path)
    split_data = json.loads(Path(split_path).read_text(encoding="utf-8"))

    raw_fams = split_data["splits"][split]
    families: dict[str, FamilyMeta] = {}
    for rec in raw_fams:
        acc = str(rec["rfam_acc"])
        families[acc] = FamilyMeta(
            rfam_acc=acc,
            rfam_id=str(rec["rfam_id"]),
            description=str(rec["description"]),
            type=str(rec["type"]),
            structural_class=str(rec["structural_class"]),
            is_mirna=bool(rec["is_mirna"]),
            viral_category=str(rec["viral_category"]),
            clan_acc=str(rec.get("clan_acc") or ""),
            viral_family=str(rec["viral_family"]),
            num_seed=int(rec["num_seed"]),
            num_nonredundant_95=int(rec["num_nonredundant_95"]),
            seed_length=int(rec["seed_length"]),
            num_bp_ss_cons=int(rec["num_bp_ss_cons"]),
            avg_pid=float(rec["avg_pid"]),
            capped_nr95_seq_count=int(rec["capped_nr95_seq_count"]),
            capped_nr95_seq_names=tuple(str(n) for n in rec["capped_nr95_seq_names"]),
            n_pairs_capped_total=int(rec["n_pairs_capped_total"]),
            n_pairs_capped_lt55=int(rec["n_pairs_capped_lt55"]),
            n_pairs_capped_lt70=int(rec["n_pairs_capped_lt70"]),
            component_id=str(rec["component_id"]),
            split=split,
            is_hcv_triebel=is_hcv_triebel_2024(str(rec["rfam_id"]), int(rec["num_seed"])),
        )

    blocks = _extract_stockholm_blocks(Path(rfam_seed_path), set(families.keys()))
    sequences: list[SequenceRecord] = []
    seq_index_map: dict[str, int] = {}
    for acc in sorted(families.keys()):
        fam = families[acc]
        degapped = _parse_block_degapped_rna(blocks[acc])
        for seq_name in fam.capped_nr95_seq_names:
            if seq_name not in degapped:
                raise KeyError(f"Frozen capped_nr95 sequence {seq_name!r} missing in {acc}")
            rna = degapped[seq_name]
            idx = len(sequences)
            sid = f"{acc}|{seq_name}"
            seq_index_map[sid] = idx
            sequences.append(
                SequenceRecord(
                    index=idx,
                    seq_id=sid,
                    rfam_acc=acc,
                    seq_name=seq_name,
                    sequence=rna,
                    length=len(rna),
                    gc_content=compute_gc_content(rna),
                    low_complexity_frac=compute_low_complexity(rna),
                    clan_acc=fam.clan_acc,
                    structural_class=fam.structural_class,
                    is_mirna=fam.is_mirna,
                    is_hcv_triebel=fam.is_hcv_triebel,
                    viral_family=fam.viral_family,
                )
            )

    expected_n_seqs = int(split_data["summary"][split]["n_capped_nr95_sequences"])
    if len(sequences) != expected_n_seqs:
        raise RuntimeError(
            f"Extracted {len(sequences)} sequences for {split!r}, expected {expected_n_seqs}"
        )

    decoys = _build_decoys(sequences, seed=DECOY_SEED)

    within_pid: dict[tuple[int, int], float] = {}
    blastn_bs: dict[tuple[int, int], float] = {}
    fremin_report: dict[str, Any] = {}

    if compute_pairs:
        cdir = Path(cache_dir)
        gt_cache_path = cdir / f"{split}_capped_nr95_ground_truth.json.gz"
        report_path = cdir / f"{split}_fremin_blast_report.json"
        cached = (
            None
            if force_recompute
            else _load_ground_truth_cache(
                gt_cache_path, split=split, split_sha256=split_sha256
            )
        )
        if cached is not None:
            within_pid, blastn_bs, fremin_report = cached
        else:
            within_pid = _compute_within_family_pids(families, blocks, seq_index_map)
            expected_pairs = int(split_data["summary"][split]["n_pairs_capped_total"])
            expected_lt55 = int(split_data["summary"][split]["n_pairs_capped_lt55"])
            if len(within_pid) != expected_pairs:
                raise RuntimeError(
                    f"Within-family pair count {len(within_pid)} != frozen {expected_pairs}"
                )
            actual_lt55 = sum(1 for p in within_pid.values() if p < 55.0)
            if actual_lt55 != expected_lt55:
                raise RuntimeError(
                    f"Twilight <55% pair count {actual_lt55} != frozen {expected_lt55}"
                )
            blastn_bs = _compute_all_vs_all_blastn(sequences, num_threads=blast_threads)
            fremin_report = _build_fremin_report(sequences, within_pid, blastn_bs)
            _save_ground_truth_cache(
                gt_cache_path,
                report_path,
                split=split,
                split_sha256=split_sha256,
                within_family_pid=within_pid,
                blastn_bitscore=blastn_bs,
                fremin_report=fremin_report,
            )

    return BenchmarkDataset(
        split=split,
        split_sha256=split_sha256,
        families=families,
        sequences=sequences,
        decoys=decoys,
        within_family_pid=within_pid,
        blastn_bitscore=blastn_bs,
        fremin_report=fremin_report,
        cache_dir=Path(cache_dir),
    )
