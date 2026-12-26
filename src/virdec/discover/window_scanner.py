"""Fixed-length window sampling, annotation, and within-window H3 features."""

from __future__ import annotations

import csv
import gzip
import math
import random
from collections import Counter, defaultdict
from collections.abc import Iterable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from itertools import groupby, pairwise
from pathlib import Path

import numpy as np

from virdec.grammars.repair import induce_repair_grammar
from virdec.grammars.tree_decompiler import score_folds_tree_mdl
from virdec.representations.folding import FoldFeatures, derive_sequence_seed, fold_sequence
from virdec.representations.tokens import covariation_rle_tokens, covariation_tokens, normalize_rna
from virdec.tools import dinucleotide_shuffle

SEED = 20261225
WINDOW = 120
STEP = 60
MAX_PRIMARY = 20
N_SAMPLES = 20
N_MFE_NULL = 20
TEMPERATURE_C = 37.0
RFAM_MODELS = 281
FREMIN_MODELS = 1511
CM_EVALUE = 0.01
ZSTD_LEVEL = 19

RNA_GROUPS = {
    "leviviricetes_ssrna_phage": (
        "IV (+ssRNA)", "Steitzviridae Fiersviridae Atkinsviridae",
    ),
    "euk_pos_ssrna": (
        "IV (+ssRNA)", ("Flaviviridae Picornaviridae Coronaviridae Tombusviridae "
        "Botourmiaviridae Potyviridae Secoviridae Betaflexiviridae"),
    ),
    "neg_ssrna": (
        "V (-ssRNA)", ("Phenuiviridae Peribunyaviridae Rhabdoviridae Paramyxoviridae "
        "Arenaviridae Hantaviridae"),
    ),
    "dsrna": ("III (dsRNA)", "Partitiviridae Spinareoviridae Sedoreoviridae"),
}
GROUPS = (*RNA_GROUPS, "small_dna_phage")
BASES = frozenset("ACGU")
Interval = tuple[int, int]


@dataclass(frozen=True)
class Genome:
    group: str
    realm: str
    baltimore: str
    viral_family: str
    accession: str
    taxid: str
    length_bp: int


@dataclass(frozen=True)
class Window:
    accession: str
    idx: int
    start: int
    end: int
    sequence: str
    cds_overlap_bp: int
    region_type: str


@dataclass(frozen=True)
class CMHit:
    accession: str
    model: str
    start: int
    end: int
    strand: str
    score: float
    evalue: float


def _genome_group(row: dict[str, str], length: int) -> str | None:
    baltimore, family = row["baltimore_group"], row["family"]
    if row["realm"] == "Riboviria":
        for group, (class_name, families) in RNA_GROUPS.items():
            if baltimore == class_name and family in families.split():
                return group
    if not row["tier1_category"].startswith("small_") or length >= 15_000:
        return None
    if baltimore == "I (dsDNA)" or (
        baltimore == "II (ssDNA)" and row["realm"] == "Floreoviria"
    ):
        return "small_dna_phage"
    return None


def sample_panel(index: Path, per_group: int = 50, seed: int = SEED) -> list[Genome]:
    """Round-robin randomized families, with one CDS-annotated RefSeq record per taxon."""
    candidates: dict[str, dict[str, list[Genome]]] = defaultdict(lambda: defaultdict(list))
    with gzip.open(index, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            length = int(row["length_bp"])
            if length < WINDOW or int(row["cds_count"]) == 0:
                continue
            group = _genome_group(row, length)
            if group:
                family = row["family"] or "unclassified"
                candidates[group][family].append(Genome(
                    group, row["realm"], row["baltimore_group"], family,
                    row["accession"], row["taxid"], length,
                ))

    rng = random.Random(seed)
    panel = []
    for group in GROUPS:
        families = sorted(candidates[group])
        rng.shuffle(families)
        buckets = {}
        for family in families:
            bucket = sorted(candidates[group][family], key=lambda genome: genome.accession)
            rng.shuffle(bucket)
            buckets[family] = bucket
        used_taxa: set[str] = set()
        while len(used_taxa) < per_group:
            before = len(used_taxa)
            for family in families:
                bucket = buckets[family]
                while bucket and (bucket[-1].taxid or bucket[-1].accession) in used_taxa:
                    bucket.pop()
                if bucket:
                    genome = bucket.pop()
                    panel.append(genome)
                    used_taxa.add(genome.taxid or genome.accession)
                if len(used_taxa) == per_group:
                    break
            if len(used_taxa) == before:
                raise ValueError(f"Only {before} eligible taxa in {group}, need {per_group}")
    return panel


def read_panel_fasta(path: Path, panel: list[Genome]) -> dict[str, str]:
    """Read only sampled accessions and validate the index against the FASTA."""
    from Bio import SeqIO

    lengths = {genome.accession: genome.length_bp for genome in panel}
    sequences = {}
    for record in SeqIO.parse(path, "fasta"):
        if record.id in lengths:
            if record.id in sequences or len(record) != lengths[record.id]:
                raise ValueError(f"Duplicate accession or index/FASTA length mismatch: {record.id}")
            sequences[record.id] = normalize_rna(str(record.seq))
    if missing := lengths.keys() - sequences.keys():
        raise ValueError(f"Sampled accessions absent from FASTA: {sorted(missing)}")
    return sequences


def merge_intervals(intervals: Iterable[Interval]) -> list[Interval]:
    """Union half-open intervals so alternative and overlapping CDSs count once."""
    merged: list[Interval] = []
    for start, end in sorted(intervals):
        if start < 0 or end <= start:
            raise ValueError(f"Invalid half-open interval: {(start, end)}")
        if merged and start <= merged[-1][1]:
            prev_start, prev_end = merged[-1]
            merged[-1] = prev_start, max(prev_end, end)
        else:
            merged.append((start, end))
    return merged


def read_cds_bed(path: Path, sequences: dict[str, str]) -> dict[str, list[Interval]]:
    cds: dict[str, list[Interval]] = defaultdict(list)
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            accession, left, right, *_ = line.split("\t")
            if accession in sequences:
                start, end = int(left), int(right)
                if end > len(sequences[accession]):
                    raise ValueError(f"CDS extends past the end of {accession}: {end}")
                cds[accession].append((start, end))
    if missing := sequences.keys() - cds.keys():
        raise ValueError(f"Sampled accessions lack CDS intervals: {sorted(missing)}")
    return {accession: merge_intervals(intervals) for accession, intervals in cds.items()}


def overlap_bp(start: int, end: int, intervals: Iterable[Interval]) -> int:
    return sum(max(0, min(end, right) - max(start, left)) for left, right in intervals)


def grid_windows(accession: str, sequence: str, cds: list[Interval]) -> list[Window]:
    windows = []
    for idx, start in enumerate(range(0, len(sequence) - WINDOW + 1, STEP)):
        end = start + WINDOW
        fragment = sequence[start:end]
        if not set(fragment) <= BASES:
            continue
        overlap = overlap_bp(start, end, cds)
        region = "boundary"
        if overlap < WINDOW // 5:
            region = "utr_intergenic"
        elif overlap >= WINDOW * 4 // 5:
            region = "in_orf"
        windows.append(Window(accession, idx, start, end, fragment, overlap, region))
    return windows


def sample_windows(windows: list[Window], seed: int = SEED) -> list[Window]:
    """Keep UTRs first under the primary cap, fill uniformly from ORFs, add odd companions."""
    if not windows:
        return []
    by_idx = {window.idx: window for window in windows}
    even = [window for window in windows if window.idx % 2 == 0]
    utr = [window for window in even if window.region_type == "utr_intergenic"]
    coding = [window for window in even if window.region_type == "in_orf"]
    rng = random.Random(f"{seed}:windows:{windows[0].accession}")
    primary = utr if len(utr) <= MAX_PRIMARY else rng.sample(utr, MAX_PRIMARY)
    primary = primary + rng.sample(coding, min(len(coding), MAX_PRIMARY - len(primary)))
    selected = {w.idx for w in primary}
    selected.update(w.idx + 1 for w in primary if w.idx + 1 in by_idx)
    return [by_idx[idx] for idx in sorted(selected)]


def composition(sequence: str) -> dict[str, float | int | bool]:
    """Dinucleotide O/E from monomer frequencies and plug-in trinucleotide entropy in bits."""
    n = len(sequence)
    bases = Counter(sequence)
    kmers = Counter(sequence[i:i + 3] for i in range(n - 2))
    dinucs = Counter(a + b for a, b in pairwise(sequence))
    entropy = -sum((count / (n - 2)) * math.log2(count / (n - 2)) for count in kmers.values())
    homopolymer = max(sum(1 for _ in run) for _, run in groupby(sequence))

    def odds(a: str, b: str) -> float:
        expected = (n - 1) * (bases[a] / n) * (bases[b] / n)
        return dinucs[a + b] / expected if expected else 0.0

    return {
        "gc_content": (bases["G"] + bases["C"]) / n,
        "cpg_oe": odds("C", "G"),
        "upa_oe": odds("U", "A"),
        "trinuc_entropy": entropy,
        "max_homopolymer_run": homopolymer,
        "is_low_complexity": entropy < 4.0 or homopolymer >= 8,
    }


def extract_rfam_cms(cm_gz: Path, families: Path, output: Path) -> None:
    with families.open() as handle:
        wanted = {row["rfam_acc"] for row in csv.DictReader(handle, delimiter="\t")}
    if len(wanted) != RFAM_MODELS:
        raise ValueError(f"Expected {RFAM_MODELS} viral Rfam models, found {len(wanted)}")
    found = set()
    with gzip.open(cm_gz, "rb") as source, output.open("wb") as sink:
        # Each Infernal CM ends in // and is followed by its HMM filter, also ending in //.
        model_lines = groupby(source, key=lambda line: line.startswith(b"INFERNAL"))
        for is_header, lines in model_lines:
            if not is_header:
                continue
            headers = list(lines)
            if len(headers) != 1:
                raise ValueError("Adjacent Infernal model headers")
            _, body = next(model_lines)
            record = list(body)
            accession = next(
                (line.split()[1].decode("ascii") for line in record if line.startswith(b"ACC ")),
                "",
            )
            if accession in wanted:
                if accession in found:
                    raise ValueError(f"Duplicate Rfam CM {accession}")
                sink.writelines(headers)
                sink.writelines(record)
                found.add(accession)
    if wanted != found:
        raise ValueError(f"Missing Rfam CMs: {sorted(wanted - found)}")


def parse_cmsearch(lines: Iterable[str]) -> list[CMHit]:
    """Parse Infernal --fmt 1, converting inclusive endpoints to half-open intervals."""
    hits = []
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split(maxsplit=17)
        left, right = sorted((int(fields[7]), int(fields[8])))
        evalue = float(fields[15])
        if evalue <= CM_EVALUE:
            hits.append(CMHit(
                fields[0], fields[3] if fields[3] != "-" else fields[2],
                left - 1, right, fields[9], float(fields[14]), evalue,
            ))
    return hits


def _shape_entropy(shapes: list[tuple[str, float]]) -> float:
    return -sum(prob * math.log2(prob) for _, prob in shapes if prob > 0)


def _fold_features(fold: FoldFeatures, compressor) -> dict[str, float]:
    tree = score_folds_tree_mdl([fold])
    # The same per-sequence Boltzmann Re-Pair encoding and MDL settings as Task 1C.
    streams = [covariation_rle_tokens(fold.sequence, db) for db in fold.boltzmann_structures]
    grammar = induce_repair_grammar(streams, min_count=2, use_mdl=True)
    tokens = covariation_tokens(fold.sequence, fold.mfe_structure)
    encoded = "".join(tokens).encode("ascii")
    size = len(compressor.compress(encoded))
    l5 = _shape_entropy(fold.boltzmann_shapes_l5)
    l3 = _shape_entropy(fold.boltzmann_shapes_l3)
    return {
        "tree_repair_bits_per_node": float(tree["repair_bits_per_node"][0]),
        "tree_repair_mdl_ratio": float(tree["repair_mdl_ratio"][0]),
        "str_covar_compression_gain": grammar.compression_gain,
        "boltzmann_shape_entropy_l5": l5,
        "boltzmann_shape_entropy_l3": l3,
        "boltzmann_shape_entropy": (l5 + l3) / 2,
        "ensemble_diversity": fold.ensemble_diversity,
        "mfe_per_nt": fold.mfe_energy / fold.length,
        "zstd_covar_bits_per_token": 8 * size / len(tokens),
        "zstd_covar_ratio": size / len(encoded),
    }


def score_window(window: Window, seed: int = SEED) -> dict[str, float | int | bool]:
    """Score a real/decoy pair using a common, independent set of 20 MFE null draws."""
    import RNA
    import zstandard

    rna = window.sequence
    if window.end - window.start != WINDOW or len(rna) != WINDOW or not set(rna) <= BASES:
        raise ValueError(f"Expected {WINDOW} unambiguous RNA bases for {window.accession}:{window.start}")
    seq_id = f"{window.accession}:{window.start}"
    rng = random.Random(derive_sequence_seed(f"{seq_id}:dinuc", rna, seed))
    shuffled = dinucleotide_shuffle(rna, rng)
    fold_options = {"seed": seed, "n_samples": N_SAMPLES, "temperature": TEMPERATURE_C}
    real = fold_sequence(rna, seq_id=seq_id, **fold_options)
    decoy = fold_sequence(shuffled, seq_id=f"{seq_id}:shuffle", **fold_options)
    if len(real.boltzmann_structures) != N_SAMPLES or len(decoy.boltzmann_structures) != N_SAMPLES:
        raise RuntimeError(f"Incomplete Boltzmann ensemble for {seq_id}")

    md = RNA.md()
    md.temperature = TEMPERATURE_C
    md.uniq_ML = 1
    energies = {rna: real.mfe_energy, shuffled: decoy.mfe_energy}
    null = []
    for _ in range(N_MFE_NULL):
        control = dinucleotide_shuffle(rna, rng)
        if control not in energies:
            _, energy = RNA.fold_compound(control, md).mfe()
            energies[control] = round(float(energy), 4)
        null.append(energies[control])
    mean, sd = float(np.mean(null)), float(np.std(null))
    compressor = zstandard.ZstdCompressor(
        level=ZSTD_LEVEL, write_checksum=False, write_content_size=False, write_dict_id=False,
    )
    real_features = _fold_features(real, compressor)
    decoy_features = _fold_features(decoy, compressor)
    real_features["mfe_zscore"] = (real.mfe_energy - mean) / sd if sd > 1e-9 else math.nan
    decoy_features["mfe_zscore"] = (decoy.mfe_energy - mean) / sd if sd > 1e-9 else math.nan
    return {
        **composition(rna),
        **real_features,
        **{f"shuf_{key}": value for key, value in composition(shuffled).items()},
        **{f"shuf_{key}": value for key, value in decoy_features.items()},
        "mfe_null_mean": mean,
        "mfe_null_sd": sd,
        "shuffle_identical_to_real": shuffled == rna,
        "delta_tree_bpn": (
            real_features["tree_repair_bits_per_node"] - decoy_features["tree_repair_bits_per_node"]
        ),
        "delta_str_gain": (
            real_features["str_covar_compression_gain"] - decoy_features["str_covar_compression_gain"]
        ),
    }


def iter_window_scores(windows: list[Window], n_workers: int):
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        yield from pool.map(score_window, windows, chunksize=8)
