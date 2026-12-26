"""Deterministic sequence artifact screening for the frozen Phase 4 loci."""

import re
import subprocess
from collections import defaultdict
from dataclasses import asdict, dataclass
from itertools import groupby
from pathlib import Path

# Trimming oligos, not instrument indexes. BLAST searches both orientations.
# Illumina: https://support-docs.illumina.com/SHARE/AdapterSequences/
# ONT: https://github.com/rrwick/Porechop/blob/master/porechop/adapters.py
# Vector primers: https://www.thermofisher.com/us/en/home/life-science/cloning/
# Vector linker: pUC19 GenBank M77789.2 multiple cloning site.
ADAPTER_PANEL = {
    "Illumina_TruSeq_R1": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    "Illumina_TruSeq_R2": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    "Illumina_P5_universal": "AATGATACGGCGACCACCGAGATCTACAC",
    "Illumina_P7_universal": "CAAGCAGAAGACGGCATACGAGAT",
    "Illumina_Nextera_transposase": "CTGTCTCTTATACACATCT",
    "Illumina_Nextera_read1": "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
    "Illumina_Nextera_read2": "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG",
    "ONT_ligation_start": "AATGTACTTCGTTCAGTTACGTATTGCT",
    "ONT_ligation_end": "GCAATACGTAACTGAACGAAGT",
    "ONT_rapid_start": "GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA",
    "PCR_27F": "AGAGTTTGATCCTGGCTCAG",
    "PCR_1492R": "TACGGTTACCTTGTTACGACTT",
    "PCR_T7": "TAATACGACTCACTATAGGG",
    "PCR_SP6": "ATTTAGGTGACACTATAG",
    "PCR_M13F": "GTAAAACGACGGCCAGT",
    "PCR_M13R": "CAGGAAACAGCTATGAC",
    "pUC19_MCS": "GAATTCGAGCTCGGTACCCGGGGATCCTCTAGAGTCGACCTGCAGGCATGCAAGCTT",
    **{f"poly_{base}": base * 24 for base in "ATGC"},
}
BLAST_FIELDS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qseq",
    "sseq",
]
DUST_ARGS = ("-level", "20", "-outfmt", "interval")
BLAST_ARGS = (
    "-task", "blastn-short", "-evalue", "10", "-word_size", "7",
    "-outfmt", "6 " + " ".join(BLAST_FIELDS),
)
BASES = "ACGT"
CANONICAL = {"AT", "TA", "GC", "CG", "GT", "TG"}


def dna(sequence):
    return sequence.upper().replace("U", "T")


def fasta(sequences):
    return "".join(f">{key}\n{sequence}\n" for key, sequence in sequences.items())


def dust_screen(sequences, executable="/opt/homebrew/bin/dustmasker"):
    """Convert DUST's zero-based inclusive output to half-open locus intervals."""
    output = subprocess.run(
        [executable, *DUST_ARGS], input=fasta(sequences), check=True, capture_output=True, text=True,
    ).stdout
    intervals = {}
    for line in output.splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0]
            if key in intervals or key not in sequences:
                raise ValueError(f"Unexpected DUST sequence ID {key}")
            intervals[key] = []
        else:
            start, stop = map(int, line.split(" - "))
            if not 0 <= start <= stop < len(sequences[key]):
                raise ValueError(f"Invalid DUST coordinates for {key}: {line}")
            previous = intervals[key]
            if previous and start <= previous[-1][1]:
                previous[-1] = (previous[-1][0], max(previous[-1][1], stop + 1))
            else:
                previous.append((start, stop + 1))
    if intervals.keys() != sequences.keys():
        raise ValueError("DUST did not return every input sequence")
    results = {}
    for key, spans in intervals.items():
        masked = sum(end - start for start, end in spans)
        fraction = masked / len(sequences[key])
        results[key] = {
            "dust_intervals": spans,
            "dust_masked_nt": masked,
            "dust_fraction": fraction,
            "flag_dust": fraction >= 0.10 or any(end - start >= 15 for start, end in spans),
        }
    return results


@dataclass(frozen=True)
class Tandem:
    start: int
    end: int
    period: int
    mismatches: int
    motif: str

    def report(self, length):
        span = self.end - self.start
        return dict(
            asdict(self), span=span, copies=span / self.period,
            mismatch_fraction=self.mismatches / span, locus_fraction=span / length,
        )


def tandem_repeat(sequence, *, min_span=12, min_period=2, max_period=30):
    """Find the longest qualifying ungapped tandem repeat window (TRF-style).

    Each column of the repeat uses its majority base, so substitutions in the
    first copy count on equal terms. Requires period in [min_period, max_period]
    (period 1 homopolymers are screened separately at >= 6 nt), at least 2 full
    copies, at least min(max(3 * period, min_span), max(18, 2 * period)) bases
    (i.e. >= 12 nt & >= 3 copies for microsatellites p=2..5, or >= 18 nt & >= 2
    copies for minisatellites p=6..30), and <= 10% column mismatches.
    Prefer longer span, fewer mismatches, shorter period, and earlier start.
    Ambiguous positions break a window.
    """
    best = None
    best_key = (0, 0, 0, 0)
    for block in re.finditer("[ACGT]+", dna(sequence)):
        bases = [BASES.index(base) for base in block[0]]
        length = len(bases)
        for period in range(min_period, min(max_period, length // 2) + 1):
            minimum = max(2 * period, min_span, min(3 * period, 18))
            if minimum > length:
                continue
            for start in range(length - max(minimum, best_key[0]) + 1):
                available = length - start
                counts = [[0] * 4 for _ in range(period)]
                maxima = [0] * period
                mismatches = 0
                last = None
                for offset in range(available):
                    column = offset % period
                    base = bases[start + offset]
                    counts[column][base] += 1
                    if counts[column][base] > maxima[column]:
                        maxima[column] += 1
                    else:
                        mismatches += 1
                    if 10 * mismatches > available:
                        break
                    span = offset + 1
                    if span >= minimum and 10 * mismatches <= span:
                        absolute = block.start() + start
                        rank = (span, -mismatches, -period, -absolute)
                        if rank > best_key:
                            best_key = rank
                            motif = "".join(BASES[row.index(max(row))] for row in counts)
                            last = Tandem(absolute, absolute + span, period, mismatches, motif)
                if last is not None:
                    best = last
    return best


def homopolymers(sequence):
    start = 0
    runs = []
    for base, run in groupby(dna(sequence)):
        size = sum(1 for _ in run)
        if base in BASES and size >= 6:
            runs.append({"base": base, "start": start, "end": start + size, "span": size})
        start += size
    return runs


def blast_short(queries, subject, workdir: Path, executable="blastn"):
    """Return every reported HSP with both sequence strings and coordinate systems."""
    panel = workdir / "subject.fna"
    panel.write_text(fasta(subject))
    output = subprocess.run(
        [executable, *BLAST_ARGS, "-subject", str(panel)],
        input=fasta(queries), check=True, capture_output=True, text=True,
    ).stdout
    hits = defaultdict(list)
    for line in output.splitlines():
        row = dict(zip(BLAST_FIELDS, line.split("\t"), strict=True))
        key = row.pop("qseqid")
        for field in ("length", "qstart", "qend", "sstart", "send"):
            row[field] = int(row[field])
        for field in ("pident", "evalue", "bitscore"):
            row[field] = float(row[field])
        row["flag"] = (
            (row["length"] >= 15 and row["pident"] >= 85) or row["evalue"] < 0.01
        )
        hits[key].append(row)
    return dict(hits)


def pair_in_row(aligned, left, right):
    """Map one-based R-scape columns to ungapped base offsets and pairing state."""
    bases = dna(aligned[left - 1] + aligned[right - 1])
    if not all(base in BASES for base in bases):
        return None
    offsets = [sum(base not in ".-~" for base in aligned[:pos - 1]) for pos in (left, right)]
    return {"offsets": offsets, "bases": bases, "canonical": bases in CANONICAL}
