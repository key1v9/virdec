"""H2 inputs and masks. All internal coordinates are BED (0-based, half-open)."""

import csv
import gzip
import hashlib
import json
import math
import re
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

from Bio.SeqIO.FastaIO import SimpleFastaParser

from virdec.tools import REPO_ROOT, run_tool

DATA = REPO_ROOT / "data"
INDEX = DATA / "manifests/refseq_tier1_index.tsv.gz"
BED = DATA / "raw/refseq_viral/tier1_cds.bed"
GENOMES = DATA / "raw/refseq_viral/tier1_genomes.fna"
RFAM = DATA / "raw/rfam/Rfam.cm.gz"
VIRAL = DATA / "manifests/rfam_viral_families.tsv"
FREMIN = DATA / "raw/fremin2023/fremin2023_all.cm"
RNA_CM = FREMIN.with_name("RNAVirus.cm")
COHORTS = ("leviviricetes", "small_dna_phage", "rfam_sparse_riboviria")
FAMILIES = {"Botourmiaviridae", "Secoviridae", "Betaflexiviridae", "Tombusviridae"}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def cohort(row):
    category = row["tier1_category"]
    if category == "ssrna_phage" and row["tax_class"] == "Leviviricetes":
        return COHORTS[0]
    if category in {"small_ssdna_phage", "small_dna_phage_other"}:
        return COHORTS[1]
    if category == "riboviria_rna" and row["family"] in FAMILIES and row["genome_type"] == "+ssRNA":
        return COHORTS[2]
    return None


def inputs():
    with gzip.open(INDEX, "rt") as f:
        index = {r["accession"]: r for r in csv.DictReader(f, delimiter="\t")}
    groups = {k: cohort(r) for k, r in index.items() if cohort(r)}
    with GENOMES.open() as f:
        seqs = {n.split()[0]: s.upper().replace("U", "T") for n, s in SimpleFastaParser(f)}
    if (len(seqs), sum(map(len, seqs.values()))) != (9681, 57359324) or index.keys() != seqs.keys():
        raise ValueError("Unexpected Tier 1 snapshot")
    if any(len(s) != int(index[k]["length_bp"]) for k, s in seqs.items()):
        raise ValueError("Tier 1 sequence length mismatch")
    cds = defaultdict(list)
    with BED.open() as f:
        for line in f:
            if not line.startswith("#"):
                acc, start, end, *_ = line.split("\t")
                cds[acc].append((int(start), int(end)))
    return groups, seqs, cds


def fasta(path, records):
    with path.open("x") as f:
        for name, seq in records:
            f.write(f">{name}\n{seq}\n")


def table(path, rows, fields):
    with path.open("x") as f:
        writer = csv.DictWriter(f, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


def extract_rfam(dst, viral_only):
    with VIRAL.open() as f:
        wanted = {r["rfam_acc"] for r in csv.DictReader(f, delimiter="\t")}
    seen = set()
    keep = False
    with gzip.open(RFAM, "rb") as src, dst.open("xb") as out:
        for line in src:
            if line.startswith(b"INFERNAL1/"):
                header = [line, next(src), next(src)]
                if not header[-1].startswith(b"ACC "):
                    raise ValueError(header)
                acc = header[-1].split()[1].decode()
                keep = not viral_only or acc in wanted
                if keep:
                    if acc in seen:
                        raise ValueError(f"Duplicate model {acc}")
                    seen.add(acc)
                    out.writelines(header)
            elif keep:
                out.write(line)
    if len(seen) != (281 if viral_only else 4336) or not wanted <= seen:
        raise ValueError(f"Incomplete Rfam extraction ({len(seen)})")


def hits(lines, cutoff):
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if float(f[15]) < cutoff:
            left, right = map(int, f[7:9])
            if f[9] not in {"+", "-"} or (left != right and (left < right) != (f[9] == "+")):
                raise ValueError(f"Inconsistent strand: {line}")
            a, b = sorted((left, right))
            if a < 1:
                raise ValueError(f"Invalid coordinate: {line}")
            yield {
                "target": f[0],
                "model": f[2],
                "accession": f[3],
                "start": a - 1,
                "end": b,
                "strand": f[9],
                "bits": float(f[14]),
                "evalue": float(f[15]),
            }


def search(cm, target, tbl, cpu, cutoff, models, *, extra_args=()):
    start = time.monotonic()
    cmd = ["cmsearch", "--cpu", cpu]
    if cutoff is not None:
        cmd.extend(["-E", cutoff])
    cmd.extend([*extra_args, "--tblout", tbl, "--noali", cm, target])
    proc = run_tool(*cmd)
    elapsed = time.monotonic() - start
    count = sum(line.startswith("Query:") for line in proc.stdout.splitlines())
    if count != models or not proc.stdout.rstrip().endswith("[ok]"):
        raise ValueError(f"Incomplete search: {count}/{models} queries")
    with tbl.open() as f:
        rows = list(hits(f, cutoff if cutoff is not None else float("inf")))
    info = {
        "seconds": elapsed,
        "models": count,
        "hits": len(rows),
        "models_with_hits": len({r["model"] for r in rows}),
        "targets_with_hits": len({r["target"] for r in rows}),
    }
    print(tbl.name, info, flush=True)
    return rows, info


def mask_known(out, cpu):
    groups, seqs, _ = inputs()
    counts = {
        g: {
            "records": sum(c == g for c in groups.values()),
            "bp": sum(len(seqs[k]) for k, c in groups.items() if c == g),
        }
        for g in COHORTS
    }
    print(counts, flush=True)
    if [v["records"] for v in counts.values()] != [941, 196, 608]:
        raise ValueError("Cohort mismatch")
    with gzip.open(INDEX, "rt") as f:
        families = Counter(
            r["family"]
            for r in csv.DictReader(f, delimiter="\t")
            if groups.get(r["accession"]) == COHORTS[2]
        )
    counts[COHORTS[2]]["families"] = families
    controls = []
    stats = {}
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        cm = Path(tmp) / "rfam15.2_viral_281.cm"
        extract_rfam(cm, True)
        fa = Path(tmp) / "cohorts.fa"
        fasta(fa, ((k, seqs[k]) for k in sorted(groups)))
        for source, db, n in [("rfam", cm, 281), ("fremin", RNA_CM, 1511)]:
            rows, info = search(db, fa, out / f"{source}.tbl", cpu, 0.01, n)
            info["by_cohort"] = dict(Counter(groups[r["target"]] for r in rows))
            stats[source] = info
            controls.extend(dict(source=source, cohort=groups[r["target"]], **r) for r in rows)
    table(
        out / "positive_controls_recovered.tsv",
        controls,
        [
            "source",
            "cohort",
            "target",
            "model",
            "accession",
            "start",
            "end",
            "strand",
            "bits",
            "evalue",
        ],
    )
    write_json(out / "mask.json", {"cohorts": counts, "searches": stats})


def low_complexity(seq, width=24, bits=1.2):
    """Yield spans of direct repeats and low-entropy 3-mer windows (overlapping words)."""
    if width < 3:
        raise ValueError("Entropy window too short")
    for pattern in (
        r"(.)\1{5,}",
        r"(..)\1{5,}",
        r"(...)\1{3,}",
        r"(.{4,6})\1{3,}",
        r"(.{7,12})\1{2,}",
        r"[^ACGT]+",
    ):
        for match in re.finditer(pattern, seq):
            yield match.span()
    if len(seq) < width:
        return
    # H = log2(n) - sum(c log2 c)/n. Update the sum in O(1) per base.
    n = width - 2
    threshold = n * (math.log2(n) - bits)
    term = [0.0] + [c * math.log2(c) for c in range(1, n + 1)]
    counts = Counter()
    score = 0.0
    for i in range(len(seq) - 2):
        if i >= n:
            old = seq[i - n : i - n + 3]
            c = counts[old]
            score += term[c - 1] - term[c]
            counts[old] -= 1
        new = seq[i : i + 3]
        c = counts[new]
        score += term[c + 1] - term[c]
        counts[new] += 1
        if i >= n - 1 and score > threshold + 1e-8:
            yield i - n + 1, i + 3


def overlaps(intervals, start, end):
    return any(a < end and b > start for a, b in intervals)


def windows(seq, cds, known, cfg, stats):
    mask = bytearray(len(seq))
    for a, b in known:
        mask[a:b] = b"\1" * (b - a)
    stats["known_bp"] += mask.count(1)
    for a, b in low_complexity(seq, cfg["entropy_width"], cfg["entropy_bits"]):
        mask[a:b] = b"\1" * (b - a)
    stats["masked_bp"] += mask.count(1)
    width = cfg["width"]
    for start in range(0, len(seq) - width + 1, cfg["step"]):
        end = start + width
        stats["grid"] += 1
        if 1 in mask[start:end]:
            continue
        region = "in_orf" if overlaps(cds, start, end) else "utr_intergenic"
        stats[region] += 1
        yield start, region, seq[start:end]


def full_rfam():
    """Materialize the entire release. Never silently reuse a stale or partial cache."""
    cache = DATA / "cache" / "Rfam15.2_all.cm"
    cache.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache.parent) as tmp:
        extracted = Path(tmp) / cache.name
        extract_rfam(extracted, False)
        if not cache.exists():
            extracted.rename(cache)
        elif digest(cache) != digest(extracted):
            raise ValueError("Cached Rfam CM file differs from pinned release")
    return cache
