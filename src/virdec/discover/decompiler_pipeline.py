"""Exploratory comparative annotation of natural sequences, with explicit attrition."""

import csv
import gzip
import hashlib
import json
import random
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from io import StringIO
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.Seq import reverse_complement
from Bio.SeqIO.FastaIO import SimpleFastaParser
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from virdec.baselines.flat_structural import ncd_similarity
from virdec.benchmark.dataset import BenchmarkDataset, SequenceRecord
from virdec.discover import masking as m
from virdec.grammars.string_decompiler import (
    covar_repair_decompiler,
    edit_grammar_decompiler,
    score_decoy_grammar_mdl,
)
from virdec.grammars.tree_decompiler import score_folds_tree_mdl, tree_edit_grammar_similarity
from virdec.grammars.virdec_decompiler import combine_similarity_matrices
from virdec.representations.folding import derive_sequence_seed, fold_sequence
from virdec.tools import dinucleotide_shuffle, run_rscape, run_tool


def record(i, feature):
    seq = feature.sequence
    gc = (seq.count("G") + seq.count("C")) / len(seq)
    return SequenceRecord(
        i, feature.seq_id, "", feature.seq_id, seq, len(seq), gc, 0.0, "", "", False, False, ""
    )


def fold_window(seq, cfg):
    return fold_sequence(seq, seq_id=seq, seed=cfg["seed"], n_samples=cfg["boltzmann"])


def triage(item):
    """Reuse the first ten draws in the 30-shuffle estimate. Both are triage only."""
    import RNA

    seq, cfg = item
    rna = seq.replace("T", "U")
    db, mfe = RNA.fold_compound(rna).mfe()
    paired = 2 * db.count("(") / len(rna)
    data = {"mfe": mfe, "paired": paired}
    if mfe / len(seq) > cfg["mfe_per_nt"] or paired < cfg["paired_fraction"]:
        return data
    rng = random.Random(derive_sequence_seed("triage", rna, cfg["seed"]))
    null = []
    for count in cfg["shuffles"]:
        for _ in range(len(null), count):
            null.append(RNA.fold_compound(dinucleotide_shuffle(rna, rng)).mfe()[1])
        sd = np.std(null)
        if sd <= 1e-8:  # No usable standardized deviation.
            return data
        z = float((mfe - np.mean(null)) / sd)
        data[f"z{count}"] = z
        if z > cfg["z"]:
            return data
    feature = fold_window(seq, cfg)
    tree = score_folds_tree_mdl([feature], view="topo")
    covar = score_decoy_grammar_mdl([record(0, feature)], {seq: feature}, mode="covariation")
    data["tree_repair_bits_per_node"] = float(tree["repair_bits_per_node"][0])
    data["str_covar_compression_gain"] = float(covar["compression_gain"][0])
    return data


def merge_windows(rows):
    """Keep the best intact 120-nt window from each connected overlap component."""
    best = None
    end = -1
    for row in sorted(rows, key=lambda r: (r["target"], r["start"])):
        if best and (row["target"] != best["target"] or row["start"] >= end):
            yield best
            best = None
            end = -1
        if best is None or (row["z30"], row["start"]) < (best["z30"], best["start"]):
            best = row
        end = max(end, row["end"])
    if best:
        yield best


def scan(out, cfg):
    start = time.monotonic()
    groups, seqs, cds = m.inputs()
    known = defaultdict(list)
    with (out / "positive_controls_recovered.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            known[r["target"]].append((int(r["start"]), int(r["end"])))
    stats = {g: Counter() for g in m.COHORTS}
    jobs = [
        (g, k, i, region, seq)
        for k, g in sorted(groups.items())
        for i, region, seq in m.windows(seqs[k], cds[k], known[k], cfg, stats[g])
    ]
    print(len(jobs), stats, flush=True)
    survivors = []
    with (
        ProcessPoolExecutor(max_workers=cfg["cpu"]) as pool,
        gzip.open(out / "triage.tsv.gz", "xt") as f,
    ):
        scores = pool.map(triage, ((seq, cfg) for *_, seq in jobs), chunksize=16)
        fields = [
            "cohort",
            "target",
            "start",
            "end",
            "region",
            "mfe",
            "paired",
            "z10",
            "z30",
            "tree_repair_bits_per_node",
            "str_covar_compression_gain",
        ]
        tsv = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        tsv.writeheader()
        for n, ((g, k, i, region, seq), score) in enumerate(zip(jobs, scores, strict=True), 1):
            row = dict(cohort=g, target=k, start=i, end=i + len(seq), region=region, **score)
            tsv.writerow(row)
            stats[g]["folded"] += 1
            stats[g]["thermo_pass"] += int("z10" in score)
            stats[g]["z10_pass"] += int("z30" in score)
            if "tree_repair_bits_per_node" in score:
                stats[g]["z30_pass"] += 1
                if (
                    score["tree_repair_bits_per_node"] > cfg["min_tree_savings_exclusive"]
                    and score["str_covar_compression_gain"] > cfg["min_string_gain_exclusive"]
                ):
                    survivors.append(dict(row, seq=seq))
                    stats[g]["grammar_pass"] += 1
            if n % 10000 == 0:
                print(n, len(survivors), round(time.monotonic() - start, 1), flush=True)
    loci = list(merge_windows(survivors))
    for row in loci:
        stats[row["cohort"]]["loci"] += 1
    m.write_json(out / "loci.json", loci)
    m.write_json(out / "scan.json", {"counts": stats, "seconds": time.monotonic() - start})
    print(stats, flush=True)


def blast(sequences, cpu):
    """Symmetric best bit score. A local exact 7-mer is not a near-duplicate."""
    with tempfile.TemporaryDirectory() as tmp:
        fa = Path(tmp) / "input.fa"
        m.fasta(fa, enumerate(sequences))
        run_tool("makeblastdb", "-in", fa, "-dbtype", "nucl")
        tsv = Path(tmp) / "alignments.tsv"
        run_tool(
            "blastn",
            "-out",
            tsv,
            "-task",
            "blastn",
            "-query",
            fa,
            "-db",
            fa,
            "-word_size",
            7,
            "-evalue",
            10,
            "-num_threads",
            cpu,
            "-max_target_seqs",
            max(2000, len(sequences)),
            "-outfmt",
            "6 qseqid sseqid bitscore nident length",
        )
        with tsv.open() as f:
            return blast_matrix(sequences, f)


def blast_matrix(sequences, lines):
    n = len(sequences)
    bits = np.zeros((n, n), dtype=np.float32)
    edges = []
    for line in lines:
        q, s, score, ident, length = line.split()
        i, j = int(q), int(s)
        if i == j:
            continue
        bits[i, j] = bits[j, i] = max(bits[i, j], float(score))
        # Count unaligned ends against identity. Also exclude equality to enforce <95%.
        if int(ident) * 100 >= 95 * max(int(length), len(sequences[i]), len(sequences[j])):
            edges.append((i, j))
    return bits, edges


def identity_edges(sequences, cutoff):
    """Global edit identity on both strands for same-width windows, including BLAST misses.

    At most k edits leave at least one of k+1 non-overlapping blocks intact.
    Index every possible location of a block and verify candidates exactly.
    """
    if not sequences:
        return
    width = len(sequences[0])
    k = int(width * (1 - cutoff) + 1e-9)
    size = width // (k + 1)
    if not size or any(len(s) != width for s in sequences):
        raise ValueError("Expected uniform nonempty windows and a positive identity threshold")
    aligner = PairwiseAligner(mode="global", match_score=0, mismatch_score=-1, gap_score=-1)
    index = defaultdict(set)
    for i, seq in enumerate(sequences):
        for query in (seq, reverse_complement(seq)):
            candidates = set()
            for pos in range(0, (k + 1) * size, size):
                candidates.update(index.get(query[pos : pos + size], ()))
            for j in sorted(candidates):
                if aligner.score(query, sequences[j]) >= -k:
                    yield i, j
        for pos in range(width - size + 1):
            index[seq[pos : pos + size]].add(i)


def locus_key(row):
    return row["seq"], row["target"], row["start"]


def components(n, edges):
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in edges:
        a, b = root(i), root(j)
        parent[max(a, b)] = min(a, b)
    return [root(i) for i in range(n)]


def dereplicate(rows, edges):
    labels = components(len(rows), edges)
    best = {}
    for i, row in enumerate(rows):
        key = labels[i]
        best[key] = min(best.get(key, i), i, key=lambda j: (rows[j]["z30"], locus_key(rows[j])))
    return sorted(best.values(), key=lambda j: locus_key(rows[j]))


def blend(mats, weights):
    """ADR-0002 z-score blend on the condensed upper triangle to bound peak RAM."""
    n = len(mats[0])
    if n < 2:
        return combine_similarity_matrices(mats, weights)
    acc = np.zeros(n * (n - 1) // 2, dtype=np.float64)
    values = np.empty_like(acc)
    weights = np.asarray(weights, dtype=np.float64)
    for mat, w in zip(mats, weights / weights.sum(), strict=True):
        offset = 0
        for i in range(n - 1):
            stop = offset + n - i - 1
            np.add(mat[i, i + 1 :], mat[i + 1 :, i], dtype=np.float64, out=values[offset:stop])
            offset = stop
        values *= 0.5
        ordered = np.sort(values)
        mu, sd = np.mean(ordered), np.std(ordered)
        del ordered
        values -= mu
        if sd > 1e-12:
            values /= sd
        values *= w
        acc += values
    del values
    lo, hi = acc.min(), acc.max()
    if hi - lo > 1e-12:
        acc -= lo
        acc /= hi - lo
    else:
        acc.fill(0)
    np.clip(acc, 0, 1, out=acc)
    result = squareform(acc.astype(np.float32), checks=False)
    np.fill_diagonal(result, 1)
    return result


def matrices(rows, bits, cfg):
    """H1 component settings and ADR-0002 weights, without fitting to H2."""
    with ProcessPoolExecutor(max_workers=cfg["cpu"]) as pool:
        features = list(pool.map(partial(fold_window, cfg=cfg), [r["seq"] for r in rows]))
    folds = {f.seq_id: f for f in features}
    if len(folds) != len(rows):
        raise ValueError("Identical sequences survived BLAST dereplication")
    records = [record(i, f) for i, f in enumerate(features)]
    dataset = BenchmarkDataset("discover", "", {}, records, [], {}, {}, {})
    g3 = tree_edit_grammar_similarity(features, ensemble=True, ncd_weight=0.35)
    g4 = edit_grammar_decompiler(
        dataset, folds, stream="both", use_boltzmann=True
    ).similarity_matrix
    g5 = covar_repair_decompiler(dataset, folds, use_boltzmann=True).similarity_matrix
    vs = blend([g3, g4, g5], [0.50, 0.25, 0.25])
    del g4, g5
    ncd = ncd_similarity(features, mode="covar_tokens", compressor="zstd", n_workers=cfg["cpu"])
    pure = blend([vs, ncd], [0.75, 0.25])
    assisted = blend([np.log1p(bits), vs], [0.60, 0.40])
    return (
        pure,
        assisted,
        {"G3_tree_edit_ens": g3, "ncd_zstd_covar_tokens": ncd, "VirDec_Struct": vs, "blastn": bits},
    )


def upper(mat, indices):
    return mat[np.ix_(indices, indices)][np.triu_indices(len(indices), 1)]


def clades(mat, rows, minimum, quantile):
    """Average linkage cut at the cohort's 90th percentile pair similarity."""
    # scipy linkage resolves equal distances by input position.
    order = sorted(range(len(rows)), key=lambda i: locus_key(rows[i]))
    if order != list(range(len(rows))):
        mat = mat[np.ix_(order, order)]
    distances = squareform(mat, checks=False)
    np.subtract(1, distances, out=distances)
    np.clip(distances, 0, 1, out=distances)
    cutoff = float(np.quantile(distances, quantile))
    labels = fcluster(linkage(distances, method="average"), t=cutoff, criterion="distance")
    groups = defaultdict(dict)
    for i, label in zip(order, labels, strict=True):
        group = groups[label]
        acc = rows[i]["target"]
        if acc not in group or rows[i]["z30"] < rows[group[acc]]["z30"]:
            group[acc] = i
    return 1 - cutoff, [
        sorted(group.values(), key=lambda i: locus_key(rows[i]))
        for group in groups.values()
        if len(group) >= minimum
    ]


def rank_clusters(rows, bits, pure, assisted, cfg):
    clusters = {}
    stats = {}
    for method, mat in [("structure", pure), ("assisted", assisted)]:
        threshold, sets = clades(mat, rows, cfg["min_cluster"], cfg["distance_quantile"])
        stats[method] = {"similarity_cut": threshold, "clusters": len(sets)}
        for subset in sets:
            key = tuple(subset)
            if key in clusters:
                clusters[key]["method"] = "both"
                continue
            members = [rows[i] for i in subset]
            cohesion = float(upper(pure, subset).mean())
            z = float(np.mean([r["z30"] for r in members]))
            clusters[key] = {
                "method": method,
                "members": members,
                "n_seed": len(subset),
                "grammar_cohesion_score": cohesion,
                "mean_mfe_zscore": z,
                "score": len(subset) * cohesion * (-z),
                "seed_blastn_lt20_pair_fraction": float((upper(bits, subset) < 20).mean()),
                "seed_in_orf_fraction": float(np.mean([r["region"] == "in_orf" for r in members])),
            }
    ranked = sorted(clusters.values(), key=lambda r: -r["score"])
    stats["built"] = len(ranked)
    stats["selected"] = len(ranked)
    return ranked, stats


def record_pairs(out, code, rows, ranked, matrices):
    """Keep exact within-cluster pair scores and hash the full, regenerable matrices."""
    index = {locus_key(row): i for i, row in enumerate(rows)}
    with gzip.open(out / f"{code}_pairs.tsv.gz", "xt") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["cluster", "seed_a", "seed_b", *matrices])
        for item in ranked:
            ids = [index[locus_key(r)] for r in item["members"]]
            for a, b in combinations(range(len(ids)), 2):
                writer.writerow(
                    [
                        item["id"],
                        f"s{a}",
                        f"s{b}",
                        *(float(mat[ids[a], ids[b]]) for mat in matrices.values()),
                    ]
                )
    return {
        name: hashlib.sha256(np.ascontiguousarray(mat)).hexdigest()
        for name, mat in matrices.items()
    }


def cluster(out, cfg):
    start = time.monotonic()
    loci = json.loads((out / "loci.json").read_text())
    stats = {}
    selected = []
    for code, group in zip("ABC", m.COHORTS, strict=True):
        rows = sorted(
            [r for r in loci if r["cohort"] == group],
            key=locus_key,
        )
        info = stats[group] = {"loci": len(rows), "built": 0, "selected": 0}
        if not rows:
            continue
        sequences = [r["seq"] for r in rows]
        bits, edges = blast(sequences, cfg["cpu"])
        edges.extend(identity_edges(sequences, cfg["nr95_exclusive"]))
        keep = dereplicate(rows, edges)
        rows = [rows[i] for i in keep]
        bits = bits[np.ix_(keep, keep)]
        info["nr95"] = len(rows)
        print(group, info, flush=True)
        if len(rows) < cfg["min_cluster"]:
            continue
        pure, assisted, raw = matrices(rows, bits, cfg)
        ranked, details = rank_clusters(rows, bits, pure, assisted, cfg)
        info.update(details)
        for i, item in enumerate(ranked, 1):
            item.update(cohort=group, id=f"{code}{i:03d}")
        info["matrix_sha256"] = record_pairs(
            out, code, rows, ranked, {"structure": pure, "assisted": assisted, **raw}
        )
        m.write_json(out / f"{code}_nr95_indices.json", keep)
        m.write_json(out / f"{code}_ranked.json", ranked)
        selected.extend(ranked)
        print(group, info, flush=True)
        del pure, assisted, raw, bits
    m.write_json(out / "selected.json", selected)
    m.write_json(out / "cluster.json", {"counts": stats, "seconds": time.monotonic() - start})


def trim_alignment(aligned, max_gap):
    cols = list(zip(*aligned.values(), strict=True))
    keep = [i for i, c in enumerate(cols) if c.count("-") <= len(c) * max_gap]
    return {k: "".join(s[i] for i in keep) for k, s in aligned.items()}


def stockholm(path, aligned, ss):
    if any(len(s) != len(ss) for s in aligned.values()):
        raise ValueError("SS_cons length mismatch")
    with path.open("x") as f:
        f.write("# STOCKHOLM 1.0\n")
        for name, s in aligned.items():
            f.write(f"{name} {s}\n")
        f.write(f"#=GC SS_cons {ss}\n//\n")


def consensus(rows, sto, cfg):
    raw = "".join(f">s{i}\n{r['seq']}\n" for i, r in enumerate(rows))
    aligned = run_tool("mafft", "--quiet", "--auto", "-", stdin=raw).stdout
    msa = trim_alignment(
        {name: s.upper().replace("T", "U") for name, s in SimpleFastaParser(StringIO(aligned))},
        cfg["max_gap_fraction"],
    )
    if len(msa) != len(rows):
        raise ValueError("MAFFT lost sequences")
    if not next(iter(msa.values())):
        return 0
    trimmed = "".join(f">{name}\n{s}\n" for name, s in msa.items())
    output = run_tool("RNAalifold", "--noPS", "--input-format=F", stdin=trimmed, cwd=sto.parent)
    ss = output.stdout.splitlines()[1].split()[0]
    stockholm(sto, msa, ss)
    return ss.count("(")


def nr98(names, alipid, cutoff=0.98):
    """Input order is strongest first. Use exact identity counts, not rounded percentages."""
    ratios = {}
    for line in alipid.splitlines():
        a, b, _, ident, total, *_ = line.split()
        ratios[frozenset([a, b])] = int(ident) / int(total)
    kept = []
    values = []
    for name in names:
        pid = [ratios[frozenset([name, k])] for k in kept]
        if all(v <= cutoff for v in pid):
            kept.append(name)
            values.extend(pid)
    return kept, float(np.mean(values)) if values else None


def oriented_sequence(seq, hit):
    a, b = hit["start"], hit["end"]
    if not 0 <= a < b <= len(seq) or hit["strand"] not in {"+", "-"}:
        raise ValueError("Invalid genomic interval or strand")
    return seq[a:b] if hit["strand"] == "+" else reverse_complement(seq[a:b])


def recruit(item, out, cfg, seqs, cds, *, database=None):
    name = item["id"]
    msa = out / "alignments" / f"{name}.seed.sto"
    item["consensus_pairs"] = consensus(item["members"], msa, cfg)
    if item["consensus_pairs"] < cfg["min_consensus_pairs"]:
        return "LOW_CONSENSUS"
    model = out / "cms" / f"{name}.cm"
    logs = out / "searches"
    refined = out / "alignments" / f"{name}.refined.sto"
    build = run_tool("cmbuild", "-n", name, "--symfrac", "0.3", "--refine", refined, model, msa)
    cal = run_tool(
        "cmcalibrate",
        "--cpu",
        cfg["cpu"],
        "-L",
        cfg["calibration_mb"],
        "--seed",
        cfg["seed"],
        model,
    )
    with (logs / f"{name}.log").open("x") as f:
        f.write(build.stdout + build.stderr + cal.stdout + cal.stderr)
    rows, info = m.search(
        model, database or m.GENOMES, logs / f"{name}.tbl", cfg["cpu"], cfg["recruit_E"], 1
    )
    item["search"] = info
    rows.sort(key=lambda r: (r["evalue"], -r["bits"], r["target"], r["start"], r["strand"]))
    for i, r in enumerate(rows):
        r["key"] = f"h{i}"
        r["seq"] = oriented_sequence(seqs[r["target"]], r)
        r["in_orf"] = m.overlaps(cds[r["target"]], r["start"], r["end"])
        r["low_complexity"] = any(
            m.low_complexity(r["seq"], cfg["entropy_width"], cfg["entropy_bits"])
        )
    item["recruits"] = rows
    item["n_strict_raw"] = len({r["target"] for r in rows if r["evalue"] < cfg["strict_E"]})
    # Retain all raw hits for the novelty screen. Select only the best clean hit per
    # accession for phylogeny, so local repeats cannot inflate the alignment depth.
    seen = set()
    clean = {}
    for r in rows:
        if not r["low_complexity"] and r["target"] not in seen:
            clean[r["key"]] = r
            seen.add(r["target"])
    item["n_clean"] = len(clean)
    if len(clean) < 2:
        item["n_seqs_nr98"] = len(clean)
        item["n_unique_genomes"] = len(clean)
        item["n_strict"] = sum(r["evalue"] < cfg["strict_E"] for r in clean.values())
        return "LOW_DEPTH"
    raw_msa = out / "alignments" / f"{name}.all.sto"
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        fa = Path(tmp) / "recruits.fa"
        m.fasta(fa, ((k, r["seq"]) for k, r in clean.items()))
        run_tool("cmalign", "--cpu", cfg["cpu"], "--outformat", "Pfam", "-o", raw_msa, model, fa)
    alipid = run_tool("esl-alipid", "--rna", "--noheader", raw_msa)
    keep, avg = nr98(clean, alipid.stdout, cfg["nr98_inclusive"])
    hits = [clean[k] for k in keep]
    item.update(
        n_seqs_nr98=len(keep),
        avg_pid=avg,
        n_unique_genomes=len({r["target"] for r in hits}),
        n_strict=sum(r["evalue"] < cfg["strict_E"] for r in hits),
        nr98=keep,
        in_orf_fraction=float(np.mean([r["in_orf"] for r in hits])),
    )
    if len(keep) < cfg["min_nr98"]:
        return "LOW_DEPTH"
    if item["n_strict"] < cfg["min_strict"]:
        return "LOW_STRICT"
    aligned = {}
    ss = None
    for line in raw_msa.read_text().splitlines():
        if line.startswith("#=GC SS_cons"):
            ss = line.split()[2]
        elif line and not line.startswith(("#", "//")):
            key, seq = line.split()
            aligned[key] = seq
    if not ss or aligned.keys() != clean.keys():
        raise ValueError("Missing aligned recruits or consensus")
    stockholm(out / "alignments" / f"{name}.sto", {k: aligned[k] for k in keep}, ss)
    bits, _ = blast([r["seq"] for r in hits], cfg["cpu"])
    item["blastn_lt20_pair_fraction"] = float((upper(bits, list(range(len(hits)))) < 20).mean())
    return "RECRUITED"


def classify(rfam, fremin):
    if rfam:
        return "KNOWN_RFAM"
    return "KNOWN_FREMIN2023" if fremin else "NOVEL_CANDIDATE"


def run_rscape_both(item, out, cfg):
    name = item["id"]
    sto = out / "alignments" / f"{name}.sto"
    root = out / "rscape" / name
    opts = {"evalue": cfg["rscape_E"], "seed": cfg["seed"]}
    one = run_rscape(sto, root / "one", two_set=False, cacofold=True, **opts)
    two = run_rscape(sto, root / "two", two_set=True, cacofold=True, **opts)
    for key, res in [("one", one), ("two", two)]:
        (root / key / "stdout.txt").write_text(res.stdout)
    item.update(
        rscape_oneset_cov_pairs=one.given.observed_covarying,
        rscape_oneset_all_pairs=len(one.given.pairs),
        rscape_oneset_min_evalue=min((p.evalue for p in one.given.pairs), default=None),
        rscape_twoset_cov_pairs=two.given.observed_covarying,
        rscape_cacofold_cov_pairs=one.cacofold.observed_covarying,
        rscape_expected_cov=one.given.expected_covarying,
        rscape_expected_sd=one.given.expected_sd,
    )


def summarize_library_hits(rows, models, cutoff, scale=1.0):
    """Compute exact per-cluster library-Bonferroni E_lib = models * E_cluster."""
    elib_rows = []
    by_model = Counter()
    min_ev = None
    min_elib = None
    for r in rows:
        ev_cluster = r["evalue"] * scale
        elib = models * ev_cluster
        by_model[r["model"]] += 1
        if min_ev is None or ev_cluster < min_ev:
            min_ev = ev_cluster
        if min_elib is None or elib < min_elib:
            min_elib = elib
        if elib < cutoff:
            elib_rows.append(r)
    top_model = by_model.most_common(1)[0][0] if by_model else None
    return {
        "models": models,
        "hits": len(elib_rows),
        "raw_e001_hits": len(rows),
        "models_with_hits": len({r["model"] for r in elib_rows}),
        "targets_with_hits": len({r["target"] for r in elib_rows}),
        "top_model": top_model,
        "min_evalue": min_ev,
        "min_elib": min_elib,
    }


def validate(item, out, rfam, cfg):
    """Search all seeds and pre-filter recruits, including discarded near-duplicates."""
    name = item["id"]
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        fa = Path(tmp) / "all.fa"
        seqs = [(f"s{i}", r["seq"]) for i, r in enumerate(item["members"])] + [
            (r["key"], r["seq"]) for r in item["recruits"]
        ]
        m.fasta(fa, seqs)
        for source, db, count in [("rfam", rfam, 4336), ("fremin", m.FREMIN, 10006)]:
            tbl = out / "searches" / f"{name}.{source}.tbl"
            rows, info = m.search(db, fa, tbl, cfg["cpu"], cfg["cm_E"], count)
            summary = summarize_library_hits(rows, count, cfg["cm_E"], scale=1.0)
            summary["seconds"] = info["seconds"]
            summary["sequences_screened"] = len(seqs)
            item[source] = summary
        ga_tbl = out / "searches" / f"{name}.rfam_ga.tbl"
        ga_rows, ga_info = m.search(rfam, fa, ga_tbl, cfg["cpu"], None, 4336, extra_args=("--cut_ga",))
        item["rfam"]["ga_hits"] = len(ga_rows)
        item["rfam"]["ga_seconds"] = ga_info["seconds"]
    item["classification"] = classify(
        item["rfam"]["hits"] + item["rfam"]["ga_hits"], item["fremin"]["hits"]
    )
    run_rscape_both(item, out, cfg)


def validate_batched(recruited, out, rfam, cfg):
    """Single batched 14,342-CM Kill-Check #1 across all recruited clusters (~35x faster)."""
    if not recruited:
        return {"rfam_seconds": 0.0, "rfam_ga_seconds": 0.0, "fremin_seconds": 0.0, "batch_bp": 0}
    fa = out / "searches" / "all_recruited.fa"
    if fa.exists():
        fa.unlink()
    cluster_bp = {}
    cluster_nseq = {}
    records = []
    for item in recruited:
        cid = item["id"]
        seqs = [(f"{cid}::s{i}", r["seq"]) for i, r in enumerate(item["members"])] + [
            (f"{cid}::{r['key']}", r["seq"]) for r in item["recruits"]
        ]
        cluster_bp[cid] = sum(len(s) for _, s in seqs)
        cluster_nseq[cid] = len(seqs)
        records.extend(seqs)
    batch_bp = sum(cluster_bp.values())
    m.fasta(fa, records)

    rfam_tbl = out / "searches" / "all_recruited.rfam.tbl"
    rfam_ga_tbl = out / "searches" / "all_recruited.rfam_ga.tbl"
    fremin_tbl = out / "searches" / "all_recruited.fremin.tbl"
    for p_tbl in (rfam_tbl, rfam_ga_tbl, fremin_tbl):
        if p_tbl.exists():
            p_tbl.unlink()

    rfam_rows, rfam_info = m.search(rfam, fa, rfam_tbl, cfg["cpu"], cfg["cm_E"], 4336)
    rfam_ga_rows, rfam_ga_info = m.search(
        rfam, fa, rfam_ga_tbl, cfg["cpu"], None, 4336, extra_args=("--cut_ga",)
    )
    fremin_rows, fremin_info = m.search(m.FREMIN, fa, fremin_tbl, cfg["cpu"], cfg["cm_E"], 10006)

    def split_by_cluster(rows):
        grouped = defaultdict(list)
        for r in rows:
            cid = r["target"].split("::", 1)[0]
            grouped[cid].append(r)
        return grouped

    by_rfam = split_by_cluster(rfam_rows)
    by_rfam_ga = split_by_cluster(rfam_ga_rows)
    by_fremin = split_by_cluster(fremin_rows)

    for item in recruited:
        cid = item["id"]
        scale = cluster_bp[cid] / batch_bp if batch_bp > 0 else 1.0
        r_sum = summarize_library_hits(by_rfam[cid], 4336, cfg["cm_E"], scale=scale)
        r_sum["ga_hits"] = len(by_rfam_ga[cid])
        r_sum["ga_models"] = sorted({r["model"] for r in by_rfam_ga[cid]})
        r_sum["sequences_screened"] = cluster_nseq[cid]
        r_sum["batched"] = True
        f_sum = summarize_library_hits(by_fremin[cid], 10006, cfg["cm_E"], scale=scale)
        f_sum["sequences_screened"] = cluster_nseq[cid]
        f_sum["batched"] = True
        item["rfam"] = r_sum
        item["fremin"] = f_sum
        item["classification"] = classify(r_sum["hits"] + r_sum["ga_hits"], f_sum["hits"])
        item["rfam_ga_hits"] = r_sum["ga_hits"]
        item["rfam_elib_hits"] = r_sum["hits"]
        item["rfam_raw_e001_hits"] = r_sum["raw_e001_hits"]
        item["rfam_top_model"] = r_sum["top_model"]
        item["rfam_min_elib"] = r_sum["min_elib"]
        item["fremin_elib_hits"] = f_sum["hits"]
        item["fremin_raw_e001_hits"] = f_sum["raw_e001_hits"]
        item["fremin_top_model"] = f_sum["top_model"]
        item["fremin_min_elib"] = f_sum["min_elib"]
        checkpoint = out / "searches" / (cid + ".json")
        if checkpoint.exists():
            checkpoint.unlink()
        m.write_json(checkpoint, item)
    return {
        "rfam_seconds": rfam_info["seconds"],
        "rfam_ga_seconds": rfam_ga_info["seconds"],
        "fremin_seconds": fremin_info["seconds"],
        "batch_bp": batch_bp,
        "batch_sequences": len(records),
    }


SCREEN_DIRS = ("alignments", "cms", "rscape", "searches")


def control(out, cfg):
    """Independent native smoke test if no discovery cluster reaches the last two stages."""
    from Bio import AlignIO

    from virdec.tools import tools_dir

    root = out / "tool_check"
    root.mkdir()
    for sub in SCREEN_DIRS:
        (root / sub).mkdir()
    source = tools_dir() / "rscape/share/tutorial/RF00050.sto"
    alignment = AlignIO.read(source, "stockholm")
    seqs = {
        f"c{i}": str(r.seq).replace("-", "").upper().replace("U", "T")
        for i, r in enumerate(alignment[:30])
    }
    database = root / "tutorial.fa"
    m.fasta(database, seqs.items())
    item = {
        "id": "FMN_control",
        "source": str(source),
        "source_sha256": m.digest(source),
        "members": [{"seq": s} for s in list(seqs.values())[:14]],
        "scope": "Bundled tutorial only. Excluded from all viral cohort counts.",
    }
    item["status"] = recruit(item, root, cfg, seqs, defaultdict(list), database=database)
    if item["status"] != "RECRUITED":
        raise ValueError("FMN positive control failed recruitment")
    validate(item, root, m.full_rfam(), cfg)
    m.write_json(root / "control.json", item)
    with (root / "searches/FMN_control.rfam.tbl").open() as f:
        if not any(r["accession"] == "RF00050" for r in m.hits(f, cfg["cm_E"])):
            raise ValueError("FMN missing from Rfam positive-control results")


def screen(out, cfg, *, resume=False):
    start = time.monotonic()
    _, seqs, cds = m.inputs()
    items = json.loads((out / "selected.json").read_text())
    if (out / "screen.json").exists():
        raise FileExistsError("Screen already completed")
    for sub in SCREEN_DIRS:
        (out / sub).mkdir(exist_ok=resume)
    rfam = m.full_rfam()
    for i, item in enumerate(items):
        checkpoint = out / "searches" / (item["id"] + ".json")
        if resume and checkpoint.exists():
            saved = json.loads(checkpoint.read_text())
            if any(saved[k] != v for k, v in item.items()):
                raise ValueError(f"Different seed for {checkpoint}")
            item.update(saved)
            continue
        # Only publish complete cluster results. A failed tool cannot leave a
        # partial alignment or CM at the path of a finished search.
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            work = Path(tmp)
            for sub in SCREEN_DIRS:
                (work / sub).mkdir()
            item["status"] = recruit(item, work, cfg, seqs, cds)
            if item["status"] == "RECRUITED":
                run_rscape_both(item, work, cfg)
            for artifact in work.glob("*/*"):
                dest = out / artifact.relative_to(work)
                if dest.exists():
                    raise FileExistsError(dest)
                artifact.rename(dest)
        m.write_json(checkpoint, item)
        print(i + 1, len(items), item["id"], item["status"], flush=True)
    recruited = [r for r in items if r["status"] == "RECRUITED"]
    batch_stats = validate_batched(recruited, out, rfam, cfg)
    m.write_json(
        out / "screen.json",
        {
            "seconds": time.monotonic() - start,
            "counts": Counter(r["status"] for r in items),
            "tier1_records": len(seqs),
            "tier1_bp": sum(map(len, seqs.values())),
            "rfam_all_sha256": m.digest(rfam),
            "batched_library_screen": batch_stats,
        },
    )


def family_catalog(items, threshold):
    """Join clusters sharing reciprocal half-locus overlaps on half the smaller NR set.

    Count a genome once even for opposite-strand models of the same locus.
    Prefer known annotations conservatively, then depth, without selecting on covariation.
    """
    loci = []
    for item in items:
        keys = set(item["nr98"])
        loci.append({r["target"]: r for r in item["recruits"] if r["key"] in keys})
        if not keys or len(loci[-1]) != len(keys):
            raise ValueError("Invalid NR98 loci")

    def related(a, b):
        shared = 0
        for target in a.keys() & b.keys():
            x, y = a[target], b[target]
            overlap = min(x["end"], y["end"]) - max(x["start"], y["start"])
            if overlap >= threshold * max(x["end"] - x["start"], y["end"] - y["start"]):
                shared += 1
        return shared >= threshold * min(len(a), len(b))

    edges = ((i, j) for i, j in combinations(range(len(items)), 2) if related(loci[i], loci[j]))
    groups = defaultdict(list)
    for label, item in zip(components(len(items), edges), items, strict=True):
        groups[label].append(item)
    priority = {"KNOWN_RFAM": 0, "KNOWN_FREMIN2023": 1, "NOVEL_CANDIDATE": 2}
    catalog = []
    for group in groups.values():
        representative = min(
            group,
            key=lambda r: (priority[r["classification"]], -r["n_seqs_nr98"], -r["score"], r["id"]),
        )
        catalog.append(dict(representative, cluster_ids=sorted(r["id"] for r in group)))
    return sorted(catalog, key=lambda r: (-r["score"], r["id"]))


CATALOG_FIELDS = [
    "id",
    "cohort",
    "method",
    "classification",
    "cluster_ids",
    "n_seed",
    "consensus_pairs",
    "n_seqs_nr98",
    "n_unique_genomes",
    "n_strict",
    "avg_pid",
    "blastn_lt20_pair_fraction",
    "in_orf_fraction",
    "grammar_cohesion_score",
    "mean_mfe_zscore",
    "seed_blastn_lt20_pair_fraction",
    "seed_in_orf_fraction",
    "rscape_oneset_cov_pairs",
    "rscape_oneset_all_pairs",
    "rscape_oneset_min_evalue",
    "rscape_twoset_cov_pairs",
    "rscape_cacofold_cov_pairs",
    "rscape_expected_cov",
    "rscape_expected_sd",
    "rfam_ga_hits",
    "rfam_elib_hits",
    "rfam_raw_e001_hits",
    "rfam_top_model",
    "rfam_min_elib",
    "fremin_elib_hits",
    "fremin_raw_e001_hits",
    "fremin_top_model",
    "fremin_min_elib",
]


def report(out, cfg):
    def load(filename):
        return json.loads((out / filename).read_text())

    metrics = {stage: load(stage + ".json") for stage in ("mask", "scan", "cluster", "screen")}
    selected = load("selected.json")
    items = [load(f"searches/{r['id']}.json") for r in selected]
    if (
        len({r["id"] for r in items}) != len(items)
        or Counter(r["status"] for r in items) != metrics["screen"]["counts"]
        or len(items) != sum(v["built"] for v in metrics["cluster"]["counts"].values())
    ):
        raise ValueError("Incomplete cluster screen")
    recruited = [r for r in items if r["status"] == "RECRUITED"]
    for r in recruited:
        for db, expected in (("rfam", 4336), ("fremin", 10006)):
            if r[db]["models"] != expected or r[db]["sequences_screened"] != len(
                r["members"]
            ) + len(r["recruits"]):
                raise ValueError("Incomplete full-library screen")
        rfam_pos = r["rfam"]["hits"] + r["rfam"].get("ga_hits", 0)
        if r["classification"] != classify(rfam_pos, r["fremin"]["hits"]):
            raise ValueError("Wrong classification")
    catalog = family_catalog(recruited, cfg["family_overlap"])
    m.write_json(out / "candidate_catalog.json", catalog)
    m.table(
        out / "candidate_catalog.tsv",
        (
            {k: (",".join(row[k]) if k == "cluster_ids" else row[k]) for k in CATALOG_FIELDS}
            for row in catalog
        ),
        CATALOG_FIELDS,
    )
    m.table(
        out / "cluster_disposition.tsv",
        (
            {
                "id": r["id"],
                "cohort": r["cohort"],
                "method": r["method"],
                "status": r["status"],
                "consensus_pairs": r["consensus_pairs"],
                "n_seqs_nr98": r.get("n_seqs_nr98"),
                "classification": r.get("classification"),
                "representative": next(
                    (x["id"] for x in catalog if r["id"] in x["cluster_ids"]), None
                ),
            }
            for r in items
        ),
        [
            "id",
            "cohort",
            "method",
            "status",
            "consensus_pairs",
            "n_seqs_nr98",
            "classification",
            "representative",
        ],
    )
    metrics.update(
        clusters=len(items),
        recruited=len(recruited),
        families=len(catalog),
        full_screens=len(recruited),
        rscape_runs=2 * len(recruited),
        classifications={
            k: sum(r["classification"] == k for r in catalog)
            for k in ["KNOWN_RFAM", "KNOWN_FREMIN2023", "NOVEL_CANDIDATE"]
        },
        by_cohort={
            g: dict(Counter(r["status"] for r in items if r["cohort"] == g)) for g in m.COHORTS
        },
        novel_with_oneset_support=sum(
            r["classification"] == "NOVEL_CANDIDATE" and r["rscape_oneset_cov_pairs"] > 0
            for r in catalog
        ),
    )
    with (out.parent / "notes.md").open("x") as f:
        print("# H2 comparative annotation\n", file=f)
        if (out / "tool_check/control.json").is_file():
            print(
                "The separate FMN tutorial tool check is excluded from all cohort counts.\n", file=f
            )
        print(
            "| Cohort | Records | bp | Folded | Grammar pass | Loci | NR95 | Clusters | Recruited |",
            file=f,
        )
        print("|---|---:|---:|---:|---:|---:|---:|---:|---:|", file=f)
        for g in m.COHORTS:
            a = metrics["mask"]["cohorts"][g]
            b = metrics["scan"]["counts"][g]
            c = metrics["cluster"]["counts"][g]
            print(
                f"| {g} | {a['records']} | {a['bp']} | {b.get('folded', 0)} | "
                f"{b.get('grammar_pass', 0)} | {c['loci']} | {c.get('nr95', 0)} | {c['built']} | "
                f"{metrics['by_cohort'][g].get('RECRUITED', 0)} |",
                file=f,
            )
        print(
            f"\n{len(recruited)} clusters qualified for both full libraries and both R-scape modes. "
            f"After merging overlapping families, {len(catalog)} remain, including "
            f"{metrics['classifications']['NOVEL_CANDIDATE']} without a known-family hit.\n",
            file=f,
        )
        print(
            """These results are exploratory. Novel candidates still need independent null controls,
multiple-testing correction, repeat and literature audits. No H2 discovery is claimed.

- Coordinates are zero-based and half-open. Records count accessions, including segments.
  Windows follow the deposited strand. CM searches cover both orientations.
  Any CDS overlap counts as in-ORF. Positive controls are initial database matches.
- Filter on MFE and paired fraction, both nested shuffle z-scores, then positive savings
  for both grammar scores. Retain the most negative z30 per connected overlap.
  NR95 joins full-window edit or BLAST identity at least 95% on either strand.
- Average linkage uses the 10th percentile of pairwise distances within each cohort.
  Structure combines VirDec-Struct with covariation-token NCD (75/25) without BLAST.
  Assisted combines log1p BLAST with VirDec-Struct (60/40). Missing BLAST hits score zero.
  Seed cohesion and mean z refer to input windows. PID and fractions are on a 0–1 scale.
  Pair tables use seed order in ranked JSON. Matrix hashes cover contiguous row-major
  arrays ordered by NR95 indices into each cohort sorted by sequence, accession and start.
- Infernal refines the seed alignment by EM. The best clean recruit per accession
  enters NR98. All raw recruits and seeds enter each qualifying cluster's library searches.
  A known Rfam match takes priority. E-values use the reported cmsearch table precision.
- Family components require at least 50% reciprocal interval overlap on at least half
  of the smaller NR98 genome set. Prefer known classifications, then larger NR98 sets.
  All cluster dispositions and individual search records are retained.
- One-set and two-set counts refer to the supplied structure. One-set all-pairs and
  minimum E include off-structure significant pairs. Missing minimum means no reported pair.
  Two-set results are exploratory because the structure was inferred from sequence data.
  The 10/30 shuffle screen does not replace Phase 4 controls.
""",
            file=f,
        )
    m.write_json(
        out / "checksums.json",
        {str(p.relative_to(out)): m.digest(p) for p in sorted(out.rglob("*")) if p.is_file()},
    )
    m.write_json(out.parent / "metrics.json", metrics)
    print(metrics, flush=True)


def verify_scan(out, cfg):
    """Reconcile both masks and every scored window before accepting a checkpoint."""
    groups, seqs, cds = m.inputs()
    known = defaultdict(list)
    mask = json.loads((out / "mask.json").read_text())
    scan_stats = json.loads((out / "scan.json").read_text())["counts"]
    controls = []
    for source, n in (("rfam", 281), ("fremin", 1511)):
        lines = (out / f"{source}.tbl").read_text().splitlines()
        raw = list(m.hits(lines, cfg["cm_E"]))
        info = mask["searches"][source]
        if lines[-1].strip() != "# [ok]" or (len(raw), n) != (info["hits"], info["models"]):
            raise ValueError("Initial search mismatch")
        for r in raw:
            known[r["target"]].append((r["start"], r["end"]))
            controls.append(dict(source=source, cohort=groups[r["target"]], **r))
    with (out / "positive_controls_recovered.tsv").open() as f:
        if list(csv.DictReader(f, delimiter="\t")) != [
            {k: str(v) for k, v in r.items()} for r in controls
        ]:
            raise ValueError("Positive control table mismatch")

    stats = {g: Counter() for g in m.COHORTS}
    expected = (
        (g, k, i, region, seq)
        for k, g in sorted(groups.items())
        for i, region, seq in m.windows(seqs[k], cds[k], known[k], cfg, stats[g])
    )
    survivors = []
    with gzip.open(out / "triage.tsv.gz", "rt") as f:
        observed = csv.DictReader(f, delimiter="\t")
        for (g, k, i, region, seq), r in zip(expected, observed, strict=True):
            for key in ("start", "end"):
                r[key] = int(r[key])
            if (r["cohort"], r["target"], r["start"], r["end"], r["region"]) != (
                g,
                k,
                i,
                i + len(seq),
                region,
            ):
                raise ValueError("Unexpected window coverage")
            stats[g]["folded"] += 1
            stats[g]["thermo_pass"] += bool(r["z10"])
            stats[g]["z10_pass"] += bool(r["z30"])
            if r["tree_repair_bits_per_node"]:
                stats[g]["z30_pass"] += 1
                for key in (
                    "mfe",
                    "paired",
                    "z10",
                    "z30",
                    "tree_repair_bits_per_node",
                    "str_covar_compression_gain",
                ):
                    r[key] = float(r[key])
                if (
                    r["tree_repair_bits_per_node"] > cfg["min_tree_savings_exclusive"]
                    and r["str_covar_compression_gain"] > cfg["min_string_gain_exclusive"]
                ):
                    survivors.append(dict(r, seq=seq))
                    stats[g]["grammar_pass"] += 1
    loci = list(merge_windows(survivors))
    for row in loci:
        stats[row["cohort"]]["loci"] += 1
    if stats != scan_stats or loci != json.loads((out / "loci.json").read_text()):
        raise ValueError("Scan counts or retained loci differ from triage")
    return seqs


def verify(out, cfg):
    """Audit a completed run without re-running or writing any stage."""

    def load(name):
        return json.loads((out / name).read_text())

    digests = load("checksums.json")
    actual = {
        str(p.relative_to(out)): m.digest(p)
        for p in out.rglob("*")
        if p.is_file() and p != out / "checksums.json"
    }
    if actual != digests:
        raise ValueError("Output inventory or checksum mismatch")
    metrics = load("../metrics.json")
    for stage in ("mask", "scan", "cluster", "screen"):
        if metrics[stage] != load(stage + ".json"):
            raise ValueError(f"Metrics differ from {stage} outputs")
    seqs = verify_scan(out, cfg)
    selected = load("selected.json")
    status = Counter()
    passed = set()
    for seed in selected:
        name = seed["id"]
        r = load(f"searches/{name}.json")
        if (
            any(r[key] != value for key, value in seed.items())
            or len({x["target"] for x in r["members"]}) < cfg["min_cluster"]
        ):
            raise ValueError(f"Seed mismatch for {name}")
        status[r["status"]] += 1
        if r["status"] == "LOW_CONSENSUS":
            if r["consensus_pairs"] >= cfg["min_consensus_pairs"]:
                raise ValueError(name)
            continue
        with (out / "searches" / f"{name}.tbl").open() as f:
            rows = list(m.hits(f, cfg["recruit_E"]))
        if (
            len(rows) != len(r["recruits"])
            or any(oriented_sequence(seqs[x["target"]], x) != x["seq"] for x in r["recruits"])
            or not (out / "cms" / f"{name}.cm").is_file()
            or not (out / "alignments" / f"{name}.refined.sto").is_file()
        ):
            raise ValueError(f"Recruitment mismatch for {name}")
        eligible = r["n_seqs_nr98"] >= cfg["min_nr98"] and r["n_strict"] >= cfg["min_strict"]
        if eligible != (r["status"] == "RECRUITED"):
            raise ValueError(f"Depth gate mismatch for {name}")
        if not eligible:
            continue
        passed.add(name)
        for source, n in (("rfam", 4336), ("fremin", 10006)):
            if r[source].get("batched"):
                if not (out / "searches" / f"all_recruited.{source}.tbl").is_file():
                    raise ValueError(f"Missing batched {source} table")
            else:
                with (out / "searches" / f"{name}.{source}.tbl").open() as f:
                    count = sum(1 for _ in m.hits(f, cfg["cm_E"]))
                if r[source].get("raw_e001_hits", r[source]["hits"]) != count:
                    raise ValueError(f"Full search mismatch for {name}")
            if (
                r[source]["models"] != n
                or r[source]["sequences_screened"] != len(seed["members"]) + len(rows)
            ):
                raise ValueError(f"Full search mismatch for {name}")
        for mode in ("one", "two"):
            for suffix in ("power", "cov", "cacofold.power", "cacofold.sto"):
                if not (out / "rscape" / name / mode / f"rscape.{suffix}").is_file():
                    raise ValueError(f"Missing R-scape output for {name}")
    catalog = load("candidate_catalog.json")
    with (out / "candidate_catalog.tsv").open() as f:
        ids = [r["id"] for r in csv.DictReader(f, delimiter="\t")]
    if (
        ids != [r["id"] for r in catalog]
        or len(ids) != metrics["families"]
        or Counter(k for row in catalog for k in row["cluster_ids"]) != Counter(passed)
        or status != metrics["screen"]["counts"]
        or len(passed) != metrics["recruited"]
    ):
        raise ValueError("Candidate disposition mismatch")
    print(f"Verified {len(digests)} files, {len(selected)} clusters and {len(ids)} families.")
