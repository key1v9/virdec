"""Reconcile the frozen H2 evidence. Never run discovery or modify an existing run."""

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import RNA

from virdec.discover.masking import INDEX, cohort
from virdec.grammars.repair import induce_repair_grammar
from virdec.grammars.tree_repair import expand_tree, induce_tree_repair, rna_tree_to_ordered
from virdec.representations.tokens import structural_tokens
from virdec.representations.tree import build_rna_tree

ROOT = Path(__file__).resolve().parents[1]
H2 = ROOT / "experiments/20261226-h2-discover-candidates"
V2 = ROOT / "experiments/20261226-h2-catalog-v2"
LIBRARIES = {"rfam": 4336, "fremin": 10006}
CUTOFF = 0.01
ARCHIVE = "h2_evidence.zip"
PINS = {
    "command.txt": "39c3af2fe476515cf4b19877481a411e19dafc3e22343df76fe9151f45a83053",
    "config.json": "afff777ce1bccd5707a435ecb77d201f01afc1bc3d736db5dbd766e49c73cf59",
    "metrics.json": "840ed066dcd25e32cc751836951e6b44b8163026bb4118eaa9d3ca6653168674",
    "outputs/checksums.json": "2abc11d0ad1a45508832d0bf42b1af8cc1fbe08da6c0d01c536c1651a28a4a2e",
}
BATCH = ("rfam", "rfam_ga", "fremin")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def checked(data, digest, name):
    if sha(data) != digest:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return data


def write_json(path, value):
    path.write_text(json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n")


def write_tsv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ",".join(v) if isinstance(v, list) else v for k, v in row.items()})


def evidence(path, manifest):
    """Bootstrap once from ignored H2 files. Subsequent replays need only git inputs."""
    if (V2 / "outputs" / ARCHIVE).exists():
        path.write_bytes((V2 / "outputs" / ARCHIVE).read_bytes())
    else:
        searches = H2 / "outputs/searches"
        inputs = [
            searches / "A131.json",
            *searches.glob("*.*.tbl"),
            *(H2 / "source").rglob("*.py"),
            *(H2 / "source").rglob("*.json"),
        ]
        with ZipFile(path, "x") as z:
            for f in sorted(inputs):
                z.writestr(
                    ZipInfo(str(f.relative_to(H2))), f.read_bytes(), compress_type=ZIP_DEFLATED
                )
    checked(
        path.read_bytes(),
        "f5c397189c2d0e89cbdf364192432c8e073909972e54cd957e162a070097184d",
        ARCHIVE,
    )
    with ZipFile(path) as z:
        files = {key: z.read(key) for key in z.namelist()}
    for key, data in files.items():
        if key.startswith("outputs/"):
            checked(data, manifest[key.removeprefix("outputs/")], key)
    stages = ["mask", "scan", "cluster", "screen", "screen-1", "screen-2", "control", "report"]
    history = (H2 / "command.txt").read_text().split("# HEAD ")[1:]
    for stage, block in zip(stages, history, strict=True):
        for digest, name in re.findall(r"^# ([a-f0-9]{64}) (.+)$", block, re.MULTILINE):
            key = f"source/{stage}/{Path(name).name}"
            checked(files[key], digest, key)
    return {Path(k).name: v.decode() for k, v in files.items() if k.startswith("outputs/")}


def lines(data):
    for line in data.splitlines():
        if line.strip() and not line.startswith(("#", "no significant pairs")):
            yield line.split()


def batch_rows(items, searches, fasta_sha):
    targets = {}
    lengths = Counter()
    for cid, item in sorted(items.items()):
        rows = [(f"s{i}", r) for i, r in enumerate(item["members"])]
        rows.extend((r["key"], r) for r in item["recruits"])
        for key, locus in rows:
            targets[f"{cid}::{key}"] = locus
            lengths[cid] += len(locus["seq"])
    fasta = "".join(f">{key}\n{row['seq']}\n" for key, row in targets.items())
    checked(fasta.encode(), fasta_sha, "all_recruited.fa")
    total = sum(lengths.values())
    if (len(targets), total) != (1813, 231408):
        raise ValueError("Unexpected batch search space")
    hits = []
    for library in BATCH:
        table = searches[f"all_recruited.{library}.tbl"]
        if not table.rstrip().endswith("# [ok]"):
            raise ValueError(f"Incomplete {library} search")
        for f in lines(table):
            cid, key = f[0].split("::")
            locus = targets[f[0]]
            elib = float(f[15]) * (lengths[cid] / total) * LIBRARIES[library.removesuffix("_ga")]
            hits.append(
                dict(
                    library=library,
                    cluster_id=cid,
                    label=f[0],
                    accession=f[1],
                    model=f[2],
                    model_accession=f[3],
                    mdl=f[4],
                    mdl_from=f[5],
                    mdl_to=f[6],
                    seq_from=f[7],
                    seq_to=f[8],
                    strand=f[9],
                    trunc=f[10],
                    **{"pass": f[11]},
                    gc=f[12],
                    bias=f[13],
                    score=f[14],
                    e_batch=f[15],
                    inc=f[16],
                    description=" ".join(f[17:]),
                    target=locus["target"],
                    nr98=key in items[cid]["nr98"],
                    cluster_bp=lengths[cid],
                    e_lib=elib,
                )
            )
    return hits


def screen(hits):
    result = {"rfam_ga_hits": sum(h["library"] == "rfam_ga" for h in hits)}
    for lib in LIBRARIES:
        rows = [h for h in hits if h["library"] == lib]
        count = sum(float(h["e_batch"]) < CUTOFF for h in rows)
        result[f"strict_raw_{lib}_e001_hits"] = count
        result[f"passes_strict_raw_{lib}_e001"] = count == 0
        result[f"{lib}_elib_hits"] = sum(h["e_lib"] < CUTOFF for h in rows)
        freq = Counter(h["model"] for h in rows)
        modal = min(freq, key=lambda m: (-freq[m], m), default=None)
        best = min(
            rows, key=lambda h: (h["e_lib"], h["model"], h["label"], h["strand"]), default={}
        )
        result.update(
            {
                f"{lib}_modal_model": modal,
                f"{lib}_modal_hits": freq[modal],
                f"{lib}_modal_min_elib": min(
                    (h["e_lib"] for h in rows if h["model"] == modal), default=None
                ),
                f"{lib}_min_elib_model": best.get("model"),
                f"{lib}_min_elib_strand": best.get("strand"),
                f"{lib}_min_elib": best.get("e_lib"),
                f"{lib}_min_elib_label": best.get("label"),
                f"{lib}_raw_accessions": len({h["target"] for h in rows}),
            }
        )
    result["passes_elib_and_ga"] = not any(
        result[k] for k in ("rfam_ga_hits", "rfam_elib_hits", "fremin_elib_hits")
    )
    return result


def masks(read):
    by_target = defaultdict(list)
    for lib in LIBRARIES:
        for f in lines(read(f"{lib}.tbl")):
            a, b = sorted(map(int, f[7:9]))
            by_target[f[0]].append(
                {
                    "library": lib,
                    "model": f[2],
                    "mask_start": a - 1,
                    "mask_end": b,
                    "mask_strand": f[9],
                    "evalue": f[15],
                    "boundary": float(f[15]) == CUTOFF,
                }
            )
    return by_target


def overlap_rows(item, family, by_target, covered):
    hits, uncovered = [], []
    for r in item["recruits"]:
        common = {
            "id": family,
            "cluster_id": item["id"],
            "key": r["key"],
            "nr98": r["key"] in item["nr98"],
            "target": r["target"],
            "start": r["start"],
            "end": r["end"],
            "strand": r["strand"],
        }
        if r["target"] not in covered:
            uncovered.append(r["target"])
        for mask in by_target[r["target"]]:
            shared = min(r["end"], mask["mask_end"]) - max(r["start"], mask["mask_start"])
            if shared > 0:
                hits.append(dict(**common, **mask, overlap_nt=shared))
    counts = {}
    for lib in LIBRARIES:
        rows = [h for h in hits if h["library"] == lib]
        for group in ("raw", "nr98"):
            chosen = [h for h in rows if group == "raw" or h["nr98"]]
            counts[f"stage1_{lib}_{group}_overlaps"] = len({h["key"] for h in chosen})
            counts[f"stage1_{lib}_{group}_intersections"] = len(chosen)
    counts["stage1_overlap_models"] = sorted({h["model"] for h in hits})
    counts["stage1_uncovered_accessions"] = sorted(set(uncovered))
    counts["nr98_seed_reuse"] = sum(
        r["key"] in item["nr98"]
        and any(
            s["target"] == r["target"] and s["start"] < r["end"] and s["end"] > r["start"]
            for s in item["members"]
        )
        for r in item["recruits"]
    )
    return counts, hits


def significant_pairs(read, cid):
    base = f"rscape/{cid}/one/rscape."
    cov = list(lines(read(base + "cov")))
    power = read(base + "power")
    caco = list(lines(read(base + "cacofold.cov")))
    supplied = [r[1:] for r in lines(power) if r[0] == "*"]
    if supplied != [r[1:3] + r[-5:] for r in cov if r[0] == "*"]:
        raise ValueError(f"{cid} supplied pairs disagree with power file")
    if [r[1:] for r in caco] != cov:
        raise ValueError(f"{cid} CaCoFold pair mismatch")
    pairs = []
    for r, c in zip(cov, caco, strict=True):
        left, right, score, e, p, subs, powr, eff, pct, can = r[-10:]
        d = abs(int(right) - int(left))
        pairs.append(
            dict(
                id=cid,
                left=int(left),
                right=int(right),
                d=d,
                in_supplied=r[0] == "*",
                in_cacofold=c[0] == "*",
                **{"E-value": float(e)},
                substitutions=int(subs),
                power=float(powr),
                canonical_pct=float(can),
                suspect_sl_flag=d <= 3 or float(can) < 50,
                score=score,
                pvalue=p,
                nseff=eff,
                nseff_pct=pct.strip("()%"),
            )
        )
    expected = next(l.split() for l in power.splitlines() if "BPAIRS expected to covary" in l)
    info = {"rscape_expected_cov": float(expected[-3]), "rscape_expected_sd": float(expected[-1])}
    for prefix, given in (("supplied", True), ("offstruct", False)):
        rows = [r for r in pairs if r["in_supplied"] == given]
        info[f"rscape_{prefix}_cov_pairs"] = len(rows)
        info[f"rscape_{prefix}_min_evalue"] = min((r["E-value"] for r in rows), default=None)
        if given:
            info["rscape_supplied_canonical_min_pct"] = min(
                (r["canonical_pct"] for r in rows), default=None
            )
        else:
            info["rscape_offstruct_suspect_sl_pairs"] = sum(r["suspect_sl_flag"] for r in rows)
    return info, pairs


def tree_rules(trees):
    grammar = induce_tree_repair(trees)

    def apply(sym, args):
        if sym < grammar.n_terminals:
            label, mask = grammar.terminal_symbols[sym]
            name = f"{label}@{mask}"
        else:
            name = f"T{sym}"
        return name + "(" + ",".join(args) + ")" if args else name

    rules = []
    for rule in grammar.rules:
        args = [f"x{i}" for i in range(rule.rank)]
        i = rule.child_slot
        stop = i + grammar.symbol_ranks[rule.child_sym]
        child = apply(rule.child_sym, args[i:stop])
        right = apply(rule.parent_sym, args[:i] + [child] + args[stop:])
        rules.append(
            {
                "rule": f"T{rule.sym}",
                "production": f"{apply(rule.sym, args)} -> {right}",
                "expanded": grammar.expand_rule_pattern(rule.sym).to_bracket_string(),
                "expanded_length": rule.expanded_nodes,
                "depth": rule.depth,
                "mdl_bits_saved": round(rule.mdl_savings, 8),
            }
        )
    counts = []
    for i, tree in enumerate(trees):
        if expand_tree(grammar, i) != tree:
            raise ValueError("TreeRePair failed to expand")
        counts.append({f"T{k}": v for k, v in grammar.tree_rule_activations(i).items()})
    return rules, counts


def string_rules(streams):
    # Ordinary Re-Pair permits costly intermediate steps. Keep their signed KT deltas.
    grammar = induce_repair_grammar(streams, use_mdl=False)
    if grammar.decompress() != streams:
        raise ValueError("Re-Pair failed to expand")

    def symbol(i):
        return grammar.vocab[i] if i < grammar.vocab_size else f"R{i}"

    rules = []
    for k, rule in grammar.rules.items():
        rules.append(
            {
                "rule": symbol(k),
                "production": f"{symbol(k)} -> {' '.join(map(symbol, rule.rhs))}",
                "expanded": " ".join(grammar.expanded_str_tokens(k)),
                "expanded_length": rule.expanded_len,
                "depth": rule.depth,
                "mdl_bits_saved": round(rule.mdl_bits_saved, 8),
            }
        )
    counts = []
    for row in grammar.compressed_sequences:
        usage = Counter()
        for k in row:
            if k in grammar.rules:
                usage[symbol(k)] += 1
                for sub, n in grammar.rules[k].descendant_counts:
                    usage[symbol(sub)] += n
        counts.append(dict(usage))
    return rules, counts


def grammar_scope(scope, docs, summary):
    keys = sorted(docs)
    loci = {k: dict(docs[k][0]) for k in keys}
    result = {"loci": loci}
    for name, build, idx in (
        ("tree_repair", tree_rules, 1),
        ("structural_repair", string_rules, 2),
    ):
        rules, counts = build([docs[k][idx] for k in keys])
        df = Counter()
        for key, usage in zip(keys, counts, strict=True):
            loci[key][name] = usage
            df.update(usage.keys())
        for rule in rules:
            rule["document_frequency"] = df[rule["rule"]]
        rules.sort(key=lambda r: (-r["document_frequency"], -r["mdl_bits_saved"], r["rule"]))
        result[name] = rules
        for rank, rule in enumerate((r for r in rules if r["document_frequency"] >= 2), 1):
            if rank > 10:
                break
            rid = rule["rule"]
            summary.append(
                dict(
                    id=scope,
                    grammar=name,
                    rank=rank,
                    documents=len(keys),
                    **rule,
                    locus_counts=[
                        f"{k}={loci[k][name][rid]}" for k in keys if rid in loci[k][name]
                    ],
                )
            )
    return result


def grammars(catalog, out):
    corpus, families, summary = {}, {}, []
    for item in catalog:
        cid = item["id"]
        docs = {}
        recruits = {r["key"]: r for r in item["recruits"]}
        for key in item["nr98"]:
            r = recruits[key]
            db, energy = RNA.fold_compound(r["seq"].upper().replace("T", "U")).mfe()
            locus = {k: r[k] for k in ("target", "start", "end", "strand")}
            locus.update(mfe=round(energy, 3), structure=db)
            docs[f"{cid}::{key}"] = (
                locus,
                rna_tree_to_ordered(build_rna_tree(db)),
                structural_tokens(db),
            )
        families[cid] = grammar_scope(cid, docs, summary)
        corpus.update(docs)
    pooled = grammar_scope("corpus", corpus, summary)
    write_json(out / "grammar_rules_catalog.json", {"families": families, "corpus": pooled})
    write_tsv(out / "grammar_rules_summary.tsv", summary)
    return {
        name: {
            "family_rules": sum(len(x[name]) for x in families.values()),
            "corpus_rules": len(pooled[name]),
        }
        for name in ("tree_repair", "structural_repair")
    }


def build(run):
    for name, digest in PINS.items():
        checked((H2 / name).read_bytes(), digest, name)
    manifest = json.loads((H2 / "outputs/checksums.json").read_text())

    def read(name):
        return checked((H2 / "outputs" / name).read_bytes(), manifest[name], name).decode()

    out = run / "outputs"
    out.mkdir(parents=True)
    searches = evidence(out / ARCHIVE, manifest)
    catalog = json.loads(read("candidate_catalog.json"))
    items = {x["id"]: x for x in catalog}
    items["A131"] = json.loads(searches["A131.json"])
    if sorted(items) != sorted(c for x in catalog for c in x["cluster_ids"]):
        raise ValueError("Incomplete component membership")
    batch = batch_rows(items, searches, manifest["searches/all_recruited.fa"])
    write_tsv(out / "batched_cmsearch_hits.tsv", batch)
    by_target = masks(read)
    index_sha = json.loads((H2 / "config.json").read_text())["inputs"][str(INDEX.relative_to(ROOT))]
    checked(INDEX.read_bytes(), index_sha, INDEX)
    with gzip.open(INDEX, "rt") as stream:
        covered = {r["accession"] for r in csv.DictReader(stream, delimiter="\t") if cohort(r)}
    if len(covered) != 1745:
        raise ValueError("Changed Stage 1 coverage")

    families, clusters, overlaps, pairs = [], [], [], []
    for x in catalog:
        cid = x["id"]
        component = [h for h in batch if h["cluster_id"] in x["cluster_ids"]]
        if cid not in x["cluster_ids"]:
            raise ValueError(f"Missing representative {cid}")
        for member in x["cluster_ids"]:
            item = items[member]
            stats = screen([h for h in component if h["cluster_id"] == member])
            counts, rows = overlap_rows(item, cid, by_target, covered)
            overlaps.extend(rows)
            cluster = dict(id=cid, cluster_id=member, **stats, **counts)
            for lib in LIBRARIES:
                standalone = searches.get(f"{member}.{lib}.tbl")
                cluster[f"{lib}_standalone_raw_hits"] = (
                    sum(float(f[15]) < CUTOFF for f in lines(standalone)) if standalone else None
                )
            cluster["n_seqs_nr98"] = len(item["nr98"])
            clusters.append(cluster)
            if member == cid:
                rep = {**stats, **counts}
        pooled = screen(component)
        for lib in LIBRARIES:
            pooled[f"{lib}_raw_e001_hits"] = pooled.pop(f"strict_raw_{lib}_e001_hits")
        aggregate = {f"component_{k}": v for k, v in pooled.items()}
        read(f"alignments/{cid}.sto")  # Verify the referenced alignment against H2.
        pair_stats, details = significant_pairs(read, cid)
        pairs.extend(details)
        fields = (
            "id",
            "cluster_ids",
            "cohort",
            "method",
            "n_seed",
            "n_seqs_nr98",
            "n_unique_genomes",
            "avg_pid",
            "in_orf_fraction",
            "blastn_lt20_pair_fraction",
            "grammar_cohesion_score",
            "mean_mfe_zscore",
            "score",
        )
        families.append(
            dict(
                **{k: x[k] for k in fields},
                historical_classification=x["classification"],
                alignment=f"{H2.name}/outputs/alignments/{cid}.sto",
                n_raw_recruits=len(x["recruits"]),
                **rep,
                **aggregate,
                **pair_stats,
            )
        )
    write_tsv(out / "cluster_evidence.tsv", clusters)
    write_tsv(out / "stage1_recruit_overlaps.tsv", overlaps)
    write_tsv(out / "rscape_significant_pairs.tsv", pairs)
    write_json(out / "candidate_catalog_v2.json", families)
    write_tsv(out / "candidate_catalog_v2.tsv", families)
    rules = grammars(catalog, out)
    adjusted = [r for r in families if r["component_passes_elib_and_ga"]]
    metrics = {
        "families": len(families),
        "clusters": len(clusters),
        "nr98_documents": sum(x["n_seqs_nr98"] for x in families),
        "batch_hits": {k: sum(h["library"] == k for h in batch) for k in BATCH},
        "stage1_boundary_rows": sum(m["boundary"] for rows in by_target.values() for m in rows),
        "stage1_intersections": len(overlaps),
        "significant_pairs": len(pairs),
        "supplied_pairs": sum(r["in_supplied"] for r in pairs),
        "passes_elib_and_ga": [r["id"] for r in adjusted],
        "also_strict_raw_rfam_negative": [
            r["id"] for r in adjusted if r["component_passes_strict_raw_rfam_e001"]
        ],
        "with_supplied_support": [r["id"] for r in adjusted if r["rscape_supplied_cov_pairs"]],
        "grammar": rules,
    }
    write_json(run / "metrics.json", metrics)
    write_json(
        run / "config.json",
        {
            "source": H2.name,
            "source_sha256": PINS,
            "index_sha256": index_sha,
            "base_commit": "da4f862f4198101bc506473012bcbb515f6a9c51",
            "builder_sha256": sha(Path(__file__).read_bytes()),
            "seed": 42,
            "stochastic_operations": False,
            "models": LIBRARIES,
            "threshold_exclusive": CUTOFF,
            "viennarna": RNA.__version__,
            "temperature_c": 37,
            "tree_view": "topo",
            "structural_tokens": "split_helices",
            "repair_use_mdl": False,
            "minimum_frequency": 2,
        },
    )
    (run / "command.txt").write_text("uv run python scripts/build_catalog_v2.py\n")
    (run / "notes.md").write_text(NOTES)
    write_json(out / "checksums.json", {p.name: sha(p.read_bytes()) for p in sorted(out.iterdir())})
    return metrics


NOTES = """# H2 catalog v2

Read alongside ADR-0004. All classifications from v1 are historical. No novelty or phase
advancement follows from these screens. No Phase 4 nulls were run. The command builds once
and then verifies a temporary rebuild byte for byte. The seed is inherited and unused.

## Evidence

Unprefixed columns describe the representative, including its one-set R-scape alignment.
Component fields pool all batch rows, preserving each cluster's own E scaling. See
`cluster_evidence.tsv` for individual decisions, standalone diagnostics and coverage.
Strict raw counts use printed batch E < 0.01 on 231,408 nt. E_lib uses printed E times
cluster nt / 231,408 times model count. GA is a separate Rfam search. The modal model
uses descending row count then lexical name. Minimum ties use model, label, strand.
Strands in the batch are relative to the submitted sequence. Counts can reuse accessions.
The archive preserves H2 source snapshots and stage metadata, A131 and the original
standalone and batch tables. Recover representative sequences and seed scores by ID
from the pinned H2 candidate_catalog.json. Alignment paths are relative to experiments/.
This is a replay of saved evidence. Missing historical BLAST matrices remain unavailable.

Stage 1 uses versioned accessions, both strands and nonempty BED intersections. Counts
ending in overlaps count distinct recruits, intersections count recruit-hit pairs.
The equality row is included for sensitivity and flagged if intersecting. Uncovered
accessions lack a Stage 1 negative. Pair coordinates are one-based MSA columns.
S/L flags mean d <= 3 or reported canonical percentage < 50. Empty minima mean no rows.
CaCoFold reuses one-set evidence. A131 is not a second independent family.

## Grammar dictionary

One deterministic ViennaRNA MFE structure per representative NR98 recruit. The pooled
corpus concatenates documents without crossing their boundaries. Each scope has its own
dictionary. Locus keys join to H2 recruits. Each locus maps rule IDs to exact activation
counts including nested uses. Empty maps are retained. Seed reuse counts NR98 loci
intersecting a seed in their cluster. Document frequency counts loci
with at least one activation. TSV lists up to ten recurring rules per grammar and scope
by decreasing document frequency, decreasing signed savings, then ID. JSON retains all
rules, expansions and loci. MDL changes are incremental bits rounded to eight decimals.

TreeRePair uses topology labels and MDL-gated LCFTG digrams. Terminal @mask bits 2 and 1
indicate first child and next sibling, in argument order. Expanded node counts omit
argument holes and synthetic forest wrappers. Structural Re-Pair uses quantized split
helix tokens and ordinary frequency stopping, so negative KT savings are retained.
Depth counts hierarchical contractions. Both grammars round-trip checked. These are
post hoc descriptions of recruited folds and cannot show that grammar improved triage.
"""


def inventory(root):
    return {p.relative_to(root): sha(p.read_bytes()) for p in root.rglob("*") if p.is_file()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=V2)
    target = parser.parse_args().output_dir.resolve()
    if target.is_relative_to(H2) or target.is_relative_to(
        ROOT / "experiments/20261226-h3-multirealm-profile"
    ):
        raise ValueError("Historical experiment paths are read-only")
    with TemporaryDirectory(dir=target.parent) as temp:
        run = Path(temp) / "run"
        metrics = build(run)
        if target.exists():
            if inventory(run) != inventory(target):
                raise ValueError(f"Rebuild differs from immutable run {target}")
            print("Verified byte-for-byte replay.")
        else:
            run.rename(target)
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
