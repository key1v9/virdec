"""Execute the frozen phage falsification panel; never overwrite a completed stage."""

import argparse
import hashlib
import json
import subprocess
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from virdec.falsify import covariation as cov
from virdec.falsify import nulls

BASE = "d00c665fefb04f617d21ffc6a936398ed2f198e3"
RUN = cov.ROOT / "experiments/20261226-phase4-falsification"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save(path, value):
    with path.open("x") as f:
        json.dump(value, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


def score(out, workers, resume=False):
    start = time.time()
    rows = cov.eligibility()
    selected = [r for r in rows if r["clean_with_partial"]]
    locus_hash = hashlib.sha256(json.dumps(selected, sort_keys=True).encode()).hexdigest()
    raw = out / "scores"
    if resume:
        prior = json.loads((out / "score_start.json").read_text())
        if prior["locus_hash"] != locus_hash:
            raise ValueError("Resume locus_hash mismatch")
        pending = [r for r in selected if not (raw / f"{r['id']}_{r['key']}.npz").exists()]
        done_count = len(selected) - len(pending)
        print(f"Resuming score: {done_count} done, {len(pending)} pending", flush=True)
    else:
        out.mkdir(parents=True, exist_ok=False)
        cov.write_tsv(
            out / "locus_eligibility.tsv",
            [{k: v for k, v in r.items() if k != "seq"} for r in rows],
        )
        save(
            out / "score_start.json",
            {
                "start": start,
                "workers": workers,
                "seed": nulls.SEED,
                "git": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                "locus_hash": locus_hash,
                "sources": {
                    p.name: sha(p)
                    for p in (Path(__file__), Path(nulls.__file__), Path(cov.__file__))
                },
            },
        )
        raw.mkdir()
        pending = selected
        done_count = 0
    if pending:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for i, (row, result) in enumerate(
                zip(pending, pool.map(nulls.score_locus, pending), strict=True), done_count + 1
            ):
                obs, scores, distinct = result
                file = raw / f"{row['id']}_{row['key']}.npz"
                tmp = raw / f".{row['id']}_{row['key']}.npz.tmp"
                with tmp.open("wb") as f:
                    np.savez_compressed(f, obs=obs, scores=scores, distinct=distinct)
                tmp.rename(file)
                if i % 10 == 0 or i == len(selected):
                    print(i, len(selected), round(time.time() - start, 1), flush=True)
    runtime_path = out / "score_runtime.json"
    if not runtime_path.exists():
        save(
            runtime_path,
            {
                "seconds": time.time() - start,
                "loci": len(selected),
                "resumed_from": done_count if resume else 0,
            },
        )


def raw_hits():
    import zipfile
    from collections import defaultdict

    items = cov.catalog()
    family = {cid: f for f in cov.ALL for cid in items[f]["cluster_ids"]}
    targets = {}
    for cid, x in items.items():
        targets.update({f"{cid}::s{i}": r for i, r in enumerate(x["members"])})
        targets.update({f"{cid}::{r['key']}": r for r in x["recruits"]})
    batch = [
        r for r in cov.read_tsv(cov.V2 / "batched_cmsearch_hits.tsv") if r["cluster_id"] in items
    ]
    names = list(batch[0])[3:19]
    hits = [dict(source="batch", **r, e_standalone=None) for r in batch]
    available = set()
    with zipfile.ZipFile(cov.V2 / "h2_evidence.zip") as z:
        for cid, x in items.items():
            for lib, size in (("rfam", 4336), ("fremin", 10006)):
                filename = f"outputs/searches/{cid}.{lib}.tbl"
                if filename not in z.namelist():
                    continue
                text = z.read(filename).decode()
                if not text.strip().endswith("# [ok]"):
                    raise ValueError(filename)
                available.add((cid, lib))
                length = sum(len(s["seq"]) for s in x["members"] + x["recruits"])
                for line in text.splitlines():
                    if not line or line.startswith("#"):
                        continue
                    fields = line.split()
                    label = f"{cid}::{fields[0]}"
                    hit = dict(zip(names, fields[1:17], strict=True))
                    raw = hit.pop("e_batch")
                    hits.append(
                        dict(
                            source="standalone",
                            library=lib,
                            cluster_id=cid,
                            label=label,
                            **hit,
                            e_batch=None,
                            e_standalone=raw,
                            description=" ".join(fields[17:]),
                            target=targets[label]["target"],
                            nr98=fields[0] in x["nr98"],
                            cluster_bp=length,
                            e_lib=float(raw) * size,
                        )
                    )
    cds = cov.annotations({r["target"] for r in targets.values()})
    accessions = defaultdict(set)
    seen = defaultdict(set)
    for h in hits:
        cid = h["cluster_id"]
        h["id"] = family[cid]
        key = (h["source"], h["id"], h["library"], h["model"])
        accessions[key].add(h["target"])
        seen[h["library"], h["label"], h["model"], h["strand"], h["seq_from"], h["seq_to"]].add(
            h["source"]
        )
    for h in hits:
        r = targets[h["label"]]
        if r.get("strand", "+") != "+" or h["target"] != r["target"]:
            raise ValueError(h["label"])
        a, b = sorted([int(h["seq_from"]), int(h["seq_to"])])
        start, end = r["start"] + a - 1, r["start"] + b
        products = [c for c in cds[r["target"]] if c["cds_start"] < end and c["cds_end"] > start]
        hit_key = h["library"], h["label"], h["model"], h["strand"], h["seq_from"], h["seq_to"]
        h.update(
            start=start,
            end=end,
            products="|".join(c["product"] for c in products),
            cds_ids="|".join(c["cds"] for c in products),
            accessions=len(accessions[h["source"], h["id"], h["library"], h["model"]]),
            printed_boundary=float(h["e_batch"] or h["e_standalone"]) == 0.01,
            counterpart="UNAVAILABLE"
            if (h["cluster_id"], h["library"]) not in available
            else ("MATCH" if len(seen[hit_key]) == 2 else "ABSENT"),
            adjusted_hit=float(h["e_lib"]) < 0.01,
        )
    return hits, targets, cds


def model_panel(models):
    import gzip
    import tarfile

    raw = cov.RAW
    lengths = {}
    seeds = {}
    for path, opener in [
        (raw / "rfam/Rfam.cm.gz", gzip.open),
        (raw / "fremin2023/fremin2023_all.cm", open),
    ]:
        with opener(path, "rb") as f:
            for line in f:
                if line.startswith(b"NAME "):
                    name = line.split()[1].decode()
                elif line.startswith(b"CLEN ") and name in models:
                    lengths[name] = int(line.split()[1])
    if lengths.keys() != models:
        raise ValueError(models - lengths.keys())

    def records(lines):
        rows = {}
        for line in lines:
            if line.strip() and not line.startswith(("#", "//")):
                key, s = line.split()
                rows[key] = rows.get(key, "") + s.upper().replace("U", "T").replace(
                    "-", ""
                ).replace(".", "")
        return rows

    for i in (2, 4):
        with tarfile.open(raw / f"fremin2023/mmc{i}.zip", "r|gz") as archive:
            for entry in archive:
                name = Path(entry.name).stem
                if entry.isfile() and name in models:
                    seeds[name] = records(archive.extractfile(entry).read().decode().splitlines())
    with gzip.open(raw / "rfam/Rfam.seed.gz", "rt", errors="replace") as f:
        lines = []
        for line in f:
            if line.startswith("#=GF ID"):
                name = line.split()[2]
            elif line.startswith("//"):
                if name in models:
                    seeds[name] = records(lines)
                lines = []
            else:
                lines.append(line)
    return lengths, seeds


def blast_panel(queries, subjects, tmp, task):
    """Best local HSP per query, retaining all equal best bit-score ties."""
    from collections import defaultdict

    from virdec.tools import run_tool

    def fasta(path, seqs):
        path.write_text("".join(f">{k}\n{s}\n" for k, s in seqs.items() if len(s) >= 3))

    fasta(tmp / "q.fa", queries)
    fasta(tmp / "s.fa", subjects)
    opts = ["-task", "blastn-short"] if task == "blastn" else []
    proc = run_tool(
        task,
        *opts,
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-evalue",
        10,
        "-outfmt",
        "6 qseqid sseqid bitscore evalue pident length qstart qend sstart send qframe sframe",
        cwd=tmp,
    )
    hsps = defaultdict(list)
    for line in proc.stdout.splitlines():
        q, s, bits, e, ident, n, a, b, c, d, u, v = line.split()
        hsps[q].append(
            {
                "subject": s,
                "bits": float(bits),
                "e": float(e),
                "identity": float(ident),
                "length": int(n),
                "qstart": int(a),
                "qend": int(b),
                "sstart": int(c),
                "send": int(d),
                "qframe": int(u),
                "sframe": int(v),
            }
        )
    return hsps


def best(hsps):
    maximum = max((h["bits"] for h in hsps), default=None)
    top = [h for h in hsps if h["bits"] == maximum]
    if not top:
        return {}
    return dict(**top[0], tied_hsps=len(top), tied_subjects=len({h["subject"] for h in top}))


def adjudicate(out):
    import tempfile
    from collections import defaultdict

    from Bio.SeqIO.FastaIO import SimpleFastaParser

    hits, targets, cds = raw_hits()
    groups = defaultdict(dict)
    for h in hits:
        groups[h["model"]][h["label"]] = targets[h["label"]]["seq"]
    lengths, seeds = model_panel(set(groups))
    comparisons = {}
    identifiers = []
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        for i, (name, queries) in enumerate(sorted(groups.items())):
            subjects = {f"r{j}": s for j, s in enumerate(seeds.get(name, {}).values())}
            identifiers.extend(
                {"model": name, "subject": f"r{j}", "seed_id": k}
                for j, k in enumerate(seeds.get(name, {}))
            )
            for task in ("blastn", "tblastx"):
                hsps = blast_panel(queries, subjects, tmp, task) if subjects else {}
                for label in queries:
                    comparisons[name, label, task] = best(hsps.get(label, []))
            if i % 50 == 0:
                print("model", i, len(groups), flush=True)
        for h in hits:
            m = h["model"]
            clen = lengths[m]
            h.update(
                consensus=clen,
                model_coverage=(int(h["mdl_to"]) - int(h["mdl_from"]) + 1) / clen,
                seed_rows=len(seeds.get(m, {})),
            )
            for task in ("blastn", "tblastx"):
                b = comparisons[m, h["label"], task]
                h[task + "_E"] = b.get("e")
                h[task + "_best"] = json.dumps(b, sort_keys=True)
            h["identity_review"] = (
                "SCREEN_POSITIVE"
                if h["adjusted_hit"] or h["library"] == "rfam_ga"
                else "UNRESOLVED"
                if not h["seed_rows"]
                else "RAW_ONLY_UNRESOLVED"
            )
        cov.write_tsv(out / "killcheck1_cm_adjudication.tsv", hits)
        cov.write_tsv(out / "killcheck1_seed_ids.tsv", identifiers)
        with (cov.RAW / "refseq_viral/tier1_genomes.fna").open() as f:
            genomes = {k.split()[0]: s for k, s in SimpleFastaParser(f) if k.split()[0] in cds}
        refs = {c["cds"]: genomes[t][c["cds_start"] : c["cds_end"]] for t in cds for c in cds[t]}
        for label, r in targets.items():
            if genomes[r["target"]][r["start"] : r["end"]] != r["seq"]:
                raise ValueError(label)
        panel = []
        # Bounded batches avoid retaining thousands of redundant short HSPs in memory.
        for i in range(0, len(targets), 50):
            batch = {k: targets[k]["seq"] for k in list(targets)[i : i + 50]}
            for task in ("blastn", "tblastx"):
                hsps = blast_panel(batch, refs, tmp, task)
                for q in batch:
                    acc = targets[q]["target"]
                    rows = hsps.get(q, [])
                    other = [h for h in rows if not h["subject"].startswith(acc + "_")]
                    panel.append(
                        {
                            "label": q,
                            "target": acc,
                            "task": task,
                            "best": json.dumps(best(rows), sort_keys=True),
                            "best_other_accession": json.dumps(best(other), sort_keys=True),
                        }
                    )
            print("CDS", i, len(targets), flush=True)
    cov.write_tsv(out / "killcheck1_cds.tsv", panel)


def attrition(rows):
    result = []
    for f in cov.ALL:
        sample = [r for r in rows if r["id"] == f]
        result.append(
            dict(
                id=f,
                nr98=len(sample),
                **{
                    key: sum(bool(r[key]) for r in sample)
                    for key in (
                        "seeds",
                        "stage1",
                        "partial",
                        "clean_with_partial",
                        "clean",
                        "clean_non_seed",
                    )
                },
                **{
                    key: sum(key in r["excluded"] for r in sample)
                    for key in ("product", "coverage", "frame")
                },
                clean_excluded=len(sample) - sum(r["clean"] for r in sample),
                clean_excluded_by_seed=sum(r["clean"] and bool(r["seeds"]) for r in sample),
            )
        )
    return result


def provenance(out, workers):
    import platform
    from importlib.metadata import version

    from virdec.tools import run_tool, tool_version

    start = json.loads((out / "score_start.json").read_text())
    rows = cov.eligibility()
    selected = [r for r in rows if r["clean_with_partial"]]
    if (
        hashlib.sha256(json.dumps(selected, sort_keys=True).encode()).hexdigest()
        != start["locus_hash"]
    ):
        raise ValueError("Changed scoring selection")
    checks = {}
    for source, pin, inputs in (
        (
            cov.H2,
            "2abc11d0ad1a45508832d0bf42b1af8cc1fbe08da6c0d01c536c1651a28a4a2e",
            ["candidate_catalog.json", *[f"alignments/{f}.sto" for f in cov.ALL]],
        ),
        (
            cov.V2,
            "d6c8e7a0bb81816b6959d40915fbb221c49e8ab5fcf2aecebafb9999606c6f68",
            [
                "candidate_catalog_v2.json",
                "batched_cmsearch_hits.tsv",
                "stage1_recruit_overlaps.tsv",
                "rscape_significant_pairs.tsv",
                "h2_evidence.zip",
            ],
        ),
    ):
        manifest = source / "checksums.json"
        if sha(manifest) != pin:
            raise ValueError(manifest)
        hashes = json.loads(manifest.read_text())
        for name in inputs:
            p = source / name
            checks[str(p.relative_to(cov.ROOT))] = sha(p)
            if sha(p) != hashes[name]:
                raise ValueError(p)
    for name in [
        "refseq_viral/tier1_cds.bed",
        "refseq_viral/tier1_cds.gff3",
        "refseq_viral/tier1_genomes.fna",
        "rfam/Rfam.cm.gz",
        "rfam/Rfam.seed.gz",
        "fremin2023/fremin2023_all.cm",
        "fremin2023/mmc2.zip",
        "fremin2023/mmc4.zip",
    ]:
        p = cov.RAW / name
        checks[str(p.relative_to(cov.ROOT))] = sha(p)
    pins = json.loads((cov.H2.parent / "config.json").read_text())["inputs"]
    for k in checks.keys() & pins.keys():
        if checks[k] != pins[k]:
            raise ValueError(k)
    return {
        "base_commit": BASE,
        "score_commit": start["git"],
        "seed": nulls.SEED,
        "workers": workers,
        "primary": cov.PRIMARY,
        "controls": cov.ALL[5:],
        "h2_seed": 42,
        "boltzmann": 20,
        "tree_view": "topo",
        "per_locus": 500,
        "per_alignment": 100,
        "significance": 0.01,
        "rscape_E": 0.05,
        "versions": {
            **{k: tool_version(k) for k in ("mafft", "R-scape", "blastn", "RNAalifold")},
            **{k: version(k) for k in ("numpy", "scipy", "ViennaRNA", "biopython")},
            "tblastx": run_tool("tblastx", "-version").stdout.splitlines()[0],
            "python": platform.python_version(),
        },
        "inputs": checks,
        "source": {
            str(p.relative_to(cov.ROOT)): sha(p)
            for p in (Path(__file__).resolve(), Path(cov.__file__), Path(nulls.__file__))
        },
    }


def evidence(out, workers):
    start = time.time()
    rows = cov.eligibility()
    save(out.parent / "config.json", provenance(out, workers))
    cov.write_tsv(out / "subset_attrition.tsv", attrition(rows))
    adjudicate(out)
    cov.run_alignments(out, rows, workers)
    save(out / "evidence_runtime.json", {"seconds": time.time() - start})


def cm_summary(out):
    data = cov.read_tsv(out / "killcheck1_cm_adjudication.tsv")
    cat = {r["id"]: r for r in json.loads((cov.V2 / "candidate_catalog_v2.json").read_text())}
    summary = []
    for f in cov.ALL:
        x = cat[f]
        batch = [r for r in data if r["id"] == f and r["source"] == "batch"]
        stand = [r for r in data if r["id"] == f and r["source"] == "standalone"]
        counts = {}
        for lib in ("rfam", "fremin"):
            raw = [r for r in batch if r["library"] == lib and float(r["e_batch"]) < 0.01]
            if len(raw) != x[f"component_{lib}_raw_e001_hits"]:
                raise ValueError(f)
            counts[f"{lib}_batch"] = len(raw)
            counts[f"{lib}_standalone"] = sum(r["library"] == lib for r in stand) if stand else None
        summary.append(
            dict(
                id=f,
                strict_raw_rfam_pass=x["component_passes_strict_raw_rfam_e001"],
                strict_raw_fremin_pass=x["component_passes_strict_raw_fremin_e001"],
                adjusted_ga_pass=x["component_passes_elib_and_ga"],
                **counts,
                ga=x["component_rfam_ga_hits"],
                boundary=sum(r["printed_boundary"] == "True" for r in batch),
                identity="UNRESOLVED"
                if x["component_passes_elib_and_ga"]
                else "KNOWN_FREMIN_SCREEN_POSITIVE",
            )
        )
    return summary


def verify(out, *, check_sources=False):
    import zipfile

    manifest = out / "checksums.json"
    expected = json.loads(manifest.read_text())
    actual = {
        str(p.relative_to(out)): sha(p) for p in out.rglob("*") if p.is_file() and p != manifest
    }
    if actual != expected:
        raise ValueError("Output checksum mismatch")
    start = json.loads((out / "score_start.json").read_text())
    with zipfile.ZipFile(out / "score_source.zip") as z:
        for name in z.namelist():
            if hashlib.sha256(z.read(name)).hexdigest() != start["sources"][Path(name).name]:
                raise ValueError(name)
    config_path = out.parent / "config.json"
    config = json.loads(config_path.read_text())
    sources = {
        str(p.relative_to(cov.ROOT)): sha(p)
        for p in (Path(__file__).resolve(), Path(cov.__file__), Path(nulls.__file__))
    }
    # Only the audited historical evidence runner lacks a recoverable source snapshot.
    runner = "scripts/run_phase4_falsification.py"
    mismatches = {
        key for key in sources.keys() | config["source"].keys()
        if sources.get(key) != config["source"].get(key)
    }
    if (
        not check_sources
        and out == RUN / "outputs"
        and sha(config_path) == "3d382894255989675157c0c8053f469cf010f8347588fe88d52a9509de2cc022"
        and runner in mismatches
    ):
        warnings.warn(
            f"Historical runner source unavailable (ADR-0006 W1): expected "
            f"{config['source'][runner]}, current {sources[runner]}. "
            "Use verify --check-sources to require an exact match.",
            stacklevel=2,
        )
        mismatches.remove(runner)
    if mismatches:
        raise ValueError(f"Source checksum mismatch: {sorted(mismatches)}")
    for path, digest in config["inputs"].items():
        if sha(cov.ROOT / path) != digest:
            raise ValueError(path)
    print(len(actual), "output files verified", sha(manifest))


def finish(out):
    rows = cov.eligibility()
    expected = {f"{r['id']}_{r['key']}.npz" for r in rows if r["clean_with_partial"]}
    if {p.name for p in (out / "scores").glob("*.npz")} != expected:
        raise ValueError("Incomplete score run")
    cm = cm_summary(out)
    cov.write_tsv(out / "killcheck1_summary.tsv", cm)
    conjunction = nulls.summarize(out, rows, cov.ALL, cov.PRIMARY)
    subsets = cov.read_tsv(out / "killcheck4_rscape_subsets.tsv")
    veto = cov.read_tsv(out / "killcheck3b_alignment_nulls.tsv")
    metrics = []
    for c in cm:
        f = c["id"]
        tests = next(r for r in conjunction if r["id"] == f and r["subset"] == "clean")
        observed = {r["subset"]: r for r in subsets if r["id"] == f}
        checks = [observed[k]["status"] for k in ("clean_fixed", "clean_non_seed_denovo")]
        support = (
            "FAIL"
            if "FAIL" in checks
            else "PASS"
            if checks == ["PASS", "PASS"]
            else "UNDERPOWERED_INCONCLUSIVE"
        )
        vetoes = [r for r in veto if r["id"] == f]
        reasons = []
        if not c["strict_raw_rfam_pass"]:
            reasons.append("STRICT_RFAM")
        if not c["adjusted_ga_pass"]:
            reasons.append("KNOWN_SCREEN")
        if tests["status"] in ("FAIL", "INCONCLUSIVE"):
            reasons.append("CONJUNCTION_" + tests["status"])
        if support != "PASS":
            reasons.append("SUPPORT_" + support)
        if any(r["status"] == "VETO" for r in vetoes):
            reasons.append("ALIGNMENT_VETO")
        if any(r["changed_gap_draws"] not in ("", "0") for r in vetoes):
            reasons.append("PHYLO_MASK_MISMATCH")
        if any(r["power_collapse"] == "True" for r in vetoes):
            reasons.append("POWER_COLLAPSE")
        metrics.append(
            dict(
                **c,
                conjunction=tests,
                support=support,
                blocks=reasons,
                verdict="CONTROL"
                if f not in cov.PRIMARY
                else "BLOCKED"
                if reasons
                else "IDENTITY_UNRESOLVED",
            )
        )
    start = json.loads((out / "score_start.json").read_text())
    elapsed = time.time() - start["start"]
    save(
        out.parent / "metrics.json",
        {
            "families": metrics,
            "elapsed_seconds": elapsed,
            "score_loci": len(expected),
            "alignment_draws": len(cov.read_tsv(out / "killcheck3b_alignment_draws.tsv")),
            "discoveries": 0,
        },
    )
    save(
        out / "checksums.json",
        {str(p.relative_to(out)): sha(p) for p in sorted(out.rglob("*")) if p.is_file()},
    )
    verify(out)


def main():
    import zipfile

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["score", "evidence", "finish", "verify", "all"])
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--check-sources", action="store_true",
                        help="Also enforce the missing historical evidence runner pin")
    parser.add_argument("--run", type=Path, default=RUN)
    args = parser.parse_args()
    out = args.run.resolve() / "outputs"
    if args.stage in ("score", "all"):
        score(out, args.workers, resume=args.resume)
        src_zip = out / "score_source.zip"
        if not src_zip.exists():
            with zipfile.ZipFile(src_zip, "x", compression=zipfile.ZIP_DEFLATED) as z:
                for p in (Path(__file__).resolve(), Path(nulls.__file__), Path(cov.__file__)):
                    z.write(p, p.relative_to(cov.ROOT))
    if args.stage in ("evidence", "all"):
        evidence(out, args.workers)
    if args.stage in ("finish", "all"):
        finish(out)
    if args.stage == "verify":
        verify(out, check_sources=args.check_sources)


if __name__ == "__main__":
    main()
