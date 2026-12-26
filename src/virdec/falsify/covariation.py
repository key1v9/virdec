"""Frozen representative membership, annotation joins and covariation tests."""

import csv
import json
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[3]
RAW = ROOT / "data/raw"
H2 = ROOT / "experiments/20261226-h2-discover-candidates/outputs"
V2 = ROOT / "experiments/20261226-h2-catalog-v2/outputs"
PRIMARY = ("A107", "A238", "A424", "A462", "A602")
ALL = (*PRIMARY, "A118", "A418", "A144", "A152")


def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("x") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def catalog():
    items = {
        x["id"]: x
        for x in json.loads((H2 / "candidate_catalog.json").read_text())
        if x["id"] in ALL
    }
    with zipfile.ZipFile(V2 / "h2_evidence.zip") as z:
        items["A131"] = json.loads(z.read("outputs/searches/A131.json"))
    return items


def annotations(targets):
    by_target = defaultdict(list)
    with (RAW / "refseq_viral/tier1_cds.bed").open() as f:
        bed = {r[3]: r for r in csv.reader(f, delimiter="\t") if r[0] in targets}
    with (RAW / "refseq_viral/tier1_cds.gff3").open() as f:
        for r in csv.reader(f, delimiter="\t"):
            if r[0] not in targets:
                continue
            attrs = dict(a.split("=", 1) for a in r[8].split(";") if a)
            b = bed.pop(attrs["ID"])
            start, end = int(r[3]) - 1, int(r[4])
            partial = attrs.get("partial", "false")
            if (
                b[:3] != [r[0], str(start), str(end)]
                or b[5:8] != [r[6], attrs["codon_start"], attrs["transl_table"]]
                or b[9] != partial
                or b[11] != unquote(attrs["product"])
            ):
                raise ValueError((r, b))
            by_target[r[0]].append(
                {
                    "cds": b[3],
                    "cds_start": start,
                    "cds_end": end,
                    "cds_strand": b[5],
                    "phase": r[7],
                    "codon_start": int(b[6]),
                    "table": int(b[7]),
                    "multi": b[8] == "true",
                    "partial": partial == "true",
                    "product": b[11],
                }
            )
    if bed:
        raise ValueError("BED records missing in GFF")
    return by_target


def eligibility():
    items = catalog()
    masks = defaultdict(list)
    for r in read_tsv(V2 / "stage1_recruit_overlaps.tsv"):
        if float(r["evalue"]) <= 0.01:
            masks[r["cluster_id"], r["key"]].append(r["model"])
    cds = annotations({r["target"] for x in items.values() for r in x["members"] + x["recruits"]})
    rows = []
    for family in ALL:
        x = items[family]
        seeds = [(cid, s) for cid in x["cluster_ids"] for s in items[cid]["members"]]
        for r in x["recruits"]:
            key = r["key"]
            if key not in x["nr98"]:
                continue
            t, a, b = r["target"], r["start"], r["end"]
            hit = [c for c in cds[t] if c["cds_start"] < b and c["cds_end"] > a]
            if len(hit) != 1 or r["strand"] != "+":
                raise ValueError("Unexpected frozen CDS or locus orientation")
            c = hit[0]
            coverage = (min(b, c["cds_end"]) - max(a, c["cds_start"])) / (b - a)
            seed_ids = sorted(
                {cid for cid, s in seeds if s["target"] == t and s["start"] < b and s["end"] > a}
            )
            mask = masks[family, key]
            reasons = []
            if mask:
                reasons.append("stage1")
            if c["cds_strand"] != "+" or c["multi"] or c["phase"] != "0" or c["codon_start"] != 1:
                reasons.append("frame")
            if not re.search("replicase|polymerase|rdrp", c["product"], re.IGNORECASE):
                reasons.append("product")
            if coverage != 1:
                reasons.append("coverage")
            sensitive = not reasons
            if c["partial"]:
                reasons.append("partial")
            rows.append(
                dict(
                    id=family,
                    key=key,
                    locus=f"{t}:{a}-{b}:+",
                    target=t,
                    start=a,
                    end=b,
                    strand="+",
                    **c,
                    offset=(c["cds_start"] - a) % 3,
                    cds_cov_frac=coverage,
                    stage1=",".join(mask),
                    seeds=",".join(seed_ids),
                    excluded=",".join(reasons),
                    clean=not reasons,
                    clean_with_partial=sensitive,
                    clean_non_seed=not reasons and not seed_ids,
                    seq=r["seq"],
                )
            )
    return rows


def read_alignment(text):
    rows = defaultdict(str)
    ss = ""
    for line in text.splitlines():
        if line.startswith("#=GC SS_cons"):
            ss += line.split()[2]
        elif line.strip() and not line.startswith(("#", "//")):
            k, s = line.split()
            rows[k] += s.upper().replace(".", "-").replace("T", "U")
    if not rows or any(len(s) != len(ss) for s in rows.values()):
        raise ValueError("Malformed alignment")
    return dict(rows), ss


def pairs(ss):
    """Convert nested Stockholm or Vienna structures to one-based source coordinates."""
    stack = []
    result = []
    for i, c in enumerate(ss, 1):
        if c in "<([{":
            stack.append(i)
        elif c in ">)]}":
            result.append((stack.pop(), i))
        elif c not in "_-.:~,":
            raise ValueError(c)
    if stack:
        raise ValueError("Unbalanced structure")
    return sorted(result)


def structure(n, pair_set):
    ss = ["."] * n
    for i, j in pair_set:
        ss[i - 1], ss[j - 1] = "<", ">"
    if pairs(ss) != sorted(pair_set):
        raise ValueError("Pair encoding failed")
    return "".join(ss)


def fixed(rows, refs):
    keep = [i for i, c in enumerate(zip(*rows.values(), strict=True), 1) if set(c) != {"-"}]
    dest = {k: "".join(s[i - 1] for i in keep) for k, s in rows.items()}
    index = {i: j for j, i in enumerate(keep, 1)}
    ledger = []
    for i, j in refs:
        a, b = index.get(i), index.get(j)
        ledger.append(
            {
                "i": i,
                "j": j,
                "left": a,
                "right": b,
                "votes": None,
                "total": None,
                "status": "MAPPED" if a and b else "LOST",
            }
        )
    return dest, ledger


def project(src, dst, refs):
    maps = []
    for k, s in src.items():
        if s.replace("-", "") != dst[k].replace("-", ""):
            raise ValueError(f"Changed residues: {k}")
        left = [i for i, x in enumerate(s, 1) if x != "-"]
        right = [i for i, x in enumerate(dst[k], 1) if x != "-"]
        maps.append(dict(zip(left, right, strict=True)))
    ledger = []
    for i, j in refs:
        votes = Counter((d[i], d[j]) for d in maps if i in d and j in d)
        n = sum(votes.values())
        m = max(votes.values(), default=0)
        modes = [p for p in votes if votes[p] == m]
        a, b = modes[0] if len(modes) == 1 else (None, None)
        ok = len(modes) == 1 and 2 * m >= n
        ledger.append(
            {
                "i": i,
                "j": j,
                "left": a,
                "right": b,
                "votes": m,
                "total": n,
                "status": "MAPPED" if ok else "UNMAPPED",
            }
        )
    # Reject both colliders, including crossings that cannot represent the nested reference.
    candidates = [r for r in ledger if r["status"] == "MAPPED"]
    for r in candidates:
        a, b = r["left"], r["right"]
        for t in candidates:
            if t is r:
                continue
            c, d = t["left"], t["right"]
            if {a, b} & {c, d} or a < c < b < d or c < a < d < b:
                r["status"] = "UNMAPPED_COLLISION"
    return ledger


def realign(src, tmp):
    from io import StringIO

    from Bio.SeqIO.FastaIO import SimpleFastaParser

    from virdec.tools import run_tool

    raw = "".join(f">{k}\n{s.replace('-', '')}\n" for k, s in src.items())
    data = run_tool("mafft", "--quiet", "--auto", "-", stdin=raw, cwd=tmp).stdout
    dest = {k: s.upper().replace("T", "U") for k, s in SimpleFastaParser(StringIO(data))}
    if dest.keys() != src.keys():
        raise ValueError("Changed membership")
    msa = "".join(f">{k}\n{s}\n" for k, s in dest.items())
    out = run_tool("RNAalifold", "--noLP", "--noPS", "--input-format=F", stdin=msa, cwd=tmp)
    return dest, out.stdout.splitlines()[1].split()[0]


def frame_counts(rows, meta, i, j):
    frame = Counter()
    for k, s in rows.items():

        def frame_at(col, s=s, k=k):
            if s[col - 1] == "-":
                return "-"
            r = meta[k]
            return str(
                (
                    len(s[: col - 1].replace("-", ""))
                    + r["start"]
                    - r["cds_start"]
                    - r["codon_start"]
                    + 1
                )
                % 3
                + 1
            )

        frame[frame_at(i) + ":" + frame_at(j)] += 1
    return json.dumps(frame, sort_keys=True)


def statistics(rows):
    import numpy as np

    # Same convention as esl-alipid: identities divided by the shorter ungapped length.
    if not rows:
        return {"pid": None, "gap_fraction": None}
    a = np.frombuffer("".join(rows.values()).encode(), dtype=np.uint8).reshape(len(rows), -1)
    lengths = (a != 45).sum(axis=1)
    ident = np.zeros((len(rows), len(rows)), dtype=np.int32)
    for base in b"ACGU":
        x = (a == base).astype(np.float32)
        ident += (x @ x.T).astype(np.int32)
    pid = ident / np.minimum.outer(lengths, lengths)
    return {
        "pid": float(pid[np.triu_indices(len(rows), 1)].mean()) if len(rows) > 1 else None,
        "gap_fraction": float((a == 45).mean()),
    }


def rscape(rows, ss, tmp, save=None, simulate=False):
    from virdec.tools import run_tool

    from .nulls import SEED

    sto = (
        "# STOCKHOLM 1.0\n"
        + "".join(f"{k} {s}\n" for k, s in rows.items())
        + f"#=GC SS_cons {ss}\n//\n"
    )
    if save and rows:
        save.with_suffix(".sto").write_text(sto)
    info = dict(
        n=len(rows),
        width=len(ss),
        supplied=len(pairs(ss)),
        **statistics(rows),
        expected_cov=None,
        expected_sd=None,
        power=None,
        substitutions=None,
        qualifying=None,
        sensitivity=None,
        min_E=None,
        status="UNDERPOWERED_INCONCLUSIVE",
    )
    if len(rows) < 5:
        return info, [], None
    (tmp / "x.sto").write_text(sto)
    opts = ["--outnull", "--profmark", "--nshuffle", "100", "--outmsa"] if simulate else []
    proc = run_tool(
        "R-scape",
        "--nofigures",
        "--outname",
        "x",
        "--seed",
        SEED,
        "-E",
        "0.05",
        *opts,
        "x.sto",
        cwd=tmp,
    )
    if "One-set statistical test" not in proc.stdout:
        raise ValueError(proc.stdout[:1500])
    if simulate:
        blocks = (tmp / "x.null.sto").read_text().split("//")
        return [read_alignment(t) for t in blocks if t.strip()], read_alignment(
            (tmp / "x.cons.sto").read_text()
        )
    cov = (tmp / "x.cov").read_text()
    power = (tmp / "x.power").read_text()
    if save and rows:
        save.with_suffix(".cov").write_text(cov)
        save.with_suffix(".power").write_text(power)
    vals = [l.split() for l in power.splitlines() if "BPAIRS expected to covary" in l]
    if not vals and not pairs(ss):
        expected = sd = 0.0
    else:
        expected, sd = float(vals[0][-3]), float(vals[0][-1])
    sig = []
    for l in cov.splitlines():
        if not l.startswith("*"):
            continue
        a, b, score, e, p, subs, pwr, eff, pct, can = l.split()[-10:]
        a, b = int(a), int(b)
        if (a, b) not in pairs(ss):
            raise ValueError(("Mismatch", a, b, ss))
        if float(e) < 0.05 and b - a > 3 and float(can) >= 60:
            sig.append(
                {
                    "left": a,
                    "right": b,
                    "d": b - a,
                    "E": float(e),
                    "score": score,
                    "p": p,
                    "substitutions": int(subs),
                    "power": float(pwr),
                    "nseff": eff,
                    "nseff_pct": pct.strip("()%"),
                    "canonical_pct": float(can),
                    "sensitivity": float(e) < 0.05 / 22,
                }
            )
    supplied = [l.split()[-7:] for l in power.splitlines() if l.strip() and not l.startswith("#")]
    info.update(
        expected_cov=expected,
        expected_sd=sd,
        power=sum(float(t[3]) for t in supplied) / len(supplied) if supplied else None,
        substitutions=sum(int(t[2]) for t in supplied),
        qualifying=len(sig),
        sensitivity=sum(t["sensitivity"] for t in sig),
        min_E=min((t["E"] for t in sig), default=None),
    )
    if expected >= 2:
        info["status"] = "PASS" if len(sig) >= 2 else "FAIL"
    return info, sig, proc.stderr


def run_subsets(out, rows):
    import tempfile

    summaries = []
    details = []
    mappings = []
    path = out / "alignments"
    path.mkdir()
    for f in ALL:
        meta = {r["key"]: r for r in rows if r["id"] == f}
        src, ss = read_alignment((H2 / "alignments" / f"{f}.sto").read_text())
        if src.keys() != meta.keys() or any(
            s.replace("-", "").replace("U", "T") != meta[k]["seq"] for k, s in src.items()
        ):
            raise ValueError(f)
        refs = pairs(ss)

        def test(name, msa, struct, ledger, f=f, meta=meta):
            tag = {"id": f, "subset": name}
            prefix = path / f"{f}_{name}"
            with tempfile.TemporaryDirectory() as folder:
                info, sig, err = rscape(msa, struct, Path(folder), prefix)
            for p in sig:
                details.append(
                    dict(**tag, **p, frames=frame_counts(msa, meta, p["left"], p["right"]))
                )
            summaries.append(
                dict(
                    **tag,
                    **info,
                    lost=sum(l["status"] == "LOST" for l in ledger),
                    unmapped=sum(l["status"].startswith("UNMAPPED") for l in ledger),
                    rfview_warning=bool(err and "RFview" in err),
                )
            )
            mappings.extend(dict(**tag, **l) for l in ledger)

        for subset in ("full", "overlap_removed", "clean", "clean_with_partial", "clean_non_seed"):
            group = {
                k: s
                for k, s in src.items()
                if subset == "full"
                or (not meta[k]["stage1"] if subset == "overlap_removed" else meta[k][subset])
            }
            if subset != "clean_non_seed":
                msa, ledger = fixed(group, refs)
                mapped = [(r["left"], r["right"]) for r in ledger if r["status"] == "MAPPED"]
                test(
                    subset + "_fixed",
                    msa,
                    structure(len(next(iter(msa.values()), "")), mapped),
                    ledger,
                )
            if subset in ("clean", "clean_non_seed"):
                if len(group) >= 2:
                    with tempfile.TemporaryDirectory() as tmp:
                        msa, fresh = realign(group, tmp)
                else:
                    msa = {k: s.replace("-", "") for k, s in group.items()}
                    fresh = "." * len(next(iter(msa.values()), ""))
                ledger = project(group, msa, refs)
                mapped = [(r["left"], r["right"]) for r in ledger if r["status"] == "MAPPED"]
                test(subset + "_denovo", msa, structure(len(fresh), mapped), ledger)
                test(subset + "_denovo_noLP", msa, fresh, [])
        print(f, flush=True)
    write_tsv(out / "killcheck4_rscape_subsets.tsv", summaries)
    write_tsv(out / "killcheck4_qualifying_pairs.tsv", details)
    write_tsv(out / "pair_projection.tsv", mappings)
    return summaries


def reinsert(row, draw):
    if len(draw) != len(row) - row.count("-"):
        raise ValueError("Different residue count")
    residues = iter(draw.replace("T", "U"))
    return "".join("-" if c == "-" else next(residues) for c in row)


def gap_changes(ref, rows):
    return sum(
        (x == "-") != (y == "-") for k, s in ref.items() for x, y in zip(s, rows[k], strict=True)
    )


def alignment_series(prefix, meta, obs):
    """Run both series, retaining native simulator outputs without post-hoc gap repair."""
    import hashlib
    import tempfile
    from statistics import mean

    from .nulls import Conditional, stream

    family = obs["id"]
    tag = {"id": family, "subset": obs["subset"]}
    summaries = []
    draws = []
    if obs["n"] >= 5:
        rows, ss = read_alignment(prefix.with_suffix(".sto").read_text())
        samplers = {
            k: Conditional(meta[k]["seq"], meta[k]["offset"], meta[k]["table"]) for k in rows
        }
        with tempfile.TemporaryDirectory() as folder:
            simulated, (filtered, filtered_ss) = rscape(rows, ss, Path(folder), simulate=True)
        if len(simulated) != 100:
            raise ValueError("Simulator output count")
    for null in ("syncodon_aln", "rscape_phylo_null"):
        result = dict(
            **tag,
            null=null,
            observed=obs["qualifying"],
            observed_expected=obs["expected_cov"],
            n=0,
            exceed=None,
            p=None,
            mean_pid=None,
            mean_gap=None,
            mean_expected=None,
            power_collapse=None,
            changed_gap_draws=None,
            distinct=None,
            status="UNDERPOWERED_INCONCLUSIVE",
        )
        summaries.append(result)
        if obs["n"] < 5:
            continue
        series = []
        for rep in range(100):
            if null == "syncodon_aln":
                ref = rows
                draw_ss = ss
                draw = {
                    k: reinsert(s, samplers[k].draw(stream(family, meta[k]["locus"], null, rep)))
                    for k, s in rows.items()
                }
                if gap_changes(ref, draw):
                    raise ValueError("Synonymous gap mask changed")
            else:
                ref = filtered
                draw, draw_ss = simulated[rep]
                if draw.keys() != ref.keys() or pairs(draw_ss) != pairs(filtered_ss):
                    raise ValueError("Unexpected simulated membership or structure")
            with tempfile.TemporaryDirectory() as folder:
                stats, sig, _ = rscape(draw, draw_ss, Path(folder))
            digest = hashlib.sha256(
                json.dumps([draw, draw_ss], sort_keys=True).encode()
            ).hexdigest()
            series.append(
                dict(
                    **tag,
                    null=null,
                    rep=rep,
                    sha256=digest,
                    **stats,
                    changed_gaps=gap_changes(ref, draw),
                    match=stats["qualifying"] >= obs["qualifying"],
                    pairs=json.dumps(sig, sort_keys=True),
                )
            )
        draws.extend(series)
        exceed = sum(r["match"] for r in series)
        changed = sum(r["changed_gaps"] > 0 for r in series)
        expected = mean(r["expected_cov"] for r in series)
        collapse = expected < 0.5 * obs["expected_cov"]
        result.update(
            n=len(series),
            exceed=exceed,
            p=(1 + exceed) / 101,
            mean_pid=mean(r["pid"] for r in series),
            mean_gap=mean(r["gap_fraction"] for r in series),
            mean_expected=expected,
            power_collapse=collapse,
            changed_gap_draws=changed,
            distinct=len({r["sha256"] for r in series}),
            status="VETO"
            if exceed
            else (
                "MASK_MISMATCH_INCONCLUSIVE"
                if changed
                else "POWER_COLLAPSE_INCONCLUSIVE"
                if collapse
                else "NO_REPRODUCTION"
            ),
        )
    return summaries, draws


def run_alignments(out, rows, workers):
    from concurrent.futures import ProcessPoolExecutor

    summaries = run_subsets(out, rows)
    tests = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for obs in summaries:
            if obs["subset"] == "clean_fixed" or (
                obs["subset"] == "clean_non_seed_denovo" and (obs["qualifying"] or 0) >= 2
            ):
                prefix = out / "alignments" / (obs["id"] + "_" + obs["subset"])
                meta = {r["key"]: r for r in rows if r["id"] == obs["id"]}
                tests.append(pool.submit(alignment_series, prefix, meta, obs))
        stats, draws = [], []
        for t in tests:
            s, d = t.result()
            stats.extend(s)
            draws.extend(d)
            print(s, flush=True)
    write_tsv(out / "killcheck3b_alignment_nulls.tsv", stats)
    write_tsv(out / "killcheck3b_alignment_draws.tsv", draws)
