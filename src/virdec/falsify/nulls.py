"""Phase 4 randomization and frozen H2 endpoints. All input loci are DNA."""

import hashlib
import random
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import pairwise
from types import SimpleNamespace

import numpy as np
import RNA
from Bio.Seq import translate

from virdec.grammars.tree_decompiler import score_folds_tree_mdl
from virdec.representations.folding import derive_sequence_seed
from virdec.tools import dinucleotide_shuffle

SEED = 20261226
N = 500
NULLS = ("dinuc", "syncodon")
SCORES = ("mfe", "tree")


def stream(family, locus, null, rep):
    key = f"{SEED}|{family}|{locus}|{null}|{rep}"
    return random.Random(hashlib.sha256(key.encode()).digest())


def dinuc(seq, rng):
    draw = dinucleotide_shuffle(seq, rng)
    if len(draw) != len(seq) or Counter(pairwise(seq)) != Counter(pairwise(draw)):
        raise ValueError("Invalid dinucleotide draw")
    return draw


def counts(seq):
    return seq.count("CG"), seq.count("TA")


class Conditional:
    """Independent rejection sampling from the product of uniform permutations.

    A repeated codon contributes the same factorial multiplicity to each assignment.
    Accepting only the target junction totals therefore samples the conditional
    distribution exactly, even for disconnected sets of feasible swaps.
    """

    def __init__(self, seq, offset, table):
        self.seq, self.offset, self.table = seq, offset, table
        end = offset + (len(seq) - offset) // 3 * 3
        self.end = end
        self.protein = translate(seq[offset:end], table=table)
        self.codons = [seq[i : i + 3] for i in range(offset, end, 3)]
        self.target = counts(seq)
        groups = defaultdict(list)
        for i, aa in enumerate(self.protein):
            groups[aa].append(i)
        self.groups = [idx for idx in groups.values() if len({self.codons[i] for i in idx}) > 1]

    def verify(self, draw):
        a, b = self.offset, self.end
        if (
            len(draw) != len(self.seq)
            or draw[:a] != self.seq[:a]
            or draw[b:] != self.seq[b:]
            or translate(draw[a:b], table=self.table) != self.protein
            or Counter(draw[i : i + 3] for i in range(a, b, 3)) != Counter(self.codons)
            or counts(draw) != self.target
        ):
            raise ValueError("Invalid conditional draw")

    def draw(self, rng):
        codons = self.codons.copy()
        while True:
            for idx in self.groups:
                for j in range(len(idx) - 1, 0, -1):
                    k, m = idx[j], idx[rng.randrange(j + 1)]
                    codons[k], codons[m] = codons[m], codons[k]
            result = self.seq[: self.offset] + "".join(codons) + self.seq[self.end :]
            if counts(result) == self.target:
                self.verify(result)
                return result


@lru_cache(maxsize=2048)
def h2_score(seq):
    """H2 triage MFE and fold_window, omitting unused BPP and shape summaries."""
    rna = seq.replace("T", "U")
    md = RNA.md()
    md.uniq_ML = 1
    fc = RNA.fold_compound(rna, md)
    db, energy = fc.mfe()
    fc.exp_params_rescale(energy)
    fc.pf()
    RNA.init_rand(derive_sequence_seed(seq, rna, 42))
    samples = list(fc.pbacktrack(20))
    if len(samples) != 20:
        raise ValueError("Incomplete Boltzmann ensemble")
    fold = SimpleNamespace(sequence=rna, mfe_structure=db, boltzmann_structures=samples)
    tree = score_folds_tree_mdl([fold], view="topo")
    return energy, float(tree["repair_bits_per_node"][0])


def score_locus(row):
    seq = row["seq"]
    sampler = Conditional(seq, row["offset"], row["table"])
    scores = np.empty((2, N, 2), dtype=np.float32)
    distinct = []
    for i, null in enumerate(NULLS):
        seen = set()
        for rep in range(N):
            rng = stream(row["id"], row["locus"], null, rep)
            draw = dinuc(seq, rng) if null == "dinuc" else sampler.draw(rng)
            seen.add(draw)
            scores[i, rep] = h2_score(draw)
        distinct.append(len(seen))
    return h2_score(seq), scores, distinct


def endpoint(obs, draws, sign, adequate):
    """Aggregate an equal-weight mean per draw before the one-sided test."""
    from math import erfc, sqrt

    result = {
        "observed": None,
        "mean": None,
        "sd": None,
        "z": None,
        "normal_tail": None,
        "exceed": None,
        "empirical": None,
        "p": 1.0,
        "status": "NO_LOCI",
    }
    if len(obs) == 0:
        return result
    values = np.asarray(draws, dtype=np.float64).mean(axis=0)
    if len(values) != N or not np.isfinite(values).all() or not np.isfinite(obs).all():
        raise ValueError("Incomplete endpoint")
    observed = float(np.mean(obs, dtype=np.float64))
    mean, sd = float(values.mean()), float(values.std()) if np.ptp(values) > 0 else 0.0
    exceed = int(np.sum(sign * values >= sign * observed))
    p = (1 + exceed) / (N + 1)
    result.update(observed=observed, mean=mean, sd=sd, exceed=exceed, empirical=p, status="ZERO_SD")
    if sd > 0:
        z = sign * (observed - mean) / sd
        result.update(z=z, normal_tail=0.5 * erfc(z / sqrt(2)), status="INADEQUATE_LOCI")
        if adequate:
            result.update(p=p, status="OK")
    return result


def adjust(families, primaries):
    """Adjust only the four marginal lists and their max over the frozen denominator."""
    from scipy.stats import false_discovery_control

    p = np.asarray([[r["p"] for r in families[f]] for f in primaries])
    if p.shape != (5, 4):
        raise ValueError("Expected five primary families by four tests")
    augmented = np.column_stack([p, p.max(axis=1)])
    bh, by = (false_discovery_control(augmented, method=m, axis=0) for m in ("bh", "by"))
    result = []
    for f, records in families.items():
        candidate = f in primaries
        i = primaries.index(f) if candidate else None
        for j, r in enumerate(records):
            r.update(
                bh=float(bh[i, j]) if candidate else None, by=float(by[i, j]) if candidate else None
            )
        pmax = max(r["p"] for r in records)
        status = "CONTROL"
        if candidate:
            if any(r["status"] != "OK" for r in records):
                status = "INCONCLUSIVE"
            elif pmax >= 0.01 or max(bh[i]) >= 0.01:
                status = "FAIL"
            elif max(by[i]) >= 0.01:
                status = "BH_ONLY_DEPENDENCE_SENSITIVE"
            else:
                status = "PASS"
        result.append(
            dict(
                id=f,
                subset=records[0]["subset"],
                primary=candidate,
                **{f"p_{r['score']}_{r['null']}": r["p"] for r in records},
                p_conj=pmax,
                bh=float(bh[i, -1]) if candidate else None,
                by=float(by[i, -1]) if candidate else None,
                status=status,
            )
        )
    return result


def summarize(out, rows, all_ids, primary):
    from .covariation import write_tsv

    arrays = {}
    diagnostics = []
    for r in rows:
        if not r["clean_with_partial"]:
            continue
        key = (r["id"], r["key"])
        with np.load(out / "scores" / f"{key[0]}_{key[1]}.npz") as data:
            obs, draws, distinct = (data[x].astype(float) for x in ("obs", "scores", "distinct"))
        if draws.shape != (2, N, 2):
            raise ValueError(key)
        adequate = bool(distinct[1] >= 10 and np.ptp(draws[1, :, 0]) > 0)
        arrays[key] = (obs, draws, adequate)
        for a, null in enumerate(NULLS):
            for b, score in enumerate(SCORES):
                diagnostics.append(
                    dict(
                        id=key[0],
                        key=key[1],
                        locus=r["locus"],
                        clean=r["clean"],
                        null=null,
                        score=score,
                        distinct=int(distinct[a]),
                        adequate_syncodon=adequate,
                        **endpoint([obs[b]], draws[None, a, :, b], (-1, 1)[b], True),
                    )
                )
    tests = []
    conjunction = []
    for subset in ("clean", "clean_with_partial"):
        families = {}
        for f in all_ids:
            selected = [arrays[f, r["key"]] for r in rows if r["id"] == f and r[subset]]
            n = len(selected)
            ok = sum(item[2] for item in selected)
            families[f] = []
            for a, null in enumerate(NULLS):
                for b, score in enumerate(SCORES):
                    obs = [o[b] for o, _, _ in selected]
                    draws = [d[a, :, b] for _, d, _ in selected]
                    res = endpoint(obs, draws, (-1, 1)[b], a == 0 or ok * 2 >= n)
                    families[f].append(
                        dict(
                            id=f,
                            subset=subset,
                            n=n,
                            adequate_syncodon=ok,
                            null=null,
                            score=score,
                            **res,
                        )
                    )
            tests.extend(families[f])
        conjunction.extend(adjust(families, primary))
    write_tsv(out / "killcheck2_3_locus_diagnostics.tsv", diagnostics)
    write_tsv(out / "killcheck2_3_null_summary.tsv", tests)
    write_tsv(out / "multiplicity_conjunction.tsv", conjunction)
    return conjunction
