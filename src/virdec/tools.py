"""Discovery and thin wrappers for the external bioinformatics toolchain.

Install the tools with ``scripts/setup_tools.sh``; verify them with
``scripts/verify_tools.py``.

Binaries are looked up in this order: ``$VIRDEC_TOOLS_DIR/bin`` (default
``<repo>/.tools/bin``), then ``PATH``, then ``/opt/homebrew/bin``.
"""

from __future__ import annotations

import os
import random
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
HOMEBREW_BIN = Path("/opt/homebrew/bin")

# name -> package. Every entry is required; verify_tools.py smoke-tests them.
TOOLS: dict[str, str] = {
    "RNAfold": "viennarna",
    "RNAplfold": "viennarna",
    "RNAalifold": "viennarna",
    "cmbuild": "infernal",
    "cmcalibrate": "infernal",
    "cmpress": "infernal",
    "cmsearch": "infernal",
    "cmscan": "infernal",
    "esl-shuffle": "easel",
    "esl-alipid": "easel",
    "esl-sfetch": "easel",
    "R-scape": "rscape",
    "mafft": "mafft",
    "blastn": "blast",
    "makeblastdb": "blast",
}

_VERSION_PATTERNS: dict[str, tuple[str, str]] = {
    # package -> (version flag, regex with one group)
    "viennarna": ("--version", r"\s(\d+\.\d+\.\d+)"),
    "infernal": ("-h", r"INFERNAL (\S+)"),
    "easel": ("-h", r"Easel (\S+)"),
    "rscape": ("-h", r"R-scape (\d\S*)"),
    "mafft": ("--version", r"v(\d+\.\d+)"),
    "blast": ("-version", r":\s*(\d+\.\d+\.\d+\+?)"),
}


class ToolNotFoundError(RuntimeError):
    pass


class ToolError(RuntimeError):
    def __init__(self, cmd: Sequence[str], returncode: int, stdout: str, stderr: str):
        self.cmd, self.returncode, self.stdout, self.stderr = list(cmd), returncode, stdout, stderr
        super().__init__(
            f"{' '.join(self.cmd)} exited {returncode}\n{(stderr or stdout).strip()[-2000:]}"
        )


def tools_dir() -> Path:
    return Path(os.environ.get("VIRDEC_TOOLS_DIR") or REPO_ROOT / ".tools")


def find_tool(name: str) -> Path:
    """Absolute, symlink-resolved path of an executable."""
    search = [str(tools_dir() / "bin"), os.environ.get("PATH", ""), str(HOMEBREW_BIN)]
    found = shutil.which(name, path=os.pathsep.join(p for p in search if p))
    if found is None:
        raise ToolNotFoundError(f"{name!r} not found; run scripts/setup_tools.sh")
    return Path(found).resolve()


def run_tool(
    name: str,
    *args: object,
    stdin: str | None = None,
    cwd: str | os.PathLike | None = None,
    timeout: float | None = None,
    check: bool = True,
) -> subprocess.CompletedProcess[str]:
    cmd = [str(find_tool(name)), *map(str, args)]
    env = os.environ.copy()
    env.pop("MAFFT_BINARIES", None)  # a stale value from conda etc. breaks mafft
    proc = subprocess.run(
        cmd, input=stdin, cwd=cwd, env=env, timeout=timeout, capture_output=True, text=True
    )
    if check and proc.returncode != 0:
        raise ToolError(cmd, proc.returncode, proc.stdout, proc.stderr)
    return proc


def tool_version(name: str) -> str:
    flag, pattern = _VERSION_PATTERNS[TOOLS[name]]
    proc = run_tool(name, flag, check=False, timeout=60)
    match = re.search(pattern, proc.stdout + proc.stderr)
    if not match:
        raise ToolError([name, flag], proc.returncode, proc.stdout, proc.stderr)
    return match.group(1)


def inspect_tools() -> dict[str, dict[str, str]]:
    """Path and version of every required tool (raises if one is missing)."""
    return {n: {"path": str(find_tool(n)), "version": tool_version(n)} for n in TOOLS}


# --------------------------------------------------------------------- ViennaRNA


@dataclass(frozen=True)
class Fold:
    sequence: str
    structure: str  # MFE structure, dot-bracket
    mfe: float  # kcal/mol
    ensemble_energy: float  # partition-function free energy, kcal/mol
    mfe_probability: float  # Boltzmann probability of the MFE structure


def fold(sequence: str, temperature: float = 37.0) -> Fold:
    """MFE and partition function via the ViennaRNA Python bindings."""
    import RNA

    seq = sequence.upper().replace("T", "U")
    md = RNA.md()
    md.temperature = temperature
    fc = RNA.fold_compound(seq, md)
    structure, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, ensemble = fc.pf()
    return Fold(seq, structure, mfe, ensemble, fc.pr_structure(structure))


# ---------------------------------------------------------- dinucleotide shuffle


def dinucleotide_counts(sequence: str) -> Counter[str]:
    return Counter(sequence[i : i + 2] for i in range(len(sequence) - 1))


def dinucleotide_shuffle(sequence: str, rng: random.Random) -> str:
    """Altschul-Erickson (1985) shuffle.

    Uniform over sequences with the same dinucleotide counts and the same first
    and last symbol. Symbols are treated literally (case and ambiguity codes).
    """
    if len(sequence) < 3:
        return sequence
    successors: dict[str, list[str]] = {}
    for a, b in zip(sequence, sequence[1:]):
        successors.setdefault(a, []).append(b)
    last = sequence[-1]
    vertices = [v for v in successors if v != last]
    while True:
        # Pick a random final exit edge per vertex; they must form a tree into `last`.
        final = {v: rng.choice(successors[v]) for v in vertices}
        reached = {last}
        for v in vertices:
            path = []
            while v not in reached and v not in path:
                path.append(v)
                v = final[v]
            if v not in reached:
                break
            reached.update(path)
        else:
            break
    edges = {}
    for v, out in successors.items():
        rest = list(out)
        if v in final:
            rest.remove(final[v])
        rng.shuffle(rest)
        if v in final:
            rest.append(final[v])
        edges[v] = iter(rest)
    result = [sequence[0]]
    for _ in range(len(sequence) - 1):
        result.append(next(edges[result[-1]]))
    return "".join(result)


def esl_dinucleotide_shuffle(sequence: str, n: int, seed: int) -> list[str]:
    """``n`` dinucleotide shuffles via Easel (output is upper-cased by Easel)."""
    if seed <= 0:
        raise ValueError("seed must be > 0: esl-shuffle treats 0 as 'pick a random seed'")
    with tempfile.TemporaryDirectory() as tmp:
        fasta = Path(tmp) / "in.fa"
        fasta.write_text(f">q\n{sequence}\n")
        out = run_tool("esl-shuffle", "-d", "--seed", seed, "-N", n, fasta).stdout
    records = out.split(">")[1:]
    return ["".join(r.split("\n")[1:]) for r in records]


# ------------------------------------------------------------------------ R-scape


@dataclass(frozen=True)
class CovaryingPair:
    flag: str  # "*" in the tested structure, "~" compatible with it, "" otherwise
    i: int  # 1-based alignment column
    j: int
    score: float
    evalue: float
    pvalue: float
    substitutions: int
    power: float


@dataclass(frozen=True)
class CovariationResult:
    """One analysed structure (the alignment's SS_cons, or the CaCoFold one)."""

    pairs: list[CovaryingPair]  # pairs passing the E-value threshold
    basepairs: int  # base pairs in the structure
    expected_covarying: float  # from the power calculation
    expected_sd: float
    observed_covarying: int
    pair_power: dict[tuple[int, int], float] = field(default_factory=dict)


@dataclass(frozen=True)
class RscapeResult:
    given: CovariationResult
    cacofold: CovariationResult | None
    cacofold_stockholm: str | None
    stdout: str


def _parse_cov(path: Path) -> list[CovaryingPair]:
    pairs = []
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        flag = line.split("\t", 1)[0].strip()
        parts = line.split()
        idx = 0
        while idx < len(parts) and not parts[idx].isdigit():
            idx += 1
        f = parts[idx:]
        if len(f) < 7:
            continue
        pairs.append(
            CovaryingPair(
                flag,
                int(f[0]),
                int(f[1]),
                float(f[2]),
                float(f[3]),
                float(f[4]),
                int(f[5]),
                float(f[6]),
            )
        )
    return pairs


def _parse_analysis(prefix: Path) -> CovariationResult:
    text = Path(f"{prefix}.power").read_text()

    def number(pattern: str) -> list[str]:
        match = re.search(pattern, text)
        if not match:
            raise ValueError(f"missing {pattern!r} in {prefix}.power")
        return list(match.groups())

    expected, sd = number(r"# BPAIRS expected to covary (\S+) \+/- (\S+)")
    power = {
        (int(i), int(j)): float(p)
        for i, j, p in re.findall(r"^[ *~]+(\d+)\s+(\d+)\s+\d+\s+([\d.]+)", text, re.M)
    }
    return CovariationResult(
        pairs=_parse_cov(Path(f"{prefix}.cov")),
        basepairs=int(number(r"# BPAIRS (\d+)")[0]),
        expected_covarying=float(expected),
        expected_sd=float(sd),
        observed_covarying=int(number(r"# BPAIRS observed to covary (\d+)")[0]),
        pair_power=power,
    )


def run_rscape(
    msa: str | os.PathLike,
    outdir: str | os.PathLike,
    *,
    cacofold: bool = False,
    two_set: bool = False,
    evalue: float = 0.05,
    seed: int = 42,
    extra_args: Sequence[str] = (),
    timeout: float | None = None,
) -> RscapeResult:
    """Run R-scape on the first alignment of a Stockholm file.

    ``two_set=True`` (``-s``) tests the SS_cons pairs as their own hypothesis set.
    That is only valid for a structure specified independently of this
    alignment's covariation; the default one-set test is the conservative choice.
    Raw outputs are left in ``outdir`` under the name ``rscape``.
    """
    if seed <= 0:
        raise ValueError("seed must be > 0 for a reproducible run")
    out = Path(outdir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    for stale in out.glob("rscape.*"):
        stale.unlink()
    args: list[object] = ["--nofigures", "--onemsa", "--outname", "rscape", "--outdir", out]
    args += ["-E", evalue, "--seed", seed]
    if cacofold:
        args.append("--cacofold")
    if two_set:
        args.append("-s")
    proc = run_tool(
        "R-scape", *args, *extra_args, Path(msa).resolve(), cwd=out, timeout=timeout
    )
    return RscapeResult(
        given=_parse_analysis(out / "rscape"),
        cacofold=_parse_analysis(out / "rscape.cacofold") if cacofold else None,
        cacofold_stockholm=(out / "rscape.cacofold.sto").read_text() if cacofold else None,
        stdout=proc.stdout,
    )
