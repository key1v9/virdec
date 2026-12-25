"""BEAR/forgi-style structural tokenization and covariation-invariant dual-channel streams.

Converts ``(sequence, dot_bracket)`` into discrete, grammar-friendly token streams:
1. ``structural_context(dot_bracket)``: per-position context over
   ``S`` (stem-open), ``s`` (stem-close), ``H`` (hairpin), ``B`` (bulge),
   ``I`` (internal loop), ``M`` (multiloop junction), ``E`` (exterior).
2. ``structural_tokens(dot_bracket)``: helix-aware run-length quantized tokens
   (e.g. ``S2``, ``H2``, ``s2``, ``B1``, ``I2``, ``M1``, ``E3``) where every
   opening stem segment ``S<k>`` pairs 1-to-1 with a closing ``s<k>`` of the
   exact same length bin.
3. ``covariation_tokens(sequence, dot_bracket)``: per-base covariation-invariant
   dual-channel stream where paired bases emit direction + pairing class
   (``SW``/``sW`` canonical Watson-Crick, ``SO``/``sO`` wobble GU/UG,
   ``SX``/``sX`` non-canonical/ambiguous) so compensatory mutations such as
   ``A-U <-> G-C`` leave the token completely invariant, and unpaired bases
   emit loop context + purine/pyrimidine class (``HR``, ``HY``, ``MR``, ``MY``, ...).
4. ``covariation_rle_tokens(sequence, dot_bracket)``: compact run-length
   quantized version of the covariation-invariant stream.
"""

from __future__ import annotations

from virdec.representations.shapes import HelixNode, build_helix_forest, parse_dot_bracket

_WC_PAIRS: frozenset[tuple[str, str]] = frozenset(
    {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
)
_WOBBLE_PAIRS: frozenset[tuple[str, str]] = frozenset({("G", "U"), ("U", "G")})
_PURINES: frozenset[str] = frozenset({"A", "G", "R"})
_PYRIMIDINES: frozenset[str] = frozenset({"C", "U", "T", "Y"})


def normalize_rna(sequence: str) -> str:
    """Uppercase RNA normalization (``T -> U``)."""
    return sequence.upper().replace("T", "U")


def pair_class(base_a: str, base_b: str) -> str:
    """Classify a base pair into ``'W'`` (Watson-Crick), ``'O'`` (wobble), or ``'X'``."""
    a = "U" if base_a.upper() == "T" else base_a.upper()
    b = "U" if base_b.upper() == "T" else base_b.upper()
    pair = (a, b)
    if pair in _WC_PAIRS:
        return "W"
    if pair in _WOBBLE_PAIRS:
        return "O"
    return "X"


def purine_pyrimidine(base: str) -> str:
    """Classify a nucleotide into ``'R'`` (purine), ``'Y'`` (pyrimidine), or ``'N'``."""
    b = base.upper()
    if b in _PURINES:
        return "R"
    if b in _PYRIMIDINES:
        return "Y"
    return "N"


def stem_length_bin(length: int) -> int:
    """Quantize stem length (bp) into 5 discrete bins (1..5)."""
    if length <= 2:
        return 1
    if length <= 4:
        return 2
    if length <= 7:
        return 3
    if length <= 12:
        return 4
    return 5


def hairpin_length_bin(length: int) -> int:
    """Quantize hairpin loop length (nt) into 4 discrete bins (1..4)."""
    if length <= 3:
        return 1
    if length <= 6:
        return 2
    if length <= 10:
        return 3
    return 4


def loop_length_bin(length: int) -> int:
    """Quantize bulge / internal / multiloop / exterior run length into 4 bins (1..4)."""
    if length <= 1:
        return 1
    if length <= 3:
        return 2
    if length <= 7:
        return 3
    return 4


def _context_length_bin(context: str, length: int) -> int:
    if context in ("S", "s"):
        return stem_length_bin(length)
    if context == "H":
        return hairpin_length_bin(length)
    return loop_length_bin(length)


def structural_context(dot_bracket: str) -> str:
    """Assign each position in ``dot_bracket`` a structural context in ``{S, s, H, B, I, M, E}``."""
    n = len(dot_bracket)
    if n == 0:
        return ""
    partner = parse_dot_bracket(dot_bracket)
    forest = build_helix_forest(dot_bracket, partner)
    ctx = ["E"] * n

    def _fill_helix(node: HelixNode) -> None:
        for k in range(node.length):
            ctx[node.outer_i + k] = "S"
            ctx[node.outer_j - k] = "s"

        children = node.children
        if not children:
            for p in range(node.inner_i + 1, node.inner_j):
                ctx[p] = "H"
            return

        if len(children) == 1:
            child = children[0]
            left_has = child.outer_i > node.inner_i + 1
            right_has = child.outer_j < node.inner_j - 1
            loop_code = "I" if (left_has and right_has) else "B"
            for p in range(node.inner_i + 1, child.outer_i):
                ctx[p] = loop_code
            for p in range(child.outer_j + 1, node.inner_j):
                ctx[p] = loop_code
            _fill_helix(child)
            return

        # Multiloop (>= 2 children)
        cursor = node.inner_i + 1
        for child in children:
            for p in range(cursor, child.outer_i):
                ctx[p] = "M"
            _fill_helix(child)
            cursor = child.outer_j + 1
        for p in range(cursor, node.inner_j):
            ctx[p] = "M"

    for root_helix in forest:
        _fill_helix(root_helix)

    return "".join(ctx)


def structural_tokens(
    dot_bracket: str,
    *,
    split_helices: bool = True,
) -> list[str]:
    """Run-length quantized structural token stream (e.g. ``['E1', 'S2', 'H2', 's2', 'E1']``).

    When ``split_helices=True`` (default), consecutive ``S`` or ``s`` characters are
    split at helix discontinuities (where ``partner[i+1] != partner[i] - 1``), so
    every opening stem token ``S<k>`` balances 1-to-1 with its closing ``s<k>``.
    """
    n = len(dot_bracket)
    if n == 0:
        return []
    partner = parse_dot_bracket(dot_bracket)
    ctx = structural_context(dot_bracket)

    tokens: list[str] = []
    run_start = 0
    for i in range(1, n + 1):
        break_run = (
            i == n
            or ctx[i] != ctx[run_start]
            or (
                split_helices
                and ctx[i] in ("S", "s")
                and partner[i] != partner[i - 1] - 1
            )
        )

        if break_run:
            c = ctx[run_start]
            run_len = i - run_start
            tokens.append(f"{c}{_context_length_bin(c, run_len)}")
            run_start = i

    return tokens


def covariation_tokens(sequence: str, dot_bracket: str) -> list[str]:
    """Per-position covariation-invariant dual-channel token stream.

    Paired positions encode direction + pairing class:
      - ``SW`` / ``sW``: canonical Watson-Crick (AU/UA/GC/CG)
      - ``SO`` / ``sO``: wobble (GU/UG)
      - ``SX`` / ``sX``: non-canonical or ambiguous
    Unpaired positions encode structural context + purine/pyrimidine class:
      - ``HR`` / ``HY`` / ``HN``, ``BR`` / ``BY`` / ``BN``, ``IR`` / ``IY`` / ``IN``,
        ``MR`` / ``MY`` / ``MN``, ``ER`` / ``EY`` / ``EN``.
    """
    if len(sequence) != len(dot_bracket):
        raise ValueError(
            f"Sequence length ({len(sequence)}) != dot-bracket length ({len(dot_bracket)})"
        )
    if not sequence:
        return []
    rna = normalize_rna(sequence)
    partner = parse_dot_bracket(dot_bracket)
    ctx = structural_context(dot_bracket)

    out: list[str] = []
    for i, c in enumerate(ctx):
        if c in ("S", "s"):
            j = partner[i]
            pcls = pair_class(rna[i], rna[j])
            out.append(f"{c}{pcls}")
        else:
            out.append(f"{c}{purine_pyrimidine(rna[i])}")
    return out


def covariation_rle_tokens(
    sequence: str,
    dot_bracket: str,
    *,
    split_helices: bool = True,
) -> list[str]:
    """Run-length quantized covariation-invariant dual-channel tokens (e.g. ``['SW2', 'HR2', 'sW2']``)."""
    base_tokens = covariation_tokens(sequence, dot_bracket)
    n = len(base_tokens)
    if n == 0:
        return []
    partner = parse_dot_bracket(dot_bracket)

    rle: list[str] = []
    run_start = 0
    for i in range(1, n + 1):
        break_run = (
            i == n
            or base_tokens[i] != base_tokens[run_start]
            or (
                split_helices
                and base_tokens[i][0] in ("S", "s")
                and partner[i] != partner[i - 1] - 1
            )
        )

        if break_run:
            tok = base_tokens[run_start]
            run_len = i - run_start
            rle.append(f"{tok}{_context_length_bin(tok[0], run_len)}")
            run_start = i

    return rle
