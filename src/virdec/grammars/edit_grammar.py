"""MDL-priced Approximate / Edit-Tolerant Grammar Induction (G4).

Implements Cherniavsky & Ladner's untried approximate grammar paradigm ``A -> X [editop]``
over RNA structural and covariation-invariant token streams:

1. Domain-grounded RNA token metric ``token_dist(t1, t2)``:
   - ``0.0`` for exact token match.
   - ``0.5`` for same structural class (``S, s, H, B, I, M, E``) with adjacent length bin
     (``|bin1 - bin2| == 1``) or compatible pairing/base subclass (``SW <-> SO``, ``HR <-> HY``).
   - ``inf`` across incompatible structural classes (e.g. hairpin ``H`` vs stem-open ``S``).
2. Bounded RNA-aware edit alignment supporting substitutions, short-loop/bulge indels,
   and 1-step biological helix bulge/wobble splits (``S5 <-> S3 B1 S2`` or ``SW4 <-> SW2 SO1 SW2``).
3. Two-stage Edit Grammar Induction:
   - Stage 1: Exact Re-Pair induction + extraction of recurring structural motifs
     (lengths 2..12), indexed by bulge-collapsed structural skeletons.
   - Stage 2: Exact MDL-gated consolidation merging near-equivalent variants into
     canonical edit-grammar templates ``T -> canonical_rhs`` with explicit per-variant
     edit scripts ``editop`` strictly whenever ``delta_dl_bits < 0``.
4. Soft MDL template activation weighted by ``exp(-beta * edit_bits)`` pooled over
   Boltzmann ensembles, plus per-sequence Boltzmann-ensemble MDL decoy scoring.
"""

from __future__ import annotations

import functools
import math
from collections import Counter, defaultdict
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.sparse import csr_matrix

from virdec.grammars.repair import RePairGrammar, induce_repair_grammar

_STRUCT_TYPES = frozenset({"S", "s", "H", "B", "I", "M", "E"})
_BULGE_LIKE = frozenset({"B", "I"})
_LOOP_TYPES = frozenset({"H", "B", "I", "M", "E"})
_PAIR_COMPAT = frozenset({"W", "O"})
_BASE_COMPAT = frozenset({"R", "Y"})


@functools.lru_cache(maxsize=4096)
def parse_rna_token(token: str) -> tuple[str, str, int]:
    """Parse a structural or covariation token into ``(struct_type, sub_class, length_bin)``.

    Examples:
        ``'S3'``  -> ``('S', '', 3)``
        ``'SW4'`` -> ``('S', 'W', 4)``
        ``'HR2'`` -> ``('H', 'R', 2)``
        ``'['``   -> ``('[', '', 0)``
    """
    if not token:
        return ("", "", 0)
    typ = token[0]
    if typ not in _STRUCT_TYPES:
        return (token, "", 0)
    rest = token[1:]
    if not rest:
        return (typ, "", 0)
    if rest.isdigit():
        return (typ, "", int(rest))
    if len(rest) >= 2 and rest[-1].isdigit():
        # Split trailing digits as bin, prefix as subclass (e.g. 'W' in 'SW3')
        idx = len(rest) - 1
        while idx > 0 and rest[idx - 1].isdigit():
            idx -= 1
        return (typ, rest[:idx], int(rest[idx:]))
    return (typ, rest, 0)


@functools.lru_cache(maxsize=65536)
def token_dist(t1: str, t2: str) -> float:
    """Domain-grounded substitution distance between two RNA structural/covariation tokens.

    - ``0.0`` if identical.
    - ``0.5`` if same structural type and adjacent length bin (``|b1 - b2| == 1``)
      or compatible pairing/base subclass (``SW`` vs ``SO``, ``HR`` vs ``HY``).
    - ``inf`` across incompatible structural classes (e.g. ``H2`` vs ``S2`` or ``S3`` vs ``s3``).
    """
    if t1 == t2:
        return 0.0
    typ1, sub1, bin1 = parse_rna_token(t1)
    typ2, sub2, bin2 = parse_rna_token(t2)
    if typ1 != typ2:
        return math.inf
    if bin1 == 0 or bin2 == 0:
        return math.inf

    d_bin = abs(bin1 - bin2)
    if d_bin >= 3:
        return math.inf

    if sub1 == sub2:
        d_sub = 0.0
    elif (sub1 in _PAIR_COMPAT and sub2 in _PAIR_COMPAT) or (
        sub1 in _BASE_COMPAT and sub2 in _BASE_COMPAT
    ):
        d_sub = 0.5
    else:
        d_sub = 0.75

    if d_bin == 0:
        return d_sub
    if d_bin == 1:
        return 0.5 + 0.5 * d_sub
    # d_bin == 2
    return 1.0 + 0.5 * d_sub


@functools.lru_cache(maxsize=4096)
def indel_cost(token: str) -> float:
    """Domain-grounded insertion/deletion cost for one RNA structural/covariation token."""
    typ, sub, length_bin = parse_rna_token(token)
    if typ in ("B", "I", "M", "E"):
        if length_bin <= 1:
            return 0.75
        if length_bin == 2:
            return 1.0
        return 1.5
    if typ in ("S", "s"):
        if sub == "O" and length_bin <= 1:
            return 0.75
        if length_bin <= 1:
            return 1.0
        return 1.5
    return 1.5


def _is_helix_interruption(token: str) -> bool:
    """Return True if ``token`` can interrupt a single stem (small bulge/internal/wobble)."""
    typ, sub, length_bin = parse_rna_token(token)
    if typ in _BULGE_LIKE and length_bin <= 2:
        return True
    return typ in ("S", "s") and sub == "O" and length_bin <= 1


def _can_bulge_split(stem_tok: str, left_tok: str, mid_tok: str, right_tok: str) -> bool:
    """Check if ``stem_tok`` can biologically split into ``(left_tok, mid_tok, right_tok)``."""
    t_s, sub_s, b_s = parse_rna_token(stem_tok)
    if t_s not in ("S", "s") or b_s < 2:
        return False
    t_l, sub_l, b_l = parse_rna_token(left_tok)
    t_r, sub_r, b_r = parse_rna_token(right_tok)
    if t_l != t_s or t_r != t_s:
        return False
    if not _is_helix_interruption(mid_tok):
        return False
    # If mid_tok is a wobble stem, ensure its direction matches the stem
    t_m, _, _ = parse_rna_token(mid_tok)
    if t_m in ("S", "s") and t_m != t_s:
        return False
    # Check subclass compatibility on left/right stems
    if sub_s and sub_l and sub_l != sub_s and not (sub_l in _PAIR_COMPAT and sub_s in _PAIR_COMPAT):
        return False
    if sub_s and sub_r and sub_r != sub_s and not (sub_r in _PAIR_COMPAT and sub_s in _PAIR_COMPAT):
        return False
    # Combined length bins must plausibly account for the unsplit stem
    return (b_l + b_r) >= max(2, b_s - 1) and b_l <= b_s and b_r <= b_s


def _can_loop_split(loop_tok: str, left_tok: str, right_tok: str) -> bool:
    """Check if a single loop token (e.g. ``HR2``) splits into two same-type loop runs (``HR1 HY1``)."""
    t0, _, b0 = parse_rna_token(loop_tok)
    if t0 not in _LOOP_TYPES or b0 == 0:
        return False
    t1, _, b1 = parse_rna_token(left_tok)
    t2, _, b2 = parse_rna_token(right_tok)
    return t1 == t0 and t2 == t0 and b1 <= b0 and b2 <= b0 and (b1 + b2) >= max(2, b0)


@dataclass(frozen=True)
class EditOp:
    """One atomic edit operation transforming a canonical template into a variant phrase."""

    op: str  # 'sub' | 'ins' | 'del' | 'split' | 'merge'
    pos: int  # 0-based position in canonical template
    src: tuple[str, ...]
    dst: tuple[str, ...]
    cost: float


def bounded_rna_edit_alignment(
    src: tuple[str, ...],
    dst: tuple[str, ...],
    *,
    max_cost: float = 2.0,
) -> tuple[float, tuple[EditOp, ...]] | None:
    """Compute minimum-cost RNA edit script transforming ``src`` -> ``dst`` within ``max_cost``.

    Supports:
      - Exact match (cost 0.0)
      - Token substitution via ``token_dist``
      - Token insertion / deletion via ``indel_cost``
      - 1-step biological helix bulge/wobble split (``S5 -> S3 B1 S2``, cost 1.0)
      - 1-step biological helix bulge/wobble merge (``S3 B1 S2 -> S5``, cost 1.0)

    Returns ``(total_cost, edit_ops)`` or ``None`` if no script has cost ``<= max_cost``.
    """
    if src == dst:
        return (0.0, ())
    m = len(src)
    n = len(dst)
    if abs(m - n) > 4:
        return None

    inf = math.inf
    dp = [[inf] * (n + 1) for _ in range(m + 1)]
    back: list[list[tuple[int, int, str, float] | None]] = [
        [None] * (n + 1) for _ in range(m + 1)
    ]
    dp[0][0] = 0.0

    for i in range(m + 1):
        for j in range(n + 1):
            cur = dp[i][j]
            if cur > max_cost + 1e-12:
                continue

            # Substitution / exact match
            if i < m and j < n:
                d = token_dist(src[i], dst[j])
                if d < inf:
                    nc = cur + d
                    if nc <= max_cost + 1e-12 and nc < dp[i + 1][j + 1]:
                        dp[i + 1][j + 1] = nc
                        back[i + 1][j + 1] = (i, j, "match" if d == 0.0 else "sub", d)

            # Deletion from src
            if i < m:
                dc = indel_cost(src[i])
                nc = cur + dc
                if nc <= max_cost + 1e-12 and nc < dp[i + 1][j]:
                    dp[i + 1][j] = nc
                    back[i + 1][j] = (i, j, "del", dc)

            # Insertion into dst
            if j < n:
                ic = indel_cost(dst[j])
                nc = cur + ic
                if nc <= max_cost + 1e-12 and nc < dp[i][j + 1]:
                    dp[i][j + 1] = nc
                    back[i][j + 1] = (i, j, "ins", ic)

            # Biological helix split: src[i] -> (dst[j], dst[j+1], dst[j+2])
            if i < m and j + 2 < n:
                nc = cur + 1.0
                if (
                    nc <= max_cost + 1e-12
                    and nc < dp[i + 1][j + 3]
                    and _can_bulge_split(src[i], dst[j], dst[j + 1], dst[j + 2])
                ):
                    dp[i + 1][j + 3] = nc
                    back[i + 1][j + 3] = (i, j, "split", 1.0)

            # Biological helix merge: (src[i], src[i+1], src[i+2]) -> dst[j]
            if i + 2 < m and j < n:
                nc = cur + 1.0
                if (
                    nc <= max_cost + 1e-12
                    and nc < dp[i + 3][j + 1]
                    and _can_bulge_split(dst[j], src[i], src[i + 1], src[i + 2])
                ):
                    dp[i + 3][j + 1] = nc
                    back[i + 3][j + 1] = (i, j, "merge", 1.0)

            # Same-loop purine/pyrimidine run split: src[i] (e.g. HR2) -> (dst[j], dst[j+1]) (e.g. HR1 HY1)
            if i < m and j + 1 < n:
                nc = cur + 0.75
                if (
                    nc <= max_cost + 1e-12
                    and nc < dp[i + 1][j + 2]
                    and _can_loop_split(src[i], dst[j], dst[j + 1])
                ):
                    dp[i + 1][j + 2] = nc
                    back[i + 1][j + 2] = (i, j, "loop_split", 0.75)

            # Same-loop purine/pyrimidine run merge: (src[i], src[i+1]) -> dst[j]
            if i + 1 < m and j < n:
                nc = cur + 0.75
                if (
                    nc <= max_cost + 1e-12
                    and nc < dp[i + 2][j + 1]
                    and _can_loop_split(dst[j], src[i], src[i + 1])
                ):
                    dp[i + 2][j + 1] = nc
                    back[i + 2][j + 1] = (i, j, "loop_merge", 0.75)

    total_cost = dp[m][n]
    if total_cost > max_cost + 1e-12:
        return None

    ops: list[EditOp] = []
    ci, cj = m, n
    while ci > 0 or cj > 0:
        step = back[ci][cj]
        if step is None:
            return None
        pi, pj, kind, cost = step
        if kind != "match":
            ops.append(
                EditOp(
                    op=kind,
                    pos=pi,
                    src=src[pi:ci],
                    dst=dst[pj:cj],
                    cost=cost,
                )
            )
        ci, cj = pi, pj
    ops.reverse()
    return (total_cost, tuple(ops))


def compute_edit_patch_bits(
    src_len: int,
    ops: tuple[EditOp, ...],
    token_info_bits: dict[str, float],
    default_tok_bits: float = 4.5,
) -> float:
    """Exact MDL bit cost of encoding an edit script ``ops`` relative to a template."""
    if not ops:
        return 0.0
    pos_bits = math.log2(max(2, src_len + 1))
    # 1-bit edit flag + gamma-like count header
    bits = 1.0 + math.log2(len(ops) + 1.0)
    for op in ops:
        bits += pos_bits
        if op.op == "sub":
            # Adjacent bin shift or compatible subclass flip takes ~1.5 bits (tag + sign)
            bits += 1.5 if op.cost <= 0.5 + 1e-9 else 2.5
        elif op.op == "del":
            bits += 1.5
        elif op.op == "ins":
            tok = op.dst[0]
            bits += 1.5 + token_info_bits.get(tok, default_tok_bits)
        elif op.op == "split":
            mid_tok = op.dst[1]
            # Op tag (2) + split ratio (~2.3) + half-entropy bulge/wobble tag
            bits += 4.3 + 0.5 * token_info_bits.get(mid_tok, default_tok_bits)
        elif op.op == "merge":
            bits += 3.5
        elif op.op in ("loop_split", "loop_merge"):
            bits += 2.5
    return bits


def collapsed_structural_skeleton(phrase: Sequence[str]) -> str:
    """Bulge/internal-collapsed structural skeleton for O(1) candidate bucketing.

    Drops ``B`` and ``I`` interruptions and collapses consecutive identical structural
    types (``SS -> S``, ``ss -> s``, ``HH -> H``, ``MM -> M``, ``EE -> E``), so
    ``S3 H2 s3``, ``S4 H2 s4``, ``S3 B1 S2 H2 s5``, ``SW3 SO1 SW2 HR2 sW4``, and
    ``SW3 HR1 HY1 sW3`` all map cleanly to ``'SHs'``.
    """
    out: list[str] = []
    for tok in phrase:
        typ, _, _ = parse_rna_token(tok)
        if typ in _BULGE_LIKE:
            continue
        if out and out[-1] == typ:
            continue
        out.append(typ)
    return "".join(out)


def _has_paired_or_loop_core(phrase: Sequence[str]) -> bool:
    """Return True if phrase contains at least one paired stem or hairpin/multiloop token."""
    for tok in phrase:
        typ, _, _ = parse_rna_token(tok)
        if typ in ("S", "s", "H", "M"):
            return True
    return False


@dataclass(frozen=True)
class EditVariant:
    """One variant phrase consolidated under an approximate edit-grammar template."""

    phrase: tuple[str, ...]
    count: int
    edit_cost: float
    edit_bits: float
    edit_ops: tuple[EditOp, ...]
    mdl_bits_saved: float


@dataclass
class EditTemplate:
    """One MDL-induced approximate edit-grammar template ``T -> canonical_rhs [editop]``."""

    template_id: int
    canonical_rhs: tuple[str, ...]
    skeleton: str
    canonical_count: int
    total_count: int
    variants: dict[tuple[str, ...], EditVariant]
    canonical_def_bits: float
    mdl_bits_saved: float

    @property
    def n_variants(self) -> int:
        return len(self.variants)


@dataclass
class EditGrammar:
    """Two-stage MDL-priced Approximate / Edit Grammar over RNA structural token streams."""

    stage1_repair: RePairGrammar
    templates: list[EditTemplate]
    variant_to_templates: dict[tuple[str, ...], list[tuple[int, float, float]]]
    skeleton_to_templates: dict[str, list[int]]
    token_info_bits: dict[str, float]
    default_tok_bits: float
    max_edit_cost: float
    total_merge_mdl_saved: float
    n_merged_variants: int
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def n_templates(self) -> int:
        return len(self.templates)


def _phrase_def_bits(
    phrase: tuple[str, ...],
    token_info_bits: dict[str, float],
    default_tok_bits: float,
) -> float:
    return sum(token_info_bits.get(tok, default_tok_bits) for tok in phrase)


def _extract_candidate_phrases(
    corpus_sequences: Sequence[Sequence[str]],
    repair_grammar: RePairGrammar,
    *,
    min_len: int = 2,
    max_len: int = 12,
    ngram_min_len: int = 3,
    ngram_max_len: int = 7,
    max_candidates: int = 6000,
    max_per_bucket: int = 64,
) -> tuple[dict[tuple[str, ...], int], set[tuple[str, ...]]]:
    """Extract Stage-1 Re-Pair rule expansions + skeleton-supported structural motifs."""
    phrase_counts: Counter[tuple[str, ...]] = Counter()
    repair_phrases: set[tuple[str, ...]] = set()

    # 1. All Stage-1 exact Re-Pair rule expansions in [min_len, max_len]
    vocab = repair_grammar.vocab
    for rule in repair_grammar.rules.values():
        if min_len <= rule.expanded_len <= max_len:
            pt = tuple(vocab[t] for t in rule.expanded_tokens)
            phrase_counts[pt] += rule.count
            repair_phrases.add(pt)

            # 2. Contiguous structural motifs of length [ngram_min_len, ngram_max_len]
    # Focus on clean structural cores starting/ending on stems or hairpins (S, s, H)
    ngram_counts: Counter[tuple[str, ...]] = Counter()
    skeleton_totals: Counter[str] = Counter()
    core_ends = ("S", "s", "H")
    for seq in corpus_sequences:
        n = len(seq)
        if n < ngram_min_len:
            continue
        seq_t = tuple(seq)
        hi = min(ngram_max_len, n)
        for length in range(ngram_min_len, hi + 1):
            for i in range(n - length + 1):
                sub = seq_t[i : i + length]
                if sub[0][0] not in core_ends or sub[-1][0] not in core_ends:
                    continue
                if not _has_paired_or_loop_core(sub):
                    continue
                ngram_counts[sub] += 1

    for phrase, cnt in ngram_counts.items():
        skel = collapsed_structural_skeleton(phrase)
        skeleton_totals[skel] += cnt

    # Keep n-grams that either recur identically (cnt >= 2) OR share a skeleton with another motif!
    for phrase, cnt in ngram_counts.items():
        if (
            cnt >= 2 or skeleton_totals[collapsed_structural_skeleton(phrase)] >= 2
        ) and (phrase not in phrase_counts or cnt > phrase_counts[phrase]):
            phrase_counts[phrase] = cnt

    # Group by collapsed skeleton and cap bucket size + total candidates deterministically
    by_skel: dict[str, list[tuple[tuple[str, ...], int]]] = defaultdict(list)
    for phrase, cnt in phrase_counts.items():
        by_skel[collapsed_structural_skeleton(phrase)].append((phrase, cnt))

    kept: dict[tuple[str, ...], int] = {}
    scored_all: list[tuple[float, tuple[str, ...], int]] = []
    for skel, items in by_skel.items():
        # Prioritize higher count and longer phrases (and exact Re-Pair rules)
        items.sort(
            key=lambda kv: (
                -(kv[1] * len(kv[0]) * (1.25 if kv[0] in repair_phrases else 1.0)),
                kv[0],
            )
        )
        for phrase, cnt in items[:max_per_bucket]:
            score = float(cnt * len(phrase)) * (1.25 if phrase in repair_phrases else 1.0)
            scored_all.append((score, phrase, cnt))

    scored_all.sort(key=lambda x: (-x[0], x[1]))
    for _, phrase, cnt in scored_all[:max_candidates]:
        kept[phrase] = cnt

    return kept, repair_phrases


def induce_edit_grammar(
    corpus_sequences: Sequence[Sequence[str]],
    *,
    min_count: int = 2,
    use_mdl: bool = True,
    max_edit_cost: float = 2.0,
    min_len: int = 2,
    max_len: int = 12,
    ngram_min_len: int = 3,
    ngram_max_len: int = 7,
    max_candidates: int = 6000,
    max_per_bucket: int = 64,
    max_templates_per_bucket: int = 24,
) -> EditGrammar:
    """Two-stage MDL-priced Approximate / Edit Grammar induction over RNA token streams.

    Stage 1: Induce exact Re-Pair grammar ``R_k`` over ``corpus_sequences``.
    Stage 2: Consolidate near-equivalent rules & structural motifs within each
    collapsed-skeleton bucket into approximate edit-grammar templates ``T -> canonical_rhs``
    with explicit ``editop`` patches whenever exact MDL strictly improves (``delta_dl < 0``).
    """
    stage1 = induce_repair_grammar(corpus_sequences, min_count=min_count, use_mdl=use_mdl)

    # Empirical token self-information (-log2 p(t)) for exact MDL phrase & patch costing
    tok_counts: Counter[str] = Counter()
    total_toks = 0
    for seq in corpus_sequences:
        for tok in seq:
            tok_counts[tok] += 1
            total_toks += 1
    denom = float(max(1, total_toks))
    vocab_n = max(2, len(tok_counts))
    token_info_bits: dict[str, float] = {
        tok: -math.log2(cnt / denom) for tok, cnt in tok_counts.items()
    }
    default_tok_bits = math.log2(float(vocab_n))

    candidates, repair_phrases = _extract_candidate_phrases(
        corpus_sequences,
        stage1,
        min_len=min_len,
        max_len=max_len,
        ngram_min_len=ngram_min_len,
        ngram_max_len=ngram_max_len,
        max_candidates=max_candidates,
        max_per_bucket=max_per_bucket,
    )

    # Bucket candidates by collapsed structural skeleton
    buckets: dict[str, list[tuple[tuple[str, ...], int]]] = defaultdict(list)
    for phrase, cnt in candidates.items():
        buckets[collapsed_structural_skeleton(phrase)].append((phrase, cnt))

    # Effective rule-table size for exact pointer & header costing (avoid overlapping-ngram dilution)
    eff_dict_size = max(2, vocab_n + max(stage1.n_rules, len(buckets)))
    rule_header_bits = math.log2(float(eff_dict_size))
    template_occ_pool = float(max(1, sum(cnt for _, cnt in candidates.items())))

    templates: list[EditTemplate] = []
    variant_to_templates: dict[tuple[str, ...], list[tuple[int, float, float]]] = defaultdict(list)
    skeleton_to_templates: dict[str, list[int]] = defaultdict(list)
    total_merge_mdl_saved = 0.0
    n_merged_variants = 0

    for skel in sorted(buckets.keys()):
        items = buckets[skel]
        # Canonical templates chosen greedily by highest (count * info_bits)
        items.sort(
            key=lambda kv: (
                -(
                    kv[1]
                    * _phrase_def_bits(kv[0], token_info_bits, default_tok_bits)
                    * (1.15 if kv[0] in repair_phrases else 1.0)
                ),
                kv[0],
            )
        )

        bucket_templates: list[EditTemplate] = []
        bucket_phrases: list[tuple[tuple[str, ...], int]] = []
        for phrase, cnt in items:
            bucket_phrases.append((phrase, cnt))
            def_bits_p = _phrase_def_bits(phrase, token_info_bits, default_tok_bits)
            ptr_bits_p = -math.log2(max(1.0, float(cnt)) / template_occ_pool)
            standalone_cost = def_bits_p + rule_header_bits + float(cnt) * ptr_bits_p

            best_tpl: EditTemplate | None = None
            best_saved = 0.0
            best_alignment: tuple[float, tuple[EditOp, ...]] | None = None
            best_patch_bits = math.inf
            best_edit_cost = math.inf

            # Pointer cost to reference an existing template in this grammar
            n_tpl_now = max(2, len(templates))
            tpl_index_bits = math.log2(float(n_tpl_now))

            for tpl in bucket_templates[:max_templates_per_bucket]:
                aligned = bounded_rna_edit_alignment(
                    tpl.canonical_rhs, phrase, max_cost=max_edit_cost
                )
                if aligned is None:
                    continue
                e_cost, e_ops = aligned
                patch_bits = compute_edit_patch_bits(
                    len(tpl.canonical_rhs), e_ops, token_info_bits, default_tok_bits
                )

                # Cost Option A: derived edit-grammar rule `A -> T [editop]`
                ptr_bits_t = min(
                    tpl_index_bits,
                    -math.log2(max(1.0, float(tpl.total_count)) / template_occ_pool),
                )
                derived_cost = ptr_bits_t + patch_bits + float(cnt) * ptr_bits_p

                # Cost Option B: inline per-instance template pointer + edit patch
                ptr_bits_merged = min(
                    tpl_index_bits,
                    -math.log2(max(1.0, float(tpl.total_count + cnt)) / template_occ_pool),
                )
                inline_cost = float(cnt) * (ptr_bits_merged + patch_bits)

                merged_cost = min(derived_cost, inline_cost)
                bits_saved = standalone_cost - merged_cost
                if bits_saved > 1e-9 and (
                    e_cost < best_edit_cost - 1e-9
                    or (
                        abs(e_cost - best_edit_cost) <= 1e-9
                        and (
                            bits_saved > best_saved
                            or (bits_saved == best_saved and best_tpl is not None
                                and tpl.canonical_rhs < best_tpl.canonical_rhs)
                        )
                    )
                ):
                    best_saved = bits_saved
                    best_tpl = tpl
                    best_alignment = aligned
                    best_patch_bits = patch_bits
                    best_edit_cost = e_cost

            if best_tpl is not None and best_alignment is not None:
                e_cost, e_ops = best_alignment
                best_tpl.variants[phrase] = EditVariant(
                    phrase=phrase,
                    count=cnt,
                    edit_cost=e_cost,
                    edit_bits=best_patch_bits,
                    edit_ops=e_ops,
                    mdl_bits_saved=best_saved,
                )
                best_tpl.total_count += cnt
                best_tpl.mdl_bits_saved += best_saved
                variant_to_templates[phrase].append(
                    (best_tpl.template_id, e_cost, best_patch_bits)
                )
                total_merge_mdl_saved += best_saved
                n_merged_variants += 1
            else:
                tid = len(templates)
                exact_var = EditVariant(
                    phrase=phrase,
                    count=cnt,
                    edit_cost=0.0,
                    edit_bits=0.0,
                    edit_ops=(),
                    mdl_bits_saved=max(0.0, float(cnt - 1) * max(0.0, def_bits_p - ptr_bits_p)),
                )
                tpl = EditTemplate(
                    template_id=tid,
                    canonical_rhs=phrase,
                    skeleton=skel,
                    canonical_count=cnt,
                    total_count=cnt,
                    variants={phrase: exact_var},
                    canonical_def_bits=def_bits_p,
                    mdl_bits_saved=exact_var.mdl_bits_saved,
                )
                templates.append(tpl)
                bucket_templates.append(tpl)
                skeleton_to_templates[skel].append(tid)
                variant_to_templates[phrase].append((tid, 0.0, 0.0))

        # Soft multi-template neighborhood linking within the same structural skeleton bucket:
        # prevents greedy order-dependence (e.g. S3 H2 s3 absorbed into S2 H1 s2 still links to S4 H2 s4)
        if len(bucket_templates) >= 2:
            for phrase, _ in bucket_phrases:
                existing_tids = {tid for tid, _, _ in variant_to_templates[phrase]}
                for tpl in bucket_templates[:max_templates_per_bucket]:
                    if tpl.template_id in existing_tids:
                        continue
                    aligned = bounded_rna_edit_alignment(
                        tpl.canonical_rhs, phrase, max_cost=max_edit_cost
                    )
                    if aligned is None:
                        continue
                    e_cost, e_ops = aligned
                    patch_bits = compute_edit_patch_bits(
                        len(tpl.canonical_rhs), e_ops, token_info_bits, default_tok_bits
                    )
                    variant_to_templates[phrase].append(
                        (tpl.template_id, e_cost, patch_bits)
                    )

    # Secondary cross-assignment: allow existing variants to softly link to other compatible
    # templates in the same bucket (capped) so overlapping structural families share support
    return EditGrammar(
        stage1_repair=stage1,
        templates=templates,
        variant_to_templates=dict(variant_to_templates),
        skeleton_to_templates=dict(skeleton_to_templates),
        token_info_bits=token_info_bits,
        default_tok_bits=default_tok_bits,
        max_edit_cost=max_edit_cost,
        total_merge_mdl_saved=total_merge_mdl_saved,
        n_merged_variants=n_merged_variants,
        metadata={
            "n_stage1_rules": stage1.n_rules,
            "n_candidates": len(candidates),
            "n_templates": len(templates),
            "n_merged_variants": n_merged_variants,
            "n_skeleton_buckets": len(skeleton_to_templates),
            "total_merge_mdl_saved": round(total_merge_mdl_saved, 4),
        },
    )


def build_edit_template_matrix(
    edit_grammar: EditGrammar,
    ensembles: Sequence[Sequence[tuple[Sequence[str], float]]],
    *,
    beta: float = 0.12,
    alpha_len: float = 0.4,
    ngram_min_len: int = 3,
    ngram_max_len: int = 7,
    include_stage1_rules: bool = True,
    stage1_weight: float = 0.5,
    sublinear_tf: bool = True,
    match_unseen_variants: bool = True,
    max_bucket_probe: int = 6,
    min_df: int = 2,
) -> csr_matrix:
    """Map each RNA sequence's Boltzmann ensemble to a soft MDL edit-template feature vector.

    Every sequence activates each matching edit-grammar template ``T`` with soft MDL
    likelihood weight ``p_m * exp(-beta * edit_bits)`` (exact match = ``1.0``, edit match
    penalized by exact edit-patch bit cost), weighted by template IDF and MDL savings,
    and L2-normalized.
    """
    n_seqs = len(ensembles)
    n_tpl = edit_grammar.n_templates
    stage1 = edit_grammar.stage1_repair
    n_s1 = stage1.n_rules if include_stage1_rules else 0
    n_features = n_tpl + n_s1
    if n_seqs == 0 or n_features == 0:
        return csr_matrix((n_seqs, max(n_features, 1)), dtype=np.float32)

    # Precompute exp(-beta * edit_bits) once for every known variant
    precomp_var_map: dict[tuple[str, ...], list[tuple[int, float]]] = {
        phrase: [(tid, math.exp(-beta * ebits)) for tid, _, ebits in hits]
        for phrase, hits in edit_grammar.variant_to_templates.items()
    }
    skel_map = edit_grammar.skeleton_to_templates
    templates = edit_grammar.templates
    tok_bits = edit_grammar.token_info_bits
    def_tok = edit_grammar.default_tok_bits
    max_ec = edit_grammar.max_edit_cost

    # Cache on-the-fly edit matches for unseen phrases
    unseen_cache: dict[tuple[str, ...], list[tuple[int, float]]] = {}

    def _lookup_phrase_activations(phrase: tuple[str, ...]) -> list[tuple[int, float]]:
        hit = precomp_var_map.get(phrase)
        if hit is not None:
            return hit
        if not match_unseen_variants:
            return []
        cached = unseen_cache.get(phrase)
        if cached is not None:
            return cached
        skel = collapsed_structural_skeleton(phrase)
        cand_tids = skel_map.get(skel)
        if not cand_tids:
            unseen_cache[phrase] = []
            return []
        matches: list[tuple[int, float]] = []
        for tid in cand_tids[:max_bucket_probe]:
            tpl = templates[tid]
            aligned = bounded_rna_edit_alignment(tpl.canonical_rhs, phrase, max_cost=max_ec)
            if aligned is not None:
                _, e_ops = aligned
                ebits = compute_edit_patch_bits(
                    len(tpl.canonical_rhs), e_ops, tok_bits, def_tok
                )
                matches.append((tid, math.exp(-beta * ebits)))
        unseen_cache[phrase] = matches
        return matches

    vsz = stage1.vocab_size
    s1_rules = stage1.rules
    s1_vocab = stage1.vocab

    doc_features: list[dict[int, float]] = []
    df = np.zeros(n_features, dtype=np.float64)

    for ens in ensembles:
        acc: dict[int, float] = {}
        for tokens, prob in ens:
            if prob <= 0.0 or not tokens:
                continue
            seq_t = tuple(tokens)
            m = len(seq_t)

            # 1. Stage-1 exact Re-Pair derivation -> both template hits & exact hierarchical rules
            parsed = stage1.parse_sequence(seq_t)
            for sym in parsed:
                if sym >= vsz:
                    rule = s1_rules[sym]
                    if include_stage1_rules:
                        col = n_tpl + (sym - vsz)
                        acc[col] = acc.get(col, 0.0) + prob
                        for d_rid, d_mult in rule.descendant_counts:
                            d_col = n_tpl + (d_rid - vsz)
                            acc[d_col] = acc.get(d_col, 0.0) + prob * d_mult
                    if 2 <= rule.expanded_len <= 12:
                        exp_p = tuple(s1_vocab[t] for t in rule.expanded_tokens)
                        for tid, soft_w in _lookup_phrase_activations(exp_p):
                            acc[tid] = acc.get(tid, 0.0) + prob * soft_w

            # 2. Structural motif n-grams -> soft MDL edit-template activations
            hi = min(ngram_max_len, m)
            core_ends = ("S", "s", "H")
            for length in range(ngram_min_len, hi + 1):
                for i in range(m - length + 1):
                    sub = seq_t[i : i + length]
                    if sub[0][0] not in core_ends or sub[-1][0] not in core_ends:
                        continue
                    if not _has_paired_or_loop_core(sub):
                        continue
                    for tid, soft_w in _lookup_phrase_activations(sub):
                        acc[tid] = acc.get(tid, 0.0) + prob * soft_w

        for col, val in acc.items():
            if val > 0.0:
                df[col] += 1.0
        doc_features.append(acc)

    idf = np.log((n_seqs + 1.0) / (df + 1.0)) + 1.0
    eff_min_df = min_df if n_seqs >= 2 else 1
    col_weights = np.zeros(n_features, dtype=np.float64)
    for tid, tpl in enumerate(templates):
        if df[tid] < eff_min_df:
            continue
        mdl_factor = math.log1p(max(0.0, tpl.mdl_bits_saved))
        if mdl_factor <= 0.0:
            mdl_factor = 1.0
        len_boost = 1.0 + alpha_len * math.log1p(len(tpl.canonical_rhs))
        col_weights[tid] = idf[tid] * mdl_factor * len_boost

    if include_stage1_rules:
        for rid, rule in s1_rules.items():
            col = n_tpl + (rid - vsz)
            if df[col] < eff_min_df:
                continue
            mdl_factor = math.log1p(max(0.0, rule.mdl_bits_saved))
            if mdl_factor <= 0.0:
                mdl_factor = 1.0
            col_weights[col] = (
                stage1_weight * idf[col] * mdl_factor * (1.0 + 0.5 * math.log1p(float(rule.depth)))
            )

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    for i, acc in enumerate(doc_features):
        if not acc:
            continue
        r_cols: list[int] = []
        r_vals: list[float] = []
        norm_sq = 0.0
        for col, tf in acc.items():
            w = col_weights[col]
            if w <= 0.0:
                continue
            tf_s = math.log1p(tf) if sublinear_tf else tf
            v = tf_s * w
            if v > 0.0:
                r_cols.append(col)
                r_vals.append(v)
                norm_sq += v * v
        if norm_sq > 0.0:
            inv_n = 1.0 / math.sqrt(norm_sq)
            rows.extend([i] * len(r_cols))
            cols.extend(r_cols)
            vals.extend(v * inv_n for v in r_vals)

    return csr_matrix(
        (np.array(vals, dtype=np.float32), (rows, cols)),
        shape=(n_seqs, n_features),
        dtype=np.float32,
    )


def edit_grammar_similarity_matrix(
    edit_grammar: EditGrammar,
    ensembles: Sequence[Sequence[tuple[Sequence[str], float]]],
    *,
    beta: float = 0.12,
    alpha_len: float = 0.4,
    include_stage1_rules: bool = True,
    stage1_weight: float = 0.5,
    sublinear_tf: bool = True,
    match_unseen_variants: bool = True,
    min_df: int = 2,
) -> np.ndarray:
    """Compute symmetric ``(N, N)`` float32 similarity matrix via soft MDL edit-grammar templates."""
    X = build_edit_template_matrix(
        edit_grammar,
        ensembles,
        beta=beta,
        alpha_len=alpha_len,
        include_stage1_rules=include_stage1_rules,
        stage1_weight=stage1_weight,
        sublinear_tf=sublinear_tf,
        match_unseen_variants=match_unseen_variants,
        min_df=min_df,
    )
    n = X.shape[0]
    sim = (X @ X.T).toarray().astype(np.float32)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    if n > 0:
        np.fill_diagonal(sim, 1.0)
    return sim


def score_sequence_ensemble_edit_mdl(
    boltzmann_token_streams: Sequence[Sequence[str]],
    *,
    max_edit_cost: float = 2.0,
) -> dict[str, float]:
    """Per-sequence Boltzmann-ensemble MDL compression & edit-template reuse metrics (Task 1C).

    Compresses the sequence's own ``K`` Boltzmann sampled token streams together (zero
    cross-sequence leakage, completely symmetric between real RNAs and shuffled decoys):
      - ``bits_per_token``: exact Re-Pair KT MDL bits per structural token across the ensemble.
      - ``compression_gain``: ``1 - DL(G_repair) / DL(raw)``.
      - ``edit_mdl_gain``: total compression gain after Stage-2 edit-grammar consolidation.
      - ``rule_reuse_density``: fraction of ensemble tokens explained by induced grammar rules.
      - ``ensemble_structure_consistency``: ``1 - (unique_structures - 1) / max(1, K - 1)``.
    """
    k_samples = len(boltzmann_token_streams)
    if k_samples == 0:
        return {
            "bits_per_token": 0.0,
            "compression_gain": 0.0,
            "edit_mdl_gain": 0.0,
            "rule_reuse_density": 0.0,
            "ensemble_structure_consistency": 0.0,
        }

    g = induce_repair_grammar(boltzmann_token_streams, min_count=2, use_mdl=True)
    raw_bits = g.raw_mdl_bits
    total_toks = g.total_raw_tokens

    # Fraction of original token positions covered by at least one non-terminal rule
    vsz = g.vocab_size
    covered_tokens = 0
    for comp_seq in g.compressed_sequences:
        for sym in comp_seq:
            if sym >= vsz:
                covered_tokens += g.rules[sym].expanded_len
    rule_reuse_density = covered_tokens / float(total_toks) if total_toks > 0 else 0.0

    # Stage-2 edit-grammar ensemble compression gain:
    # Encode each Boltzmann sample relative to the mode (most frequent) fold as
    # `S_m -> S_mode [editop]` and measure exact fraction of raw ensemble bits saved!
    counts = Counter(tuple(s) for s in boltzmann_token_streams if s)
    unique_streams = list(counts.keys())
    consistency = (
        1.0 - float(len(unique_streams) - 1) / float(max(1, k_samples - 1))
        if k_samples > 1
        else 1.0
    )

    if len(unique_streams) >= 2 and raw_bits > 1e-12:
        mode_stream = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
        tok_counts: Counter[str] = Counter()
        for st in boltzmann_token_streams:
            tok_counts.update(st)
        denom = float(max(1, total_toks))
        tok_bits = {t: -math.log2(c / denom) for t, c in tok_counts.items()}
        def_tok = math.log2(float(max(2, len(tok_counts))))

        # Cost to describe the entire ensemble as mode_stream + per-sample edit patches (or fallback raw)
        mode_def_bits = _phrase_def_bits(mode_stream, tok_bits, def_tok)
        ens_edit_bits = mode_def_bits
        for st, mult in counts.items():
            if st == mode_stream:
                ens_edit_bits += float(mult) * 1.0  # 1-bit exact-match pointer to mode template
                continue
            raw_st_bits = _phrase_def_bits(st, tok_bits, def_tok)
            al = (
                bounded_rna_edit_alignment(mode_stream, st, max_cost=max_edit_cost)
                if len(mode_stream) <= 40 and len(st) <= 40
                else None
            )
            if al is not None:
                patch_bits = compute_edit_patch_bits(
                    len(mode_stream), al[1], tok_bits, def_tok
                )
                # Derived variant rule paid once + 1-bit pointer per extra occurrence
                ens_edit_bits += min(raw_st_bits + float(mult), patch_bits + float(mult))
            else:
                ens_edit_bits += raw_st_bits + float(mult)
        edit_gain = max(g.compression_gain, 1.0 - (ens_edit_bits / raw_bits))
    else:
        edit_gain = g.compression_gain

    return {
        "bits_per_token": g.bits_per_symbol,
        "compression_gain": g.compression_gain,
        "edit_mdl_gain": min(1.0, max(-1.0, edit_gain)),
        "rule_reuse_density": rule_reuse_density,
        "ensemble_structure_consistency": consistency,
    }
