"""Exact linear-time Sequitur grammar induction (Nevill-Manning & Witten 1997) with MDL accounting.

Serves as the G1 negative baseline (replicating Cherniavsky & Ladner 2004 on viral
nucleotide sequences) as well as a general lossless straight-line grammar inducer
supporting multi-sequence corpora separated by unique sequence-boundary sentinels.

Invariants strictly maintained by Sequitur:
1. Digram uniqueness: no adjacent symbol pair ``(a, b)`` (excluding sequence sentinels)
   occurs more than once across the start rule and all non-terminal rules.
2. Rule utility: every non-terminal rule is referenced at least twice (``ref_count >= 2``).
3. Boundary integrity: unique negative sentinels separate input sequences; no digram
   touching a sentinel is ever indexed or contracted into a rule.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from virdec.grammars._canonical import canonical_streams, restore_rows

_LN2 = math.log(2.0)


def kt_universal_code_bits(counts: Counter[int] | dict[int, int], alphabet_size: int) -> float:
    """Exact Krichevsky-Trofimov (KT) universal order-0 code length in bits.

    For a sequence of ``N = sum(counts)`` symbols over an alphabet of size ``K``:
        ``DL_KT = (lgamma(N + K/2) - lgamma(K/2) - sum_s (lgamma(c_s + 1/2) - lgamma(1/2))) / ln(2)``

    This is a valid prefix-free lossless code length (Kraft inequality holds) that
    automatically incorporates the exact Rissanen/NML ``((K - 1) / 2) log2(N)``
    model-complexity penalty without ad-hoc approximations.
    """
    n_total = sum(counts.values())
    if n_total <= 0:
        return 0.0
    k = max(int(alphabet_size), len(counts), 1)
    half = 0.5
    lgamma_half = math.lgamma(half)
    total_ln = math.lgamma(n_total + k * half) - math.lgamma(k * half)
    for c in counts.values():
        if c > 0:
            total_ln -= math.lgamma(c + half) - lgamma_half
    return max(0.0, total_ln / _LN2)


def _elias_gamma_bits(n: int) -> float:
    """Exact Elias gamma code length in bits for a positive integer ``n >= 1``."""
    if n < 1:
        raise ValueError(f"Elias gamma requires n >= 1, got {n}")
    return float(2 * math.floor(math.log2(n)) + 1)


class _Rule:
    """Internal mutable Sequitur rule with circular doubly-linked RHS."""

    __slots__ = ("alive", "guard", "ref_count", "rule_id")

    def __init__(self, rule_id: int) -> None:
        self.rule_id = rule_id
        self.ref_count = 0
        self.alive = True
        guard = _Node(value=-1, target=None, owner=self, is_guard=True)
        guard.next = guard
        guard.prev = guard
        self.guard = guard

    def first(self) -> _Node:
        return self.guard.next

    def last(self) -> _Node:
        return self.guard.prev

    def is_empty(self) -> bool:
        return self.guard.next is self.guard


class _Node:
    """Internal doubly-linked symbol node inside a Sequitur rule."""

    __slots__ = ("alive", "is_guard", "is_sentinel", "next", "owner", "prev", "target", "value")

    def __init__(
        self,
        value: int,
        target: _Rule | None,
        owner: _Rule,
        *,
        is_guard: bool = False,
    ) -> None:
        self.value = value
        self.target = target
        self.owner = owner
        self.is_guard = is_guard
        self.is_sentinel = (not is_guard) and (value < 0)
        self.prev: _Node = self
        self.next: _Node = self
        self.alive = True


@dataclass(frozen=True)
class SequiturRuleInfo:
    """Immutable snapshot of one induced Sequitur non-terminal rule."""

    rule_id: int
    rhs: tuple[int, ...]
    ref_count: int
    expanded_tokens: tuple[int, ...]
    expanded_len: int
    depth: int
    descendant_rules: frozenset[int]


@dataclass
class SequiturGrammar:
    """Lossless Sequitur straight-line grammar with exact MDL accounting."""

    vocab: list[str]
    token_to_id: dict[str, int]
    start_sequences: list[list[int]]
    rules: dict[int, SequiturRuleInfo]
    total_raw_tokens: int
    raw_mdl_bits: float
    grammar_mdl_bits: float
    fixed_width_bits: float
    bits_per_symbol: float
    raw_bits_per_symbol: float
    compression_gain: float
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def vocab_size(self) -> int:
        return len(self.vocab)

    @property
    def n_rules(self) -> int:
        return len(self.rules)

    def feature_sequences(self) -> list[list[int]]:
        """Identical streams may have different online parses. Use the shortest
        observed parse (then canonical symbol order) for all copies in scoring.
        Keep the actual start rule intact for lossless decompression and MDL.
        """
        keys = [tuple(row) for row in self.decompress_ids()]
        best: dict[tuple[int, ...], list[int]] = {}
        for key, row in zip(keys, self.start_sequences, strict=True):
            prior = best.get(key)
            if prior is None or (len(row), row) < (len(prior), prior):
                best[key] = row
        return [best[key] for key in keys]

    def expand_symbol(self, sym: int, _cache: dict[int, tuple[int, ...]] | None = None) -> tuple[int, ...]:
        """Recursively expand a symbol ID into its terminal token ID tuple."""
        if sym < self.vocab_size:
            return (sym,)
        if _cache is not None and sym in _cache:
            return _cache[sym]
        info = self.rules[sym]
        if _cache is not None:
            _cache[sym] = info.expanded_tokens
        return info.expanded_tokens

    def decompress_ids(self) -> list[list[int]]:
        """Losslessly decompress every encoded sequence back to terminal token IDs."""
        out: list[list[int]] = []
        for seq in self.start_sequences:
            buf: list[int] = []
            for sym in seq:
                if sym < self.vocab_size:
                    buf.append(sym)
                else:
                    buf.extend(self.rules[sym].expanded_tokens)
            out.append(buf)
        return out

    def decompress(self) -> list[list[str]]:
        """Losslessly decompress every encoded sequence back to string tokens."""
        vocab = self.vocab
        return [[vocab[tid] for tid in seq] for seq in self.decompress_ids()]

    def verify_invariants(self) -> dict[str, Any]:
        """Verify Sequitur's digram-uniqueness, rule-utility, and boundary invariants."""
        ref_counts: Counter[int] = Counter()
        digrams: Counter[tuple[int, int]] = Counter()
        boundary_violations = 0

        for seq in self.start_sequences:
            for s in seq:
                if s < 0:
                    boundary_violations += 1
                elif s >= self.vocab_size:
                    ref_counts[s] += 1
            for i in range(len(seq) - 1):
                digrams[(seq[i], seq[i + 1])] += 1

        for info in self.rules.values():
            for s in info.rhs:
                if s < 0:
                    boundary_violations += 1
                elif s >= self.vocab_size:
                    ref_counts[s] += 1
            for i in range(len(info.rhs) - 1):
                digrams[(info.rhs[i], info.rhs[i + 1])] += 1

        utility_violations = [
            rid for rid in self.rules if ref_counts.get(rid, 0) < 2
        ]
        # Note: overlapping triples like 'aaa' have two adjacent 'aa' digrams, which is legal
        # in Sequitur because the two occurrences overlap! Only non-overlapping duplicates violate
        # digram uniqueness.
        non_overlapping_digrams: Counter[tuple[int, int]] = Counter()
        all_streams: list[Sequence[int]] = list(self.start_sequences) + [
            info.rhs for info in self.rules.values()
        ]
        for stream in all_streams:
            i = 0
            m = len(stream)
            while i < m - 1:
                pair = (stream[i], stream[i + 1])
                non_overlapping_digrams[pair] += 1
                if i + 2 < m and stream[i] == stream[i + 1] == stream[i + 2]:
                    i += 2
                else:
                    i += 1
        digram_violations = [
            pair for pair, cnt in non_overlapping_digrams.items() if cnt > 1
        ]
        return {
            "ok": (
                boundary_violations == 0
                and len(utility_violations) == 0
                and len(digram_violations) == 0
            ),
            "boundary_violations": boundary_violations,
            "utility_violations": utility_violations,
            "digram_violations": digram_violations,
        }


class _SequiturBuilder:
    """Mutable linear-time Nevill-Manning & Witten (1997) Sequitur engine."""

    def __init__(self, vocab_size: int) -> None:
        self.vocab_size = vocab_size
        self.start_rule = _Rule(rule_id=-1)
        self.next_rule_id = vocab_size
        self.active_rules: dict[int, _Rule] = {}
        self.digram_index: dict[tuple[int, int], _Node] = {}

    def _is_valid_digram_start(self, node: _Node) -> bool:
        if not node.alive or node.is_guard or node.is_sentinel:
            return False
        nxt = node.next
        return nxt.alive and not nxt.is_guard and not nxt.is_sentinel

    def _delete_digram(self, node: _Node) -> None:
        if node.is_guard or node.is_sentinel:
            return
        nxt = node.next
        if nxt.is_guard or nxt.is_sentinel:
            return
        key = (node.value, nxt.value)
        if self.digram_index.get(key) is node:
            del self.digram_index[key]

    def _join(self, left: _Node, right: _Node) -> None:
        old_left_next = left.next
        if old_left_next is not left and not left.is_guard and not old_left_next.is_guard:
            self._delete_digram(left)
            # NMW97 triple-symbol preservation when breaking overlapping 'aaa' runs
            if (
                not right.is_guard
                and not right.is_sentinel
                and not right.prev.is_guard
                and not right.next.is_guard
                and right.value == right.prev.value == right.next.value
            ):
                self.digram_index[(right.value, right.next.value)] = right
            if (
                not left.is_guard
                and not left.is_sentinel
                and not left.prev.is_guard
                and not old_left_next.is_guard
                and left.value == left.prev.value == old_left_next.value
            ):
                self.digram_index[(left.prev.value, left.value)] = left.prev

        left.next = right
        right.prev = left

    def _insert_after(self, pos: _Node, node: _Node) -> None:
        right = pos.next
        node.next = right
        right.prev = node
        self._join(pos, node)
        if node.target is not None:
            node.target.ref_count += 1

    def _remove_node(self, node: _Node) -> None:
        self._delete_digram(node)
        self._join(node.prev, node.next)
        node.alive = False
        if node.target is not None:
            node.target.ref_count -= 1

    def _new_rule(self) -> _Rule:
        rid = self.next_rule_id
        self.next_rule_id += 1
        rule = _Rule(rule_id=rid)
        self.active_rules[rid] = rule
        return rule

    def _append_to_rule(self, rule: _Rule, value: int, target: _Rule | None) -> _Node:
        node = _Node(value=value, target=target, owner=rule)
        self._insert_after(rule.last(), node)
        return node

    def _check(self, node: _Node) -> bool:
        if not self._is_valid_digram_start(node):
            return False
        key = (node.value, node.next.value)
        found = self.digram_index.get(key)
        if found is None or not self._is_valid_digram_start(found) or (found.value, found.next.value) != key:
            self.digram_index[key] = node
            return False
        if found is node or found.next is node or node.next is found:
            # Overlapping digram (e.g. 'aaa') — do not match with itself
            return False
        self._match(node, found)
        return True

    def _substitute(self, sym: _Node, rule: _Rule) -> None:
        prev = sym.prev
        nxt = sym.next
        owner = sym.owner
        self._remove_node(sym)
        self._remove_node(nxt)
        nt = _Node(value=rule.rule_id, target=rule, owner=owner)
        self._insert_after(prev, nt)
        if not self._check(prev) and nt.alive:
            self._check(nt)

    def _expand(self, nt_node: _Node) -> None:
        """Inline a non-terminal rule whose reference count dropped to 1."""
        sub_rule = nt_node.target
        if sub_rule is None or not nt_node.alive or not sub_rule.alive:
            return
        left = nt_node.prev
        right = nt_node.next
        owner = nt_node.owner

        self._delete_digram(left)
        self._delete_digram(nt_node)
        nt_node.alive = False
        sub_rule.ref_count -= 1
        sub_rule.alive = False
        self.active_rules.pop(sub_rule.rule_id, None)

        first = sub_rule.first()
        last = sub_rule.last()
        cur = first
        while cur is not sub_rule.guard:
            cur.owner = owner
            cur = cur.next

        left.next = first
        first.prev = left
        last.next = right
        right.prev = last

        # Re-check the two newly stitched boundary digrams
        if left.alive:
            self._check(left)
        if last.alive:
            self._check(last)

    def _match(self, new_d: _Node, matching_d: _Node) -> None:
        if (
            matching_d.prev.is_guard
            and matching_d.next.next.is_guard
            and matching_d.owner is not self.start_rule
        ):
            rule = matching_d.owner
            self._substitute(new_d, rule)
        else:
            rule = self._new_rule()
            self._append_to_rule(rule, new_d.value, new_d.target)
            self._append_to_rule(rule, new_d.next.value, new_d.next.target)
            self._substitute(matching_d, rule)
            if new_d.alive and new_d.next.alive:
                self._substitute(new_d, rule)
            if rule.alive and not rule.is_empty():
                rf = rule.first()
                if self._is_valid_digram_start(rf):
                    self.digram_index[(rf.value, rf.next.value)] = rf

        if rule.alive and not rule.is_empty():
            first = rule.first()
            if first.alive and first.target is not None and first.target.ref_count == 1:
                self._expand(first)
            if rule.alive and not rule.is_empty():
                last = rule.last()
                if last.alive and last.target is not None and last.target.ref_count == 1:
                    self._expand(last)

    def append_token(self, token_id: int) -> None:
        last = self.start_rule.last()
        node = _Node(value=token_id, target=None, owner=self.start_rule)
        self._insert_after(last, node)
        if not last.is_guard and not last.is_sentinel and not node.is_sentinel:
            self._check(last)


def _compute_sequitur_mdl(
    raw_token_counts: Counter[int],
    vocab_size: int,
    start_sequences: list[list[int]],
    rules: dict[int, SequiturRuleInfo],
) -> tuple[float, float, float]:
    """Compute exact universal KT MDL bits for raw stream vs Sequitur grammar.

    Returns ``(raw_mdl_bits, grammar_mdl_bits, fixed_width_bits)``.
    For Sequitur, rule arities are variable (>= 2), so we encode:
      - All non-sentinel symbols in ``start_sequences`` + all rule RHS symbols under
        exact KT universal order-0 coding over ``vocab_size + n_rules`` symbols.
      - Plus exact Elias-gamma length headers ``sum_r elias_gamma(|rhs_r| - 1)`` bits
        to delimit variable-length rules losslessly.
    """
    raw_mdl_bits = kt_universal_code_bits(raw_token_counts, max(vocab_size, 1))

    sym_counts: Counter[int] = Counter()
    total_grammar_syms = 0
    for seq in start_sequences:
        for s in seq:
            sym_counts[s] += 1
            total_grammar_syms += 1

    rule_delim_bits = 0.0
    for info in rules.values():
        for s in info.rhs:
            sym_counts[s] += 1
            total_grammar_syms += 1
        rule_delim_bits += _elias_gamma_bits(max(1, len(info.rhs) - 1))

    eff_alpha = max(vocab_size + len(rules), 1)
    grammar_mdl_bits = kt_universal_code_bits(sym_counts, eff_alpha) + rule_delim_bits
    fixed_width_bits = (
        float(total_grammar_syms) * math.log2(max(eff_alpha, 2)) + rule_delim_bits
        if total_grammar_syms > 0
        else 0.0
    )
    return raw_mdl_bits, grammar_mdl_bits, fixed_width_bits


def induce_sequitur_grammar(
    sequences: Sequence[Sequence[str]],
    *,
    vocab: Sequence[str] | None = None,
) -> SequiturGrammar:
    """Induce an exact lossless Sequitur grammar over a multi-sequence token corpus.

    Each input sequence is separated by a unique negative sentinel so rules never cross
    sequence boundaries. Returns a :class:`SequiturGrammar` with exact MDL bit accounting.
    """
    sequences, order = canonical_streams(sequences)
    if vocab is None:
        seen: dict[str, int] = {}
        vocab_list: list[str] = []
        for seq in sequences:
            for tok in seq:
                if tok not in seen:
                    seen[tok] = len(vocab_list)
                    vocab_list.append(tok)
    else:
        vocab_list = list(vocab)
        seen = {tok: i for i, tok in enumerate(vocab_list)}
        for seq in sequences:
            for tok in seq:
                if tok not in seen:
                    seen[tok] = len(vocab_list)
                    vocab_list.append(tok)

    vocab_size = len(vocab_list)
    builder = _SequiturBuilder(vocab_size=vocab_size)
    raw_counts: Counter[int] = Counter()
    total_raw = 0

    for seq_idx, seq in enumerate(sequences):
        if seq_idx > 0:
            # Unique negative sentinel prevents cross-sequence digrams and rules
            builder.append_token(-(seq_idx + 1))
        for tok in seq:
            tid = seen[tok]
            raw_counts[tid] += 1
            total_raw += 1
            builder.append_token(tid)

    # Extract start rule split by sequence boundary sentinels
    start_seqs: list[list[int]] = []
    if len(sequences) > 0:
        cur_seq: list[int] = []
        node = builder.start_rule.first()
        while node is not builder.start_rule.guard:
            if node.is_sentinel:
                start_seqs.append(cur_seq)
                cur_seq = []
            else:
                cur_seq.append(node.value)
            node = node.next
        start_seqs.append(cur_seq)

    # Extract active rules and renumber densely starting at vocab_size
    raw_rule_rhs: dict[int, tuple[int, ...]] = {}
    for rid, rule in builder.active_rules.items():
        if not rule.alive or rule.is_empty():
            continue
        rhs: list[int] = []
        cur = rule.first()
        while cur is not rule.guard:
            rhs.append(cur.value)
            cur = cur.next
        raw_rule_rhs[rid] = tuple(rhs)

    # Topological order of rules (leaves first) for deterministic renumbering & expansion
    old_to_new: dict[int, int] = {}
    ordered_old_ids: list[int] = []
    visited: set[int] = set()

    def _dfs_order(rid: int) -> None:
        if rid in visited:
            return
        visited.add(rid)
        for s in raw_rule_rhs[rid]:
            if s in raw_rule_rhs:
                _dfs_order(s)
        ordered_old_ids.append(rid)

    for rid in sorted(raw_rule_rhs.keys()):
        _dfs_order(rid)

    for idx, old_id in enumerate(ordered_old_ids):
        old_to_new[old_id] = vocab_size + idx

    def _remap(sym: int) -> int:
        return old_to_new.get(sym, sym)

    remapped_start: list[list[int]] = [[_remap(s) for s in seq] for seq in start_seqs]

    # Count actual references across start_sequences and rules
    actual_refs: Counter[int] = Counter()
    for seq in remapped_start:
        for s in seq:
            if s >= vocab_size:
                actual_refs[s] += 1
    remapped_rhs: dict[int, tuple[int, ...]] = {}
    for old_id in ordered_old_ids:
        new_id = old_to_new[old_id]
        rhs_t = tuple(_remap(s) for s in raw_rule_rhs[old_id])
        remapped_rhs[new_id] = rhs_t
        for s in rhs_t:
            if s >= vocab_size:
                actual_refs[s] += 1

    rules_info: dict[int, SequiturRuleInfo] = {}
    for old_id in ordered_old_ids:
        new_id = old_to_new[old_id]
        rhs_t = remapped_rhs[new_id]
        expanded: list[int] = []
        max_child_depth = 0
        desc: set[int] = set()
        for s in rhs_t:
            if s < vocab_size:
                expanded.append(s)
            else:
                child = rules_info[s]
                expanded.extend(child.expanded_tokens)
                max_child_depth = max(max_child_depth, child.depth)
                desc.add(s)
                desc.update(child.descendant_rules)
        exp_t = tuple(expanded)
        rules_info[new_id] = SequiturRuleInfo(
            rule_id=new_id,
            rhs=rhs_t,
            ref_count=actual_refs[new_id],
            expanded_tokens=exp_t,
            expanded_len=len(exp_t),
            depth=max_child_depth + 1,
            descendant_rules=frozenset(desc),
        )

    raw_bits, gram_bits, fixed_bits = _compute_sequitur_mdl(
        raw_counts, vocab_size, remapped_start, rules_info
    )
    bps = gram_bits / float(total_raw) if total_raw > 0 else 0.0
    raw_bps = raw_bits / float(total_raw) if total_raw > 0 else 0.0
    gain = 1.0 - (gram_bits / raw_bits) if raw_bits > 1e-12 else 0.0

    return SequiturGrammar(
        vocab=vocab_list,
        token_to_id=seen,
        start_sequences=restore_rows(remapped_start, order),
        rules=rules_info,
        total_raw_tokens=total_raw,
        raw_mdl_bits=raw_bits,
        grammar_mdl_bits=gram_bits,
        fixed_width_bits=fixed_bits,
        bits_per_symbol=bps,
        raw_bits_per_symbol=raw_bps,
        compression_gain=gain,
        metadata={
            "n_sequences": len(sequences),
            "n_rules": len(rules_info),
            "max_depth": max((r.depth for r in rules_info.values()), default=0),
        },
    )


def sequitur_bits_per_symbol(sequences: Sequence[str | Sequence[str]]) -> dict[str, float]:
    """Convenience helper to measure exact Sequitur MDL bits/symbol on a sequence corpus."""
    token_seqs: list[list[str]] = [list(s) for s in sequences]
    g = induce_sequitur_grammar(token_seqs)
    return {
        "total_raw_tokens": float(g.total_raw_tokens),
        "n_rules": float(g.n_rules),
        "raw_mdl_bits": g.raw_mdl_bits,
        "grammar_mdl_bits": g.grammar_mdl_bits,
        "bits_per_symbol": g.bits_per_symbol,
        "raw_bits_per_symbol": g.raw_bits_per_symbol,
        "fixed_width_bits_per_symbol": (
            g.fixed_width_bits / float(g.total_raw_tokens) if g.total_raw_tokens > 0 else 0.0
        ),
        "compression_gain": g.compression_gain,
    }
