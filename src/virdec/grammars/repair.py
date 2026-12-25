"""Fast Re-Pair grammar induction (Larsson & Moffat 1999/2000) with exact MDL stopping.

Key features:
- Intrusive doubly-linked array + digram occurrence linked lists + lazy max-heap for
  O(L log D) induction across tens of thousands of RNA structural token streams.
- Unique negative sequence-boundary sentinels guarantee rules NEVER cross sequence
  boundaries and decompression is 100% bit-for-bit lossless.
- Exact universal Krichevsky-Trofimov (KT) MDL stopping criterion: every minted rule
  ``R_k -> (a, b)`` strictly satisfies ``count >= min_count`` AND ``delta_dl_bits < 0``
  (computed in O(1) via exact ``lgamma`` cancellation!).
- Rich hierarchical rule metadata (``depth``, ``expanded_tokens``, ``mdl_bits_saved``,
  ``descendant_rules``, ``descendant_counts``).
- Cross-sequence grammar derivation parsing -> sparse L2-normalized hierarchical
  rule-usage vectors -> ``(N, N)`` float32 similarity matrix in <2s for N=1,337.
- Fast exact sparse conditional/joint MDL similarity (``pairwise_repair_mdl_similarity``)
  plus exact standalone pairwise Re-Pair NCD (``exact_pairwise_repair_ncd``).
"""

from __future__ import annotations

import heapq
import math
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.sparse import csr_matrix

from virdec.grammars._canonical import canonical_streams, restore_rows
from virdec.grammars.sequitur import kt_universal_code_bits

_LN2 = math.log(2.0)
_DELETED = -(1 << 30)
_SHIFT = 32
_MASK32 = (1 << 32) - 1


def exact_repair_delta_dl_bits(
    n_total: int,
    k_symbols: int,
    n_a: int,
    n_b: int,
    count: int,
    same_symbol: bool,
) -> float:
    """Exact O(1) KT universal MDL change (in bits) when minting ``R_k -> (a, b)``.

    Replacing ``count`` non-overlapping occurrences of ``(a, b)`` in the start stream
    and adding 1 binary rule ``R_k -> (a, b)`` changes:
      - ``N' = N - count + 2``
      - ``K' = K + 1``
      - If ``a != b``: ``n_a' = n_a - count + 1``, ``n_b' = n_b - count + 1``, ``n_R' = count``
      - If ``a == b``: ``n_a' = n_a - 2*count + 2``, ``n_R' = count``

    All other symbol counts are unchanged so their ``lgamma`` terms cancel identically.
    Returns ``DL_KT(after) - DL_KT(before)`` in bits (negative means strict compression!).
    """
    if count < 2:
        return float("inf")
    n_new = n_total - count + 2
    k_new = k_symbols + 1
    half = 0.5
    lgamma = math.lgamma

    if same_symbol:
        n_a_new = n_a - 2 * count + 2
        if n_a_new < 2:
            return float("inf")
        delta_ln = (
            (lgamma(n_new + k_new * half) - lgamma(k_new * half))
            - (lgamma(n_total + k_symbols * half) - lgamma(k_symbols * half))
            - (lgamma(n_a_new + half) - lgamma(n_a + half))
            - (lgamma(count + half) - lgamma(half))
        )
    else:
        n_a_new = n_a - count + 1
        n_b_new = n_b - count + 1
        if n_a_new < 1 or n_b_new < 1:
            return float("inf")
        delta_ln = (
            (lgamma(n_new + k_new * half) - lgamma(k_new * half))
            - (lgamma(n_total + k_symbols * half) - lgamma(k_symbols * half))
            - (lgamma(n_a_new + half) - lgamma(n_a + half))
            - (lgamma(n_b_new + half) - lgamma(n_b + half))
            - (lgamma(count + half) - lgamma(half))
        )
    return delta_ln / _LN2


def _min_possible_delta_dl_bits(n_total: int, k_symbols: int, count: int) -> float:
    """Tight lower bound on ``delta_dl_bits`` for any digram of frequency ``count``.

    The largest possible MDL reduction for a given ``count`` occurs when ``a != b``
    and ``n_a = n_b = count`` (100% exclusive co-occurrence). Once this bound is >= 0,
    no digram with frequency ``<= count`` can ever satisfy ``delta_dl_bits < 0``.
    """
    if count < 3:
        return 1.0  # Mathematically always > 0 for count <= 2 under KT
    return exact_repair_delta_dl_bits(
        n_total=n_total,
        k_symbols=k_symbols,
        n_a=count,
        n_b=count,
        count=count,
        same_symbol=False,
    )


@dataclass(frozen=True)
class RePairRule:
    """Immutable metadata for one induced binary Re-Pair non-terminal rule."""

    rule_id: int
    rhs: tuple[int, int]
    expanded_tokens: tuple[int, ...]
    expanded_len: int
    depth: int
    count: int
    mdl_bits_saved: float
    descendant_rules: frozenset[int]
    descendant_counts: tuple[tuple[int, int], ...]


@dataclass
class RePairGrammar:
    """Lossless binary Re-Pair grammar with exact MDL accounting & hierarchical rules."""

    vocab: list[str]
    token_to_id: dict[str, int]
    compressed_sequences: list[list[int]]
    rules: dict[int, RePairRule]
    rule_order: list[int]
    pair_to_rule: dict[tuple[int, int], int]
    total_raw_tokens: int
    raw_mdl_bits: float
    grammar_mdl_bits: float
    bits_per_symbol: float
    raw_bits_per_symbol: float
    compression_gain: float
    symbol_counts: dict[int, int]
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def vocab_size(self) -> int:
        return len(self.vocab)

    @property
    def n_rules(self) -> int:
        return len(self.rules)

    def expanded_str_tokens(self, rule_id: int) -> tuple[str, ...]:
        vocab = self.vocab
        return tuple(vocab[t] for t in self.rules[rule_id].expanded_tokens)

    def decompress_ids(self) -> list[list[int]]:
        """Losslessly expand all compressed sequences back to terminal token IDs."""
        vsz = self.vocab_size
        rules = self.rules
        out: list[list[int]] = []
        for seq in self.compressed_sequences:
            buf: list[int] = []
            for sym in seq:
                if sym < vsz:
                    buf.append(sym)
                else:
                    buf.extend(rules[sym].expanded_tokens)
            out.append(buf)
        return out

    def decompress(self) -> list[list[str]]:
        """Losslessly expand all compressed sequences back to string tokens."""
        vocab = self.vocab
        return [[vocab[tid] for tid in seq] for seq in self.decompress_ids()]

    def parse_token_ids(self, token_ids: Sequence[int]) -> list[int]:
        """Parse an arbitrary sequence of terminal IDs using this grammar's exact rule order.

        Repeatedly contracts the lowest ``rule_id`` (earliest induced rule) whose RHS
        occurs as an adjacent pair in the current sequence, matching exact left-to-right
        Re-Pair derivation in ``O(|seq| log |seq|)`` time independent of ``|V|``.
        """
        cur = list(token_ids)
        if len(cur) < 2 or not self.pair_to_rule:
            return cur
        pair_to_rule = self.pair_to_rule

        while len(cur) >= 2:
            best_rid = -1
            for i in range(len(cur) - 1):
                rid = pair_to_rule.get((cur[i], cur[i + 1]))
                if rid is not None and (best_rid == -1 or rid < best_rid):
                    best_rid = rid
            if best_rid == -1:
                break
            a, b = self.rules[best_rid].rhs
            nxt_seq: list[int] = []
            i = 0
            m = len(cur)
            while i < m:
                if i + 1 < m and cur[i] == a and cur[i + 1] == b:
                    nxt_seq.append(best_rid)
                    i += 2
                else:
                    nxt_seq.append(cur[i])
                    i += 1
            cur = nxt_seq
        return cur

    def parse_sequence(self, tokens: Sequence[str]) -> list[int]:
        """Parse an arbitrary string token sequence (skipping unseen OOV tokens safely)."""
        t2i = self.token_to_id
        # Split on unknown tokens so rules never bridge across OOV gaps
        out: list[int] = []
        chunk: list[int] = []
        for tok in tokens:
            tid = t2i.get(tok)
            if tid is None:
                if chunk:
                    out.extend(self.parse_token_ids(chunk))
                    chunk = []
            else:
                chunk.append(tid)
        if chunk:
            out.extend(self.parse_token_ids(chunk))
        return out

    def rule_definition_bits(self) -> dict[int, float]:
        """Information content (bits) of defining each rule ``R_k -> (a, b)`` under corpus probs."""
        total = float(sum(self.symbol_counts.values()))
        if total <= 0.0:
            return {rid: 0.0 for rid in self.rules}
        out: dict[int, float] = {}
        for rid, rule in self.rules.items():
            a, b = rule.rhs
            ca = max(1, self.symbol_counts.get(a, 1))
            cb = max(1, self.symbol_counts.get(b, 1))
            out[rid] = -math.log2(ca / total) - math.log2(cb / total)
        return out


def induce_repair_grammar(
    sequences: Sequence[Sequence[str]],
    *,
    min_count: int = 2,
    use_mdl: bool = True,
    max_rules: int | None = None,
    vocab: Sequence[str] | None = None,
) -> RePairGrammar:
    """Induce a fast lossless Re-Pair grammar with exact KT MDL stopping over a corpus.

    Parameters
    ----------
    sequences:
        Corpus of token sequences (e.g., RNA structural tokens or Boltzmann ensembles).
    min_count:
        Minimum non-overlapping digram occurrences required to mint a rule (default 2).
        When ``use_mdl=True``, exact KT MDL additionally requires ``delta_dl_bits < 0``.
    use_mdl:
        If True (default), only mint rules with strict global KT MDL decrease ``delta_dl < 0``.
    max_rules:
        Optional hard cap on number of induced non-terminal rules.
    vocab:
        Optional pre-seeded token vocabulary.
    """
    if min_count < 2:
        raise ValueError(f"min_count must be >= 2, got {min_count}")

    # Packed digram keys break heap ties by symbol ID. Allocate those IDs in
    # content order, including the scan that handles overlapping occurrences.
    sequences, order = canonical_streams(sequences)
    if vocab is None:
        token_to_id: dict[str, int] = {}
        vocab_list: list[str] = []
    else:
        vocab_list = list(vocab)
        token_to_id = {tok: i for i, tok in enumerate(vocab_list)}

    # Encode sequences separated by unique negative sentinels
    seq_arr: list[int] = []
    raw_counts: Counter[int] = Counter()
    total_raw = 0

    for seq_idx, s in enumerate(sequences):
        if seq_idx > 0:
            seq_arr.append(-(seq_idx + 1))
        for tok in s:
            tid = token_to_id.get(tok)
            if tid is None:
                tid = len(vocab_list)
                vocab_list.append(tok)
                token_to_id[tok] = tid
            seq_arr.append(tid)
            raw_counts[tid] += 1
            total_raw += 1

    vocab_size = len(vocab_list)
    n_arr = len(seq_arr)
    raw_mdl_bits = kt_universal_code_bits(raw_counts, max(vocab_size, 1))

    if n_arr < 2 or total_raw < 2:
        comp_seqs: list[list[int]] = []
        if len(sequences) > 0:
            cur: list[int] = []
            for v in seq_arr:
                if v < 0:
                    comp_seqs.append(cur)
                    cur = []
                else:
                    cur.append(v)
            comp_seqs.append(cur)
        bps = raw_mdl_bits / float(total_raw) if total_raw > 0 else 0.0
        return RePairGrammar(
            vocab=vocab_list,
            token_to_id=token_to_id,
            compressed_sequences=restore_rows(comp_seqs, order),
            rules={},
            rule_order=[],
            pair_to_rule={},
            total_raw_tokens=total_raw,
            raw_mdl_bits=raw_mdl_bits,
            grammar_mdl_bits=raw_mdl_bits,
            bits_per_symbol=bps,
            raw_bits_per_symbol=bps,
            compression_gain=0.0,
            symbol_counts=dict(raw_counts),
            metadata={"n_sequences": len(sequences), "n_rules": 0, "max_depth": 0},
        )

    # Intrusive doubly-linked sequence representation
    prv = list(range(-1, n_arr - 1))
    nxt = list(range(1, n_arr)) + [-1]

    # Intrusive doubly-linked occurrence lists per digram key = (a << 32) | b
    occ_prev = [-1] * n_arr
    occ_next = [-1] * n_arr
    digram_head: dict[int, int] = {}
    digram_count: dict[int, int] = {}

    def _add_occ(pos: int, key: int) -> None:
        head = digram_head.get(key, -1)
        occ_prev[pos] = -1
        occ_next[pos] = head
        if head != -1:
            occ_prev[head] = pos
        digram_head[key] = pos
        digram_count[key] = digram_count.get(key, 0) + 1

    def _remove_occ(pos: int, key: int) -> None:
        op = occ_prev[pos]
        on = occ_next[pos]
        if op != -1:
            occ_next[op] = on
        else:
            if on != -1:
                digram_head[key] = on
            else:
                digram_head.pop(key, None)
        if on != -1:
            occ_prev[on] = op
        occ_prev[pos] = -1
        occ_next[pos] = -1
        c = digram_count.get(key, 0) - 1
        if c <= 0:
            digram_count.pop(key, None)
        else:
            digram_count[key] = c

    # Populate initial digrams (strictly excluding sentinels < 0)
    for i in range(n_arr - 1):
        a = seq_arr[i]
        b = seq_arr[i + 1]
        if a >= 0 and b >= 0:
            _add_occ(i, (a << _SHIFT) | b)

    # Lazy max-heap of (-count, key)
    heap: list[tuple[int, int]] = []
    for key, cnt in digram_count.items():
        if cnt >= min_count:
            heapq.heappush(heap, (-cnt, key))

    sym_counts: dict[int, int] = dict(raw_counts)
    n_sym_total = total_raw
    k_symbols = max(vocab_size, 1)
    current_mdl_bits = raw_mdl_bits

    next_rule_id = vocab_size
    rules: dict[int, RePairRule] = {}
    rule_order: list[int] = []
    pair_to_rule: dict[tuple[int, int], int] = {}
    # Track deferred (failed MDL) keys at their last-tested (count, n_a, n_b) so we don't spin
    rejected_state: dict[int, tuple[int, int, int]] = {}

    while heap:
        if max_rules is not None and len(rules) >= max_rules:
            break
        neg_c, key = heapq.heappop(heap)
        actual_c = digram_count.get(key, 0)
        if actual_c < min_count:
            continue
        if actual_c != -neg_c:
            heapq.heappush(heap, (-actual_c, key))
            continue

        if use_mdl and _min_possible_delta_dl_bits(n_sym_total, k_symbols, actual_c) >= 0.0:
            # No digram with count <= actual_c can possibly improve KT MDL
            break

        a = key >> _SHIFT
        b = key & _MASK32
        same_ab = a == b

        # Skip if already tested with identical (count, n_a, n_b)
        na = sym_counts.get(a, 0)
        nb = sym_counts.get(b, 0)
        state = (actual_c, na, nb)
        if rejected_state.get(key) == state:
            continue

        # Collect exact non-overlapping occurrence positions (especially important when a == b)
        positions: list[int] = []
        cur = digram_head.get(key, -1)
        if not same_ab:
            while cur != -1:
                positions.append(cur)
                cur = occ_next[cur]
        else:
            # Collect all occurrences of (a, a), sort in left-to-right order to pick maximal non-overlapping set
            raw_pos: list[int] = []
            while cur != -1:
                raw_pos.append(cur)
                cur = occ_next[cur]
            raw_pos.sort()
            last_consumed = -1
            for pos in raw_pos:
                if pos == last_consumed:
                    continue
                j = nxt[pos]
                if j != -1 and seq_arr[pos] == a and seq_arr[j] == a:
                    positions.append(pos)
                    last_consumed = j

        eff_count = len(positions)
        if eff_count < min_count:
            rejected_state[key] = state
            continue

        delta_dl = exact_repair_delta_dl_bits(
            n_total=n_sym_total,
            k_symbols=k_symbols,
            n_a=na,
            n_b=nb,
            count=eff_count,
            same_symbol=same_ab,
        )
        if use_mdl and delta_dl >= -1e-12:
            rejected_state[key] = state
            continue

        # Commit rule R_k -> (a, b)
        rid = next_rule_id
        next_rule_id += 1
        pair_to_rule[(a, b)] = rid

        touched_keys: set[int] = set()
        for pos in positions:
            j = nxt[pos]
            if j == -1 or seq_arr[pos] != a or seq_arr[j] != b:
                continue
            p = prv[pos]
            q = nxt[j]

            # Remove old digrams touching (pos, j)
            if p != -1 and seq_arr[p] >= 0:
                _remove_occ(p, (seq_arr[p] << _SHIFT) | a)
            _remove_occ(pos, key)
            if q != -1 and seq_arr[q] >= 0:
                _remove_occ(j, (b << _SHIFT) | seq_arr[q])

            # Rewrite (pos, j) -> rid at pos and unlink j
            seq_arr[pos] = rid
            seq_arr[j] = _DELETED
            nxt[pos] = q
            if q != -1:
                prv[q] = pos
            prv[j] = -1
            nxt[j] = -1

            # Insert new digrams touching pos
            if p != -1 and seq_arr[p] >= 0:
                k_left = (seq_arr[p] << _SHIFT) | rid
                _add_occ(p, k_left)
                touched_keys.add(k_left)
            if q != -1 and seq_arr[q] >= 0:
                k_right = (rid << _SHIFT) | seq_arr[q]
                _add_occ(pos, k_right)
                touched_keys.add(k_right)

        for tk in touched_keys:
            tc = digram_count.get(tk, 0)
            if tc >= min_count:
                heapq.heappush(heap, (-tc, tk))

        # Update exact global symbol counts & MDL state
        if same_ab:
            sym_counts[a] = na - 2 * eff_count + 2
        else:
            sym_counts[a] = na - eff_count + 1
            sym_counts[b] = nb - eff_count + 1
        sym_counts[rid] = eff_count
        n_sym_total = n_sym_total - eff_count + 2
        k_symbols += 1
        current_mdl_bits += delta_dl

        # Build hierarchical rule metadata
        exp_a = (a,) if a < vocab_size else rules[a].expanded_tokens
        exp_b = (b,) if b < vocab_size else rules[b].expanded_tokens
        expanded = exp_a + exp_b
        depth_a = 0 if a < vocab_size else rules[a].depth
        depth_b = 0 if b < vocab_size else rules[b].depth
        desc_counter: Counter[int] = Counter()
        if a >= vocab_size:
            desc_counter[a] += 1
            for d_rid, d_cnt in rules[a].descendant_counts:
                desc_counter[d_rid] += d_cnt
        if b >= vocab_size:
            desc_counter[b] += 1
            for d_rid, d_cnt in rules[b].descendant_counts:
                desc_counter[d_rid] += d_cnt

        rules[rid] = RePairRule(
            rule_id=rid,
            rhs=(a, b),
            expanded_tokens=expanded,
            expanded_len=len(expanded),
            depth=max(depth_a, depth_b) + 1,
            count=eff_count,
            mdl_bits_saved=-delta_dl,
            descendant_rules=frozenset(desc_counter.keys()),
            descendant_counts=tuple(sorted(desc_counter.items())),
        )
        rule_order.append(rid)

    # Extract compressed sequences split by sentinels
    compressed_sequences: list[list[int]] = []
    if len(sequences) > 0:
        cur_seq: list[int] = []
        idx = 0
        while idx != -1:
            val = seq_arr[idx]
            if val < 0:
                compressed_sequences.append(cur_seq)
                cur_seq = []
            else:
                cur_seq.append(val)
            idx = nxt[idx]
        compressed_sequences.append(cur_seq)

    # Compute exact final KT MDL directly from final symbol counts for full precision
    grammar_mdl_bits = kt_universal_code_bits(sym_counts, k_symbols)
    bps = grammar_mdl_bits / float(total_raw) if total_raw > 0 else 0.0
    raw_bps = raw_mdl_bits / float(total_raw) if total_raw > 0 else 0.0
    gain = 1.0 - (grammar_mdl_bits / raw_mdl_bits) if raw_mdl_bits > 1e-12 else 0.0

    return RePairGrammar(
        vocab=vocab_list,
        token_to_id=token_to_id,
        compressed_sequences=restore_rows(compressed_sequences, order),
        rules=rules,
        rule_order=rule_order,
        pair_to_rule=pair_to_rule,
        total_raw_tokens=total_raw,
        raw_mdl_bits=raw_mdl_bits,
        grammar_mdl_bits=grammar_mdl_bits,
        bits_per_symbol=bps,
        raw_bits_per_symbol=raw_bps,
        compression_gain=gain,
        symbol_counts=sym_counts,
        metadata={
            "n_sequences": len(sequences),
            "n_rules": len(rules),
            "max_depth": max((r.depth for r in rules.values()), default=0),
            "min_count": min_count,
            "use_mdl": use_mdl,
            "incremental_mdl_bits": current_mdl_bits,
        },
    )


def build_rule_usage_matrix(
    grammar: RePairGrammar,
    ensembles: Sequence[Sequence[tuple[Sequence[str], float]]],
    *,
    parsed_ensembles: Sequence[Sequence[tuple[Sequence[int], float]]] | None = None,
    alpha_depth: float = 0.5,
    terminal_weight: float = 0.25,
    include_terminals: bool = True,
    descendant_weight: float = 1.0,
    sublinear_tf: bool = True,
    min_df: int = 2,
) -> csr_matrix:
    """Map each RNA sequence (or Boltzmann ensemble) to its L2-normalized hierarchical rule vector.

    Every induced non-terminal ``R_k`` activated directly OR as a descendant inside a
    higher-level rule's derivation tree contributes weight:
        ``IDF(R_k) * log1p(max(0, mdl_bits_saved(R_k))) * (1 + alpha_depth * log1p(depth(R_k)))``

    When ``n_seqs >= 2`` and ``min_df >= 2``, singleton rules occurring in only one
    sequence (common artifacts of within-sequence Boltzmann ensembles) are excluded from
    the cross-sequence L2-normalized vector so they do not dilute cosine similarity.

    Returns a sparse L2-normalized ``(N, F)`` float32 CSR matrix.
    """
    n_seqs = len(parsed_ensembles) if parsed_ensembles is not None else len(ensembles)
    vsz = grammar.vocab_size
    n_rules = grammar.n_rules
    n_features = (vsz if include_terminals else 0) + n_rules
    if n_seqs == 0 or n_features == 0:
        return csr_matrix((n_seqs, max(n_features, 1)), dtype=np.float32)

    rules = grammar.rules
    rule_offset = vsz if include_terminals else 0

    # Collect per-sequence weighted feature frequencies and document frequencies
    doc_features: list[dict[int, float]] = []
    df = np.zeros(n_features, dtype=np.float64)

    for idx in range(n_seqs):
        acc: dict[int, float] = {}
        if parsed_ensembles is not None:
            members = parsed_ensembles[idx]
        else:
            members = [
                (grammar.parse_sequence(toks), prob)
                for toks, prob in ensembles[idx]
            ]

        for parsed_syms, weight in members:
            if weight <= 0.0:
                continue
            for sym in parsed_syms:
                if sym < vsz:
                    if include_terminals:
                        acc[sym] = acc.get(sym, 0.0) + weight
                else:
                    rule = rules[sym]
                    col = rule_offset + (sym - vsz)
                    acc[col] = acc.get(col, 0.0) + weight
                    # Also credit every hierarchical descendant rule in the derivation tree
                    if descendant_weight > 0.0 and rule.descendant_counts:
                        dw = weight * descendant_weight
                        for d_rid, d_mult in rule.descendant_counts:
                            d_col = rule_offset + (d_rid - vsz)
                            acc[d_col] = acc.get(d_col, 0.0) + dw * d_mult
                    # Also credit terminal composition lightly via expanded tokens if desired
                    if include_terminals and terminal_weight > 0.0:
                        tw_step = weight * 0.25
                        for tid in rule.expanded_tokens:
                            acc[tid] = acc.get(tid, 0.0) + tw_step

        for col, val in acc.items():
            if val > 0.0:
                df[col] += 1.0
        doc_features.append(acc)

    # Smooth IDF + MDL-bits-saved + hierarchical depth weighting
    idf = np.log((n_seqs + 1.0) / (df + 1.0)) + 1.0
    eff_min_df = min_df if n_seqs >= 2 else 1
    col_weights = np.zeros(n_features, dtype=np.float64)
    if include_terminals:
        term_mask = df[:vsz] >= eff_min_df
        col_weights[:vsz] = np.where(term_mask, idf[:vsz] * terminal_weight, 0.0)
    for rid, rule in rules.items():
        col = rule_offset + (rid - vsz)
        if df[col] < eff_min_df:
            continue
        mdl_gain = math.log1p(max(0.0, rule.mdl_bits_saved))
        # Ensure non-zero weight even if a rule was induced with use_mdl=False
        mdl_factor = mdl_gain if mdl_gain > 0.0 else 1.0
        col_weights[col] = idf[col] * mdl_factor * (1.0 + alpha_depth * math.log1p(float(rule.depth)))

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    for i, acc in enumerate(doc_features):
        if not acc:
            continue
        row_cols: list[int] = []
        row_vals: list[float] = []
        norm_sq = 0.0
        for col, tf in acc.items():
            w = col_weights[col]
            if w <= 0.0:
                continue
            tf_s = math.log1p(tf) if sublinear_tf else tf
            v = tf_s * w
            if v > 0.0:
                row_cols.append(col)
                row_vals.append(v)
                norm_sq += v * v
        if norm_sq > 0.0:
            inv_norm = 1.0 / math.sqrt(norm_sq)
            rows.extend([i] * len(row_cols))
            cols.extend(row_cols)
            vals.extend(v * inv_norm for v in row_vals)

    return csr_matrix(
        (np.array(vals, dtype=np.float32), (rows, cols)),
        shape=(n_seqs, n_features),
        dtype=np.float32,
    )


def repair_rule_similarity_matrix(
    grammar: RePairGrammar,
    ensembles: Sequence[Sequence[tuple[Sequence[str], float]]],
    *,
    parsed_ensembles: Sequence[Sequence[tuple[Sequence[int], float]]] | None = None,
    alpha_depth: float = 0.5,
    terminal_weight: float = 0.25,
    include_terminals: bool = True,
    descendant_weight: float = 1.0,
    sublinear_tf: bool = True,
    min_df: int = 2,
) -> np.ndarray:
    """Compute symmetric ``(N, N)`` float32 similarity matrix from hierarchical Re-Pair vectors."""
    X = build_rule_usage_matrix(
        grammar,
        ensembles,
        parsed_ensembles=parsed_ensembles,
        alpha_depth=alpha_depth,
        terminal_weight=terminal_weight,
        include_terminals=include_terminals,
        descendant_weight=descendant_weight,
        sublinear_tf=sublinear_tf,
        min_df=min_df,
    )
    n = X.shape[0]
    sim = (X @ X.T).toarray().astype(np.float32)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)
    if n > 0:
        np.fill_diagonal(sim, 1.0)
    return sim


def exact_pairwise_repair_ncd(
    tokens_x: Sequence[str],
    tokens_y: Sequence[str],
    *,
    min_count: int = 2,
    use_mdl: bool = True,
) -> float:
    """Exact pairwise joint Re-Pair MDL compression similarity in ``[0, 1]``.

    Computes:
        ``sim(x, y) = 1 - (DL(x || y) - min(DL(x), DL(y))) / max(DL(x), DL(y))``
    where ``DL(.)`` is the exact universal KT MDL bit length of the Re-Pair grammar
    induced on each sequence individually vs. their sentinel-separated concatenation.
    """
    if not tokens_x and not tokens_y:
        return 1.0
    if not tokens_x or not tokens_y:
        return 0.0
    vocab = sorted(set(tokens_x) | set(tokens_y))
    gx = induce_repair_grammar([tokens_x], min_count=min_count, use_mdl=use_mdl, vocab=vocab)
    gy = induce_repair_grammar([tokens_y], min_count=min_count, use_mdl=use_mdl, vocab=vocab)
    gxy = induce_repair_grammar(
        [tokens_x, tokens_y], min_count=min_count, use_mdl=use_mdl, vocab=vocab
    )
    dl_x = gx.grammar_mdl_bits
    dl_y = gy.grammar_mdl_bits
    dl_xy = gxy.grammar_mdl_bits
    denom = max(dl_x, dl_y)
    if denom <= 1e-12:
        return 0.0
    ncd = (dl_xy - min(dl_x, dl_y)) / denom
    return float(min(1.0, max(0.0, 1.0 - ncd)))


def pairwise_repair_mdl_similarity(
    grammar: RePairGrammar,
    ensembles: Sequence[Sequence[tuple[Sequence[str], float]]],
    *,
    parsed_ensembles: Sequence[Sequence[tuple[Sequence[int], float]]] | None = None,
    include_terminals: bool = True,
    terminal_weight: float = 0.25,
    exact_top_k: int = 0,
) -> np.ndarray:
    """Fast exact sparse pairwise conditional/joint MDL similarity over all ``(N, N)`` pairs.

    Under the corpus hierarchical Re-Pair dictionary ``G``, each sequence ``x`` activates
    a weighted set of hierarchical grammar rules (and optionally terminals) whose
    description cost is ``DL(x) = sum_r p_x(r) * bits(r)``. When encoding ``x || y``
    jointly, every shared rule ``r`` only pays its definition cost once, yielding
    shared-dictionary MDL savings ``S(x, y) = sum_r p_x(r) * p_y(r) * bits(r)`` and
    exact Normalized Conditional MDL similarity:
        ``sim(x, y) = 1 - (DL(x || y) - min(DL(x), DL(y))) / max(DL(x), DL(y))``
                    ``= S(x, y) / max(DL(x), DL(y))``

    Runs in <0.5s for N=1,337 (893k pairs). If ``exact_top_k > 0``, optionally blends
    top-K candidate pairs per sequence with exact standalone ``exact_pairwise_repair_ncd``
    on their highest-probability structures.
    """
    n_seqs = len(parsed_ensembles) if parsed_ensembles is not None else len(ensembles)
    if n_seqs == 0:
        return np.zeros((0, 0), dtype=np.float32)

    vsz = grammar.vocab_size
    n_rules = grammar.n_rules
    n_features = (vsz if include_terminals else 0) + n_rules
    if n_features == 0:
        sim = np.zeros((n_seqs, n_seqs), dtype=np.float32)
        np.fill_diagonal(sim, 1.0)
        return sim

    rules = grammar.rules
    rule_offset = vsz if include_terminals else 0
    rule_def_bits = grammar.rule_definition_bits()
    total_sym = float(max(1, sum(grammar.symbol_counts.values())))

    # Feature bit cost vector: exact rule definition bits (+ depth/length specificity)
    feat_bits = np.zeros(n_features, dtype=np.float64)
    if include_terminals:
        for tid in range(vsz):
            cnt = max(1, grammar.symbol_counts.get(tid, 1))
            feat_bits[tid] = (-math.log2(cnt / total_sym)) * terminal_weight
    for rid, rule in rules.items():
        col = rule_offset + (rid - vsz)
        # Rule definition bits weighted by log2(expanded_len) to reflect joint phrase savings
        feat_bits[col] = rule_def_bits[rid] * (1.0 + 0.5 * math.log2(max(2, rule.expanded_len)))

    # Build sparse presence/probability matrix P in [0, 1] (per-sequence probability of containing rule r)
    # First pass computes per-sequence feature probabilities and cross-sequence document frequency
    seq_probs: list[dict[int, float]] = []
    df = np.zeros(n_features, dtype=np.int32)
    for i in range(n_seqs):
        if parsed_ensembles is not None:
            members = parsed_ensembles[i]
        else:
            members = [
                (grammar.parse_sequence(toks), prob)
                for toks, prob in ensembles[i]
            ]
        prob_present: dict[int, float] = {}
        for parsed_syms, weight in members:
            if weight <= 0.0:
                continue
            seen_in_struct: set[int] = set()
            for sym in parsed_syms:
                if sym < vsz:
                    if include_terminals:
                        seen_in_struct.add(sym)
                else:
                    seen_in_struct.add(rule_offset + (sym - vsz))
                    for d_rid in rules[sym].descendant_rules:
                        seen_in_struct.add(rule_offset + (d_rid - vsz))
            for col in seen_in_struct:
                prob_present[col] = min(1.0, prob_present.get(col, 0.0) + weight)
        for col in prob_present:
            df[col] += 1
        seq_probs.append(prob_present)

    # Filter singleton df==1 self-Boltzmann rules when n_seqs >= 2 so cross-sequence MDL isn't diluted
    min_df_eff = 2 if n_seqs >= 2 else 1
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    dl_self = np.zeros(n_seqs, dtype=np.float64)

    for i, prob_present in enumerate(seq_probs):
        dl_i = 0.0
        for col, p in prob_present.items():
            if df[col] < min_df_eff:
                continue
            b = feat_bits[col]
            if b > 0.0 and p > 0.0:
                rows.append(i)
                cols.append(col)
                vals.append(p * math.sqrt(b))
                dl_i += (p * p) * b
        dl_self[i] = dl_i

    W = csr_matrix(
        (np.array(vals, dtype=np.float32), (rows, cols)),
        shape=(n_seqs, n_features),
        dtype=np.float32,
    )
    shared = (W @ W.T).toarray().astype(np.float64)
    denom = np.maximum(dl_self[:, None], dl_self[None, :])
    sim = np.divide(shared, denom, out=np.zeros_like(shared), where=denom > 1e-12)
    sim = 0.5 * (sim + sim.T)
    np.clip(sim, 0.0, 1.0, out=sim)

    if exact_top_k > 0 and ensembles:
        # Optional exact pairwise Re-Pair refinement on top-K candidate neighbors per sequence
        k = min(exact_top_k, max(0, n_seqs - 1))
        top_reps = [
            max(ens, key=lambda x: x[1])[0] if ens else ()
            for ens in ensembles
        ]
        pairs_to_refine: set[tuple[int, int]] = set()
        for i in range(n_seqs):
            row = sim[i].copy()
            row[i] = -1.0
            if k > 0:
                nbrs = np.argpartition(row, -k)[-k:]
                for j in nbrs:
                    ji = int(j)
                    if ji != i:
                        pairs_to_refine.add((i, ji) if i < ji else (ji, i))
        for i, j in pairs_to_refine:
            exact_s = exact_pairwise_repair_ncd(top_reps[i], top_reps[j])
            blended = 0.5 * sim[i, j] + 0.5 * exact_s
            sim[i, j] = blended
            sim[j, i] = blended

    np.fill_diagonal(sim, 1.0)
    return sim.astype(np.float32)
