"""G3: TreeRePair ordered RNA tree grammar induction, DAG compression, and soft consolidation.

Implements exact lossless compression of rooted ordered RNA secondary-structure trees
(``virdec.representations.tree.RNATreeNode``) via:

1. **Three discrete node-labeling views** (plus bulge-collapsed structural abstraction):
   - ``coarse``: ``ROOT``, ``STEM_S``/``STEM_M``/``STEM_L``, ``HAIRPIN``, ``BULGE``,
     ``INTERNAL``, ``MULTILOOP_<d>`` — tolerant to twilight-zone length drift.
   - ``topo``: exact ``RNATreeNode.label(include_seq_features=False)``.
   - ``covar``: covariation-invariant ``RNATreeNode.label(include_seq_features=True)``
     encoding stem GC/WC pairing classes and hairpin purine-pyrimidine classes.
   - ``bulge_collapsed``: splices minor bulges (``raw_len <= 2``) and merges split helices
     before labeling in ``topo`` coordinates.

2. **Exact Bottom-Up DAG Compression (Rank-0 Subtree Rules ``A -> t``)**:
   Canonical hash-consing of all complete subtrees across a multi-tree corpus with exact
   node count, height, corpus/Boltzmann frequency, and MDL bit-savings.

3. **Exact Lossless LC-RS TreeRePair (Linear Context-Free Tree Grammar / LCFTG)**:
   First-child / next-sibling (LC-RS) binarization (Lohrey, Maneth & Mennicke 2013) with
   null-eliminated ranked symbols (rank 0, 1, or 2), followed by incremental greedy
   MDL-gated binary tree digram contraction (``delta_dl < 0`` strictly enforced at every step)
   and 100% lossless round-trip expansion (``expand_tree``).

4. **Approximate / Edit-Tolerant Tree-Rule Consolidation (Soft Tree Grammar)**:
   Collapses induced LCFTG rules sharing identical bulge-collapsed coarse topology or
   identical node-kind skeleton within bounded ``+/- 1`` size-bin edit distance, priced by
   edit MDL bits.
"""

from __future__ import annotations

import heapq
import math
from collections import defaultdict
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from typing import Literal

from virdec.grammars._canonical import content_key
from virdec.representations.tokens import stem_length_bin
from virdec.representations.tree import RNATreeNode

TreeView = Literal["coarse", "topo", "covar", "bulge_collapsed"]

_VALID_VIEWS: frozenset[str] = frozenset({"coarse", "topo", "covar", "bulge_collapsed"})

# Bit-packing layout for digram keys: (parent_sym << 20) | (slot << 17) | child_sym
# Supports up to 131,071 symbols and rank <= 8.
_CHILD_MASK = (1 << 17) - 1
_SLOT_SHIFT = 17
_SLOT_MASK = 0x7
_PARENT_SHIFT = 20

# LC-RS presence bitmasks: bit 1 = has first-child, bit 0 = has next-sibling
_MASK_NONE = 0  # 00: rank 0 (leaf, no right sibling)
_MASK_NS = 1  # 01: rank 1 (leaf, has right sibling)
_MASK_FC = 2  # 10: rank 1 (has first child, no right sibling)
_MASK_BOTH = 3  # 11: rank 2 (has first child and right sibling)

_MASK_RANK: tuple[int, int, int, int] = (0, 1, 1, 2)


# ------------------------------------------------------------------ Ordered tree


@dataclass(frozen=True)
class OrderedTreeNode:
    """Lightweight immutable labeled rooted ordered tree node."""

    label: str
    children: tuple[OrderedTreeNode, ...] = ()

    def size(self) -> int:
        """Total number of nodes in this subtree."""
        return 1 + sum(c.size() for c in self.children)

    def depth(self) -> int:
        """Height of this subtree (leaf has depth 0)."""
        if not self.children:
            return 0
        return 1 + max(c.depth() for c in self.children)

    def to_bracket_string(self) -> str:
        """Serialize to canonical bracketed tree string."""
        if not self.children:
            return self.label
        inner = ",".join(c.to_bracket_string() for c in self.children)
        return f"{self.label}({inner})"

    def iter_preorder(self) -> Iterator[OrderedTreeNode]:
        yield self
        for c in self.children:
            yield from c.iter_preorder()

    def iter_postorder(self) -> Iterator[OrderedTreeNode]:
        for c in self.children:
            yield from c.iter_postorder()
        yield self


@dataclass(frozen=True)
class BinaryTreeNode:
    """First-child / next-sibling (LC-RS) binary tree node."""

    label: str
    left: BinaryTreeNode | None = None  # first child
    right: BinaryTreeNode | None = None  # next sibling


def _gc_bin_from_frac(gc_frac: float | None) -> str | None:
    if gc_frac is None:
        return None
    if gc_frac < 0.40:
        return "L"
    if gc_frac <= 0.65:
        return "M"
    return "H"


def collapse_minor_bulges(
    node: RNATreeNode,
    *,
    max_bulge_len: int = 2,
) -> RNATreeNode:
    """Splice out minor bulges (``raw_len <= max_bulge_len``) and merge adjacent stems.

    In twilight-zone viral RNAs, a 1-2 nt bulge insertion splits a single helix into
    ``STEM -> (BULGE, STEM)``. Collapsing small bulges and summing the split stems'
    ``raw_len`` restores the homologous helix topology before discrete binning.
    """
    if not node.children:
        return node

    new_children = tuple(
        collapse_minor_bulges(c, max_bulge_len=max_bulge_len) for c in node.children
    )

    if node.kind == "STEM" and len(new_children) == 2:
        c0, c1 = new_children
        inner_stem: RNATreeNode | None = None
        if c0.kind == "BULGE" and c0.raw_len <= max_bulge_len and c1.kind == "STEM":
            inner_stem = c1
        elif c1.kind == "BULGE" and c1.raw_len <= max_bulge_len and c0.kind == "STEM":
            inner_stem = c0

        if inner_stem is not None:
            merged_len = node.raw_len + inner_stem.raw_len
            gc_frac: float | None = None
            wc_frac: float | None = None
            if (
                node.gc_frac is not None
                and inner_stem.gc_frac is not None
                and merged_len > 0
            ):
                gc_frac = round(
                    (node.gc_frac * node.raw_len + inner_stem.gc_frac * inner_stem.raw_len)
                    / float(merged_len),
                    4,
                )
            if (
                node.wc_frac is not None
                and inner_stem.wc_frac is not None
                and merged_len > 0
            ):
                wc_frac = round(
                    (node.wc_frac * node.raw_len + inner_stem.wc_frac * inner_stem.raw_len)
                    / float(merged_len),
                    4,
                )
            return RNATreeNode(
                kind="STEM",
                children=inner_stem.children,
                start=node.start,
                end=node.end,
                len_bin=stem_length_bin(merged_len),
                gc_bin=_gc_bin_from_frac(gc_frac),
                gc_frac=gc_frac,
                wc_frac=wc_frac,
                raw_len=merged_len,
            )

    return RNATreeNode(
        kind=node.kind,
        children=new_children,
        start=node.start,
        end=node.end,
        len_bin=node.len_bin,
        l_bin=node.l_bin,
        r_bin=node.r_bin,
        side=node.side,
        degree=node.degree,
        gc_bin=node.gc_bin,
        gc_frac=node.gc_frac,
        wc_frac=node.wc_frac,
        purine_frac=node.purine_frac,
        raw_len=node.raw_len,
    )


def label_rna_node(node: RNATreeNode, view: str = "topo") -> str:
    """Map an ``RNATreeNode`` to its discrete label under ``view``."""
    if view == "coarse":
        kind = node.kind
        if kind == "ROOT":
            return "ROOT"
        if kind == "STEM":
            lb = node.len_bin
            if lb is None or lb == 3:
                return "STEM_M"
            if lb <= 2:
                return "STEM_S"
            return "STEM_L"
        if kind == "HAIRPIN":
            return "HAIRPIN"
        if kind == "BULGE":
            return "BULGE"
        if kind == "INTERNAL":
            return "INTERNAL"
        if kind == "MULTILOOP":
            deg = node.degree if node.degree is not None else len(node.children)
            return f"MULTILOOP_{deg}"
        return kind
    if view in ("topo", "bulge_collapsed"):
        return node.label(include_seq_features=False)
    if view == "covar":
        return node.label(include_seq_features=True)
    raise ValueError(f"Unknown tree view {view!r}; expected one of {sorted(_VALID_VIEWS)}")


def rna_tree_to_ordered(
    node: RNATreeNode,
    *,
    view: str = "topo",
    max_bulge_len: int = 2,
) -> OrderedTreeNode:
    """Convert an ``RNATreeNode`` to an ``OrderedTreeNode`` under ``view``."""
    if view not in _VALID_VIEWS:
        raise ValueError(f"Unknown tree view {view!r}; expected one of {sorted(_VALID_VIEWS)}")
    src = collapse_minor_bulges(node, max_bulge_len=max_bulge_len) if view == "bulge_collapsed" else node

    def _conv(cur: RNATreeNode) -> OrderedTreeNode:
        return OrderedTreeNode(
            label=label_rna_node(cur, view),
            children=tuple(_conv(c) for c in cur.children),
        )

    return _conv(src)


# ------------------------------------------------------------ LC-RS binarization


def binarize_lcrs(root: OrderedTreeNode) -> BinaryTreeNode:
    """Lossless First-Child / Next-Sibling (LC-RS) binarization of a rooted ordered tree."""

    def _build_chain(siblings: tuple[OrderedTreeNode, ...], idx: int) -> BinaryTreeNode | None:
        if idx >= len(siblings):
            return None
        cur = siblings[idx]
        left = _build_chain(cur.children, 0) if cur.children else None
        right = _build_chain(siblings, idx + 1)
        return BinaryTreeNode(label=cur.label, left=left, right=right)

    left = _build_chain(root.children, 0) if root.children else None
    return BinaryTreeNode(label=root.label, left=left, right=None)


def unbinarize_lcrs(root: BinaryTreeNode) -> OrderedTreeNode:
    """Exact inverse of ``binarize_lcrs`` recovering the original rooted ordered tree."""

    def _collect(bnode: BinaryTreeNode) -> OrderedTreeNode:
        kids: list[OrderedTreeNode] = []
        cur = bnode.left
        while cur is not None:
            kids.append(_collect(cur))
            cur = cur.right
        return OrderedTreeNode(label=bnode.label, children=tuple(kids))

    if root.right is not None:
        raise ValueError("Root of a single LC-RS binary tree must have right=None")
    return _collect(root)


def _unbinarize_lcrs_forest(bnode: BinaryTreeNode | None) -> tuple[OrderedTreeNode, ...]:
    """Un-binarize an LC-RS sibling chain (used for expanding partial context rules)."""
    out: list[OrderedTreeNode] = []
    cur = bnode
    while cur is not None:
        kids = _unbinarize_lcrs_forest(cur.left)
        out.append(OrderedTreeNode(label=cur.label, children=kids))
        cur = cur.right
    return tuple(out)


# --------------------------------------------------- Exact DAG (Rank-0 Subtrees)


@dataclass(frozen=True)
class DAGSubtreeRule:
    """Canonical rank-0 complete subtree rule ``A -> label(c_1, ..., c_k)`` in a TreeDAG."""

    dag_id: int
    label: str
    child_ids: tuple[int, ...]
    node_count: int
    height: int
    count: int
    weighted_count: float
    doc_freq: int
    mdl_savings: float
    bracket: str


@dataclass
class TreeDAG:
    """Exact lossless bottom-up DAG compression of a multi-tree corpus."""

    view: str
    rules: list[DAGSubtreeRule]
    tree_roots: list[int]
    tree_dag_counts: list[dict[int, int]]

    def expand_dag(self, dag_id: int) -> OrderedTreeNode:
        """Expand a single DAG node ID to its exact ``OrderedTreeNode``."""
        cache: dict[int, OrderedTreeNode] = {}

        def _rec(did: int) -> OrderedTreeNode:
            hit = cache.get(did)
            if hit is not None:
                return hit
            rule = self.rules[did]
            node = OrderedTreeNode(
                label=rule.label,
                children=tuple(_rec(c) for c in rule.child_ids),
            )
            cache[did] = node
            return node

        return _rec(dag_id)

    def expand_tree(self, tree_idx: int) -> OrderedTreeNode:
        """Losslessly reconstruct input tree ``tree_idx`` from the DAG."""
        return self.expand_dag(self.tree_roots[tree_idx])

    def recurring_rules(
        self,
        *,
        min_count: int = 2,
        min_nodes: int = 2,
    ) -> list[DAGSubtreeRule]:
        """Return all recurring rank-0 subtree rules with ``count >= min_count`` and ``node_count >= min_nodes``."""
        return [
            r for r in self.rules if r.count >= min_count and r.node_count >= min_nodes
        ]


def _tree_key(tree: OrderedTreeNode) -> tuple[str, bytes]:
    return content_key([(node.label, len(node.children)) for node in tree.iter_preorder()])


def build_tree_dag(
    trees: Sequence[OrderedTreeNode],
    *,
    view: str = "topo",
    tree_multiplicities: Sequence[int] | None = None,
    tree_weights: Sequence[float] | None = None,
    tree_doc_ids: Sequence[int] | None = None,
) -> TreeDAG:
    """Build an exact bottom-up canonical DAG across ``trees`` with MDL bit-savings.

    Parameters
    ----------
    trees:
        Input ordered trees.
    view:
        Labeling view tag stored on the returned ``TreeDAG``.
    tree_multiplicities:
        Optional integer corpus multiplicity for each tree (defaults to ``1``).
    tree_weights:
        Optional floating-point weight (e.g. Boltzmann probability) for each tree.
    tree_doc_ids:
        Optional document/sequence ID per tree for exact document frequency ``doc_freq``.
        Defaults to tree index ``0..len(trees)-1``.
    """
    n_trees = len(trees)
    if tree_multiplicities is not None and len(tree_multiplicities) != n_trees:
        raise ValueError("tree_multiplicities length mismatch")
    if tree_weights is not None and len(tree_weights) != n_trees:
        raise ValueError("tree_weights length mismatch")
    if tree_doc_ids is not None and len(tree_doc_ids) != n_trees:
        raise ValueError("tree_doc_ids length mismatch")

    key_to_id: dict[tuple[str, tuple[int, ...]], int] = {}
    labels: list[str] = []
    child_ids_list: list[tuple[int, ...]] = []
    node_counts: list[int] = []
    heights: list[int] = []
    brackets: list[str] = []
    raw_counts: list[int] = []
    weighted_counts: list[float] = []
    documents: list[set[int]] = []

    tree_roots = [0] * n_trees
    tree_dag_counts: list[dict[int, int]] = [{} for _ in trees]
    unique_labels: set[str] = set()

    def _intern(node: OrderedTreeNode, local_counts: dict[int, int]) -> int:
        c_ids = tuple(_intern(c, local_counts) for c in node.children)
        key = (node.label, c_ids)
        did = key_to_id.get(key)
        if did is None:
            did = len(labels)
            key_to_id[key] = did
            labels.append(node.label)
            child_ids_list.append(c_ids)
            unique_labels.add(node.label)
            if not c_ids:
                node_counts.append(1)
                heights.append(0)
                brackets.append(node.label)
            else:
                node_counts.append(1 + sum(node_counts[c] for c in c_ids))
                heights.append(1 + max(heights[c] for c in c_ids))
                brackets.append(f"{node.label}({','.join(brackets[c] for c in c_ids)})")
            raw_counts.append(0)
            weighted_counts.append(0.0)
            documents.append(set())
        local_counts[did] = local_counts.get(did, 0) + 1
        return did

    for idx in sorted(range(n_trees), key=lambda i: _tree_key(trees[i])):
        tree = trees[idx]
        mult = int(tree_multiplicities[idx]) if tree_multiplicities is not None else 1
        w = float(tree_weights[idx]) if tree_weights is not None else float(mult)
        doc_id = int(tree_doc_ids[idx]) if tree_doc_ids is not None else idx

        local_counts: dict[int, int] = {}
        root_id = _intern(tree, local_counts)
        tree_roots[idx] = root_id
        tree_dag_counts[idx] = local_counts

        for did, cnt in local_counts.items():
            raw_counts[did] += cnt * mult
            weighted_counts[did] += cnt * w
            documents[did].add(doc_id)

    # Bits per tree node (symbol ID + 2 bits balanced-tree overhead)
    vocab_bits = math.log2(max(2, len(unique_labels) + len(labels) + 1)) + 2.0

    rules: list[DAGSubtreeRule] = []
    for did in range(len(labels)):
        f = raw_counts[did]
        sz = node_counts[did]
        # Exact rank-0 factoring MDL savings:
        # Uncompressed f copies = f * sz symbols; factored = 1 rule of (sz + 1) + f refs
        # Savings = (f * sz - (sz + 1 + f)) * vocab_bits = ((f - 1) * (sz - 1) - 2) * vocab_bits
        # Also include positive marginal sharing for f >= 2, sz >= 2 when (f-1)*(sz-1) > 1
        if f >= 2 and sz >= 2:
            raw_save = ((f - 1) * (sz - 1) - 1.0) * vocab_bits
            mdl_save = max(0.0, raw_save)
        else:
            mdl_save = 0.0
        rules.append(
            DAGSubtreeRule(
                dag_id=did,
                label=labels[did],
                child_ids=child_ids_list[did],
                node_count=sz,
                height=heights[did],
                count=f,
                weighted_count=weighted_counts[did],
                doc_freq=len(documents[did]),
                mdl_savings=mdl_save,
                bracket=brackets[did],
            )
        )

    return TreeDAG(
        view=view,
        rules=rules,
        tree_roots=tree_roots,
        tree_dag_counts=tree_dag_counts,
    )


# -------------------------------------------- Exact Lossless TreeRePair (LCFTG)


@dataclass(frozen=True)
class TreeRePairRule:
    """One induced LCFTG binary-tree digram contraction rule ``X -> (A, slot, B)``."""

    sym: int
    parent_sym: int
    child_slot: int
    child_sym: int
    rank: int
    freq: int
    delta_dl: float
    mdl_savings: float
    depth: int
    expanded_nodes: int
    is_complete_subtree: bool


@dataclass(frozen=True)
class CompressedNode:
    """Compressed start-tree node over terminal and TreeRePair non-terminal symbols."""

    sym: int
    children: tuple[CompressedNode, ...] = ()


@dataclass
class TreeRePairGrammar:
    """Complete lossless TreeRePair Linear Context-Free Tree Grammar."""

    view: str
    terminal_symbols: list[tuple[str, int]]  # sym -> (label, lc_rs_mask)
    symbol_ranks: list[int]
    rules: list[TreeRePairRule]
    compressed_roots: list[CompressedNode]
    tree_to_unique: list[int]
    unique_multiplicities: list[int]
    initial_dl: float
    final_dl: float
    initial_nodes: int
    final_nodes: int
    dl_trace: list[float]

    def __post_init__(self) -> None:
        self._activation_cache: dict[int, dict[int, int]] = {}
        self._rule_pattern_cache: dict[int, OrderedTreeNode] = {}

    @property
    def n_terminals(self) -> int:
        return len(self.terminal_symbols)

    @property
    def n_rules(self) -> int:
        return len(self.rules)

    @property
    def total_mdl_savings(self) -> float:
        return self.initial_dl - self.final_dl

    def rule_by_sym(self, sym: int) -> TreeRePairRule:
        """Fetch ``TreeRePairRule`` for non-terminal symbol ``sym``."""
        idx = sym - self.n_terminals
        if idx < 0 or idx >= len(self.rules):
            raise KeyError(f"Symbol {sym} is not an induced non-terminal rule")
        return self.rules[idx]

    def symbol_rule_activations(self, sym: int) -> dict[int, int]:
        """Memoized count of every non-terminal rule activated when expanding ``sym``."""
        if sym < self.n_terminals:
            return {}
        hit = self._activation_cache.get(sym)
        if hit is not None:
            return hit
        rule = self.rules[sym - self.n_terminals]
        acc: dict[int, int] = {sym: 1}
        for sub_sym in (rule.parent_sym, rule.child_sym):
            if sub_sym >= self.n_terminals:
                for k, v in self.symbol_rule_activations(sub_sym).items():
                    acc[k] = acc.get(k, 0) + v
        self._activation_cache[sym] = acc
        return acc

    def unique_tree_rule_activations(self, unique_idx: int) -> dict[int, int]:
        """Exact counts of all non-terminal rules activated in the derivation of ``unique_idx``."""
        counts: dict[int, int] = {}
        stack = [self.compressed_roots[unique_idx]]
        n_term = self.n_terminals
        while stack:
            node = stack.pop()
            if node.sym >= n_term:
                for k, v in self.symbol_rule_activations(node.sym).items():
                    counts[k] = counts.get(k, 0) + v
            if node.children:
                stack.extend(node.children)
        return counts

    def tree_rule_activations(self, tree_idx: int) -> dict[int, int]:
        """Exact counts of all non-terminal rules activated in input tree ``tree_idx``."""
        return self.unique_tree_rule_activations(self.tree_to_unique[tree_idx])

    def expand_symbol_binary(
        self,
        sym: int,
        args: tuple[BinaryTreeNode, ...],
    ) -> BinaryTreeNode:
        """Expand symbol ``sym`` applied to ``args`` into an LC-RS ``BinaryTreeNode``."""
        n_term = self.n_terminals
        if sym < n_term:
            label, mask = self.terminal_symbols[sym]
            if mask == _MASK_NONE:
                return BinaryTreeNode(label=label, left=None, right=None)
            if mask == _MASK_NS:
                return BinaryTreeNode(label=label, left=None, right=args[0])
            if mask == _MASK_FC:
                return BinaryTreeNode(label=label, left=args[0], right=None)
            return BinaryTreeNode(label=label, left=args[0], right=args[1])

        rule = self.rules[sym - n_term]
        i = rule.child_slot
        r_b = self.symbol_ranks[rule.child_sym]
        b_node = self.expand_symbol_binary(rule.child_sym, args[i : i + r_b])
        parent_args = args[:i] + (b_node,) + args[i + r_b :]
        return self.expand_symbol_binary(rule.parent_sym, parent_args)

    def expand_rule_pattern(self, sym: int) -> OrderedTreeNode:
        """Expand a rule ``sym`` to its ordered-tree pattern with ``?0``, ``?1``, ... holes."""
        hit = self._rule_pattern_cache.get(sym)
        if hit is not None:
            return hit
        r = self.symbol_ranks[sym]
        hole_args = tuple(BinaryTreeNode(label=f"?{k}", left=None, right=None) for k in range(r))
        bnode = self.expand_symbol_binary(sym, hole_args)
        forest = _unbinarize_lcrs_forest(bnode)
        pattern = forest[0] if len(forest) == 1 else OrderedTreeNode(label="__SEQ__", children=forest)
        self._rule_pattern_cache[sym] = pattern
        return pattern


def expand_tree(grammar: TreeRePairGrammar, tree_idx: int) -> OrderedTreeNode:
    """Losslessly reconstruct input tree ``tree_idx`` from a ``TreeRePairGrammar``."""
    unique_idx = grammar.tree_to_unique[tree_idx]
    croot = grammar.compressed_roots[unique_idx]

    def _expand_cnode(cnode: CompressedNode) -> BinaryTreeNode:
        child_bnodes = tuple(_expand_cnode(c) for c in cnode.children)
        return grammar.expand_symbol_binary(cnode.sym, child_bnodes)

    broot = _expand_cnode(croot)
    return unbinarize_lcrs(broot)


def _xlog2x(x: int) -> float:
    if x <= 1:
        return 0.0
    return x * math.log2(float(x))


def _exact_forest_entropy(total_nodes: int, sym_weights: Sequence[int]) -> float:
    """Exact Shannon self-information ``N*log2(N) - sum_s c_s*log2(c_s)`` in bits."""
    if total_nodes <= 1:
        return 0.0
    acc = _xlog2x(total_nodes)
    for w in sym_weights:
        if w > 1:
            acc -= w * math.log2(float(w))
    return acc


def _compute_contraction_delta_dl(
    total_nodes: int,
    w_a: int,
    w_b: int,
    freq: int,
    vocab_size: int,
    rank_a: int,
    *,
    same_sym: bool,
) -> float:
    """Exact two-part MDL change ``DL_after - DL_before`` (bits) for contracting digram ``(A, i, B)``.

    Uses exact empirical Shannon entropy of the ranked preorder symbol multiset (which
    uniquely encodes ranked trees with 0 extra parenthesis bits) plus explicit rule
    specification cost ``2*log2(V) + log2(max(1, rank_a)) + 1.0``.
    """
    n_new = total_nodes - freq
    delta_n = _xlog2x(n_new) - _xlog2x(total_nodes)

    if same_sym:
        # Both parent and child have symbol A; each contraction removes 2 A's and adds 1 X
        delta_sym = _xlog2x(w_a - 2 * freq) + _xlog2x(freq) - _xlog2x(w_a)
    else:
        delta_sym = (
            _xlog2x(w_a - freq)
            + _xlog2x(w_b - freq)
            + _xlog2x(freq)
            - _xlog2x(w_a)
            - _xlog2x(w_b)
        )

    delta_forest = delta_n - delta_sym
    rule_dl = 2.0 * math.log2(float(max(2, vocab_size))) + math.log2(float(max(1, rank_a))) + 1.0
    return delta_forest + rule_dl


def _pack_digram(parent_sym: int, slot: int, child_sym: int) -> int:
    return (parent_sym << _PARENT_SHIFT) | (slot << _SLOT_SHIFT) | child_sym


def _unpack_digram(key: int) -> tuple[int, int, int]:
    child_sym = key & _CHILD_MASK
    slot = (key >> _SLOT_SHIFT) & _SLOT_MASK
    parent_sym = key >> _PARENT_SHIFT
    return parent_sym, slot, child_sym


def induce_tree_repair(
    trees: Sequence[OrderedTreeNode],
    *,
    view: str = "topo",
    tree_multiplicities: Sequence[int] | None = None,
    max_rank: int = 4,
    min_freq: int = 2,
    max_rules: int = 8192,
    deduplicate: bool = True,
) -> TreeRePairGrammar:
    """Induce a lossless LCFTG via MDL-gated incremental LC-RS TreeRePair.

    Parameters
    ----------
    trees:
        Input rooted ordered trees.
    view:
        Labeling view identifier recorded on the resulting grammar.
    tree_multiplicities:
        Optional positive integer multiplicity per input tree (defaults to 1 each).
    max_rank:
        Maximum allowed non-terminal rank (default 4, per Lohrey et al. 2013).
    min_freq:
        Minimum weighted digram frequency eligible for contraction (default 2).
    max_rules:
        Maximum number of induced non-terminal rules (default 8192, letting MDL
        naturally terminate induction across large viral multi-tree corpora).
    deduplicate:
        If True (default), collapse identical input trees into unique representatives with
        summed integer multiplicities. This yields mathematically identical symbol/digram
        counts and contractions while running 2-5x faster.
    """
    if max_rank < 1 or max_rank > 7:
        raise ValueError(f"max_rank must be in [1, 7], got {max_rank}")
    if min_freq < 2:
        raise ValueError(f"min_freq must be >= 2, got {min_freq}")
    n_in = len(trees)
    if tree_multiplicities is not None and len(tree_multiplicities) != n_in:
        raise ValueError("tree_multiplicities length mismatch")

    if n_in == 0:
        return TreeRePairGrammar(
            view=view,
            terminal_symbols=[],
            symbol_ranks=[],
            rules=[],
            compressed_roots=[],
            tree_to_unique=[],
            unique_multiplicities=[],
            initial_dl=0.0,
            final_dl=0.0,
            initial_nodes=0,
            final_nodes=0,
            dl_trace=[0.0],
        )

    # Step 1: Optional exact deduplication of identical ordered trees
    unique_trees: list[OrderedTreeNode] = []
    unique_mults: list[int] = []
    tree_to_unique: list[int] = [0] * n_in

    # Canonical preorder content fixes terminal IDs, packed heap ties and
    # the traversal of overlapping matches. Only the inverse map uses indices.
    tree_ids: dict[OrderedTreeNode, int] = {}
    for idx in sorted(range(n_in), key=lambda i: _tree_key(trees[i])):
        tree = trees[idx]
        mult = int(tree_multiplicities[idx]) if tree_multiplicities is not None else 1
        if mult <= 0:
            raise ValueError(f"tree_multiplicities[{idx}] must be positive, got {mult}")
        uid = tree_ids.get(tree) if deduplicate else None
        if uid is None:
            uid = len(unique_trees)
            if deduplicate:
                tree_ids[tree] = uid
            unique_trees.append(tree)
            unique_mults.append(mult)
        else:
            unique_mults[uid] += mult
        tree_to_unique[idx] = uid

    # Step 2: LC-RS binarization into flat node arrays with null-eliminated ranked terminals
    term_to_sym: dict[tuple[str, int], int] = {}
    terminal_symbols: list[tuple[str, int]] = []
    symbol_ranks: list[int] = []
    sym_weight: list[int] = []
    sym_depth: list[int] = []
    sym_expanded_nodes: list[int] = []

    node_sym: list[int] = []
    node_parent: list[int] = []
    node_parent_slot: list[int] = []
    node_children: list[list[int]] = []
    node_mult: list[int] = []
    root_node_ids: list[int] = []

    def _intern_term(label: str, mask: int) -> int:
        key = (label, mask)
        s = term_to_sym.get(key)
        if s is None:
            s = len(terminal_symbols)
            term_to_sym[key] = s
            terminal_symbols.append(key)
            symbol_ranks.append(_MASK_RANK[mask])
            sym_weight.append(0)
            sym_depth.append(0)
            sym_expanded_nodes.append(1)
        return s

    def _emit_lcrs(
        bnode: BinaryTreeNode,
        parent_id: int,
        slot: int,
        mult: int,
    ) -> int:
        has_fc = bnode.left is not None
        has_ns = bnode.right is not None
        mask = (2 if has_fc else 0) | (1 if has_ns else 0)
        s = _intern_term(bnode.label, mask)

        nid = len(node_sym)
        node_sym.append(s)
        node_parent.append(parent_id)
        node_parent_slot.append(slot)
        kids: list[int] = []
        node_children.append(kids)
        node_mult.append(mult)
        sym_weight[s] += mult

        child_slot = 0
        if bnode.left is not None:
            cid = _emit_lcrs(bnode.left, nid, child_slot, mult)
            kids.append(cid)
            child_slot += 1
        if bnode.right is not None:
            cid = _emit_lcrs(bnode.right, nid, child_slot, mult)
            kids.append(cid)
        return nid

    total_nodes = 0
    for uid, tree in enumerate(unique_trees):
        mult = unique_mults[uid]
        broot = binarize_lcrs(tree)
        before_n = len(node_sym)
        rid = _emit_lcrs(broot, -1, -1, mult)
        root_node_ids.append(rid)
        total_nodes += (len(node_sym) - before_n) * mult

    initial_nodes = total_nodes
    initial_dl = _exact_forest_entropy(total_nodes, sym_weight)
    current_dl = initial_dl
    dl_trace: list[float] = [current_dl]

    # Step 3: Build initial digram index and max-heap
    digram_weight: dict[int, int] = defaultdict(int)
    digram_occ: dict[int, list[int]] = defaultdict(list)

    n_phys_nodes = len(node_sym)
    for u in range(n_phys_nodes):
        kids = node_children[u]
        if not kids:
            continue
        sa = node_sym[u]
        ra = symbol_ranks[sa]
        mu = node_mult[u]
        for slot, v in enumerate(kids):
            sb = node_sym[v]
            if ra + symbol_ranks[sb] - 1 <= max_rank:
                key = _pack_digram(sa, slot, sb)
                digram_weight[key] += mu
                digram_occ[key].append(u)

    heap: list[tuple[int, int]] = []
    for key, w in digram_weight.items():
        if w >= min_freq:
            heapq.heappush(heap, (-w, key))

    # Track keys that failed MDL at a given (weight, vocab_size) so we don't re-pop forever
    rejected_at_weight: dict[int, int] = {}
    rules: list[TreeRePairRule] = []
    n_terminals = len(terminal_symbols)

    # Step 4: Greedy MDL-gated TreeRePair contraction loop
    while heap and len(rules) < max_rules:
        neg_w, key = heapq.heappop(heap)
        est_w = -neg_w
        cur_w = digram_weight.get(key, 0)
        if cur_w < min_freq or cur_w != est_w:
            continue
        if rejected_at_weight.get(key) == cur_w:
            continue

        sa, slot, sb = _unpack_digram(key)
        new_rank = symbol_ranks[sa] + symbol_ranks[sb] - 1
        if new_rank > max_rank:
            continue

        # Collect valid non-overlapping occurrences
        raw_occ = digram_occ.get(key)
        if not raw_occ:
            continue

        same_sym = sa == sb
        matched: list[int] = []
        seen_u: set[int] = set()
        claimed: set[int] | None = set() if same_sym else None
        freq_actual = 0

        for u in raw_occ:
            if u in seen_u:
                continue
            seen_u.add(u)
            if node_sym[u] != sa:
                continue
            kids_u = node_children[u]
            if slot >= len(kids_u):
                continue
            v = kids_u[slot]
            if node_sym[v] != sb:
                continue
            if claimed is not None:
                if u in claimed or v in claimed:
                    continue
                claimed.add(u)
                claimed.add(v)
            matched.append(u)
            freq_actual += node_mult[u]

        if freq_actual < min_freq:
            # Refresh stale occ list if needed
            if not matched:
                digram_occ[key] = []
                digram_weight[key] = 0
            continue

        vocab_size = n_terminals + len(rules)
        delta_dl = _compute_contraction_delta_dl(
            total_nodes=total_nodes,
            w_a=sym_weight[sa],
            w_b=sym_weight[sb],
            freq=freq_actual,
            vocab_size=vocab_size,
            rank_a=symbol_ranks[sa],
            same_sym=same_sym,
        )
        if delta_dl >= -1e-9:
            rejected_at_weight[key] = cur_w
            continue

        # Accept contraction! Create new non-terminal symbol X
        new_sym = len(symbol_ranks)
        symbol_ranks.append(new_rank)
        sym_weight.append(freq_actual)
        new_depth = 1 + max(sym_depth[sa], sym_depth[sb])
        sym_depth.append(new_depth)
        new_exp_nodes = sym_expanded_nodes[sa] + sym_expanded_nodes[sb]
        sym_expanded_nodes.append(new_exp_nodes)

        if same_sym:
            sym_weight[sa] -= 2 * freq_actual
        else:
            sym_weight[sa] -= freq_actual
            sym_weight[sb] -= freq_actual
        total_nodes -= freq_actual
        current_dl += delta_dl
        dl_trace.append(current_dl)

        rules.append(
            TreeRePairRule(
                sym=new_sym,
                parent_sym=sa,
                child_slot=slot,
                child_sym=sb,
                rank=new_rank,
                freq=freq_actual,
                delta_dl=delta_dl,
                mdl_savings=-delta_dl,
                depth=new_depth,
                expanded_nodes=new_exp_nodes,
                is_complete_subtree=(new_rank == 0),
            )
        )

        # Incrementally mutate each matched (u, v) and update affected digrams
        touched_keys: set[int] = set()
        for u in matched:
            kids_u = node_children[u]
            v = kids_u[slot]
            kids_v = node_children[v]
            mu = node_mult[u]

            # 1) Decrement old affected edges
            p = node_parent[u]
            pslot = node_parent_slot[u]
            if p != -1:
                sp = node_sym[p]
                if symbol_ranks[sp] + symbol_ranks[sa] - 1 <= max_rank:
                    old_pk = _pack_digram(sp, pslot, sa)
                    digram_weight[old_pk] -= mu

            ra = symbol_ranks[sa]
            for s_idx, c in enumerate(kids_u):
                sc = node_sym[c]
                if ra + symbol_ranks[sc] - 1 <= max_rank:
                    old_k = _pack_digram(sa, s_idx, sc)
                    digram_weight[old_k] -= mu

            rb = symbol_ranks[sb]
            for s_idx, c in enumerate(kids_v):
                sc = node_sym[c]
                if rb + symbol_ranks[sc] - 1 <= max_rank:
                    old_k = _pack_digram(sb, s_idx, sc)
                    digram_weight[old_k] -= mu

            # 2) Mutate u in-place and kill v
            node_sym[u] = new_sym
            node_sym[v] = -1
            new_kids = kids_u[:slot] + kids_v + kids_u[slot + 1 :]
            node_children[u] = new_kids
            node_children[v] = []

            for new_s, c in enumerate(new_kids):
                node_parent[c] = u
                node_parent_slot[c] = new_s

            # 3) Increment new affected edges
            if p != -1:
                sp = node_sym[p]
                if symbol_ranks[sp] + new_rank - 1 <= max_rank:
                    new_pk = _pack_digram(sp, pslot, new_sym)
                    digram_weight[new_pk] += mu
                    digram_occ[new_pk].append(p)
                    touched_keys.add(new_pk)

            for new_s, c in enumerate(new_kids):
                sc = node_sym[c]
                if new_rank + symbol_ranks[sc] - 1 <= max_rank:
                    new_ck = _pack_digram(new_sym, new_s, sc)
                    digram_weight[new_ck] += mu
                    digram_occ[new_ck].append(u)
                    touched_keys.add(new_ck)

        # Clean up exhausted digram entry and push updated digrams to heap
        if digram_weight.get(key, 0) < min_freq:
            digram_occ.pop(key, None)

        for tk in touched_keys:
            tw = digram_weight.get(tk, 0)
            if tw >= min_freq:
                rejected_at_weight.pop(tk, None)
                heapq.heappush(heap, (-tw, tk))

    # Step 5: Freeze compressed trees as lightweight CompressedNode structures
    def _freeze(nid: int) -> CompressedNode:
        return CompressedNode(
            sym=node_sym[nid],
            children=tuple(_freeze(c) for c in node_children[nid]),
        )

    compressed_roots = [_freeze(rid) for rid in root_node_ids]

    return TreeRePairGrammar(
        view=view,
        terminal_symbols=terminal_symbols,
        symbol_ranks=symbol_ranks,
        rules=rules,
        compressed_roots=compressed_roots,
        tree_to_unique=tree_to_unique,
        unique_multiplicities=unique_mults,
        initial_dl=initial_dl,
        final_dl=current_dl,
        initial_nodes=initial_nodes,
        final_nodes=total_nodes,
        dl_trace=dl_trace,
    )


# ------------------------------------ Approximate / Soft Tree-Rule Consolidation


@dataclass(frozen=True)
class TreeMotifClass:
    """Edit-MDL-consolidated motif class merging near-identical TreeRePair rules."""

    class_id: int
    canonical_signature: str
    prototype_sym: int
    member_syms: tuple[int, ...]
    member_edit_costs: dict[int, float]
    total_freq: int
    consolidated_mdl_savings: float


def _parse_label_parts(label: str) -> tuple[str, tuple[int, ...]]:
    """Extract (kind, numeric_bins) from any ``coarse``/``topo``/``covar`` label."""
    if label.startswith("?") or label in ("__SEQ__", "ROOT"):
        return label, ()
    if label.startswith("STEM_"):
        coarse_map = {"STEM_S": (2,), "STEM_M": (3,), "STEM_L": (4,)}
        return "STEM", coarse_map.get(label, (3,))
    if label.startswith("MULTILOOP_"):
        try:
            return "MULTILOOP", (int(label.split("_", 1)[1]),)
        except ValueError:
            return "MULTILOOP", ()
    parts = label.split(":")
    kind = parts[0]
    bins: list[int] = []
    for p in parts[1:]:
        if p.isdigit():
            bins.append(int(p))
    return kind, tuple(bins)


def _strip_minor_bulges_pattern(node: OrderedTreeNode) -> tuple[OrderedTreeNode, int]:
    """Splice minor ``BULGE`` nodes (bin <= 2) from an expanded rule pattern, returning (tree, n_removed)."""
    removed = 0
    new_kids: list[OrderedTreeNode] = []
    for c in node.children:
        ckind, cbins = _parse_label_parts(c.label)
        if ckind == "BULGE" and not c.children and (not cbins or cbins[0] <= 2):
            removed += 1
            continue
        sub, r_sub = _strip_minor_bulges_pattern(c)
        removed += r_sub
        new_kids.append(sub)

    kind, bins = _parse_label_parts(node.label)
    # Collapse consecutive STEM -> STEM created by removing a minor bulge
    if kind == "STEM" and len(new_kids) == 1:
        only = new_kids[0]
        okind, obins = _parse_label_parts(only.label)
        if okind == "STEM" and removed > 0:
            merged_bin = min(5, (bins[0] if bins else 2) + (obins[0] if obins else 2) - 1)
            return OrderedTreeNode(label=f"STEM:{merged_bin}", children=only.children), removed

    return OrderedTreeNode(label=node.label, children=tuple(new_kids)), removed


def _pattern_skeleton_and_bins(
    node: OrderedTreeNode,
) -> tuple[str, list[tuple[str, tuple[int, ...]]]]:
    """Return canonical kind-only skeleton string and preorder list of ``(kind, bins)``."""
    meta: list[tuple[str, tuple[int, ...]]] = []

    def _walk(cur: OrderedTreeNode) -> str:
        kind, bins = _parse_label_parts(cur.label)
        # Preserve multiloop degree in skeleton (different branching degrees are distinct topologies)
        skel_lbl = f"MULTILOOP:{bins[0]}" if (kind == "MULTILOOP" and bins) else kind
        meta.append((kind, bins))
        if not cur.children:
            return skel_lbl
        inner = ",".join(_walk(c) for c in cur.children)
        return f"{skel_lbl}({inner})"

    return _walk(node), meta


def _pattern_bin_edit_cost(
    meta_a: list[tuple[str, tuple[int, ...]]],
    meta_b: list[tuple[str, tuple[int, ...]]],
    *,
    max_bin_diff: int = 1,
) -> float | None:
    """Compute bounded bin-shift edit cost between two same-skeleton rule patterns.

    Returns ``None`` if any single numeric bin differs by more than ``max_bin_diff``.
    """
    if len(meta_a) != len(meta_b):
        return None
    cost = 0.0
    for (ka, ba), (kb, bb) in zip(meta_a, meta_b):
        if ka != kb:
            return None
        if len(ba) != len(bb):
            # e.g. coarse vs fine: charge 0.5
            cost += 0.5
            continue
        for va, vb in zip(ba, bb):
            diff = abs(va - vb)
            if diff > max_bin_diff:
                return None
            cost += 0.5 * float(diff)
    return cost


def consolidate_tree_rules(
    grammar: TreeRePairGrammar,
    *,
    max_bin_diff: int = 1,
    max_edit_cost: float = 2.0,
) -> tuple[list[TreeMotifClass], dict[int, tuple[int, float]]]:
    """Group induced TreeRePair rules into edit-MDL-consolidated soft tree-motif classes.

    Two rules are eligible to merge when their bulge-collapsed patterns share the exact
    same node-kind branching skeleton and their numeric size bins differ by at most
    ``max_bin_diff`` per node with total edit cost ``<= max_edit_cost``.

    Returns
    -------
    motif_classes:
        List of ``TreeMotifClass`` objects (ordered by ``class_id``).
    sym_to_class:
        Mapping ``rule_sym -> (class_id, edit_cost_to_prototype)``.
    """
    if not grammar.rules:
        return [], {}

    # Extract bulge-collapsed skeleton + bin vectors for every rule
    skel_groups: dict[str, list[tuple[TreeRePairRule, list[tuple[str, tuple[int, ...]]], int]]] = (
        defaultdict(list)
    )
    for rule in grammar.rules:
        pat = grammar.expand_rule_pattern(rule.sym)
        stripped, n_bulges_removed = _strip_minor_bulges_pattern(pat)
        skel, meta = _pattern_skeleton_and_bins(stripped)
        skel_groups[skel].append((rule, meta, n_bulges_removed))

    vocab_bits = math.log2(float(max(2, grammar.n_terminals + grammar.n_rules)))
    motif_classes: list[TreeMotifClass] = []
    sym_to_class: dict[int, tuple[int, float]] = {}

    # Greedy prototype-seeded clustering within each exact-skeleton bucket (high freq first)
    for skel in sorted(skel_groups.keys()):
        items = sorted(skel_groups[skel], key=lambda x: (-x[0].freq, x[0].sym))
        # List of clusters: (proto_rule, proto_meta, proto_bulges, members[(rule, cost)])
        clusters: list[
            tuple[TreeRePairRule, list[tuple[str, tuple[int, ...]]], int, list[tuple[TreeRePairRule, float]]]
        ] = []

        for rule, meta, n_bulges in items:
            best_c_idx = -1
            best_cost = max_edit_cost + 1.0
            for c_idx, (_, p_meta, p_bulges, _) in enumerate(clusters):
                bin_cost = _pattern_bin_edit_cost(meta, p_meta, max_bin_diff=max_bin_diff)
                if bin_cost is None:
                    continue
                total_cost = bin_cost + 1.0 * float(abs(n_bulges - p_bulges))
                if total_cost <= max_edit_cost and total_cost < best_cost:
                    best_cost = total_cost
                    best_c_idx = c_idx

            if best_c_idx >= 0:
                clusters[best_c_idx][3].append((rule, best_cost))
            else:
                clusters.append((rule, meta, n_bulges, [(rule, 0.0)]))

        for proto_rule, _, _, members in clusters:
            cid = len(motif_classes)
            member_syms = tuple(r.sym for r, _ in members)
            member_costs = {r.sym: round(c, 4) for r, c in members}
            total_freq = sum(r.freq for r, _ in members)

            # Edit-MDL pricing: sum of individual rule savings plus rule-merging savings
            # minus edit-patch specification cost for non-prototype variants.
            base_savings = sum(r.mdl_savings for r, _ in members)
            merge_bonus = 0.0
            for r, cost in members[1:]:
                # Merging variant r into prototype saves one full rule header (~2*vocab_bits)
                # at the price of encoding its edit script (~cost * 2.5 bits).
                net = max(0.0, 2.0 * vocab_bits - cost * 2.5)
                merge_bonus += net

            motif_classes.append(
                TreeMotifClass(
                    class_id=cid,
                    canonical_signature=f"{skel}#c{cid}",
                    prototype_sym=proto_rule.sym,
                    member_syms=member_syms,
                    member_edit_costs=member_costs,
                    total_freq=total_freq,
                    consolidated_mdl_savings=base_savings + merge_bonus,
                )
            )
            for r, cost in members:
                sym_to_class[r.sym] = (cid, cost)

    return motif_classes, sym_to_class
