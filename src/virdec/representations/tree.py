"""Canonical ordered RNA secondary-structure tree representation.

Converts any valid ``dot_bracket`` (and optional ``sequence``) into a rooted
ordered tree of ``RNATreeNode`` objects designed for TreeRePair / DAG grammar
compression and tree-kernel methods:

    - ``ROOT``: exterior level with ordered top-level ``STEM`` children
    - ``STEM(len_bin, gc_bin, wc_frac, ...)``: maximal contiguous helix
    - ``HAIRPIN(len_bin, purine_frac)``: terminal hairpin loop inside a stem
    - ``BULGE(side, len_bin)``: one-sided bulge (``side`` in ``{"L", "R"}``),
      ordered 5'->3' relative to the sibling inner ``STEM``
    - ``INTERNAL(l_bin, r_bin)``: two-sided internal loop wrapping its inner ``STEM``
    - ``MULTILOOP(degree)``: branching junction wrapping ``degree >= 2`` child ``STEM``s
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import Any

from virdec.representations.shapes import HelixNode, build_helix_forest, parse_dot_bracket
from virdec.representations.tokens import (
    hairpin_length_bin,
    loop_length_bin,
    normalize_rna,
    pair_class,
    purine_pyrimidine,
    stem_length_bin,
)


def _gc_bin(gc_frac: float | None) -> str:
    if gc_frac is None:
        return "U"
    if gc_frac < 0.40:
        return "L"
    if gc_frac <= 0.65:
        return "M"
    return "H"


def _purine_bin(purine_frac: float | None) -> str:
    if purine_frac is None:
        return "U"
    if purine_frac < 0.35:
        return "Y"
    if purine_frac <= 0.65:
        return "B"
    return "R"


@dataclass(frozen=True)
class RNATreeNode:
    """Immutable node in a canonical rooted ordered RNA structure tree."""

    kind: str  # ROOT | STEM | HAIRPIN | BULGE | INTERNAL | MULTILOOP
    children: tuple[RNATreeNode, ...] = ()
    # Span in 0-based coordinates (inclusive [start, end], or (-1, -1) if empty)
    start: int = -1
    end: int = -1
    # Discrete structural bins
    len_bin: int | None = None
    l_bin: int | None = None
    r_bin: int | None = None
    side: str | None = None  # "L" | "R" for BULGE
    degree: int | None = None  # number of child stems for MULTILOOP
    # Sequence-derived features (None when built from structure alone)
    gc_bin: str | None = None
    gc_frac: float | None = None
    wc_frac: float | None = None
    purine_frac: float | None = None
    # Exact raw integer measurements for diagnostics / custom binning
    raw_len: int = 0
    meta: dict[str, Any] = field(default_factory=dict, compare=False, hash=False)

    def label(self, *, include_seq_features: bool = False) -> str:
        """Compact canonical discrete node label for TreeRePair / DAG / tree kernels."""
        if self.kind == "ROOT":
            return "ROOT"
        if self.kind == "STEM":
            base = f"STEM:{self.len_bin}"
            if include_seq_features and self.gc_bin is not None:
                wc_tag = "W" if (self.wc_frac is not None and self.wc_frac >= 0.8) else "O"
                return f"{base}:{self.gc_bin}:{wc_tag}"
            return base
        if self.kind == "HAIRPIN":
            base = f"HAIRPIN:{self.len_bin}"
            if include_seq_features and self.purine_frac is not None:
                return f"{base}:{_purine_bin(self.purine_frac)}"
            return base
        if self.kind == "BULGE":
            return f"BULGE:{self.side}:{self.len_bin}"
        if self.kind == "INTERNAL":
            return f"INTERNAL:{self.l_bin}:{self.r_bin}"
        if self.kind == "MULTILOOP":
            return f"MULTILOOP:{self.degree}"
        return self.kind

    def to_bracket_string(self, *, include_seq_features: bool = False) -> str:
        """Serialize to canonical bracketed tree string, e.g. ``ROOT(STEM:2(HAIRPIN:2))``."""
        lbl = self.label(include_seq_features=include_seq_features)
        if not self.children:
            return lbl
        child_str = ",".join(
            c.to_bracket_string(include_seq_features=include_seq_features)
            for c in self.children
        )
        return f"{lbl}({child_str})"

    def iter_preorder(self) -> Iterator[RNATreeNode]:
        """Yield nodes in left-to-right preorder."""
        yield self
        for c in self.children:
            yield from c.iter_preorder()

    def iter_postorder(self) -> Iterator[RNATreeNode]:
        """Yield nodes in left-to-right postorder."""
        for c in self.children:
            yield from c.iter_postorder()
        yield self

    def size(self) -> int:
        """Total number of nodes in this subtree (including self)."""
        return 1 + sum(c.size() for c in self.children)

    def depth(self) -> int:
        """Height of this subtree (leaf has depth 0)."""
        if not self.children:
            return 0
        return 1 + max(c.depth() for c in self.children)

    def subtree_signatures(self, *, include_seq_features: bool = False) -> list[str]:
        """Return canonical bracket string of every subtree (useful for DAG / kernel features)."""
        return [
            node.to_bracket_string(include_seq_features=include_seq_features)
            for node in self.iter_preorder()
        ]

    def to_dict(self) -> dict[str, Any]:
        """Serialize node and subtree to a JSON-compatible dict."""
        return {
            "kind": self.kind,
            "label": self.label(include_seq_features=False),
            "start": self.start,
            "end": self.end,
            "len_bin": self.len_bin,
            "l_bin": self.l_bin,
            "r_bin": self.r_bin,
            "side": self.side,
            "degree": self.degree,
            "gc_bin": self.gc_bin,
            "gc_frac": self.gc_frac,
            "wc_frac": self.wc_frac,
            "purine_frac": self.purine_frac,
            "raw_len": self.raw_len,
            "children": [c.to_dict() for c in self.children],
        }


def build_rna_tree(dot_bracket: str, sequence: str | None = None) -> RNATreeNode:
    """Build a canonical rooted ordered ``RNATreeNode`` tree from ``dot_bracket`` (+ optional ``sequence``)."""
    n = len(dot_bracket)
    rna: str | None = None
    if sequence is not None:
        if len(sequence) != n:
            raise ValueError(
                f"Sequence length ({len(sequence)}) != dot-bracket length ({n})"
            )
        rna = normalize_rna(sequence)

    if n == 0:
        return RNATreeNode(kind="ROOT", children=(), start=-1, end=-1, raw_len=0)

    partner = parse_dot_bracket(dot_bracket)
    forest = build_helix_forest(dot_bracket, partner)

    def _build_stem(node: HelixNode) -> RNATreeNode:
        gc_frac: float | None = None
        wc_frac: float | None = None
        gc_b: str | None = None
        if rna is not None:
            gc_cnt = 0
            wc_cnt = 0
            for k in range(node.length):
                b_l = rna[node.outer_i + k]
                b_r = rna[node.outer_j - k]
                if b_l in ("G", "C"):
                    gc_cnt += 1
                if b_r in ("G", "C"):
                    gc_cnt += 1
                if pair_class(b_l, b_r) == "W":
                    wc_cnt += 1
            gc_frac = round(gc_cnt / (2.0 * node.length), 4)
            wc_frac = round(wc_cnt / float(node.length), 4)
            gc_b = _gc_bin(gc_frac)

        children = node.children
        if not children:
            hp_start = node.inner_i + 1
            hp_end = node.inner_j - 1
            hp_len = max(0, hp_end - hp_start + 1)
            pur_frac: float | None = None
            if rna is not None and hp_len > 0:
                pur_cnt = sum(
                    1 for p in range(hp_start, hp_end + 1) if purine_pyrimidine(rna[p]) == "R"
                )
                pur_frac = round(pur_cnt / float(hp_len), 4)
            hp_node = RNATreeNode(
                kind="HAIRPIN",
                children=(),
                start=hp_start if hp_len > 0 else node.inner_i,
                end=hp_end if hp_len > 0 else node.inner_j,
                len_bin=hairpin_length_bin(hp_len),
                purine_frac=pur_frac,
                raw_len=hp_len,
            )
            stem_children: tuple[RNATreeNode, ...] = (hp_node,)
        elif len(children) == 1:
            child = children[0]
            child_stem = _build_stem(child)
            left_len = child.outer_i - (node.inner_i + 1)
            right_len = (node.inner_j - 1) - child.outer_j
            if left_len > 0 and right_len > 0:
                internal_node = RNATreeNode(
                    kind="INTERNAL",
                    children=(child_stem,),
                    start=node.inner_i + 1,
                    end=node.inner_j - 1,
                    l_bin=loop_length_bin(left_len),
                    r_bin=loop_length_bin(right_len),
                    raw_len=left_len + right_len,
                    meta={"left_len": left_len, "right_len": right_len},
                )
                stem_children = (internal_node,)
            elif left_len > 0:
                bulge_node = RNATreeNode(
                    kind="BULGE",
                    children=(),
                    start=node.inner_i + 1,
                    end=child.outer_i - 1,
                    side="L",
                    len_bin=loop_length_bin(left_len),
                    raw_len=left_len,
                )
                stem_children = (bulge_node, child_stem)
            else:
                bulge_node = RNATreeNode(
                    kind="BULGE",
                    children=(),
                    start=child.outer_j + 1,
                    end=node.inner_j - 1,
                    side="R",
                    len_bin=loop_length_bin(right_len),
                    raw_len=right_len,
                )
                stem_children = (child_stem, bulge_node)
        else:
            ml_children = tuple(_build_stem(c) for c in children)
            ml_unpaired = (
                (children[0].outer_i - (node.inner_i + 1))
                + sum(
                    children[idx + 1].outer_i - (children[idx].outer_j + 1)
                    for idx in range(len(children) - 1)
                )
                + ((node.inner_j - 1) - children[-1].outer_j)
            )
            ml_node = RNATreeNode(
                kind="MULTILOOP",
                children=ml_children,
                start=node.inner_i + 1,
                end=node.inner_j - 1,
                degree=len(children),
                raw_len=ml_unpaired,
            )
            stem_children = (ml_node,)

        return RNATreeNode(
            kind="STEM",
            children=stem_children,
            start=node.outer_i,
            end=node.outer_j,
            len_bin=stem_length_bin(node.length),
            gc_bin=gc_b,
            gc_frac=gc_frac,
            wc_frac=wc_frac,
            raw_len=node.length,
        )

    root_children = tuple(_build_stem(h) for h in forest)
    return RNATreeNode(
        kind="ROOT",
        children=root_children,
        start=0,
        end=n - 1,
        raw_len=n,
        meta={"n_top_stems": len(root_children)},
    )
