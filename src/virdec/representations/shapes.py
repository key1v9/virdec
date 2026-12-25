"""Exact pure-Python implementation of Giegerich et al. (2004) abstract RNA shapes.

Implements the five canonical abstraction levels (pi_1 through pi_5) defined in:
    Giegerich, Voss & Rehmsmeier (2004), "Abstract shapes of RNA",
    Nucleic Acids Research 32(16):4843-4851.

Abstraction hierarchy (most concrete -> most abstract):
    - Level 1 (pi_1): Preserves all helices ``[...]`` and all unpaired regions
      ``_`` in external loops, multiloops, bulges, and internal loops (hairpin
      loop unpaired bases are omitted, since every hairpin ``[]`` has a loop).
      Example: ``..((..((...))..))..`` -> ``_[_[]_]_``
    - Level 2 (pi_2): Retains helix interruptions (bulges and internal loops)
      and their ``_`` markers, but omits ``_`` in external loops and multiloops.
      Example: ``..((..((...))..))..`` -> ``[_[]_]``
    - Level 3 (pi_3): Drops all ``_`` markers while retaining every helix
      interruption (bulges, internal loops, and multiloops) as nested ``[...]``.
      Example: ``..((..((...))..))..`` -> ``[[]]``
    - Level 4 (pi_4): Drops all ``_`` markers and collapses one-sided bulges,
      retaining internal loops (two-sided interruptions) and multiloops.
      Example: bulge ``((..((...))))`` -> ``[]``; internal ``((..((...))..))`` -> ``[[]]``
    - Level 5 (pi_5): Purest nesting topology. Drops all ``_`` markers and
      collapses both bulges and internal loops; only multiloops create nesting.
      Example: hairpin ``[]``, tandem hairpins ``[][]``, internal-loop stem
      ``[]``, multiloop ``[[][]]``, tRNA cloverleaf ``[[][][]]``.

An all-unpaired non-empty structure (e.g. ``"....."``) maps to ``"_"`` at all
levels; an empty string ``""`` maps to ``""``.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class HelixNode:
    """Internal representation of a maximal contiguous stacked helix."""

    outer_i: int  # 5' outermost paired index (0-based)
    outer_j: int  # 3' outermost paired index (0-based)
    inner_i: int  # 5' innermost paired index (0-based)
    inner_j: int  # 3' innermost paired index (0-based)
    length: int  # number of stacked base pairs (>= 1)
    children: tuple[HelixNode, ...]  # directly enclosed helices in 5'->3' order


def parse_dot_bracket(dot_bracket: str) -> list[int]:
    """Validate a nested dot-bracket string over ``(``, ``)``, ``.`` and return pair table.

    Returns a list ``partner`` of length ``len(dot_bracket)`` where ``partner[i] == j``
    if positions ``i`` and ``j`` are paired, and ``partner[i] == -1`` if unpaired.
    Raises ``ValueError`` on invalid characters or unbalanced parentheses.
    """
    n = len(dot_bracket)
    partner = [-1] * n
    stack: list[int] = []
    for i, ch in enumerate(dot_bracket):
        if ch == "(":
            stack.append(i)
        elif ch == ")":
            if not stack:
                raise ValueError(
                    f"Unbalanced closing parenthesis ')' at index {i} in dot-bracket string"
                )
            j = stack.pop()
            partner[j] = i
            partner[i] = j
        elif ch == ".":
            continue
        else:
            raise ValueError(
                f"Invalid character {ch!r} at index {i}; expected only '(', ')', or '.'"
            )
    if stack:
        raise ValueError(
            f"Unbalanced opening parenthesis '(' at index {stack[-1]} in dot-bracket string"
        )
    return partner


def build_helix_forest(
    dot_bracket: str,
    partner: list[int] | None = None,
) -> tuple[HelixNode, ...]:
    """Decompose a valid dot-bracket string into a forest of maximal stacked helices."""
    if partner is None:
        partner = parse_dot_bracket(dot_bracket)
    n = len(dot_bracket)

    def _parse_region(start: int, end: int) -> tuple[HelixNode, ...]:
        helices: list[HelixNode] = []
        pos = start
        while pos <= end:
            if partner[pos] == -1:
                pos += 1
                continue
            outer_i = pos
            outer_j = partner[pos]
            # Collapse maximal directly stacked pairs: (i, j), (i+1, j-1), ...
            inner_i = outer_i
            inner_j = outer_j
            while inner_i + 1 < inner_j - 1 and partner[inner_i + 1] == inner_j - 1:
                inner_i += 1
                inner_j -= 1
            length = inner_i - outer_i + 1
            children = _parse_region(inner_i + 1, inner_j - 1)
            helices.append(
                HelixNode(
                    outer_i=outer_i,
                    outer_j=outer_j,
                    inner_i=inner_i,
                    inner_j=inner_j,
                    length=length,
                    children=children,
                )
            )
            pos = outer_j + 1
        return tuple(helices)

    return _parse_region(0, n - 1)


def _render_helix(node: HelixNode, level: int) -> str:
    """Render a single maximal helix node at Giegerich abstraction level 1..5."""
    children = node.children
    if not children:
        # Hairpin loop: [] at every level (hairpin unpaired bases are never '_' in pi_1..pi_5)
        return "[]"

    if len(children) == 1:
        child = children[0]
        left_unpaired = child.outer_i > node.inner_i + 1
        right_unpaired = child.outer_j < node.inner_j - 1
        child_shape = _render_helix(child, level)

        if level == 5:
            # Collapse both bulges and internal loops
            return child_shape

        if level == 4:
            # Collapse one-sided bulges; retain two-sided internal loops
            if left_unpaired and right_unpaired:
                return f"[{child_shape}]"
            return child_shape

        if level == 3:
            # Retain all bulges and internal loops as nested brackets, without '_'
            return f"[{child_shape}]"

        # Levels 1 and 2: retain bulge/internal loop '_' markers
        left_str = "_" if left_unpaired else ""
        right_str = "_" if right_unpaired else ""
        return f"[{left_str}{child_shape}{right_str}]"

    # Multiloop (>= 2 child helices)
    if level >= 2:
        inner = "".join(_render_helix(c, level) for c in children)
        return f"[{inner}]"

    # Level 1: preserve unpaired runs inside the multiloop
    parts: list[str] = []
    cursor = node.inner_i + 1
    for child in children:
        if child.outer_i > cursor:
            parts.append("_")
        parts.append(_render_helix(child, level))
        cursor = child.outer_j + 1
    if cursor <= node.inner_j - 1:
        parts.append("_")
    return f"[{''.join(parts)}]"


def _render_forest(
    forest: tuple[HelixNode, ...],
    seq_len: int,
    level: int,
) -> str:
    if seq_len == 0:
        return ""
    if not forest:
        return "_"
    if level >= 2:
        return "".join(_render_helix(h, level) for h in forest)

    # Level 1: preserve exterior unpaired runs
    parts: list[str] = []
    cursor = 0
    for h in forest:
        if h.outer_i > cursor:
            parts.append("_")
        parts.append(_render_helix(h, level))
        cursor = h.outer_j + 1
    if cursor < seq_len:
        parts.append("_")
    return "".join(parts)


def abstract_shape(dot_bracket: str, level: int = 5) -> str:
    """Compute the Giegerich et al. (2004) abstract RNA shape at ``level`` (1..5)."""
    if level not in (1, 2, 3, 4, 5):
        raise ValueError(f"Abstract shape level must be in {{1, 2, 3, 4, 5}}, got {level!r}")
    if not dot_bracket:
        return ""
    forest = build_helix_forest(dot_bracket)
    return _render_forest(forest, len(dot_bracket), level)


def all_shapes(
    dot_bracket: str,
    levels: tuple[int, ...] = (5, 3, 1),
) -> dict[int, str]:
    """Compute abstract RNA shapes for multiple levels with a single parse."""
    for lvl in levels:
        if lvl not in (1, 2, 3, 4, 5):
            raise ValueError(f"Abstract shape level must be in {{1, 2, 3, 4, 5}}, got {lvl!r}")
    if not dot_bracket:
        return {lvl: "" for lvl in levels}
    forest = build_helix_forest(dot_bracket)
    n = len(dot_bracket)
    return {lvl: _render_forest(forest, n, lvl) for lvl in levels}
