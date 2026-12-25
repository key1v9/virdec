"""Content ordering at the corpus boundary, before vocabulary or rule IDs exist."""

import json
from collections.abc import Sequence
from hashlib import sha256
from typing import TypeVar

T = TypeVar("T")


def content_key(content: object) -> tuple[str, bytes]:
    """Frame token boundaries unambiguously. The bytes break even a digest collision."""
    data = json.dumps(content, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return sha256(data).hexdigest(), data


def canonical_streams(streams: Sequence[Sequence[str]]) -> tuple[list[Sequence[str]], list[int]]:
    order = sorted(range(len(streams)), key=lambda i: content_key(tuple(streams[i])))
    return [streams[i] for i in order], order


def restore_rows(rows: list[T], order: list[int]) -> list[T]:
    """Undo induction order on feature rows, before forming either similarity axis."""
    restored = rows.copy()
    for original, row in zip(order, rows, strict=True):
        restored[original] = row
    return restored
