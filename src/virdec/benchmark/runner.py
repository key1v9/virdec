"""Immutable experiment directory helper for reproducible Phase 2–4 runs.

Every run gets its own folder under ``experiments/<YYYYMMDD>-<slug>/`` with
``config.json`` (including git commit SHA and dataset/split SHA-256 hashes),
``command.txt``, ``metrics.json``, and ``notes.md``. Refuses to overwrite
existing experiment directories.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from virdec.benchmark.dataset import (
    DEFAULT_RFAM_SEED,
    DEFAULT_SPLIT_JSON,
    DEFAULT_SPLIT_SHA256,
    verify_split_integrity,
)
from virdec.tools import REPO_ROOT

DEFAULT_EXPERIMENTS_DIR = REPO_ROOT / "experiments"
_SLUG_RE = re.compile(r"^[a-z0-9][a-z0-9_-]{0,80}$")


def _git_info(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    try:
        sha = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=repo_root, text=True, stderr=subprocess.DEVNULL
        ).strip()
        status = subprocess.check_output(
            ["git", "status", "--porcelain"], cwd=repo_root, text=True, stderr=subprocess.DEVNULL
        ).strip()
        return {"git_commit_sha": sha, "git_dirty": bool(status)}
    except (subprocess.SubprocessError, OSError):
        return {"git_commit_sha": "unknown", "git_dirty": None}


def _file_sha256_if_exists(path: Path) -> str | None:
    if not path.is_file():
        return None
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


@dataclass(frozen=True)
class ExperimentRun:
    """Handle to an immutable ``experiments/<YYYYMMDD>-<slug>/`` directory."""

    run_dir: Path
    slug: str
    config: dict[str, Any]

    @property
    def config_path(self) -> Path:
        return self.run_dir / "config.json"

    @property
    def command_path(self) -> Path:
        return self.run_dir / "command.txt"

    @property
    def metrics_path(self) -> Path:
        return self.run_dir / "metrics.json"

    @property
    def notes_path(self) -> Path:
        return self.run_dir / "notes.md"

    def save_metrics(self, metrics: dict[str, Any]) -> Path:
        """Write ``metrics.json`` (refuses to overwrite if already written)."""
        if self.metrics_path.exists():
            raise FileExistsError(
                f"Refusing to overwrite immutable metrics file: {self.metrics_path}"
            )
        self.metrics_path.write_text(
            json.dumps(metrics, indent=2, sort_keys=False) + "\n", encoding="utf-8"
        )
        return self.metrics_path

    def save_notes(self, markdown_text: str) -> Path:
        """Write ``notes.md`` (refuses to overwrite if already written)."""
        if self.notes_path.exists():
            raise FileExistsError(
                f"Refusing to overwrite immutable notes file: {self.notes_path}"
            )
        self.notes_path.write_text(markdown_text.rstrip() + "\n", encoding="utf-8")
        return self.notes_path

    def save_json(self, filename: str, payload: Any) -> Path:
        """Write an auxiliary JSON artifact inside this run directory (no overwrite)."""
        target = self.run_dir / filename
        if target.exists():
            raise FileExistsError(f"Refusing to overwrite immutable artifact: {target}")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        return target


def create_experiment_dir(
    slug: str,
    config: dict[str, Any],
    command: str | Sequence[str],
    *,
    split: str = "dev",
    base_dir: Path = DEFAULT_EXPERIMENTS_DIR,
    date_str: str | None = None,
    split_path: Path = DEFAULT_SPLIT_JSON,
    sha256_path: Path = DEFAULT_SPLIT_SHA256,
    rfam_seed_path: Path = DEFAULT_RFAM_SEED,
) -> ExperimentRun:
    """Create an immutable ``experiments/<YYYYMMDD>-<slug>/`` folder with full provenance.

    Raises ``FileExistsError`` if the target directory already exists.
    """
    if not _SLUG_RE.match(slug):
        raise ValueError(
            f"Invalid experiment slug {slug!r}; use lowercase alphanumerics, '-', or '_'"
        )
    if date_str is None:
        date_str = datetime.now(UTC).strftime("%Y%m%d")

    run_dir = Path(base_dir) / f"{date_str}-{slug}"
    if run_dir.exists():
        raise FileExistsError(
            f"Experiment directory already exists (runs are immutable): {run_dir}"
        )

    split_sha256 = verify_split_integrity(split_path=split_path, sha256_path=sha256_path)
    rfam_seed_sha256 = _file_sha256_if_exists(Path(rfam_seed_path))

    try:
        import RNA

        rna_ver = getattr(RNA, "__version__", "unknown")
    except ImportError:
        rna_ver = "unavailable"

    cmd_str = command if isinstance(command, str) else " ".join(str(x) for x in command)
    provenance: dict[str, Any] = {
        "slug": slug,
        "split": split,
        "created_utc": datetime.now(UTC).isoformat(),
        "python_version": sys.version.split()[0],
        "viennarna_version": rna_ver,
        **_git_info(),
        "split_path": str(split_path),
        "split_sha256": split_sha256,
        "rfam_seed_sha256": rfam_seed_sha256,
        "config": dict(config),
    }

    run_dir.mkdir(parents=True, exist_ok=False)
    (run_dir / "config.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    (run_dir / "command.txt").write_text(cmd_str.strip() + "\n", encoding="utf-8")

    return ExperimentRun(run_dir=run_dir, slug=slug, config=provenance)
