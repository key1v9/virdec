# virdec

**Viral Genome Decompiler** — discovering unannotated functional RNA elements and compressed syntactic constraints in viral dark matter using formal grammar induction, MDL compression, and phylogenetic covariation.

> **Status:** Phase 2 (`benchmark`) active — Phase 1 (`explore`) exit gate passed (17/17 tests, toolchain verified, Rfam 15.2 + RefSeq Viral 238 + Fremin 2023 10,006 CMs manifested, zero-leakage `dev`/`held_out` split frozen).  
> **Live dashboard:** Attached to `swarm-infra` at `http://127.0.0.1:4848` (ledger: `.swarm/events.jsonl`).

## Start here

1. [`AGENTS.md`](AGENTS.md) — operating contract, proof gates, and `swarm` CLI commands
2. [`docs/spec.md`](docs/spec.md) — **the decision page**: thesis, falsifiable hypotheses, datasets, null models, and open choices
3. [`literature/README.md`](literature/README.md) — verified prior-art map, novelty watchlist, and verification baselines
4. [`docs/findings-log.md`](docs/findings-log.md) — append-only log of measured facts
5. [`docs/decisions/0001-prior-art-and-novelty-bar.md`](docs/decisions/0001-prior-art-and-novelty-bar.md) — ADR pinning Rfam 15.2, Fremin 2023 masking, and GraphClust2-level H1 baselines

## Inventory

| Area | Path | Status |
|---|---|---|
| Research spec & decision page | `docs/spec.md` | Active (+ ADR-0001 amendments) |
| Prior art & baselines | `literature/README.md`, `literature/notes/prior_art_and_gaps.md` | Verified (33 citations + Rfam 15.2 census) |
| Findings log | `docs/findings-log.md` | Populated with Phase 1 measured facts |
| Swarm ledger | `.swarm/events.jsonl` | Active — Phase 2 (`benchmark`) |
| Data fetch & manifests | `data/fetch_*.py`, `data/manifests/` | Verified (Rfam 15.2, RefSeq Viral 238, Fremin 2023 10,006 CMs) |
| Locked benchmark split | `data/splits/rfam_viral_split.json` | Frozen (`de074087...`, 86 `dev` / 64 `held_out`, 0 leakage) |
| Toolchain setup & wrapper | `scripts/setup_tools.sh`, `scripts/verify_tools.py`, `src/virdec/tools.py` | Verified (ViennaRNA 2.8.0, Infernal 1.1.5, R-scape 2.6.22, MAFFT, BLAST+) |
| Verification & null-model suite | `tests/` | 17/17 passing |
| Experiment runs | `experiments/` | Ready for Phase 2 immutable runs |
| Manuscript / preprint | `paper/` | Empty — populated in `paper` phase |

## Quickstart

```bash
# Inspect swarm state
./scripts/swarm status

# Create local Python environment (CPU-only)
uv sync --extra dev

# Run verification checks
uv run pytest
```
