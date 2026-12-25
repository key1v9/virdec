# virdec

**Viral Genome Decompiler** — discovering unannotated functional RNA elements and compressed syntactic constraints in viral dark matter using formal grammar induction, MDL compression, and phylogenetic covariation.

> **Status:** Phase 0 (Context & scaffold ready; swarm not yet launched).  
> **Live dashboard:** Attached to `swarm-infra` at `http://127.0.0.1:4848` (ledger: `.swarm/events.jsonl`).

## Start here

1. [`AGENTS.md`](AGENTS.md) — operating contract, proof gates, and `swarm` CLI commands
2. [`docs/spec.md`](docs/spec.md) — **the decision page**: thesis, falsifiable hypotheses, datasets, null models, and open choices
3. [`literature/README.md`](literature/README.md) — prior-art map and verification baselines
4. [`docs/findings-log.md`](docs/findings-log.md) — append-only log of measured facts

## Inventory

| Area | Path | Status |
|---|---|---|
| Research spec & decision page | `docs/spec.md` | Draft — ready for review before launch |
| Prior art & baselines | `literature/README.md` | Seeded — needs full PDF/citation audit in `explore` |
| Findings log | `docs/findings-log.md` | Empty — populated by measured runs |
| Swarm ledger | `.swarm/events.jsonl` | Initialized (`explore → benchmark → discover → falsify → paper`) |
| Data fetch & manifest | `data/` | Not yet fetched (`explore` phase) |
| Core package | `src/virdec/` | Stubbed — architecture left to swarm |
| Verification & null-model suite | `tests/` | Smoke test passing; benchmark/null tests to be added |
| Experiment runs | `experiments/` | Empty — one immutable folder per run |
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
