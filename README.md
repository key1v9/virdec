# virdec

**Viral Genome Decompiler** — discovering unannotated functional RNA elements and compressed syntactic constraints in viral dark matter using formal grammar induction, MDL compression, and phylogenetic covariation.

> **Status:** Phase 3 (`discover`) active — Phase 2 (`benchmark`) cleared independent Skeptic gate (`PASS WITH WARNINGS`, `102/102` tests passing, C1/C2 closed, ADR-0003 honest H1 synthesis recorded).  
> **Live dashboard:** Attached to `swarm-infra` at `http://127.0.0.1:4848` (ledger: `.swarm/events.jsonl`).

## Start here

1. [`AGENTS.md`](AGENTS.md) — operating contract, proof gates, and `swarm` CLI commands
2. [`docs/spec.md`](docs/spec.md) — **the decision page**: thesis, falsifiable hypotheses, datasets, null models, and open choices
3. [`literature/README.md`](literature/README.md) — verified prior-art map, novelty watchlist, and verification baselines
4. [`docs/findings-log.md`](docs/findings-log.md) — append-only log of measured facts
5. [`docs/decisions/0003-h1-c1-retraction-and-remediation.md`](docs/decisions/0003-h1-c1-retraction-and-remediation.md) — Phase 2 honest H1 verdict & C1/C2 remediation

## Inventory

| Area | Path | Status |
|---|---|---|
| Research spec & decision page | `docs/spec.md` | Active (+ ADR-0001 / ADR-0002 / ADR-0003) |
| Prior art & baselines | `literature/README.md`, `literature/notes/prior_art_and_gaps.md` | Verified (33 citations + Rfam 15.2 census) |
| Findings log | `docs/findings-log.md` | Populated through Phase 2 (incl. C1 retraction & post-fix exploratory numbers) |
| Independent Skeptic audits | `docs/audits/phase2_benchmark_skeptic_*.md` | Phase 2 gate cleared (`PASS WITH WARNINGS`; C1/C2 closed) |
| Swarm ledger | `.swarm/events.jsonl` | Active — Phase 3 (`discover`) |
| Data fetch & manifests | `data/fetch_*.py`, `data/manifests/` | Verified (Rfam 15.2, RefSeq Viral 238, Fremin 2023 10,006 CMs) |
| Locked benchmark split | `data/splits/rfam_viral_split.json` | Frozen (`de074087...`, 86 `dev` / 64 `held_out`, 0 leakage) |
| Core package | `src/virdec/{tools,representations,benchmark,baselines,grammars,discover}` | Order-invariant grammars & baselines verified (`102/102` tests) |
| Experiment runs | `experiments/` | 3 immutable Phase 2 runs (`dev-full`, `held-out-final`, `c1-fixed-exploratory`) |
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
