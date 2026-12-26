# virdec

**Viral Genome Decompiler** — discovering unannotated functional RNA elements and compressed syntactic constraints in viral dark matter using formal grammar induction, MDL compression, and phylogenetic covariation.

> **Status:** Phase 4 (`falsify`) active — Phase 3 (`discover`) cleared independent Skeptic gate (`PASS WITH WARNINGS`, `155/155` tests passing, C1 closed, `experiments/20261226-h2-catalog-v2/` byte-for-byte replay verified; zero H2 discoveries promoted pending Phase 4 null/novelty falsification).  
> **Live dashboard:** Attached to `swarm-infra` at `http://127.0.0.1:4848` (ledger: `.swarm/events.jsonl`).

## Start here

1. [`AGENTS.md`](AGENTS.md) — operating contract, proof gates, and `swarm` CLI commands
2. [`docs/spec.md`](docs/spec.md) — **the decision page**: thesis, falsifiable hypotheses, datasets, null models, and open choices
3. [`literature/README.md`](literature/README.md) — verified prior-art map, novelty watchlist, and verification baselines
4. [`docs/findings-log.md`](docs/findings-log.md) — append-only log of measured facts
5. [`docs/decisions/0003-h1-c1-retraction-and-remediation.md`](docs/decisions/0003-h1-c1-retraction-and-remediation.md) — Phase 2 honest H1 verdict & C1/C2 remediation
6. [`docs/decisions/0004-phase3-killcheck1-and-phase4-prereg.md`](docs/decisions/0004-phase3-killcheck1-and-phase4-prereg.md) — Phase 3 catalog v2 & pre-registered Phase 4 falsification protocol

## Inventory

| Area | Path | Status |
|---|---|---|
| Research spec & decision page | `docs/spec.md` | Active (+ ADR-0001 through ADR-0004) |
| Prior art & baselines | `literature/README.md`, `literature/notes/prior_art_and_gaps.md` | Verified (33 citations + Rfam 15.2 census) |
| Findings log | `docs/findings-log.md` | Populated through Phase 3 (H1, H3, H2 catalog v2) |
| Independent Skeptic audits | `docs/audits/phase{2,3}_*_skeptic_*.md` | Phase 2 & Phase 3 gates cleared (`PASS WITH WARNINGS`) |
| Swarm ledger | `.swarm/events.jsonl` | Active — Phase 4 (`falsify`) |
| Data fetch & manifests | `data/fetch_*.py`, `data/manifests/` | Verified (Rfam 15.2, RefSeq Viral 238, Fremin 2023 10,006 CMs) |
| Locked benchmark split | `data/splits/rfam_viral_split.json` | Frozen (`de074087...`, 86 `dev` / 64 `held_out`, 0 leakage) |
| Core package | `src/virdec/{tools,representations,benchmark,baselines,grammars,discover}` | Verified (`155/155` tests passing) |
| Experiment runs | `experiments/` | 6 immutable runs (3 Phase 2 H1 + H3 profile + H2 discovery + H2 catalog v2) |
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
