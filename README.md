# virdec

**Viral Genome Decompiler** — discovering unannotated functional RNA elements and compressed syntactic constraints in viral dark matter using formal grammar induction, MDL compression, and phylogenetic covariation.

> **Status:** Phase 4 (`falsify`) execution complete (`174/174` tests passing; `0` confirmed literal H2 discoveries; `A107` sole biological survivor across dinuc/syncodon/non-seed R-scape/syncodon-alignment nulls, blocked by strict raw Rfam & phylo gap-mask mismatch) — ready for independent Phase 4 Skeptic gate (`falsify-skeptic`) before Phase 5 (`paper`).  
> **Live dashboard:** Attached to `swarm-infra` at `http://127.0.0.1:4848` (ledger: `.swarm/events.jsonl`).

## Start here

1. [`AGENTS.md`](AGENTS.md) — operating contract, proof gates, and `swarm` CLI commands
2. [`docs/spec.md`](docs/spec.md) — **the decision page**: thesis, falsifiable hypotheses, datasets, null models, and open choices
3. [`literature/README.md`](literature/README.md) — verified prior-art map, novelty watchlist, and verification baselines
4. [`docs/findings-log.md`](docs/findings-log.md) — append-only log of measured facts
5. [`docs/decisions/0003-h1-c1-retraction-and-remediation.md`](docs/decisions/0003-h1-c1-retraction-and-remediation.md) — Phase 2 honest H1 verdict & C1/C2 remediation
6. [`docs/decisions/0004-phase3-killcheck1-and-phase4-prereg.md`](docs/decisions/0004-phase3-killcheck1-and-phase4-prereg.md) & [`docs/decisions/0005-phase4-operational-clarifications.md`](docs/decisions/0005-phase4-operational-clarifications.md) — Phase 3 catalog v2 & pre-registered Phase 4 falsification protocol

## Inventory

| Area | Path | Status |
|---|---|---|
| Research spec & decision page | `docs/spec.md` | Active (+ ADR-0001 through ADR-0005) |
| Prior art & baselines | `literature/README.md`, `literature/notes/prior_art_and_gaps.md` | Verified (40+ citations + Rfam 15.2 census + 175 Phase 4 archived records) |
| Findings log | `docs/findings-log.md` | Populated through Phase 4 (`falsify`) |
| Independent Skeptic audits | `docs/audits/phase{2,3}_*_skeptic_*.md` | Phase 2 & Phase 3 gates cleared; Phase 4 Skeptic gate pending |
| Swarm ledger | `.swarm/events.jsonl` | Active — Phase 4 (`falsify`), `falsify-nulls` & `falsify-novelty` done |
| Data fetch & manifests | `data/fetch_*.py`, `data/manifests/` | Verified (Rfam 15.2, RefSeq Viral 238, Fremin 2023 10,006 CMs) |
| Locked benchmark split | `data/splits/rfam_viral_split.json` | Frozen (`de074087...`, 86 `dev` / 64 `held_out`, 0 leakage) |
| Core package | `src/virdec/{tools,representations,benchmark,baselines,grammars,discover,falsify}` | Verified (`174/174` tests passing) |
| Experiment runs | `experiments/` | 8 immutable runs (3 Phase 2 H1 + H3 + H2 + H2 v2 + Phase 4 falsification & novelty) |
| Manuscript / preprint | `paper/` | Empty — populated in `paper` phase after Phase 4 Skeptic gate |

## Quickstart

```bash
# Inspect swarm state
./scripts/swarm status

# Create local Python environment (CPU-only)
uv sync --extra dev

# Run verification checks
uv run pytest
```
