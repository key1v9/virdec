# virdec

**Viral Genome Decompiler** — discovering unannotated functional RNA elements and compressed syntactic constraints in viral dark matter using formal grammar induction, MDL compression, and phylogenetic covariation.

> **Status:** Complete — All 5 research phases (`explore` → `benchmark` → `discover` → `falsify` → `paper`) cleared independent Skeptic & cross-provider reproducibility gates (`PASS`, `186/186` tests passing, `0` open audits). Final reproducible preprint in [`paper/manuscript.md`](paper/manuscript.md). **Zero confirmed H2 discoveries**; `A107` remains a blocked exploratory observation. [Read ADR-0006](docs/decisions/0006-phase4-remediation-and-paper-scope.md).
>
> **Live dashboard:** Attached to `swarm-infra` at `http://127.0.0.1:4848` (ledger: `.swarm/events.jsonl`).

## Start here

1. [`AGENTS.md`](AGENTS.md) — operating contract, proof gates, and `swarm` CLI commands
2. [`docs/spec.md`](docs/spec.md) — **the decision page**: thesis, falsifiable hypotheses, datasets, null models, and open choices
3. [`literature/README.md`](literature/README.md) — verified prior-art map, novelty watchlist, and verification baselines
4. [`docs/findings-log.md`](docs/findings-log.md) — append-only log of measured facts
5. [`docs/decisions/0003-h1-c1-retraction-and-remediation.md`](docs/decisions/0003-h1-c1-retraction-and-remediation.md) — Phase 2 honest H1 verdict & C1/C2 remediation
6. [`docs/decisions/0004-phase3-killcheck1-and-phase4-prereg.md`](docs/decisions/0004-phase3-killcheck1-and-phase4-prereg.md) & [`docs/decisions/0005-phase4-operational-clarifications.md`](docs/decisions/0005-phase4-operational-clarifications.md) — Phase 3 catalog v2 & pre-registered Phase 4 falsification protocol
7. [Phase 4 Skeptic audit](docs/audits/phase4_falsify_skeptic_audit.md), [ADR-0006](docs/decisions/0006-phase4-remediation-and-paper-scope.md) and [versioned correction](experiments/20261226-phase4-novelty-v2/) — evidence limits and manuscript scope

## Inventory

| Area | Path | Status |
|---|---|---|
| Research spec & decision page | `docs/spec.md` | Active (+ ADR-0001 through ADR-0006) |
| Prior art & baselines | `literature/README.md`, `literature/notes/prior_art_and_gaps.md` | Rfam 15.2 census and bounded Phase 4 search with 175 keyed records (173 distinct DOI-or-ID keys, including preprints and journal versions) |
| Findings log | `docs/findings-log.md` | Populated through Phase 4 (`falsify`) |
| Independent Skeptic audits | `docs/audits/phase{2,3,4,5}_*.md` | All phase gates cleared (Phase 5 cross-provider reproducibility verdict: `PASS`) |
| Swarm ledger | `.swarm/events.jsonl` | Complete — Phase 5 (`paper`), `0` open audits |
| Data fetch & manifests | `data/fetch_*.py`, `data/manifests/` | Verified (Rfam 15.2, RefSeq Viral 238, Fremin 2023 10,006 CMs) |
| Locked benchmark split | `data/splits/rfam_viral_split.json` | Frozen (`de074087...`, 86 `dev` / 64 `held_out`, 0 leakage) |
| Core package | `src/virdec/{tools,representations,benchmark,baselines,grammars,discover,falsify}` | 186/186 tests passed, including Phase 4 replay and Phase 5 byte-identical paper artifact checks |
| Experiment runs | `experiments/` | 9 immutable runs (3 H1, 1 H3, 2 H2, Phase 4 falsification, novelty and novelty v2) |
| Manuscript / preprint | `paper/` | Complete & independently verified (`PASS`, byte-identical 22-artifact replay, `paper/manifest.json` `aa2bff63...`) |

## Quickstart

```bash
# Inspect swarm state
./scripts/swarm status

# Create local Python environment (CPU-only)
uv sync --extra dev

# Verify the correction with pinned local inputs and run the tests
uv run python scripts/build_phase4_remediation.py --verify
uv run pytest
```
