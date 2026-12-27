# Phase 5 Independent Reproducibility Re-Check (`paper-repro-recheck`)

**Re-Check Date:** 2026-12-26  
**Reviewed Commit:** `b179a417e7e335f19ad25680a3606e2109bd639f` (`b179a41`)  
**Baseline Audited Commit:** `10428d3658155c712ef5fc051c5689586428fc07` (`10428d3`)  
**Prior Audit Report:** `docs/audits/phase5_paper_repro_audit.md` (`FAIL (CRITICAL BLOCKERS)` solely for `C1`)  
**Reviewer Role:** Independent Cross-Provider Reproducibility Reviewer (Reviewer 2)  
**Scope:** Targeted read-only verification of the `C1` remediation in commit `b179a41`, diff isolation across all protected directories, exact held-out and development BLASTn `<20`-bit numerical reconciliation, manifest integrity, and deterministic byte-for-byte replay.

---

## PHASE 5 REPRODUCIBILITY VERDICT: **PASS**

**Summary:** Critical blocker **`C1`** (Figure 1 Panel B split mislabeling in `paper/manuscript.md`) is **RESOLVED** via Option A of `docs/audits/phase5_paper_repro_audit.md`. Commit `b179a41` modifies **only** `paper/manuscript.md` inside `paper/` (lines 71, 73, and 95), leaving all paper build scripts, figures, tables, exploratory alignments, `paper/manifest.json`, `experiments/`, `data/`, and `docs/decisions/` completely untouched. Every `held_out` and `dev` BLASTn `<20`-bit pair count and percentage in `paper/manuscript.md` lines 70–100 reconciles exactly with `experiments/20261225-h1-c1-fixed-exploratory-heldout/metrics.json`, `experiments/20261225-h1-dev-full/metrics.json`, `paper/tables/paper_numbers.json`, and visual inspection of `paper/figures/fig1_h1_twilight_and_c1.png`. Manifest verification (`aa2bff63c5fd651646c822328ce044b7273df572b33b5373a26207c5248e9c88`), `tests/test_paper_artifacts.py` (`5/5` passing), and an independent clean byte-for-byte replay all **PASS** with zero blockers and zero warnings.

---

## Blocker Resolution Status

| ID | Prior Severity | Summary | Status at `b179a41` |
|---|---|---|---|
| **`C1`** | CRITICAL | Figure 1 Panel B plotted `held_out` Fremin BLASTn `<20`-bit fractions (`26.3%`, `8.9%`, `61.4%`, `66.6%`) while Figure 1 alt text and caption claimed `development` pairs, contradicting Section 3.1 `dev` values (`22.54%`, `74.32%`, `88.02%`). | **RESOLVED** — `paper/manuscript.md` lines 71, 73, and 95 now accurately label Figure 1 Panel B as `held-out` pairs (`7,601` true pairs across `58` multi-sequence families) and report all four `held_out` fractions alongside the four `dev` fractions with explicit split attribution. |

No new critical blockers or warnings were introduced. Prior informational notes (`I1`–`I3` in `docs/audits/phase5_paper_repro_audit.md`) remain unchanged and non-blocking.

---

## Check-by-Check Verification Evidence

### 1. Diff Isolation (`10428d3..b179a41`) — **PASS**

- `git rev-parse HEAD` confirmed `b179a417e7e335f19ad25680a3606e2109bd639f`.
- `git diff --stat 10428d3 b179a41` touched only 3 repository files total:
  - `.swarm/events.jsonl` (`+5`)
  - `docs/audits/phase5_paper_repro_audit.md` (`+142`)
  - `paper/manuscript.md` (`+3 / -3`)
- `git diff --name-only 10428d3 b179a41 -- paper/` returned **only** `paper/manuscript.md`.
- `git diff --name-only 10428d3 b179a41 -- paper/scripts/ paper/figures/ paper/tables/ paper/exploratory_alignments/ paper/manifest.json experiments/ data/ docs/decisions/` returned **empty** (zero changes).
- Exact diff in `paper/manuscript.md`:
  - **Line 71 (image alt text):** changed `development BLASTn coverage` → `held-out BLASTn coverage`.
  - **Line 73 (Figure 1 caption):** changed `The bit-score panel uses known development pairs.` → `The bit-score panel uses known held-out pairs (\`7,601\` true pairs across \`58\` multi-sequence families).`
  - **Line 95 (Section 3.1 prose):** explicitly leads with `held-out data (Figure 1, right top)` counts and percentages for all four strata, followed by `development data (\`14,805\` true pairs)` percentages for all four strata.

---

### 2. Independent Numerical & Visual Reconciliation (`paper/manuscript.md` lines 70–100) — **PASS**

Verified programmatically against `experiments/20261225-h1-c1-fixed-exploratory-heldout/metrics.json`, `experiments/20261225-h1-dev-full/metrics.json`, and `paper/tables/paper_numbers.json`, and visually against `paper/figures/fig1_h1_twilight_and_c1.png` (Panel B: `Fremin 2023 screen / True pairs below 20 bits`, figure header `Exploratory held_out replay · 745 trimmed records in 64 families`):

- `paper/tables/paper_numbers.json["h1_fremin"] == experiments/20261225-h1-c1-fixed-exploratory-heldout/metrics.json["fremin_report"]`: **EXACT DICT MATCH**.
- Family counts in `held_out` `fremin_report`: `n_families_total = 64`, `n_families_with_pairs = 58` (matches Figure 1 header `64 families` and Figure 1 caption `58` multi-sequence families).

#### `held_out` BLASTn `<20`-bit pairs (`experiments/20261225-h1-c1-fixed-exploratory-heldout/metrics.json`)

| Stratum | Raw `n_blast_lt20 / n_pairs` | Exact Ratio (`json`) | `paper/manuscript.md` (line 95) | Figure 1 Panel B (`fig1_h1_twilight_and_c1.png`) | Verdict |
|---|---:|---:|---:|---:|---|
| `all_true_pairs` (`All`) | `2,001 / 7,601` | `0.26325483` (`0.263255`) | `26.33%` (`2,001/7,601`) | `26.3%` | **MATCH** |
| `id_55_95_pairs` (`55–95%`) | `454 / 5,083` | `0.08931733` (`0.089317`) | `8.93%` (`454/5,083`) | `8.9%` | **MATCH** |
| `twilight_lt55_pairs` (`<55%`) | `1,547 / 2,518` | `0.61437649` (`0.614376`) | `61.44%` (`1,547/2,518`) | `61.4%` | **MATCH** |
| `deep_twilight_lt45_pairs` (`<45%`) | `770 / 1,156` | `0.66608997` (`0.66609`) | `66.61%` (`770/1,156`) | `66.6%` | **MATCH** |

#### `dev` BLASTn `<20`-bit pairs (`experiments/20261225-h1-dev-full/metrics.json`)

| Stratum | Raw `n_blast_lt20 / n_pairs` | Exact Ratio (`json`) | `paper/manuscript.md` (line 95) | Verdict |
|---|---:|---:|---:|---|
| `all_true_pairs` (`All`) | `3,337 / 14,805` | `0.22539683` (`0.225397`) | `22.54%` (`14,805` true pairs) | **MATCH** |
| `id_55_95_pairs` (`55–95%`) | `1,123 / 11,826` | `0.09496026` (`0.09496`) | `9.50%` | **MATCH** |
| `twilight_lt55_pairs` (`<55%`) | `2,214 / 2,979` | `0.74320242` (`0.743202`) | `74.32%` | **MATCH** |
| `deep_twilight_lt45_pairs` (`<45%`) | `1,212 / 1,377` | `0.88017429` (`0.880174`) | `88.02%` | **MATCH** |

---

### 3. Artifact Manifest, Paper Test Suite & Byte-for-Byte Replay — **PASS**

| Check | Command | Observed Output | Result |
|---|---|---|---|
| Manifest SHA-256 | `shasum -a 256 paper/manifest.json` | `aa2bff63c5fd651646c822328ce044b7273df572b33b5373a26207c5248e9c88` (matches `paper/README.md`) | **PASS** |
| In-place verification | `uv run python paper/scripts/build_paper_artifacts.py --verify` | Exit `0`: `Verified 182 inputs and 22 outputs.` | **PASS** |
| Paper artifact tests | `uv run pytest tests/test_paper_artifacts.py -q` | Exit `0`: `5 passed` (`..... [100%]`) | **PASS** |
| Clean byte-for-byte replay | `uv run python paper/scripts/build_paper_artifacts.py --output-dir /tmp/virdec_paper_repro_recheck` + `diff -rq` vs `paper/{figures,tables,exploratory_alignments,manifest.json}` | Exit `0`: `Built 22 outputs from 182 inputs`, `0` byte diffs across all 22 outputs + `manifest.json` (`aa2bff63…`); temp dir removed cleanly | **PASS** |
| Working tree hygiene | `git status --short` | Only pre-existing `M .swarm/events.jsonl` (prior to writing this report); zero edits to code, data, experiments, or `paper/` | **PASS** |
