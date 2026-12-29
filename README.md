# virdec — Viral Genome Decompiler

**Can compression find hidden RNA structures in viruses?** virdec tests whether alignment-free grammar induction and MDL compression (borrowed from compiler theory) can recover known viral structured RNAs that sequence search misses, and discover new ones.

> **Result: a documented negative result.** No novel RNA family was confirmed. The one robust finding is methodological: a family-disjoint benchmark split can still leak labels through *the order in which records are fed to the model*. We caught that, retracted our own headline claim, and kept the corrected analysis.
>
> **Status:** research complete, **not peer reviewed**. The code, analysis and manuscript were produced by a swarm of AI coding agents working under the proof-gate rules in [`AGENTS.md`](AGENTS.md). Treat every claim as exploratory until independently replicated.

## Background in one minute

- A virus genome is a string of letters. RNA genomes fold back on themselves into shapes (hairpins, pseudoknots) and some of those shapes do real jobs: start translation, package the genome, stall host enzymes.
- Evolution preserves the *fold* more than the *letters*. Distant relatives can share a fold while sharing under 55% of their sequence (the "twilight zone"), and letter-matching tools such as BLAST then see nothing.
- The gold-standard proof that a fold is real is **covariation** (R-scape): paired positions mutate together across related genomes. It needs an alignment first, and alignments break in the twilight zone. That is the chicken-and-egg problem virdec tried to sidestep.
- **The bet:** predict the fold of each 120-nt window, write it as a string, and compress those strings with grammar induction (Sequitur, Re-Pair, TreeRePair). Windows that share compressed "idioms" should be relatives, with no alignment needed.

## What we found

| Question | Verdict | Evidence |
|---|---|---|
| **H1** Does grammar/MDL beat BLAST and k-mer baselines on twilight-zone relatives? | **Not supported.** | The first held-out run showed a win (family-balanced MAP below 55% identity: 0.5000). A skeptic review found that online Sequitur received records grouped by family. After content-hash ordering the score fell to 0.3859, behind a flat feature ensemble (0.3990) and BLASTn (0.4600). The original claim is retracted ([ADR-0003](docs/decisions/0003-h1-c1-retraction-and-remediation.md)). The corrected comparison is exploratory because the held-out set had already been examined. |
| **H2** Can it find novel structured RNAs that pass R-scape and shuffle controls? | **0 confirmed** (3 required). | 1,745 RefSeq genomes → 179,414 windows → 21 candidate families → 12 with no adjusted Rfam/Fremin hit → 5 with R-scape covariation → **0 passing every gate**. Lead `A107` survives the shuffle and covariation nulls but fails strict Rfam exclusion, shows unstable repeat calls, and has no independent replication, so it stays a *blocked exploratory observation* ([ADR-0006](docs/decisions/0006-phase4-remediation-and-paper-scope.md)). |
| **H3** Does compression profile where selection acts on structure? | **Partly, descriptive only.** | Across 250 genomes in five virus groups, *Leviviricetes* (RNA phages) show the largest real-minus-shuffled differences in fold stability and compressibility. Adding grammar scores to composition and folding features did not improve retrieval of annotated elements. |

## Read the paper

- [`paper/manuscript.pdf`](paper/manuscript.pdf) (11 pages), or the source [`paper/manuscript.md`](paper/manuscript.md) with [`references.bib`](paper/references.bib)
- Tables and figures: [`paper/tables/`](paper/tables/), [`paper/figures/`](paper/figures/)
- Every measured number with its source file: [`docs/findings-log.md`](docs/findings-log.md)

New to the topic? Read [`docs/spec.md`](docs/spec.md) for the hypotheses and the falsification bar.

## How it was built

virdec ran as a five-phase program (`explore` → `benchmark` → `discover` → `falsify` → `paper`). Each phase ended with an independent **Skeptic** review by an agent with fresh context, whose job was to break the claims. Their written audits are in [`docs/audits/`](docs/audits/) and the decisions they forced are in [`docs/decisions/`](docs/decisions/). The task ledger is [`.swarm/events.jsonl`](.swarm/events.jsonl), a plain JSON-lines file you can read directly. The `scripts/swarm` wrapper drives a private orchestration tool that is not part of this repository.

Ground rules enforced throughout: lock the benchmark split before tuning, touch held-out data once, never promote a candidate without covariation plus shuffled controls, and never overwrite a past run ([`experiments/`](experiments/) holds 9 immutable runs, each with config, seed, command and outputs).

## Repository map

| Path | Contents |
|---|---|
| `src/virdec/` | Library: `representations`, `grammars`, `baselines`, `benchmark`, `discover`, `falsify`, `tools` |
| `scripts/` | Experiment runners, verification scripts, and `setup_tools.sh` (toolchain installer) |
| `experiments/` | Immutable run folders (config, command, metrics, outputs) |
| `data/` | Fetch scripts, SHA-256 manifests, and the frozen benchmark split (raw downloads are gitignored) |
| `literature/` | Prior-art map with verification tags, and the Rfam viral census |
| `paper/` | Manuscript, tables, figures, and the artifact build script |
| `docs/` | Spec, findings log, architecture decision records, skeptic audits |
| `tests/` | 186 tests |

## Reproducing

Everything runs on CPU. It was developed on an Apple Silicon Mac (10 cores, 16 GB RAM) and needs Python 3.11 or newer plus [`uv`](https://docs.astral.sh/uv/).

**1. Check the paper artifacts (no downloads).** Rebuilds and verifies 22 tables and figures from the frozen results committed here:

```bash
uv sync --extra dev --locked
uv run python paper/scripts/build_paper_artifacts.py --verify
shasum -a 256 paper/manifest.json   # expect aa2bff63c5fd651646c822328ce044b7273df572b33b5373a26207c5248e9c88
```

**2. Run the tests that need no external data.** On a fresh clone `uv run pytest` gives 161 passed and 4 skipped. The remaining 21 tests (14 failures, 7 errors) need the raw datasets and native tools from step 3, so those failures are expected until you complete it.

**3. Full reproduction (macOS arm64 only).** Install and verify the toolchain, then fetch the pinned datasets:

```bash
scripts/setup_tools.sh                 # builds ViennaRNA 2.8.0, Infernal 1.1.5, R-scape 2.6.22 into .tools/
uv run python scripts/verify_tools.py
uv run python data/fetch_rfam.py           # Rfam 15.2, about 77 MB
uv run python data/fetch_refseq_viral.py   # RefSeq Viral release 238, about 695 MB
uv run python data/fetch_fremin2023.py     # Fremin et al. 2023 models, about 958 MB
uv run pytest
```

`setup_tools.sh` also expects Homebrew for MAFFT and BLAST+. Linux and Intel macOS are untested. Downloads are checked against the SHA-256 manifests in [`data/manifests/`](data/manifests/).

## Limitations

- **Not peer reviewed, and written by AI agents.** Neither the code nor the conclusions have had independent human expert review.
- **H1 is confirmatory only for the original, retracted run.** The corrected analysis reused a held-out set that had already been seen, so it cannot count as confirmation.
- **Candidate novelty and homology are unresolved for all five H2 leads.** Prior-art coverage is bounded and there is no independent replication or genome-wide false-discovery control across the 179,414 scanned windows.
- **Recorded command lines contain the original author's local paths.** Tool-generated files under `experiments/` include absolute paths from the machine that ran them. They are left untouched because run folders are immutable and checksummed.
- **Platform.** The toolchain installer targets macOS arm64.

## Data and third-party tools

virdec downloads, but does not redistribute, these sources: [Rfam](https://rfam.org) 15.2, NCBI RefSeq Viral release 238, and the covariance models of [Fremin, Bhatt & Kyrpides (2023)](https://doi.org/10.1016/j.csbj.2023.11.010). It builds ViennaRNA, Infernal and R-scape from upstream release tarballs and uses MAFFT and BLAST+ from Homebrew. Each carries its own license and citation requirements; see [`literature/README.md`](literature/README.md) for the full reference list.
