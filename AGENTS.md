# virdec — Agent Operating Contract

Read `README.md` (status) → `docs/spec.md` (intent, hypotheses, falsification bar) → `docs/findings-log.md` (established facts).

## Mission

Test whether **alignment-free grammar induction and compression (compiler/MDL methods)** can:
1. Recover known viral structured RNA elements in the sequence-identity twilight zone (`<55%` identity) better than primary-sequence or naive MFE baselines.
2. Discover **genuinely novel, unannotated** structured RNA elements in public viral genomes that pass phylogenetic covariation validation (**R-scape**, `E < 0.05`) and survive adversarial null controls.

**Be ambitious, then be skeptical.** A negative result backed by clean benchmarks is vastly better than a p-hacked "discovery."

## Non-Negotiable Scientific Rules

- **Proof, not confidence.** Every claim must cite a runnable script, exact dataset snapshot/hash, and measured output. Never promote a candidate RNA element to a finding without passing both phylogenetic covariation (`R-scape`) and shuffled negative controls (dinucleotide-preserving and, for coding regions, synonymous-codon-preserving).
- **The builder does not grade its own work.** Any task moving to `done` in the ledger requires independent proof: either a reproducible check command (`--check "<cmd>" --exit 0`) or a distinct verifier/skeptic thread (`--verifier <otherThreadId>`).
- **Never p-hack or leak held-out controls.** Lock the positive-control Rfam benchmark split *before* tuning decompiler heuristics. Keep held-out viral families untouched until final evaluation.
- **Immutable experiment runs.** Every run gets its own folder under `experiments/<YYYYMMDD>-<slug>/` with config, exact seed, commit SHA, command, and raw outputs. Never overwrite a past run.
- **No paid APIs or GPUs required.** Everything must run locally on CPU (Apple Silicon M-series, 10 cores, 16 GB RAM). Prefer Python (`uv`) for orchestration/analysis and Rust (`cargo`) if hot inner loops need speed.
- **Every fact has one home.** Record measured numbers in `docs/findings-log.md` (and via `./scripts/swarm finding`), architectural/scope changes in `docs/decisions/`, and current inventory in `README.md`.
- **Keep secrets and bulk raw data out of git.** Never commit `.env` or gigabyte dumps; commit fetch scripts, checksums (`data/manifests/`), small benchmark subsets, and derived tables.

## Swarm Ledger (`swarm-infra`)

Use `./scripts/swarm` (wraps `/Users/key/swarm-infra/bin/swarm.mjs`) for all swarm state. Do not invent a parallel tracker or custom dashboard—this repo is already attached to the `swarm-infra` daemon (`http://127.0.0.1:4848`).

```bash
./scripts/swarm status
./scripts/swarm phase <explore|benchmark|discover|falsify|paper>
./scripts/swarm add <id> --title "..." --phase <phase> [--after id1,id2] [--why "..."]
./scripts/swarm start <id> --thread <threadId>
./scripts/swarm move <id> checking --note "..." --output path/to/artifact
./scripts/swarm move <id> done --check "uv run pytest ..." --exit 0
# or:
./scripts/swarm move <id> done --verifier <distinctThreadId> --note "..."
./scripts/swarm finding "<measured fact>" --kind measured --task <id> --source path/to/file
./scripts/swarm decision "<decision>" --why "<rationale>" [--task <id>]
./scripts/swarm audit --summary "<skeptic issue>" --severity critical|warning|info --task <id>
./scripts/swarm checkpoint --summary "..." --next "..." [--blocker "..."]
```

### Required Skeptic Gate
Before advancing out of `benchmark`, `discover`, or `falsify`, run an independent **Skeptic / Reviewer 2** agent (fresh context, no builder framing) whose sole mandate is to falsify the phase's claims—checking for data leakage, Rfam 15 overlap, sequence-conservation-without-covariation artifacts, repeat/low-complexity false positives, and multiple-testing inflation. Log every issue with `./scripts/swarm audit` and resolve with evidence before proceeding.

## Model Routing Policy

- **Current active directive (user override, 2026-12-25):** Route delegated tasks to **GPT model families (`codex` provider: `gpt-6.3-astra`, `gpt-6.2-sol`, `gpt-6.1-terra`, `gpt-6-luna`)** going forward unless the user instructs otherwise.
- **Other authorized providers (historical / fallback):** **Google (`antigravity`: `gemini-4-neon`, `gemini-4-carbon`, `gemini-helium`, `gemini-4-hydrogen`)** and **Claude (`claudeAgent`: `claude-opus-5-6`, `claude-sonnet-5-6`, `claude-haiku-5-5`)**.
- **Cross-provider / fresh-context independence:** Skeptic / Reviewer-2 verification must always run in a fresh context without builder framing (cross-provider auditing is encouraged whenever permitted by the active directive).

## Freedom Over Method

You choose the specific grammar-induction algorithms, representations (sequence, dot-bracket, RNA abstract shapes, dual coding+structure alphabets), and code architecture. Only the **intent, proof gates, and reproducibility rules** above are fixed.
