# virdec — Agent Operating Contract

Read `README.md` (status) → `docs/spec.md` (intent, hypotheses, falsification bar) → `docs/findings-log.md` (established facts).

## Mission

Test whether **alignment-free grammar induction and compression (compiler/MDL methods)** can:
1. Recover known viral structured RNA elements in the sequence-identity twilight zone (`<55%` identity) better than primary-sequence or naive MFE baselines.
2. Discover **genuinely novel, unannotated** structured RNA elements in public viral genomes that pass phylogenetic covariation validation (**R-scape**, `E < 0.05`) and survive adversarial null controls.

**Be ambitious, then be skeptical.** A negative result backed by clean benchmarks is vastly better than a p-hacked "discovery."

## Non-Negotiable Scientific Rules

- **Proof, not confidence.** Every claim must cite a runnable script, exact dataset snapshot/hash, and measured output. Never promote a candidate RNA element to a finding without passing both phylogenetic covariation (`R-scape`) and shuffled negative controls (dinucleotide-preserving and, for coding regions, synonymous-codon-preserving).
- **The builder does not grade its own work.** Any task marked done requires independent proof: either a reproducible check command with its expected exit code, or review by a distinct verifier/skeptic agent.
- **Never p-hack or leak held-out controls.** Lock the positive-control Rfam benchmark split *before* tuning decompiler heuristics. Keep held-out viral families untouched until final evaluation.
- **Immutable experiment runs.** Every run gets its own folder under `experiments/<YYYYMMDD>-<slug>/` with config, exact seed, commit SHA, command, and raw outputs. Never overwrite a past run.
- **No paid APIs or GPUs required.** Everything must run locally on CPU (Apple Silicon M-series, 10 cores, 16 GB RAM). Prefer Python (`uv`) for orchestration/analysis and Rust (`cargo`) if hot inner loops need speed.
- **Every fact has one home.** Record measured numbers in `docs/findings-log.md`, architectural/scope changes in `docs/decisions/`, and current inventory in `README.md`.
- **Keep secrets and bulk raw data out of git.** Never commit `.env` or gigabyte dumps; commit fetch scripts, checksums (`data/manifests/`), small benchmark subsets, and derived tables.

## Required Skeptic Gate
Before advancing out of `benchmark`, `discover`, or `falsify`, run an independent **Skeptic / Reviewer 2** agent (fresh context, no builder framing) whose sole mandate is to falsify the phase's claims—checking for data leakage, Rfam 15 overlap, sequence-conservation-without-covariation artifacts, repeat/low-complexity false positives, and multiple-testing inflation. Write the audit up under `docs/audits/`, log each issue by severity, and resolve it with evidence before proceeding. Fresh context matters more than vendor, but a different AI vendor from the builder is encouraged.

## Freedom Over Method

You choose the specific grammar-induction algorithms, representations (sequence, dot-bracket, RNA abstract shapes, dual coding+structure alphabets), and code architecture. Only the **intent, proof gates, and reproducibility rules** above are fixed.
