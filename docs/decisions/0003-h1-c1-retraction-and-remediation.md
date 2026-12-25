# ADR-0003 — H1 retraction and post-audit remediation

**2026-12-25 · Phase 2 · H1 superiority withdrawn**

We retract the confirmatory claim that VirDec-Full outperformed the competing methods on the original holdout. This applies to the rankings, effect sizes and inference that depended on the submitted order, including the apparent win over Flat-Full. The [original record](../../experiments/20261225-h1-held-out-final/) remains intact. Its numbers describe that computation only. The [audit](../audits/phase2_benchmark_skeptic_audit.md) found no breach of the frozen partition. It found a label leak **within** each partition.

**EXPLORATORY POST-AUDIT DIAGNOSTIC (NOT A NEW BLIND CONFIRMATORY RUN)**

The holdout has already been observed. We kept [ADR-0002](0002-h1-preregistration.md) fixed, including weights and thresholds chosen on the affected development run. This tests what happens when we correct the implementation without selecting new parameters. A new confirmatory test would require an independent, unseen sample and a prospective lock. This decision does not advance the phase.

## What changed

**C1.** The loader grouped records by Rfam accession. Sentinels blocked rules from crossing record boundaries, but the online Sequitur dictionary retained the history of earlier records. The three affected channels carried 0.70 of Full's nominal weight. The audit's three perturbations reduced Full's MAP55 from 0.499963 to 0.307710–0.340687, below Flat-Full's 0.398961 in each case. Choosing a favorable shuffle would preserve arbitrary dependence on the caller.

[Canonical ordering](../../src/virdec/grammars/_canonical.py) sorts by the pair of SHA-256 hex digest and the exact bytes hashed. Compact UTF-8 JSON preserves token boundaries. String grammars order the actual token streams, including individual ensemble streams. Trees use sequence and fold content, then ordered preorder labels and arities. Lookup IDs only connect records to fixed folds. Neither family annotations nor indices break ties. Re-Pair and TreeRePair allocate symbol IDs after ordering, so packed heap keys and rule IDs are deterministic. Edit candidates use phrase tuples for ties, including equal-cost, equal-saving templates. Tree document frequencies count distinct documents even if their occurrences are separated.

The inverse mapping restores parses or feature rows **before** the similarity product, which restores both matrix axes. Identical streams can have different valid online parses. For retrieval, every copy uses the shortest observed parse with canonical symbol order breaking ties. The lossless start rule and MDL calculation retain all original parses. Z-score reductions use sorted off-diagonal scores. This guarantee concerns induction with fixed input content. Historical fold sampling used ID-derived seeds. Renaming records and regenerating folds would be a different input experiment.

**C2.** The explicit permission check on `load_split("held_out")` remains. A cold dev load must create its own ground truth in an empty temporary directory without creating any held-out files. A separate test compares held-out filenames, sizes, nanosecond modification times and SHA-256 digests before and after a normal dev load and the baseline suite. The diagnostic used temporary copies of all five authorized cache files. Loading the real and decoy folds took 0.134 s and loading their MFE z-scores took 0.0019 s.

**W1.** The [driver](../../scripts/run_h1_benchmark.py) validates the dev source, split digest, grammar settings, six composites and 132 clustering thresholds before loading records. Locked runs have no path to a threshold sweep. The diagnostic also checks the exact ADR-0002 lock digest. The emitted lock is byte-identical to the input and retains `source_split=dev`. The run config records the input digest, evaluated split, seed, source file digests and cache digests. The two additional controls are retrieval-only because no clustering cuts were registered for them. Appending them preserves the original 33 bootstrap seed assignments.

## Exploratory results

The [complete tables](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/outputs/) cover 745 records in 64 families. AP55 and AP45 are pooled average precision below 55% and 45% identity. MAP55 and R@5 are family means for the 20 families with twilight queries. ARI uses overall average-linkage clustering at the dev cut. A dash means no registered cut. Values below are rounded to six decimals. [Metrics](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/metrics.json) include the unrounded retrieval scores, family results and 1,000-replicate intervals.

| Method | AP55 | AP45 | AP BLAST<20 | MAP55 | R@5 | ARI |
|---|---:|---:|---:|---:|---:|---:|
| VirDec-Full | 0.273521 | 0.268655 | 0.110574 | 0.385922 | 0.284102 | 0.306331 |
| Flat-Full-Combined | 0.332997 | 0.310532 | 0.117582 | 0.398961 | 0.267066 | 0.322857 |
| blastn_bitscore | 0.313508 | 0.214833 | 0.007487 | 0.459967 | 0.373013 | 0.707922 |
| kmer_k4_5_6 | 0.304378 | 0.290607 | 0.090535 | 0.390639 | 0.298489 | 0.378653 |
| nspdk_mfe_seq_struct | 0.283706 | 0.223590 | 0.085582 | 0.337921 | 0.213880 | 0.218263 |
| mfe_feature_rbf | 0.039544 | 0.021993 | 0.025037 | 0.119511 | 0.056406 | 0.185134 |
| VirDec-Struct | 0.310643 | 0.233843 | 0.247232 | 0.373745 | 0.276720 | 0.538748 |
| G3_tree_edit_ens | 0.278530 | 0.148683 | 0.290173 | 0.367152 | 0.263475 | 0.655234 |
| G3_tree_repair_ens | 0.141084 | 0.066795 | 0.136687 | 0.170023 | 0.093056 | 0.514050 |
| Flat-Struct-Combined | 0.233084 | 0.105542 | 0.320060 | 0.439616 | 0.288081 | 0.620444 |
| nspdk_ens_struct_only | 0.220216 | 0.146016 | 0.174430 | 0.195104 | 0.114168 | 0.242620 |
| struct_kmer_ens | 0.173491 | 0.095025 | 0.134325 | 0.173585 | 0.088461 | 0.486654 |
| ncd_zstd_covar_tokens | 0.094417 | 0.019746 | 0.165713 | 0.351297 | 0.266316 | 0.504943 |
| length_only | 0.150505 | 0.073743 | 0.117649 | 0.419024 | 0.276350 | — |
| length_plus_gc | 0.151993 | 0.083367 | 0.115564 | 0.446056 | 0.293817 | — |
| BLASTn+VirDec-Struct | 0.384019 | 0.282356 | 0.043571 | 0.570767 | 0.390961 | 0.782953 |
| BLASTn+Flat-Struct | 0.492308 | 0.285783 | 0.194765 | 0.645812 | 0.427928 | 0.830390 |

**H1 fails its stated bar.** Full trails Flat-Full on all four primary endpoints. Its AP55 is 0.273521 (family bootstrap 95% interval 0.127270–0.492150). It wins on MAP55 in 10/20 families against Flat-Full (two-sided Wilcoxon p = 0.474905) and 7/20 against BLASTn (p = 0.227330). It exceeds BLASTn on AP45 and the conditional BLAST<20 stratum, but trails BLASTn on AP55, MAP55, recall and ARI. Full also trails the length and length-plus-GC controls on MAP55. A nonsignificant difference does not demonstrate equivalence.

**The narrower result depends on the metric.** VirDec-Struct and the multi-view edit TreeRePair model (`G3_tree_edit_ens`) exceed Flat-Struct, structural k-mers, structure-only NSPDK and length plus GC on AP55 and AP45. Both trail Flat-Struct on BLAST<20 and trail Flat-Struct and length plus GC on MAP55 and recall. Plain TreeRePair (`G3_tree_repair_ens`) falls below length plus GC on AP55, AP45 and MAP55. The edit model's overall average-linkage ARI exceeds Flat-Struct's but trails BLASTn's. Combining BLASTn with Flat-Struct beats combining it with VirDec-Struct on all six displayed measures.

## Limits on interpretation

**W2.** Both Struct composites are **structure-enriched**. Pair classes, GC and purine information retain sequence signal. The token name `covar` does not imply evolutionary covariation. The full models use different feature sets, including different ensemble inputs. Equal search budgets cannot isolate the effect of grammar induction. Shared dictionaries, IDF and score scaling use the evaluated cohort, so these are transductive results. They do not establish performance for a new query.

**W3.** NSPDK is a hashed neighborhood-kernel proxy. It omits the full GraphClust pipeline, including its representative selection, clustering and refinement. The [audit, W3](../audits/phase2_benchmark_skeptic_audit.md) traced the weak MFE average-linkage ARI to a 260-record cluster spanning 22 families at the frozen cut. The connected-components result differs. We make no claim of outperforming GraphClust as a system.

**W4.** ROOL and GOLLD supply 777/2,518 twilight positives and 506/1,156 deep positives. CC23, which includes both, supplies 1,594/2,518 and 835/1,156 respectively. These are shares of positive pairs. AP contribution depends on ranks. The audit's original contribution estimates cannot be transferred to the corrected scores. The 20 families occupy only six components of sizes 9, 5, 3, 1, 1 and 1. The diagnostic averaged paired MAP55 differences within component and repeated the two-sided Wilcoxon test across components. Full versus Flat-Full gives p = 0.6875 and Full versus BLASTn gives p = 0.3125. None of the 11 contrasts survives BH at 0.05 (minimum q = 0.171875). The six units provide a sensitivity analysis with limited power. Even their independence is uncertain. Family bootstrap intervals condition on the fitted scores, use approximate binning for many distinct scores and do not test paired AP differences. BH adjustment covers the 11 contrasts within each metric, without correcting across all outcomes or rankings.

**W5.** The controls use `L = 1 − |Li − Lj| / max(Li, Lj)` and `(L + 1 − |GCi − GCj|) / 2` with fractional GC. Pre-trimmed Rfam seeds give length unusual predictive power. Score ratios cannot identify the causal contribution of structure. BLAST<20 selects positives only, keeping 263,799 negatives. Only 1,547 of its 2,001 positives also meet the twilight definition. BLAST is weak by construction here. The benchmark does not replicate the full Fremin pipeline.

**W6.** The [repeat report](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/outputs/low_complexity_audit.json) flags 0/100 top-weighted rules for raw Sequitur, structural Re-Pair and tree Re-Pair, and 1/100 for edit templates. Yet 53/100 top-weighted raw rules contain a homopolymer of at least four bases in their first 48 characters. By count, 21/100 raw rules trigger the whole-rule predicate. This prefix check cannot measure enrichment, rule contributions to individual predictions or immunity to longer and imperfect repeats. The rule audit covers selected views, leaving both joint Sequitur channels outside its scope.

**W7.** Historical figures remain attributable to their original runs. The earlier dev fold timing has no stored timing field. The diagnostic timing above measures warm reload only. The audit's raw-directory sizes are 78,325,161 bytes for Rfam, 707,428,580 for RefSeq Viral and 1,004,071,730 for Fremin (957.56 MiB). The older rounded storage labels used inconsistent units. Input identity rests on hashes. Task 1A's thermodynamic comparator combines six features. The z-score alone is evaluated on the separate decoy task. MFE z alone achieves AUROC 0.877769 versus 0.670292 for tree bits per node and 0.861822 for the best recorded blend. No result here establishes a novel RNA, functional conservation or phylogenetic covariation.

## Verification and reversibility

[Regression tests](../../tests/test_permutation_invariance.py) exercise 36 dev records from six families at seeds 101 and 202. The second trial also replaces record IDs, positions and family labels while preserving folds. The tests restore both axes for 12 grammar prototypes, two locked composites, tree MDL distance, four baselines and both confound controls. On all 745 held-out records the driver re-induced the six underlying Full channels for each seed. The maximum absolute differences after restoration were **0.0 for seed 101 and 0.0 for seed 202**. Only the original-order matrices were scored.

The [run config](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/config.json) records a dirty checkout based on `7f5d1bad40713f5a13ec42c518f15fc5ca8e47a2`. Use the source hashes to identify the actual implementation. The split SHA-256 is `de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`. The input and emitted lock SHA-256 is `bfb2afd0b1b1647b7076c709a6e6eb8b7baca0eb5205ab970e5c31ce3a44054d`. The diagnostic metrics SHA-256 is `d27950d436782c36059db8fbe43d3a5b53f06936ca68644b876a579274dee765`. All six tuning traces were empty and all 132 thresholds matched.

The [saved command](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/command.txt) documents the single replay. The following checks read its outputs without running another evaluation.

```sh
shasum -a 256 -c data/manifests/splits_sha256.txt
git diff --exit-code 7f5d1ba -- experiments/20261225-h1-dev-full experiments/20261225-h1-held-out-final
uv run python scripts/verify_h1_remediation.py
uv run pytest -v
uv run ruff check scripts/{run_h1_benchmark,verify_h1_remediation}.py src/virdec/grammars/*.py tests/test_{baselines,benchmark_harness,permutation_invariance}.py
```

The post-run suite passed 102/102 tests in 51.86 s (exit 0). Ruff reported zero errors (exit 0). The manifest check returned `data/splits/rfam_viral_split.json: OK` and the artifact verifier exited 0. A before-and-after comparison found identical paths, byte sizes, nanosecond modification times and SHA-256 digests for all 27 protected files, including the five held-out cache files. The historical experiment directories also had zero Git diff. Reverting the code would restore the ordering defect. It could not restore the holdout's blind status.
