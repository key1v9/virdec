# Phase 2 benchmark | Independent Skeptic audit

Reviewed 2026-12-25 at `7f5d1bad40713f5a13ec42c518f15fc5ca8e47a2`. **Hold Phase 3.** The partition is intact. Within each partition the loader presents the correct family grouping to an online learner. Breaking that grouping reverses the principal comparison in all three diagnostic permutations. The post-evaluation test gate also fails.

The numbers below describe the submitted run unless explicitly marked diagnostic. No scores were used to select new parameters. The original holdout has been observed. A repeat on it can diagnose errors but cannot supply a new blind confirmation.

## CRITICAL C1 — True family order reaches the learner

`src/virdec/benchmark/dataset.py:644–673` concatenates records by sorted Rfam accession, retaining the frozen within-family order. `grammars/string_decompiler.py:209–213` and `grammars/virdec_decompiler.py:358–382` preserve that order. `grammars/sequitur.py:470–483` feeds one stateful builder. A unique sentinel prevents a rule spanning two records but does not reset the dictionary. All three Sequitur channels, totaling 0.70 of Full's nominal z-score weights, receive this information. This is **within-split label leakage through order** even though no explicit family label is a similarity feature.

**Controlled falsification.** Starting with the original cached folds and dev lock, I reproduced the published Full scores. I then permuted only the order of input records to those three channels using NumPy `default_rng(seed).permutation`, restored both matrix axes by the inverse permutation, and recombined with the unchanged Struct matrix. Labels, sequences, folds, competitor scores, evaluation masks and weights stayed fixed. These are all the permutations tested. No threshold sweep.

| Held-out input | AP <55 | AP <45 | AP BLAST<20 | Macro MAP <55 | Macro R@5 <55 |
|---|---:|---:|---:|---:|---:|
| Full, submitted family blocks | .333639 | .347454 | .147562 | .499963 | .336231 |
| Full, seed 20261224 | .236658 | .215889 | .090723 | .307710 | .201694 |
| Full, seed 20261225 | .244153 | .228510 | .098169 | .340687 | .254486 |
| Full, seed 20261226 | .243960 | .227894 | .093485 | .333155 | .213223 |
| Flat-Full, fixed reference | .332997 | .310532 | .117582 | .398961 | .267066 |
| BLASTn, fixed reference | .313508 | .214833 | .007487 | .459967 | .373013 |

At seed 20261224, raw / paired / context MAP fell from .329816 / .307072 / .371256 to .131019 / .215963 / .287150. On dev the same check gave .191001 / .180511 / .207128 → .062139 / .105974 / .148288. The effect predates the final evaluation. The permutations change both between- and within-family order. They establish material dependence on a label-derived ordering, without isolating the contribution of each ordering choice. The original advantage over Flat-Full of +.101002 MAP becomes −.091251 to −.058274. The original claim of a robust Full win fails.

**Evidence needed to close C1.** Withdraw confirmatory claims for the affected results. Preserve the original records. Require evidence that ordering and any tie-breaking supplied to feature extraction are independent of labels, with a row-permutation regression check after restoring indices. Document a corrected analysis as exploratory or use a genuinely untouched, independently locked evaluation for a new confirmatory claim. No favorable seed selection. An honest negative conclusion is acceptable under the project spec.

## CRITICAL C2 — The all-tests-pass gate fails after evaluation

The read-only command below returned **exit 1, four passed and one failed**. `tests/test_benchmark_harness.py:53–56` rejects five existing held-out files (ground truth, BLAST report, real and decoy folds, MFE z-scores). `tests/test_baselines.py:455–457` has the same unconditional assertion, identified by inspection. The pre-evaluation test receipt at ledger event 58 cannot certify this state. The files are consistent with the authorized final run and do not establish early access.

```sh
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONPATH=src .venv/bin/python -B -m pytest \
  -p no:cacheprovider --capture=no -q tests/test_benchmark_harness.py \
  -k 'permission_guard or no_held_out or exact or confound_helpers' --tb=short
```

**Evidence needed to close C2.** Preserve the caches. Separately verify pre-run isolation and that dev operations leave authorized held-out artifacts unchanged. Supply a passing full-suite receipt on the post-run state. I did not run tests requiring writes.

## INFO I1 — Partition and chronology verified

| Commit | UTC | Evidence from the tree and log |
|---|---|---|
| `bf5ebf4` | Dec 25 04:23:17 | Split, manifest and builder committed. No benchmark or grammar implementation. |
| `3c79a93` | 04:35:12 | Dataset, metrics, experiment runner and representations added. |
| `efe895d` | 15:40:17 | Baselines, grammar code, benchmark driver, dev outputs, lock and ADR-0002 committed. |
| `7f5d1ba` | 15:56:17 | 12 paths added or changed, limited to final artifacts, findings and ledger. No source, test, script or split changes. |

The manifest check printed `data/splits/rfam_viral_split.json: OK`. Only `bf5ebf4` touches either locked split file. Rfam 15.2, seed 20261224, 150 eligible families in 32 components, 86/64 families (57.3%/42.7%), 1,337/745 records and 2,979/2,518 twilight positives across 31/20 families agree. Independent intersections of accessions, nonempty clan IDs, declared viral family labels, component IDs, capped record names and literal sequences each give zero. Five identical sequences occur within dev across RF03536/RF03547, both CL00156, excluded as cross-family negatives. No duplicates in held-out. The frozen `leakage_audit` records zero BLASTn hits in both directions and all-vs-all at E < .001, length ≥20, and zero bidirectional CM hits at E < .01. I checked the recorded results and builder assertions, without rerunning external searches. This addresses the declared Rfam split, with no evidence about discovery novelty or phylogenetic covariation.

## WARNING W1 — Provenance limits and permissive fallback

The lock files **fail byte equality**. The complete diff is line 3, `source_split` changing from `dev` to `held_out` because `scripts/run_h1_benchmark.py:817–820` writes the current split. Removing only this field gives equal JSON. All six modes, component lists and weights and all 132 thresholds (33 × 4) match dev in the actual results. All held-out tuning traces are empty and all 33 cluster entries report `frozen_thresholds`. The recorded command matches ADR-0002. No evidence of a held-out sweep here. Lines 452–465 require a flag and a lock path but do not authenticate the lock. Lines 724–738 would sweep if a method were missing. Several grammar settings are constants repeated in the emitted lock. Future replay should reject incomplete or mismatched locks and record the input lock hash.

The final config names `efe895d90731b21a2fa68005fb1768ebf1b5a75c`. Ledger event 61 started held-out at 15:40:25 UTC, the first cache birth time was 15:40:28 UTC, config creation was 15:55:42.886 UTC and runtime was 916.95 s. `benchmark/runner.py:_git_info` checks the whole checkout **before** directory creation but after computation. The tracked start event alone explains a dirty checkout. Git proves zero committed code changes, not the absence of transient edits or other runs. Dev also records dirty base `3c79a93`, which lacks the driver. Use the submitted source tree for reproducibility. Exact-once execution is consistent with available evidence but cannot be independently certified.

## INFO I2 — Symmetric mode selection and baseline mechanics

`scripts/run_h1_benchmark.py:555–639` and `grammars/virdec_decompiler.py:880–966` agree with the raw traces. Each of the four main composites tried six weight vectors in each of raw and z-score modes on dev, maximizing ½ AP55 + ½ macro MAP55. Both rescues tried three z-score blends only. Flat-Struct / Flat-Full chose raw (.20/.35/.35/.10 and .40/.40/.20). Struct / Full chose z-score (.50/.25/.25 and .30/.20/.20/.30). BLAST weights were .40 for flat and .60 for VirDec. No asymmetric mode restriction.

`baselines/sequence.py` uses canonical nucleotide windows, skips ambiguity, smooths IDF and L2-normalizes. BLAST uses symmetric max bit scores with zero for missing hits. `flat_structural.py` has split-wide structural n-gram and shape TF-IDF and symmetric mean concatenation lengths for NCD. `thermodynamic.py` uses 50 dinucleotide shuffles, a per-record seed and negative z for Task 1C. Task 1A uses a standardized six-feature RBF including GC and z, so it does not isolate a z-only retrieval baseline. The caches declare 50 shuffles and 20 fold samples per record. Real fold sequences match both loaders and all 2,082 paired decoys preserve dinucleotide counts.

## WARNING W2 — Feature sets and transduction limit attribution

The cohorts are evaluated transductively. Grammars learn shared rules on the target cohort, k-mer and structural vectors learn cohort IDF, and z-score mixing and agglomerative distance scaling reuse cohort statistics. NSPDK uses per-graph normalization and cosine, **no IDF**. Corpus reuse alone is compatible with a batch clustering question. It does not measure inductive transfer to a new query. C1 adds a separate, asymmetric advantage.

Full includes two joint base/structure Sequitur streams over top 3 paired-state and top 5 context samples plus nested Struct. Flat-Full uses k=4–6 sequence features, MFE sequence/state NSPDK and ensemble structural k-mers. It lacks matched joint ensemble inputs and the nested Flat-Struct branch. The separately scored ensemble NSPDK does not enter Flat-Full. Equal grid sizes cannot isolate a grammar effect.

“Pure structure” overstates both methods. G3 includes a `covar` view with stem GC and pairing information and hairpin purine bins (`tree_decompiler.py:538–562`, `tree_repair.py:225–226`, `representations/tree.py:77–90`). G4-both and G5 use pair class and unpaired purine/pyrimidine tokens (`representations/tokens.py:190–219`, `string_decompiler.py:411–474`). Flat-Struct uses the same kind of sequence information through its .35 covar NCD weight. These are structure-enriched representations. The word “covar” describes an encoding, with no evolutionary test. No matched ablation establishes that NCD alone “anchored” the flat result.

## WARNING W3 — NSPDK is a proxy and the cutoff merges families

`baselines/nspdk.py:87–183` and `nspdk_graph_vector` implement labeled backbone and pair edges, rooted neighborhoods, unordered pairs, block normalization, radii 0–2 and distances 0–4. These ranges agree with [Heyne et al. §2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371856/). The 18-bit hashed WL-style representation, nucleotide × paired-state labels and MFE or weighted top-five samples differ from the paper's stacking vertices and RNAshapes representatives. The common linkage and connected-components scorers omit the published clustering and refinement stages described by [Miladi et al.](https://academic.oup.com/gigascience/article/8/12/giz150/5663672). A reasonable ADR-0001 kernel comparator, with no demonstrated exact equivalence, no basis for a full GraphClust defeat claim and no evidence of deliberate handicapping.

I reproduced the MFE sequence/state ARIs at the single locked average-linkage cut .663443. Per-split min–max scaling maps it to raw similarity .375904 on dev and .367234 held-out. Median different-family similarity rises from .301954 to .318975. Dev yielded 241 clusters, largest 75, ARI .604368. Held-out yielded 82, largest **260 records from 22 families**, ARI .218263. That cluster accounts for 30,986 of 31,528 false co-clustered pairs (98.28%). Held-out has 5,689 true co-clustered and 1,912 missed pairs. Homogeneity fell .923329 → .713481 while completeness rose .817478 → .863689. This directly implicates overmerging. Frozen connected-components ARI was .636796. No optimum was estimated on held-out.

## INFO I3 — Metric arithmetic checks out

`benchmark/metrics.py` groups equal scores before computing stepwise average precision (AP), handles fractional recall at tied cutoffs, excludes same-clan cross-family negatives and averages twilight query AP within each family before averaging families. The tie and clustering unit checks passed. The identity strata use within-family seed-alignment identities. The twilight clustering scores cover **all records in eligible families** after clustering the entire split, not only queries with a qualifying partner or only low-identity edges.

The bootstrap uses 1,000 family draws per replicate set, positive multiplicities m(f) and negative multiplicities m(f)m(g), with percentile intervals. AP points are exact, pooled CIs approximate when unique scores exceed 1,024 (adaptive binning). Scores and fitted representations stay fixed. Macro intervals resample family means. Separate method CIs are not a paired difference test. Two-sided Wilcoxon uses common finite family scores and drops zero differences. Independent SciPy recalculation agreed on p, wins and both BH adjustments for all 11 contrasts × 3 metrics × 2 splits. BH “global” means 11 contrasts **within a metric**. No single adjustment covers all outcomes and method rankings.

## WARNING W4 — Heavy family concentration and fragile inference

Of 2,518 twilight and 1,156 deep positives, ROOL + GOLLD supply 777 (30.86%) and 506 (43.77%). Their larger CC23 component including the three C4 families supplies 1,594 (63.30%) and 835 (72.23%). To measure actual contribution, assign each positive the precision at its tied score endpoint divided by total positives. Summing these values reproduces AP. In the last two columns I instead removed every pair incident to the specified families, including negatives, and recomputed AP at fixed scores. This changes prevalence and ranks. It is not a refit or an additive decomposition.

| Submitted method | ROOL + GOLLD share of AP, 55 / 45 | CC23 share, 55 / 45 | AP without two, 55 / 45 | AP without CC23, 55 / 45 |
|---|---:|---:|---:|---:|
| VirDec-Full | 63.64% / 76.19% | 75.00% / 81.00% | .2652 / .2273 | .3120 / .3627 |
| Flat-Full | 70.01% / 83.75% | 77.18% / 86.15% | .2116 / .1432 | .2915 / .2481 |
| VirDec-Struct | 52.35% / 69.93% | 78.37% / 87.40% | .2230 / .1069 | .1344 / .0454 |
| G3 | 34.30% / 48.61% | 74.95% / 85.73% | .2459 / .1118 | .1137 / .0260 |
| BLASTn | 42.49% / 49.01% | 49.31% / 51.64% | .2510 / .1731 | .4174 / .3351 |

After omitting CC23 from already computed family MAPs, Full loses to BLASTn .4705 vs .5233. The 20 families span **six** atomic components (9, 5, 3, 1, 1, 1), with correlated evolutionary histories and shared negatives. A diagnostic Wilcoxon on six within-component mean differences gives Full vs Flat-Full p=.4375, vs k4–6 .3125, vs MFE NSPDK .4375 and vs BLAST 1.0. None of the 11 component contrasts clears global BH .05 (minimum raw p=.03125). Components are a conservative sensitivity unit, not a proven model of independence. Dev also has 20/31 twilight families in CC04. Treat family-level significance and interval coverage cautiously.

**All 20 held-out family MAPs** from `task1a.*.per_family_metrics.*.map_lt55`, sorted by positive count. Full and Struct denote VirDec. Median Full .4109, Flat-Full .3437, BLAST .4066, Struct .2653 and Flat-Struct .3671. A one-pair family receives the same macro weight as ROOL.

| Family | Component | <55 | <45 | Full | Flat-Full | BLAST | Struct | Flat-Struct |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| ROOL | CC23 | 411 | 258 | 0.8601 | 0.9419 | 0.6116 | 0.7081 | 0.7713 |
| GOLLD | CC23 | 366 | 248 | 0.6996 | 0.5496 | 0.3705 | 0.6352 | 0.6521 |
| c4-2 | CC23 | 357 | 225 | 0.3904 | 0.2464 | 0.1141 | 0.5400 | 0.8293 |
| C4 | CC23 | 296 | 85 | 0.7624 | 0.5669 | 0.0759 | 0.8472 | 0.9804 |
| Phage_DGR | CC32 | 226 | 49 | 0.0747 | 0.0439 | 0.5251 | 0.1264 | 0.2739 |
| Corona_pk3 | CC02 | 206 | 37 | 0.5423 | 0.0920 | 0.1078 | 0.4382 | 0.3441 |
| c4-a1b1 | CC23 | 164 | 19 | 0.2294 | 0.1639 | 0.1783 | 0.1350 | 0.1782 |
| aCoV-5UTR | CC02 | 94 | 50 | 0.8675 | 0.9215 | 0.9751 | 0.5661 | 0.5850 |
| aCoV-3UTR | CC02 | 84 | 35 | 0.4314 | 0.3295 | 0.8658 | 0.2542 | 0.2399 |
| bCoV-5UTR | CC02 | 64 | 62 | 0.3501 | 0.4162 | 0.3514 | 0.1704 | 0.2959 |
| bCoV-3UTR | CC02 | 60 | 48 | 0.2300 | 0.2381 | 0.4427 | 0.1755 | 0.3901 |
| IRES_Picorna_2 | CC02 | 57 | 4 | 0.9269 | 0.9294 | 1.0000 | 0.7652 | 0.7769 |
| Corona_FSE | CC02 | 49 | 0 | 0.1440 | 0.0166 | 0.1320 | 0.2081 | 0.1553 |
| HDV_ribozyme | CC05 | 34 | 0 | 0.7686 | 0.6499 | 0.0858 | 0.0959 | 0.2579 |
| dCoV-5UTR | CC02 | 20 | 17 | 0.8731 | 0.6202 | 0.8810 | 0.3297 | 0.1982 |
| dCoV-3UTR | CC02 | 11 | 10 | 0.3678 | 0.2266 | 0.5999 | 0.2379 | 0.4719 |
| SCV_PTE | CC07 | 9 | 9 | 0.1142 | 0.0119 | 0.0515 | 0.0201 | 0.0870 |
| BTE | CC07 | 7 | 0 | 1.0000 | 0.6061 | 0.3300 | 0.7697 | 0.6437 |
| Mu-gpT-DE | CC31 | 2 | 0 | 0.0834 | 0.3579 | 0.5009 | 0.2763 | 0.5944 |
| Tombus_3_III | CC07 | 1 | 0 | 0.2833 | 0.0505 | 1.0000 | 0.1775 | 0.0667 |

**Registered sensitivity checks.** Removing mir-BART2 and mir-BHRF1-3 leaves 2,518 twilight positives and reduces negatives from 263,799 to 260,095. Full AP55 .333639 → .333696, Struct .310518 → .310665, Flat-Struct .233084 → .236240. Full all-pairs AP .643097 → .642785. Held-out has no flagged HCV families, so both HCV rows are identities for every method. Dev has eight eligible flagged families and Full AP55 changes .187553 → .198970. The code downweights pairs, without collapsing the MAP tests. Clan-fold uses all identities and changes positives from 7,601 to 13,341. Full falls .643097 → .448795, below Flat-Struct .450284 and BLAST .499401. This cannot establish robustness specifically in the twilight subset.

## WARNING W5 — Length is a strong competitor and the BLAST contrast is conditional

Diagnostic definitions fixed across splits were L = 1 − |Li − Lj| / max(Li,Lj), G = 1 − |GCi − GCj| with GC fractions from the loader, and the untrained equal mean (L+G)/2. Same evaluation masks and ties, no bootstrap or parameter selection. Each cell lists dev / held-out.

| Method | AP <55 | AP <45 | AP BLAST<20 | Macro MAP <55 |
|---|---:|---:|---:|---:|
| L | .019815 / .150505 | .006579 / .073743 | .034350 / .117649 | .103450 / .419024 |
| G | .005428 / .016468 | .002300 / .007799 | .005977 / .013408 | .021556 / .059206 |
| L + G | .024083 / .151993 | .007676 / .083367 | .034709 / .115564 | .163035 / .446056 |
| VirDec-Full | .187553 / .333639 | .095279 / .347454 | .096699 / .147562 | .377718 / .499963 |
| VirDec-Struct | .053500 / .310518 | .018515 / .233548 | .044680 / .247088 | .210350 / .373841 |
| G3 | .031477 / .278616 | .010921 / .148638 | .035576 / .290219 | .196734 / .367025 |
| Flat-Struct | .034133 / .233084 | .009792 / .105542 | .061599 / .320060 | .262090 / .439616 |
| Zstd covar NCD | .012031 / .094417 | .003753 / .019746 | .024183 / .165713 | .177896 / .351297 |

Length alone attains 45%, 48%, 54%, 65%, 159% of the five submitted held-out AP55 scores in table order and 80%, 48%, 41%, 37%, 71% on BLAST<20. These are score ratios, **not fractions causally explained**. Length + GC exceeds Struct, G3, Flat-Struct and NCD on family MAP, and all three order diagnostics for Full. On ROOL and GOLLD length alone gets .9133 and .7589 MAP. Feature-specific effects would require a controlled comparison.

`evaluate_similarity_matrix` restricts BLAST<20 **positives only** (2,001 positives, 1,979 zero hits, 263,799 negatives). Only 1,547 of these positives also meet <55. The reported 19.7× is arithmetically right (.147562/.007487), with BLAST near prevalence .00753 by construction. Restricting negatives too leaves 259,508, with Full .152615 and BLAST .007720. That sensitivity does not rescue a general superiority claim. Flat-Struct .320060 and G3 .290219 both beat Full on the submitted stratum. The harness uses BLAST+ word size 7 and E ≤10, not the HS-BLASTN pipeline or its full filtering and clustering protocol. A below-threshold pair can still have indirect links.

**Task 1C.** Pearson r triples are GC / length / low-complexity entropy deficit. Pooled combines 745 real and 745 matched decoys, real uses only real scores, and gap uses real minus paired decoy against the real covariates. BPN means bits per node.

| Held-out method | AUROC | Pooled | Real | Gap |
|---|---:|---|---|---|
| MFE z | 0.877769 | +0.012 / +0.068 / -0.099 | +0.012 / +0.142 / -0.181 | -0.001 / +0.127 / -0.147 |
| mfe_per_nt | 0.708727 | +0.623 / +0.025 / -0.049 | +0.676 / -0.077 / +0.043 | +0.186 / -0.285 / +0.216 |
| ncd_zstd_covar_resid | 0.746638 | -0.076 / +0.000 / +0.076 | -0.012 / -0.177 / +0.232 | +0.102 / -0.276 / +0.233 |
| tree BPN | 0.670132 | +0.317 / -0.151 / +0.092 | +0.328 / -0.197 / +0.125 | +0.028 / -0.079 / +0.054 |
| tree_combined | 0.667424 | +0.340 / -0.226 / +0.163 | +0.353 / -0.288 / +0.204 | +0.019 / -0.097 / +0.063 |
| str_covar_compression_gain | 0.683432 | +0.241 / -0.295 / +0.246 | +0.273 / -0.363 / +0.312 | +0.025 / -0.073 / +0.061 |
| MFE z+tree BPN | 0.804457 | +0.188 / -0.048 / -0.004 | +0.204 / -0.038 / -0.027 | +0.017 / +0.019 / -0.046 |
| MFE z+tree GC resid | 0.808477 | +0.007 / +0.004 / -0.045 | +0.018 / +0.014 / -0.071 | +0.018 / +0.016 / -0.043 |
| MFE z+0.25*tree GC resid | 0.86172 | +0.010 / +0.046 / -0.081 | +0.014 / +0.098 / -0.145 | +0.006 / +0.087 / -0.111 |

The pooled zero length r for NCD follows from the pooled OLS design including length (`flat_structural.py:534–553`). It masks real-only −.177 and gap −.276. “Zero-shuffle” means no per-item shuffle normalization for the compression score. Evaluation still uses decoys and residualization uses their pooled distribution. Tree BPN has substantial GC correlation. No blend surpasses MFE z alone. No evidence here establishes structural causality or covariation.

## WARNING W6 — Zero whole-rule flags does not establish repeat immunity

I regenerated `outputs/low_complexity_audit.json` in memory with exact JSON equality and intercepted the top 100 before truncation to the saved top ten. In `virdec_decompiler.py:88–143,157–207,567–748`, the nucleotide predicate flags whole homopolymers, exact period 2–3 repeats of at least two cycles, or entropy <1 bit at length ≥4. Structural labels use single-symbol runs or entropy <1 at length ≥3. They miss balanced alternating labels with exactly 1 bit, longer periods, local tracts and many imperfect repeats.

| Grammar | Held-out rules | LC among top 100 by count | LC among top 100 by weight, dev / held-out | Minimum held-out top-weight entropy |
|---|---:|---:|---:|---:|
| Raw Sequitur | 4,301 | 21 | 0 / 0 | 1.5453 |
| Structural Re-Pair | 8,328 | 4 | 0 / 0 | 1.9502 |
| Edit templates | 1,729 | 4 | 2 / 1 | .9183 |
| Tree Re-Pair | 4,237 | 4 | 0 / 0 | 1.9508 |

Raw rank 1 contains UUUU and GGGG. Within the first 48 displayed bases alone, 61/100 have a run ≥4 and 12/100 contain three copies of a 2–3-base unit (overlap allowed). These diagnostics show local repeats, without assigning enrichment or false positives. Of the top 100 raw rules, 90 have document frequency two and ten have frequency three. The sorted coefficient omits actual per-document TF, row normalization and pairwise contributions. Tree patterns use the topology view and the edit audit uses the structural stream. Neither audits the full composite or both G1b channels. Dev filtering reduced AP55 .096744 → .082185 raw, .089084 → .083420 context, .026417 → .026106 structural. Held-out ablation is empty by design. Retain the narrow 0/100 assertion for the three named grammars only.

## WARNING W7 — Findings log reconciliation and scope of H1

I checked the figures in `docs/findings-log.md:22–24` against both raw `metrics.json` files, their `fremin_report`, `task1a`, `task1b`, `task1c`, `wilcoxon_tests` and `composites`, plus the separate LC reports. **The displayed H1 point estimates, intervals, p values, within-group BH values, wins and ratios agree at their printed precision.** The problems are attribution, selective comparisons and provenance.

* **Harness, line 22.** Dev 3,337/14,805 = 22.54%, 2,214/2,979 = 74.32%, 2,162/2,979 = 72.57% zero-hit, median 0, 28/31 twilight families, 1,212/1,377 = 88.02%. BLAST all .753987 [.661452, .840908], AP55 .068419 [.021015, .221242], AP45 .008535, MAP55 .282507. The earlier 4.91 s for eight workers has no timing field in either metrics file or the cited BLAST report. K=20 is verified.
* **Dev, line 23.** Both runs have 33 methods and B=1,000. Full AP55 CI [.071478, .384430]. Additional dev AP55 / AP45 / BLAST<20 / MAP55 values are Flat-Full .104350 / .030313 / .039267 / .361231 (AP55 unrounded .10434987), k4–6 .084751 / .026216 / .025349 / .282311 and MFE NSPDK .034191 / .007004 / .018474 / .211965. Full MAP p vs k4–6, BLAST and NSPDK is .030484, .041363, .00034511, respective group q .050807, .051704, .001726. Full vs Flat-Full p=.224087. Struct vs structural k-mer and structure-only NSPDK compares AP55 .053500 to .017836 and .012481, with **MAP** p=.00002223 and .008061. Flat-Struct MAP .262090 beats Struct .210350. BLAST + Struct moves agglomerative ARI .785703 → .815529 and AMI .882783 → .909201, while flat rescue wins MAP .379693 vs .333251. MFE/tree AUROC .800953/.659370, pooled tree r(length, LC) −.057963/+.017851. Excess-AUROC ratios (.659612−.5)/(.702384−.5) and (.588291−.5)/(.775149−.5) give 78.9% phage and 32.1% IRES. Held-out analogues are 33.5% and 33.6%.
* **Held-out, line 24.** Full ranks first among non-rescue entries for MAP and first overall for AP45 **in the submitted ordering**. CIs for AP55, AP45 and BLAST<20 are [.216187,.571487], [.171605,.639235] and [.089943,.336499]. Full AP55 exceeds Flat-Full by just .000642. No AP difference test is reported. The MAP difference vs BLAST is +.039997, 10/20 wins, paired bootstrap CI [−.1240,+.2145]. A nonsignificant test does not demonstrate equivalence. BLAST wins macro R@5 .373013 vs .336231 and agglomerative ARI .707922 vs .458585. The spec's “beat all baselines” bar is unmet even before C1. No numerical nontrivial margin was fixed.
* **Held-out counterexamples.** Struct AP55 / AP45 beats structure-only NSPDK .220216 / .146016 and structural k-mer .173491 / .095025. Flat-Struct wins MAP, BLAST<20, R@5 (.288081 vs .276330) and agglomerative ARI (.620444 vs .538074). Flat rescue beats VirDec rescue in MAP .645812 vs .570783, AP55 .492308 vs .384050, AP45 .285783 vs .282299, BLAST<20 .194765 vs .043552 and agglomerative ARI .830390 vs .782953. The log mentions its MAP win but omits its strength and the other losses.
* **Clustering qualifier.** G3 leads non-BLAST methods in agglomerative ARI overall/twilight .655234/.589422. Its AMIs .773903/.727660 trail Full .827197/.733334. Connected-components overall ARI is .715327 for Full and .126955 for G3. “Top alignment-free clustering” needs the algorithm and metric. The Task 1C and LC values reconcile as shown in W5–W6.

**Held-out paired MAP audit.** Each row tests the first method minus the comparator. Group q reproduces the log. Global q includes all 11 MAP contrasts. Values below are descriptive given C1 and W4.

| First | Comparator | First wins / 20 | p | Group q | Global q |
|---|---|---:|---:|---:|---:|
| Full | Flat-Full .398961 | 14 | .010689 | .017815 | .016797 |
| Full | MFE NSPDK .337921 | 17 | .005581 | .013952 | .010232 |
| Full | k4–6 .390639 | 13 | .026642 | .033302 | .036633 |
| Full | k4 .320746 | 16 | .000210 | .001049 | .001154 |
| Full | BLAST .459967 | 10 | .756166 | .756166 | .756166 |
| Struct | NSPDK structure .195104 | 17 | .001432 | .002865 | .003939 |
| Struct | Structural k-mer .173585 | 20 | 1.90735e−6 | 7.62939e−6 | 2.09808e−5 |
| Struct | Zstd covar .351297 | 10 | .674223 | .674223 | .741645 |
| Struct | Flat-Struct .439616 | 6 | .048441 | .064588 | .059206 |
| VirDec rescue | BLAST .459967 | 14, one tie | .003762 | .003762 | .008277 |
| VirDec rescue | Flat rescue .645812 | 2, one tie | .000837 | .001675 | .003071 |

### Earlier log entries and evidence boundaries

Lines 13–21 contain historical measurements outside the H1 metrics schema. The following cross-checks distinguish corroboration from missing proof.

* **INFO I4.** Local system and version checks support M5, 10 cores, 16 GiB, Python 3.13.12, ViennaRNA CLI/bindings 2.8.0, Infernal 1.1.5, Easel .49, R-scape 2.6.22, MAFFT 7.526 and BLAST+ 2.17.0+. `.tools/logs/infernal.log:1250` records 170 passed. Event 13 records RF00050 13/23 and 17/37. Neither benchmark file verifies the historical five-test run or expected 9.8 ± 1.6, and I did not rerun that toolchain.
* **INFO I4.** Manifested raw-directory file sizes and SHA-256s matched. `rfam_manifest.json` and the TSV support 4,336 families, 281/7,857 included families/seeds, 217/5,832 unambiguous (199/17/1), 64 flagged, 43 across 13 clans, 23 below 55% average identity across **all** included and 19 canonical. `refseq_viral_manifest.json` confirms release 238 on 2026-11-09, 19,641 records, 9,681 Tier 1 records, 57,359,324 bp, 91.20%/8.80%, 25,105 features, 25,765 intervals, 9,485 = 8,289 + 941 + 234 + 21, plus 152 and 44 under 15 kb. `fremin2023_manifest.json` confirms PMC10690425.1 and 10,006 = 8,495 + 1,511, all four calibration tags and the smoke-test receipt.
* **INFO I4.** The separate virus-only census TSV gives 144, median 4, 74/144 (51%) below five, 19 clanned, 34 herpesvirus miRNAs, nine HCV names at 57 seeds, one Leviviridae. The 2026-12-21 release and 132 clans, 100% viral definition, Fremin 2023 volume 21 pp. 5630–5639, score range 20–200, and 2004 DNASequitur 4/5 above 2 bits including 2.06–2.11 are traceable to the local census notes, prior-art table and manifest. These are literature claims, outside benchmark verification.
* **WARNING W7.** The historical disk figures lack consistent units. Regular files now total 78,325,161, 707,428,580 and 1,004,071,730 bytes under the three raw directories. The cited 77 and 695 MB do not reproduce as current totals. The last is 957.56 MiB. These differences do not change the input hashes.

## Reproduction appendix

Paths are relative to the repository root. Code references shorten `src/virdec/`. The exact experiment roots are `experiments/20261225-h1-dev-full` and `experiments/20261225-h1-held-out-final`. The original commands are in their respective `command.txt` files. Do not rerun the experiment writer for this audit.

```sh
git log --stat --no-walk --format='%h %aI %cI %s' bf5ebf4 3c79a93 efe895d 7f5d1ba
git show 7f5d1ba --stat
git diff --stat efe895d 7f5d1ba -- scripts src tests
git diff --stat bf5ebf4 -- data/splits data/manifests/splits_sha256.txt
shasum -a 256 -c data/manifests/splits_sha256.txt
shasum -a 256 data/raw/rfam/rfam_viral.seed data/cache/*_capped_nr95_{ground_truth,folds}.json.gz
shasum -a 256 experiments/20261225-h1-*/{metrics,outputs/locked_prereg_config}.json
diff experiments/20261225-h1-{dev-full,held-out-final}/outputs/locked_prereg_config.json
```

| SHA-256 input | Digest |
|---|---|
| Split | `de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04` |
| Rfam viral seed | `2f161c05f83efe2aaaf00bca07ea35faf27f6fe70c5c41f2c1eb1ee992704782` |
| Dev metrics | `df9402933bc4006d782e60c4cdeed5cdc7a1f66cc1d8241b9df10f1ddf32512d` |
| Held-out metrics | `f6bfb09531aa2509bc3c9704a26b47dd14e34b7d745cb37deb14ef3bd003a688` |
| Dev lock | `bfb2afd0b1b1647b7076c709a6e6eb8b7baca0eb5205ab970e5c31ce3a44054d` |
| Held-out emitted lock | `36df35b6a68586a2d0b8c55e16c681d19b7af572b31ac7cbafbbdfdd3d967b6c` |
| Dev ground truth | `fb1e9c4436d44deb7849bf6ca3384e8b853839f7a6e83be19e73a9642c6033f6` |
| Held-out ground truth | `46f4acb52daf01f7e53b462e4d70c75dfc787fd5ce98ecc5da677ca5520ba584` |
| Dev folds | `cab712c48366775b116dfc45e1e8f6c3aceffc16b72c49f9538cb10a561caa1e` |
| Held-out folds | `336ae30e249bb5e3d86b4405ef51f1cfa673618620f67c491af3e82aa118664f` |

<details>
<summary>Read-only diagnostic used for C1, I1–I3 and W1–W6 (exit 0)</summary>

Run from the audited checkout with the above caches. The Python audit hook rejects writes and subprocesses, including cache regeneration. It reads the existing results and recomputes selected matrices in memory. Seeded permutations are stress tests only. The last line prints `match True` for the held-out LC report.

```sh
PYTHONPATH=src .venv/bin/python -Bu - <<'PY'
import sys, os


def guard(event, args):
    if (event == "open" and args[2] & (os.O_CREAT | os.O_WRONLY | os.O_RDWR | os.O_TRUNC)) or event in (
        "os.rename",
        "os.remove",
        "os.mkdir",
        "subprocess.Popen",
    ):
        raise RuntimeError(event, args[:2])


sys.addaudithook(guard)
import json, numpy as np, glob, collections
from virdec.benchmark.dataset import load_split
from virdec.benchmark.metrics import evaluate_similarity_matrix as ev, auprc
from virdec.representations.folding import load_fold_cache


def read(split, filename="metrics.json"):
    return json.load(
        open(
            glob.glob(
                "experiments/*-" + ("dev-full" if split == "dev" else "held-out-final") + "/" + filename
            )[0]
        )
    )


def data(split):
    d = load_split(split, allow_held_out=True)
    assert d.fremin_report == read(split)["fremin_report"]
    return d


def folds(d):
    return load_fold_cache(d.cache_dir / (d.split + "_capped_nr95_folds.json.gz"))


from dataclasses import replace
from scipy.stats import wilcoxon, false_discovery_control
import virdec.grammars.virdec_decompiler as v

lock = read("dev", "outputs/locked_prereg_config.json")
other = read("held_out", "outputs/locked_prereg_config.json")
assert dict(other, source_split="dev") == lock
D, H = map(data, ["dev", "held_out"])
for attr in ["rfam_acc", "viral_family", "clan_acc", "component_id", "sequence", "seq_name"]:
    print(
        attr,
        len(
            (
                {
                    getattr(r, attr)
                    for r in (D.sequences if attr in ("sequence", "seq_name") else D.families.values())
                }
                & {
                    getattr(r, attr)
                    for r in (H.sequences if attr in ("sequence", "seq_name") else H.families.values())
                }
            )
            - {""}
        ),
    )
methods = [
    "VirDec-Full",
    "VirDec-Struct",
    "G3_tree_edit_ens",
    "Flat-Struct-Combined",
    "ncd_zstd_covar_tokens",
    "Flat-Full-Combined",
    "blastn_bitscore",
    "BLASTn+Flat-Struct",
    "BLASTn+VirDec-Struct",
]
keys = ["twilight_lt55", "deep_twilight_lt45", "blast_invisible_lt20", "blast_invisible_lt20_twilight_lt55"]
for d in [D, H]:
    m = read(d.split)
    a = m["task1a"]
    for k, r in m["composites"].items():
        assert all(r[z] == lock["composites"][k][z] for z in ("mode", "weights", "components"))
        print(k, collections.Counter(x["mode"] for x in r["tuning_trace"]))
    for k, r in m["task1b"].items():
        assert all(r[z]["threshold"] == t for z, t in lock["clustering_thresholds"][k].items())
        if d is H:
            assert r["mode"] == "frozen_thresholds"
    for metric, rows in m["wilcoxon_tests"].items():
        for idx, r in enumerate(rows):
            u, w = [a[r[z]]["per_family_metrics"] for z in ("method_a", "method_b")]
            diff = {k: u[k][metric] - w[k][metric] for k in u if metric in u[k] and metric in w[k]}
            assert np.isclose(wilcoxon(list(diff.values())).pvalue, r["p_value"])
            assert sum(x > 1e-12 for x in diff.values()) == r["n_a_better"]
            for field, sub in [("global", rows), ("group", [x for x in rows if x["group"] == r["group"]])]:
                assert np.isclose(
                    false_discovery_control([x["p_value"] for x in sub])[sub.index(r)], r["bh_fdr_" + field]
                )
            if metric == "map_lt55":
                c = {k: d.families[k].component_id for k in diff}
                z = [np.mean([diff[k] for k in diff if c[k] == cc]) for cc in sorted(set(c.values()))]
                print(
                    r["method_b"], r["p_value"], r["bh_fdr_group"], r["bh_fdr_global"], wilcoxon(z).pvalue
                )
    print(a["VirDec-Full"]["strata"])
    for k, r in m["task1c"]["methods"].items():
        print(
            k,
            r["auroc"],
            *[
                tuple(z["pearson_r"] for z in r["confound_correlations_" + s].values())
                for s in ("all", "real", "delta")
            ],
        )
    L, G = [np.array([getattr(x, k) for x in d.sequences]) for k in ("length", "gc_content")]
    S = 1 - abs(L[:, None] - L) / np.maximum(L[:, None], L)
    T = 1 - abs(G[:, None] - G)
    for name, x in [("length", S), ("gc", T), ("both", (S + T) / 2)]:
        a[name] = ev(x, d, n_bootstrap=0).to_dict()
    print(
        d.split, [(k, a["length"]["strata"][k]["n_pos"], a["length"]["strata"][k]["n_neg"]) for k in keys]
    )
    for name in ["length", "gc", "both"] + methods:
        r = a[name]
        print(
            name,
            *[round(r["strata"][k]["auprc"], 6) for k in keys],
            round(r["macro_map_lt55"], 6),
            round(r["macro_recall_at_5_lt55"], 6),
        )
p = collections.Counter()
q = collections.Counter()
for (i, j), identity in H.within_family_pid.items():
    f = H.sequences[i].rfam_acc
    if identity < 55:
        p[f] += 1
    if identity < 45:
        q[f] += 1
F = [f for f, _ in p.most_common()]
for f in F:
    t = H.families[f]
    print(
        f,
        t.rfam_id,
        t.component_id,
        t.clan_acc,
        p[f],
        q[f],
        *[round(a[m]["per_family_metrics"][f]["map_lt55"], 4) for m in methods + ["length", "both"]],
    )
for m in methods:
    vals = [a[m]["per_family_metrics"][f]["map_lt55"] for f in F]
    print(
        m,
        np.median(vals),
        np.mean(vals[2:]),
        np.mean(
            [v for f, v in zip(F, vals) if H.families[f].component_id != H.families[F[0]].component_id]
        ),
    )
from scripts.run_h1_benchmark import (
    raw_sequitur_decompiler,
    seq_struct_boltzmann_sequitur_decompiler,
    tree_edit_grammar_similarity,
    edit_grammar_decompiler,
    covar_repair_decompiler,
    build_composite_from_locked_spec,
)
from virdec.baselines import nspdk_similarity, kmer_similarity, structural_kmer_similarity
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from virdec.benchmark.metrics import adjusted_rand_index

for split in ("dev", "held_out"):
    d = data(split)
    f = folds(d)
    o = [f[s] for s in d.seq_ids()]
    x = nspdk_similarity(o, n_workers=1)
    y = d.family_labels()
    i, j = np.triu_indices(len(y), 1)
    u = x[i, j].astype(float)
    t = lock["clustering_thresholds"]["nspdk_mfe_seq_struct"]["agglomerative_overall"]
    dist = (u.max() - u) / (u.max() - u.min())
    pred = fcluster(linkage(dist, method="average"), t, criterion="distance")
    same = pred[i] == pred[j]
    pos = y[i] == y[j]
    print(
        split,
        u.min(),
        u.max(),
        u.max() - t * np.ptp(u),
        np.median(u[~pos]),
        adjusted_rand_index(y, pred),
        len(set(pred)),
        collections.Counter(pred).most_common(3),
        sum(same & pos),
        sum(same & ~pos),
        sum(pos & ~same),
    )
    big = collections.Counter(pred).most_common(1)[0][0]
    print(len(set(y[pred == big])), sum((pred[i] == big) & same & ~pos))
pool = {
    "blastn_bitscore": d.get_blastn_matrix(),
    "nspdk_mfe_seq_struct": x,
    "kmer_k4_5_6": kmer_similarity([r.sequence for r in d.sequences], ks=(4, 5, 6)),
    "struct_kmer_ens": structural_kmer_similarity(o, mode="structural", ks=(3, 4, 5), ensemble=True),
}
pool["G3_tree_edit_ens"] = tree_edit_grammar_similarity(f, ensemble=True, seq_ids=d.seq_ids())
pool["G4_edit_both_boltz"] = edit_grammar_decompiler(
    d, f, stream="both", use_boltzmann=True
).similarity_matrix
pool["G5_covar_repair_boltz"] = covar_repair_decompiler(d, f, use_boltzmann=True).similarity_matrix


def seqparts(dataset):
    for k, al, n in [("G1b_seq_ctx_boltz5", "context", 5), ("G1b_seq_paired_boltz3", "paired", 3)]:
        pool[k] = seq_struct_boltzmann_sequitur_decompiler(
            dataset, f, alphabet=al, top_k=n, low_complexity_filter=False
        ).similarity_matrix
    pool["G1_raw_sequitur"] = raw_sequitur_decompiler(dataset).similarity_matrix


seqparts(d)
for k in ["VirDec-Struct", "VirDec-Full", "Flat-Full-Combined"]:
    pool[k] = build_composite_from_locked_spec(k, lock["composites"][k], pool).similarity_matrix
cl = np.array([r.clan_acc for r in d.sequences])
neg = ~pos & ((cl[i] == "") | (cl[i] != cl[j]))
pid = np.array([d.within_family_pid.get((a, b), 100) for a, b in zip(i, j)])
b = pool["blastn_bitscore"][i, j]
C = np.array([d.families[r].component_id == "CC23" for r in y])
R = np.isin(y, ["RF03087", "RF02032"])
for name in ["VirDec-Full", "Flat-Full-Combined", "VirDec-Struct", "G3_tree_edit_ens", "blastn_bitscore"]:
    u = pool[name][i, j]
    for key, P in [
        ("twilight_lt55", pid < 55),
        ("deep_twilight_lt45", pid < 45),
        ("blast_invisible_lt20", (b < 20) & pos),
    ]:
        z = np.where(neg | P)[0]
        z = z[np.argsort(-u[z])]
        ends = np.r_[np.flatnonzero(np.diff(u[z])), len(z) - 1]
        prec = np.cumsum(P[z])[ends] / (ends + 1)
        w = np.repeat(prec, np.diff(np.r_[-1, ends])) * P[z] / P.sum()
        assert abs(w.sum() - read(split)["task1a"][name]["strata"][key]["auprc"]) < 1e-6
        print(
            name,
            key,
            w.sum(),
            *[
                (w[M[i[z]]].sum() / w.sum(), auprc(P[h], u[h]))
                for M in [R, C]
                for h in [(P | neg) & ~M[i] & ~M[j]]
            ],
        )
        if key == "blast_invisible_lt20":
            h = (P | neg) & (b < 20)
            print("matched", h.sum() - P.sum(), auprc(P[h], u[h]))


def compare():
    for k in ["VirDec-Struct", "VirDec-Full"]:
        pool[k] = build_composite_from_locked_spec(k, lock["composites"][k], pool).similarity_matrix
    a = ev(pool["VirDec-Full"], d, n_bootstrap=0)
    print(
        "Full",
        *[a.strata[k].auprc for k in ["twilight_lt55", "deep_twilight_lt45", "blast_invisible_lt20"]],
        a.macro_map_lt55,
        a.macro_recall_at_5_lt55,
    )


compare()
for seed in (20261224, 20261225, 20261226):
    p = np.random.default_rng(seed).permutation(len(d.sequences))
    ip = p.argsort()
    seqparts(replace(d, sequences=[d.sequences[i] for i in p]))
    for k in pool:
        if k.startswith("G1"):
            pool[k] = pool[k][np.ix_(ip, ip)]
    print(seed)
    for k, s in pool.items():
        if k.startswith("G1"):
            a = ev(s, d, n_bootstrap=0)
            print(k, a.strata["twilight_lt55"].auprc, a.macro_map_lt55)
    compare()
p = np.random.default_rng(20261224).permutation(D.n_sequences)
f = folds(D)
seqparts(replace(D, sequences=[D.sequences[i] for i in p]))
for k, s in pool.items():
    if k.startswith("G1"):
        a = ev(s[np.ix_(p.argsort(), p.argsort())], D, n_bootstrap=0)
        print("dev", k, a.strata["twilight_lt55"].auprc, a.macro_map_lt55)
d = data("held_out")
f = folds(d)
orig = v._summarize_top_k_audit


def inspect(records, *, top_k):
    out = orig(records, top_k=top_k)
    top = sorted(records, key=lambda r: (-r["weight"], -r["count"], r["rule_str"]))[:top_k]
    print({k: x for k, x in out.items() if not isinstance(x, list)})
    print(collections.Counter(r["df"] for r in top).most_common(5), min(r["entropy_bits"] for r in top))
    if " " not in top[0]["rule_str"] and "(" not in top[0]["rule_str"]:
        import re

        for cond in [lambda s: re.search(r"(.)\1{3,}", s), lambda s: re.search(r"(.{2,3})\1{2,}", s)]:
            hits = [r["rule_str"] for r in top if cond(r["rule_str"])]
            print(len(hits))
    return out


v._summarize_top_k_audit = inspect
r = v.audit_grammar_low_complexity(d, f, top_k=100, run_filter_ablation=False)
print("match", r == read("held_out", "outputs/low_complexity_audit.json"))
PY
```

</details>

**GATE VERDICT: FAIL (CRITICAL BLOCKERS)**
