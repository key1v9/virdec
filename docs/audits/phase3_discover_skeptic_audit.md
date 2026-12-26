# Phase 3 independent Skeptic audit

**Review target** `da4f862f4198101bc506473012bcbb515f6a9c51`, RefSeq Viral 238. The decision concerns entry to falsification. Phase 3 can legitimately return an empty or uncertain candidate set. It does need to identify which entries satisfy the specified Rfam screen.

**CRITICAL C1 — The catalog does not establish the required Rfam-negative status.** Four of 12 `NOVEL_CANDIDATE` representatives already have reported Rfam hits below 0.01, including A107 and A238. The program substitutes a different criterion. The independent audit also found that recruits in two of the five highlighted alignments overlap Stage 1 Fremin intervals. The measured H3 associations reproduce. The H2 output remains useful as an exploratory ranking. No homolog, artifact or novel structure is established by a label alone.

## INFO I1 — Evidence and limits

Paths below use `H3 = experiments/20261226-h3-multirealm-profile` and `H2 = experiments/20261226-h2-discover-candidates`. Tables and searches are under their respective `outputs/`. The expandable reproduction section contains the runnable in-memory checks. The local H2 run includes ignored files. I used the saved outputs, with no new folding, alignment, CM search, BLAST, R-scape run or experimental null simulation. I did not change the findings log, ledger, sources, tests or runs.

| Evidence | SHA-256 |
|---|---|
| H3 metrics | `0ff08ff6e0de1d0719fa2c3216976fe6e7a2f87f9d5a2ef28b60efe895a5cfbc` |
| H2 metrics | `840ed066dcd25e32cc751836951e6b44b8163026bb4118eaa9d3ca6653168674` |
| H2 output checksums | `2abc11d0ad1a45508832d0bf42b1af8cc1fbe08da6c0d01c536c1651a28a4a2e` |
| Tier 1 FASTA | `1d93f9986156a1c2c0a9d4525fd842adb7833038c35775fed2de1d8297281df6` |
| CDS BED | `5080aed3869248c58f7a6dbe80736ecefa74e3460ea0c1ba7ccb0f656cb0bf10` |
| CDS GFF3 | `855f31b11ae9985eaf88ca5ef2fcb997b1bbcd6076d1ed3a35f91b7430f79049` |

## H3 findings-log reconciliation

**INFO I2 — Sampling and computation check out.** I reproduced the seeded panel, windows, composition of both members, exact dinucleotide counts and annotation overlaps. All five output hashes and both source hashes agree. Recomputing the four tables from Parquet, including the fixed-prediction family bootstrap, matched every CSV. The coupling table also agrees with the embedded metrics. The other three tables are represented in metrics by hashes and summary counts. SciPy BH recomputation agreed for each complete test family.

- 250 distinct accessions and taxids, 50 per stratum, 37 viral family labels. These include segments. The four realms contribute 200 Riboviria, 35 Floreoviria, 12 Varidnaviria and 3 Duplodnaviria. The five strata are not five realms.
- 9,149 real/shuffle pairs, 4,609 primary and 4,540 overlapping companions. Primary widths are all 120 nt, variance 0, minimum within-accession start spacing 120 nt, maximum 20 per accession. The primary tests exclude odd windows. Removing either-member low complexity leaves 4,444 pairs. All 250 accessions contribute.
- `h3_realm_summary.csv` uses Wilcoxon on accession mean differences, with 26/40 BH discoveries across eight outcomes and five strata. The two quoted outcomes below match the log after rounding. Tree values are savings per node.

| Stratum | Primary | Retained | Δ MFE z | q | Δ tree | q | Partial ρ | Matched accessions for region test |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Leviviricetes | 1,000 | 991 | −2.348201 | 2.37e−14 | +0.317056 | 1.66e−13 | −0.625809 | 23 |
| Eukaryotic +ssRNA | 983 | 958 | −0.680862 | 1.41e−9 | +0.071734 | 0.002646 | −0.603350 | 42 |
| Small DNA phage | 1,000 | 922 | −0.533604 | 4.03e−10 | +0.048202 | 0.04026 | −0.593378 | 46 |
| dsRNA | 696 | 676 | −0.267639 | 0.06663 | +0.062951 | 0.03976 | −0.600713 | 16 |
| −ssRNA | 930 | 897 | −0.067602 | 0.48346 | +0.000471 | 0.83328 | −0.545472 | 34 |

- `h3_utr_vs_orf.csv` uses paired accession means. The 50 Wilcoxon and 50 adjusted HC1 tests share **one 100-test BH family**. Six unadjusted contrasts and zero adjusted contrasts pass, minimum adjusted q 0.0745566. Covariates are GC, CpG and UpA O/E, low-complexity indicator, trinucleotide entropy and maximum homopolymer length. The adjusted intercept corresponds to zero covariate difference. `h3_coupling.csv` uses residualized ranks of accession means, 34/35 pass BH, tree ρ range −0.625809 to −0.545472.
- `h3_known_vs_bg.csv` gives 51 Rfam and 137 Fremin overlaps, two shared, 186 union on 68 accessions in 15 families, 4,423 double negatives. Accession-weighted, five viral-family-disjoint folds with training-only scaling reproduce AUROC 0.835711 → 0.832653 and average precision 0.146567 → 0.144212. Union q values are 0.08991 and 0.26673. Zero of six BH comparisons pass. This supports “no detected improvement” in this panel. Bootstrap draws condition on the fitted predictions, with 1,000 valid for any and Fremin, 992 for Rfam.
- The H3-era test inventory collects 13 scanner cases and 115 total after excluding the subsequently added `test_discover_pipeline.py`. The run contains no historical pytest transcript to certify 13/13 or 115/115 passes. Collection only was appropriate under the read-only constraint.

**WARNING W1 — The selection claim exceeds the design.** “Extreme genome-wide structural selection” in the log should read “largest observed real-minus-dinucleotide-shuffle differences in the sampled windows.” Sampling prioritizes UTR-like regions, excludes intermediate boundaries and caps accessions. Of 616 UTR/intergenic windows, 134 include 1–23 CDS bases. Another 160 in-ORF windows are partly noncoding. The null permits protein and codon changes. Both scores derive from predicted folds, and accession averaging leaves phylogenetic dependence. H2 shares 125 accessions with H3. These are observational associations, with no independent replication or causal selection test.

**WARNING W2 — The positive label is broad.** The H3 annotation uses 281 viral Rfam and 1,511 Fremin RNA models, a one-base overlap on either strand and deposited-strand folding. Of the 186 positives, 51 are reverse-only, including 43/105 Leviviricetes positives. Only four viral families carry Rfam positives. The classification result measures overlap under this definition. It cannot establish equivalence of methods or performance against comprehensive annotations.

## H2 pipeline and catalog

**INFO I3 — The recorded funnel reconciles.** The read-only verifier exited 0 with “Verified 3476 files, 1368 clusters and 21 families.” The masks, scan, cluster and screen JSON match metrics. I also checked all catalog TSV fields against JSON, all 22 qualifying recruit tables against their checkpoints, all batch sequences against genomic orientation, all library counts and minima, both R-scape modes, and the family merge in forward and reverse order. No observed strand inversion or missing batch member. CM alignment inputs for the five agree with both the underlying recruits and the concatenated CaCoFold Stockholm rows after normalizing case and gap notation.

| Cohort | Records | bp | Folded | z30 pass | Grammar pass | Loci | Clusters | Recruited |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Leviviricetes | 941 | 3,684,787 | 80,514 | 40,676 | 40,676 | 10,579 | 873 | 18 |
| Small DNA phages | 196 | 1,485,792 | 30,635 | 1,998 | 1,998 | 1,348 | 91 | 2 |
| Rfam-sparse +ssRNA | 608 | 3,209,795 | 68,265 | 8,232 | 8,232 | 4,376 | 404 | 2 |
| Total | 1,745 | 8,380,374 | 179,414 | 50,906 | 50,906 | 16,303 | 1,368 | 22 |

Of 205,183 grid windows, 179,414 unmasked 120-nt windows entered folding. Of 1,368 clusters, 1,335 failed consensus and 11 failed depth. Recruitment used the full 9,681-record Tier 1 database. A107 and A131 merged, leaving 21 representatives. Under the implemented decision rule I reproduce 1 Rfam flag (C055), 8 Fremin flags, 12 provisional negatives and 5 with at least one significant supplied pair. All five are Leviviricetes. These counts describe the pipeline.

**WARNING W3 — No evidence of a grammar-specific discovery gain.** The two positive-savings filters rejected zero z30 survivors. The merge keeps the most negative z30 in each connected component. The “structure” branch omits BLAST from the similarity blend but uses nucleotide-informed covariation tokens, and BLAST participates in upstream deduplication. The assisted branch includes BLAST directly. Neither branch establishes that compression outperformed thermodynamic triage. The catalog supplies coordinates, alignments, aggregate cohesion and member savings, but no explicit learned productions or rule-to-locus mapping as required in §6 of `docs/spec.md`. Supply that missing exit artifact before sign-off.

**INFO I4 — Order and leakage checks.** Code inspection found canonical locus sorting, explicit recruit ties and no benchmark family-label input to discovery. All 1,368 member lists are sorted and accession-unique. I reconciled 616,878 saved within-cluster pairs, cohesion, rank formula and seed BLAST fractions. Reversing each saved submatrix and its labels gave identical local linkage groups, as did reversing the 22 inputs to family merging. The saved pair tables omit between-cluster distances. End-to-end permutation invariance of the entire 1,368-cluster result remains unverified. Seed reuse is extensive and is a separate independence issue below.

**WARNING W4 — Provenance and verifier coverage.** The H3 config reports a dirty checkout at `d7555ab`, with both named sources hash-matched. H2 starts there at six workers, then uses `1e79881` for clustering and eight workers for screening, control and reporting. Three screen invocations include a switch from individual to batched validation. The 23 local source snapshots match the command hashes. Four and then eight earlier checkpoint digests differ from final output as completed recruit JSONs were updated in place. Final control/report prerequisite hashes agree. The command history represents interrupted work, not an executable clean replay.

Only 587/3,476 checksummed outputs are tracked. The local source snapshots, batch tables, FASTA, many intermediate alignments and checkpoint files are ignored. `verify` checks hashes and basic consistency but only tests for the existence of batched tables, compares recruit counts and extracted sequences without replaying every field, and checks catalog IDs rather than all values. It does not recompute GA, E scaling, classes, pair statistics or merges. Preserve compact evidence and stage source versions with a digest-pinned archive before relying on a fresh checkout. The outputs do not preserve the final recruit BLAST matrices. The quoted fractions agree with catalog values and imply integral pair counts, but their original scores cannot be independently recounted here.

## Known-family evidence

**CRITICAL C1 continued — The liberal novelty label comes from the decision rule.** The specification in §§1, 5 and 6 requires Rfam-negative verification at per-model E < 0.01. `masking.py:mask_known` uses a viral subset and RNA-only Fremin library. `decompiler_pipeline.py:611–749` later applies the full libraries to extracted seeds and recruits, declaring a match only for Rfam GA or a library-adjusted hit. Multiplying by 4,336 or 10,006 makes positive calls harder and leaves more apparent negatives. With cluster-scaled E, the effective per-model cutoffs are about 2.31e−6 and 9.99e−7. A weak genuine homolog can escape. A raw hit alone also fails to prove homology. Keep screen failures and biological identities distinct.

| Provisional representative | Raw Rfam rows | Lowest batch E | Minimum scaled library E | GA rows |
|---|---:|---:|---:|---:|
| A107 | 4 | 0.0011 | 0.462062 | 0 |
| A118 | 3 | 0.0031 | 0.386215 | 0 |
| A238 | 4 | 0.00066 | 0.585639 | 0 |
| B040 | 2 | 0.0091 | 0.813167 | 0 |

A131 adds three Rfam rows to A107's component, with its own minimum library E 0.044869 against IRES_Bip. The merged row retains only A107 statistics. Ten of 12 provisional representatives have raw Fremin rows. Only A457 and A473 have zero raw rows in both batch libraries, and A473 overlaps a Stage 1 interval. Neither has supplied-pair support. The Fremin extension is separate from the explicit Rfam gate.

**INFO I5 — Batch arithmetic.** All 1,813 input records (231,408 nt) are accounted for. The full CM files have 4,336 and 10,006 model headers. The raw batch tables contain 43 Rfam, zero GA and 495 Fremin rows. All three end in `[ok]`. Recomputing `N × E_batch × cluster_bp / 231408` reproduces reported minima and hit counts across 22 clusters. The smallest cluster is 2,644 nt, so even the smallest factor is 49.54. A batch E ≥ 0.01 cannot pass the implemented adjusted cutoff by that arithmetic. This rules out a simple reporting-threshold hole for the **adjusted** screen. It does not certify filter equivalence, unrounded precision or a complete per-cluster raw screen.

**WARNING W5 — “Exact” and “raw” need qualification.** Saved individual searches give the following direct comparison. Each cell lists individual → batch raw counts, then the corresponding minimum library E. The adjusted calls agree in these eight comparisons, while the table precision and reporting space change the evidence available for the spec gate.

| Cluster | Rfam | Fremin |
|---|---|---|
| A107 | 17 → 4, 0.4336 → 0.4621 | 108 → 22, 0.4203 → 0.4168 |
| A118 | 15 → 3, 0.3859 → 0.3862 | 151 → 16, 0.2702 → 0.2674 |
| A131 | 14 → 3, 0.04336 → 0.04487 | 97 → 17, 0.3702 → 0.3710 |
| A144 | 21 → 5, 0.5203 → 0.5339 | 291 → 105, 0.0005303 → 0.0005257 |

The FMN control yields 44 distinct GA target labels, all RF00050. These are 14 seeds and 30 recruits from the same 30 tutorial records. It exercises standalone `validate`. It does not calibrate batch sensitivity or provide 44 independent controls.

### WARNING W6 — The modal model and strongest model are conflated

The `top_model` field chooses the most frequent model. The minimum is taken over all models. The log incorrectly assigns A238's minimum to RNAVirus_630. Below, each entry gives target key, strand relative to the batch sequence, bits and printed batch E. Counts are rows / distinct FASTA labels / distinct accessions. The named examples all use forward genomic input windows.

| Cluster and model | Counts | Target, bits / E |
|---|---|---|
| A238 RNAVirus_630 | 6 / 6 / 6 | h237+ 31.6/2e−5, h221+ 30.1/5.2e−5, h255+ 26.6/0.00045, h269+ 26.2/0.00057, h207+ 24.8/0.0014, h315+ 21.7/0.0096 |
| A238 DNAVirus_4811 | 1 / 1 / 1 | h114− 27.4/7.2e−6 |
| A107 DNAVirus_1781 | 5 / 3 / 2 | s7+ and h0+ 25.2/0.00043 each, h18+ 24.0/0.00091, s7− 23.4/0.0013, h0− 20.2/0.0092 |
| A107 L31-Firmicutes | 2 / 2 / 1 | s6− and h13− 23.6/0.0011 each |
| A118 RNAVirus_1056 | 3 / 3 / 3 | h21+ 24.7/0.0017, h22+ and h15+ 24.3/0.0021 each |
| A418 RNAVirus_912 | 2 / 2 / 1 | s2+ and h3+ 22.1/0.0012 each |
| C055 mir-186 | 3 / 3 / 2 | h7+ 30.8/5.3e−5, s15+ 23.5/0.0043, h14+ 22.7/0.0073 |

- A238 has 39 Fremin rows over 37 labels, 36 accessions and 27 models. Four of six RNAVirus_630 matches are 5′ truncated. Its best adjusted E is **0.040953**. The **0.014743** minimum comes from reverse DNAVirus_4811. A107's 22 Fremin rows span 14 models. Its reported minima 0.417 Fremin and 0.462 Rfam round correctly.
- A118's 16 Fremin rows span 10 models. RNAVirus_1056 has minimum adjusted E 0.488751, with ten hits in the earlier standalone search. RNAVirus_1441 supplies the batch minimum 0.267375. A418's apparent replication is one accession, adjusted E 0.138903. A424, A462 and A602 likewise have two Fremin rows each from one seed/recruit accession apiece.
- C055 has six raw Rfam rows and one adjusted hit, h7, E_lib 0.005439. Its seed s15 is the same accession, and h14 was filtered from NR98. No GA support. Treat `KNOWN_RFAM` as an exclusion flag, with mir-186 identity unresolved.

### WARNING W7 — Stage 1 mask overlaps re-enter the catalog

The strict parser retains 151 Rfam and 2,418 Fremin hits. The latter file contains 2,419 rows. One printed E of 0.01 is excluded, touching A003 (low consensus). No selected seed overlaps a strict Stage 1 hit. There is no post-recruit genomic exclusion in `recruit`. Extracted fragments can omit flanking parts of known matches. H3 uses an inclusive comparison at the same printed boundary. Preserve borderline rows explicitly.

I intersected every raw recruit with Stage 1 intervals on identical versioned accessions, using half-open BED coordinates and both strands. **Zero Rfam intersections** in the five or A131. Fremin overlaps occur in A238 (12 intersections on 11/342 raw, all retained in 339 NR98) and A424 (3 on 2/19, both retained). A107 (162 raw), A131 (146), A462 (14) and A602 (11) have none. Below are all overlaps among provisional representatives, including A473 outside the five. All models in this table are Fremin.

| Recruit | RefSeq | Recruit interval | Model and strand | Stage 1 interval | Shared nt | Stage 1 E |
|---|---|---|---|---|---:|---:|
| A238 h82 | NC_074304.1 | 2980–3124 | RNAVirus_917 + | 3095–3166 | 29 | 0.0062 |
| A238 h188 | NC_074042.1 | 2756–2902 | RNAVirus_885 + | 2667–2764 | 8 | 0.0077 |
| A238 h216 | NC_074115.1 | 2817–2960 | RNAVirus_885 + | 2725–2819 | 2 | 0.0013 |
| A238 h221 | NC_073941.1 | 2505–2624 | RNAVirus_630 + | 2487–2542 | 37 | 0.00056 |
| A238 h223 | NC_074490.1 | 3405–3543 | RNAVirus_63 - | 3368–3419 | 14 | 2.4e-17 |
| A238 h226 | NC_074577.1 | 3359–3483 | RNAVirus_15 - | 3446–3517 | 37 | 7e-05 |
| A238 h252 | NC_074364.1 | 3279–3418 | RNAVirus_1095 + | 3206–3298 | 19 | 0.0018 |
| A238 h264 | NC_074374.1 | 3321–3450 | RNAVirus_1095 + | 3233–3329 | 8 | 9.7e-05 |
| A238 h279 | NC_074041.1 | 2702–2823 | RNAVirus_885 + | 2612–2705 | 3 | 0.00034 |
| A238 h306 | NC_074373.1 | 3285–3409 | RNAVirus_1095 + | 3197–3293 | 8 | 0.00085 |
| A238 h306 | NC_074373.1 | 3285–3409 | RNAVirus_255 - | 3382–3453 | 27 | 0.00015 |
| A238 h338 | NC_074370.1 | 3301–3420 | RNAVirus_1095 + | 3227–3320 | 19 | 0.00013 |
| A424 h11 | NC_074339.1 | 4013–4158 | RNAVirus_679 - | 4153–4234 | 5 | 0.0026 |
| A424 h14 | NC_074347.1 | 4063–4232 | RNAVirus_903 + | 4210–4291 | 22 | 0.0097 |
| A424 h14 | NC_074347.1 | 4063–4232 | RNAVirus_978 + | 4170–4253 | 62 | 0.0074 |
| A473 h5 | NC_074588.1 | 4894–5026 | RNAVirus_542 - | 4823–4903 | 9 | 0.009 |

A238 h221 confirms a same-strand genomic RNAVirus_630 overlap. Among all these intersections, only A238 h226 hits endpoints of significant **supplied** pairs (167–220 and 170–215), on an opposite-strand mask. A424 h14 shares 62 nt with RNAVirus_978 but its significant pair endpoints lie outside. Edge overlaps justify review and sensitivity checks. They do not establish whole-family identity. A stage without genomic coverage cannot supply a negative by absence.

**INFO I6 — Family overlap.** No pair of the five intersects by even 1 nt, on raw recruits or NR98. A107 and A238 share 159 NR98 accessions, so independence cannot be inferred from disjoint coordinates. A107/A131 share 142 overlapping NR98 loci and form one component. Across all 21 representatives, only A107 and Fremin-flagged A144 intersect at NR98, on 117 accessions over 4–23 nt (maximum reciprocal fraction 16.1%). “21 non-overlapping families” should say “21 components at the declared 50% rule.”

## R-scape and alignment forensics

**INFO I7 — Counts reconcile when the tested structures are distinguished.** All 46 significant one-set pairs for the five also occur in the corresponding CaCoFold table with identical numeric fields. Ten are marked in the supplied structure. The other 36 are outside it. The counts below are supplied one-set / supplied two-set / CaCoFold. Expected counts and SD come from the one-set supplied-structure power files. The log's rounded depths, identities, BLAST percentages and pair counts agree.

| Family | Method | NR98 | Mean / max identity | BLAST <20 | Counts | Expected | Min E all | Min E supplied |
|---|---|---:|---|---:|---|---|---:|---:|
| A107 (+A131) | structure | 160 | 0.5630 / 0.9419 | 41.41% | 4 / 6 / 19 | 6.6 ± 0.9 | 2.10871e−14 | 2.10871e−14 |
| A238 | structure | 339 | 0.5228 / 0.9306 | 55.22% | 3 / 4 / 24 | 6.5 ± 0.9 | 7.89014e−28 | 5.72088e−6 |
| A424 | assisted | 19 | 0.4719 / 0.6917 | 27.49% | 1 / 4 / 1 | 2.1 ± 1.1 | 0.0148804 | 0.0148804 |
| A462 | assisted | 14 | 0.6341 / 0.8626 | 15.38% | 1 / 4 / 1 | 4.5 ± 1.8 | 0.035981 | 0.035981 |
| A602 | assisted | 11 | 0.4580 / 0.6667 | 27.27% | 1 / 1 / 1 | 0.4 ± 0.6 | 0.00167378 | 0.00167378 |

**WARNING W8 — A238's headline E belongs to an adjacent coding correlation.** Columns 225–226 have 0.6% reported canonical pairing and 336/338 complete rows at codon positions 1–2. Its best supplied pair is 173–209. A107 has 11 short and 7 low-canonical pairs, 11 in their union. A238 has 15 short and 17 low-canonical, 19 in their union. The CaCoFold power reports themselves flag 11/19 and 17/24 as possibly coding. My flags overlap and use different criteria. None of the ten supplied pairs triggers either flag. Treat all 30 flagged correlations as suspect for ordinary secondary pairing. CaCoFold uses the same signal, so its count provides no independent confirmation. A118 and A418 each have two off-structure hits and zero supplied hits. The five-family count uses the latter criterion consistently.

**WARNING W9 — Coding, gaps, reuse and power.** I cross-checked the versioned BED intervals with GFF3 product, strand and phase. All 543 NR98 rows across these five overlap one plus-strand, single-interval CDS with codon start 1 and phase 0. Each family has distinct taxids internally. Mean PID uses identities divided by the shorter ungapped length. No pair exceeds 98%. In-ORF fraction 1.0 means any overlap. A238 h296 extends 61 nt beyond its coat CDS. Some annotations are partial, so the codon positions below describe annotated frames.

| Family | Products among NR98 | Partial CDS annotations | Alignment columns / >50% gaps | NR98 rows reusing seed loci | Main concern |
|---|---|---:|---:|---:|---|
| A107 | 160 RdRp | 13 | 164 / 31 | 14 | Supplied pairs mostly 3–1 or 1–3, shared genomes and coding dependence |
| A238 | 336 polymerase/replicase, h222 hypothetical, h229 maturation, h296 coat | 31 | 258 / 115 | 14 | Supplied pairs overwhelmingly 3–3, heterogeneous annotations, partial mask overlaps |
| A424 | 16 RdRp, 3 maturation (h10, h12, h16) | 0 | 194 / 47 | 8 | 16/19 at 1–1, actual separations 22–45 nt, effective fraction 64.4%, power 0.42 |
| A462 | 14 RdRp | 0 | 133 / 2 | 8 | All 3–1, six substitutions, power 0.19 |
| A602 | 11 RdRp | 2 | 180 / 16 | 10 | All 1–2 across different codons, ten substitutions, power 0.36, one non-seed locus |

No annotated lysis overlap. The exceptional products warrant alignment review. Gaps and mixed frames alone cannot prove misalignment. No retained sequence triggered the production repeat/entropy filter or the H3 whole-fragment complexity flag. A relaxed exact three-copy repeat probe (unit 2–12 nt) finds 39, 71, 2, 3 and 2 rows respectively, with only 6–9 nt matches in this scan. No strong evidence for pervasive long tandem repeats. This is not an adapter or imperfect-repeat clearance.

**WARNING W10 — The one-set result remains exploratory.** Seed alignments inform the CMs that select and align these same genomes. Two-set testing further conditions on the inferred structure. One-set E accounts for the within-alignment search. It leaves selection across clusters, alignments and modes unresolved. As a diagnostic only, 0.05/22 ≈ 0.00227 on minimum supplied E would retain A107, A238 and A602 and exclude A424 and A462. This arithmetic does not account for adaptive recruitment or establish three discoveries.

### INFO I8 — Complete significant-pair ledger

The tables in `rscape/<id>/one/` agree with both power files on the significant entries. **Bold** marks a supplied pair. Every listed row is also in CaCoFold. Coordinates are one-based MSA columns, d is absolute column separation, S marks d ≤ 3, L marks reported canonical <50%, and G marks <80% complete rows (descriptive). Reported effective percentage and canonical percentage are R-scape fields. Raw % separately counts AU, UA, GC, CG, GU and UG among the n complete rows. All other complete pairs are noncanonical. Frame entries give left and right codon positions followed by the number of complete rows, with x outside CDS. Mapping counts preceding nongaps on each row before applying the annotated frame.

| Family | Columns | d | E | Substitutions | Power | nseff % | Canonical % | Raw % | n | Frames × count | Flags |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| A107 | 5–6 | 1 | 0.00982213 | 81 | 0.94 | 92.5 | 68.8 | 69.9 | 156 | 12×152 31×3 23×1 | S |
| A107 | 13–161 | 148 | 0.0170573 | 33 | 0.79 | 96.2 | 97.7 | 97.6 | 127 | 13×124 11×2 12×1 | G |
| A107 | 15–159 | 144 | 1.73196e-08 | 83 | 0.94 | 90.0 | 91.2 | 92.2 | 128 | 31×125 32×2 33×1 | — |
| A107 | 18–156 | 138 | 0.0230983 | 124 | 1.00 | 92.5 | 75.0 | 75.0 | 136 | 31×133 32×2 33×1 | — |
| A107 | 25–26 | 1 | 1.37125e-12 | 81 | 0.94 | 93.4 | 23.6 | 26.2 | 160 | 12×159 31×1 | SL |
| A107 | 30–143 | 113 | 0.0107499 | 116 | 1.00 | 93.8 | 65.3 | 64.7 | 139 | 33×137 31×2 | — |
| A107 | **45–98** | 53 | 0.000411223 | 72 | 0.92 | 94.1 | 85.4 | 87.3 | 158 | 31×156 33×1 21×1 | — |
| A107 | **51–92** | 41 | 1.9927e-13 | 84 | 0.94 | 92.9 | 90.1 | 88.5 | 157 | 31×154 32×2 21×1 | — |
| A107 | **54–88** | 34 | 8.74856e-07 | 72 | 0.92 | 93.3 | 89.2 | 91.1 | 158 | 31×156 32×1 21×1 | — |
| A107 | **55–87** | 32 | 2.10871e-14 | 96 | 0.97 | 91.6 | 84.8 | 85.4 | 158 | 13×156 11×1 33×1 | — |
| A107 | 92–93 | 1 | 0.0338 | 64 | 0.90 | 94.7 | 68.8 | 71.0 | 155 | 12×153 23×2 | S |
| A107 | 99–100 | 1 | 0.00371126 | 82 | 0.94 | 90.4 | 59.5 | 65.4 | 159 | 23×158 12×1 | S |
| A107 | 107–108 | 1 | 1.87878e-08 | 103 | 0.98 | 92.4 | 19.7 | 21.9 | 160 | 12×159 31×1 | SL |
| A107 | 113–114 | 1 | 1.12866e-06 | 45 | 0.85 | 90.2 | 8.7 | 6.9 | 160 | 12×159 31×1 | SL |
| A107 | 116–118 | 2 | 0.0107499 | 24 | 0.69 | 92.2 | 90.7 | 88.7 | 151 | 12×149 31×1 13×1 | S |
| A107 | 120–121 | 1 | 2.24874e-05 | 56 | 0.89 | 90.2 | 2.7 | 2.1 | 141 | 12×139 31×1 23×1 | SL |
| A107 | 123–124 | 1 | 8.74856e-07 | 64 | 0.90 | 90.7 | 3.7 | 3.5 | 142 | 12×140 31×1 23×1 | SL |
| A107 | 138–139 | 1 | 2.18281e-06 | 92 | 0.96 | 87.3 | 38.4 | 36.1 | 144 | 12×140 23×3 31×1 | SL |
| A107 | 147–148 | 1 | 0.0017133 | 99 | 0.97 | 90.5 | 29.3 | 30.5 | 141 | 12×137 23×3 31×1 | SL |
| A238 | 67–69 | 2 | 2.43006e-12 | 190 | 1.00 | 87.2 | 14.6 | 13.4 | 335 | 12×331 31×2 23×1 32×1 | SL |
| A238 | 71–73 | 2 | 3.47318e-10 | 71 | 0.92 | 86.9 | 3.0 | 2.4 | 334 | 12×331 32×1 23×1 31×1 | SL |
| A238 | 81–82 | 1 | 7.98135e-17 | 210 | 1.00 | 87.0 | 14.6 | 15.7 | 332 | 12×331 31×1 | SL |
| A238 | 82–102 | 20 | 0.0102254 | 218 | 1.00 | 85.9 | 52.1 | 54.7 | 331 | 22×331 | — |
| A238 | 84–91 | 7 | 7.23248e-05 | 122 | 1.00 | 83.9 | 32.4 | 27.8 | 334 | 12×331 23×2 31×1 | L |
| A238 | 101–102 | 1 | 2.41467e-06 | 226 | 1.00 | 83.0 | 38.7 | 37.9 | 335 | 12×333 23×2 | SL |
| A238 | 108–110 | 2 | 3.86524e-08 | 214 | 1.00 | 88.5 | 39.8 | 37.8 | 336 | 13×336 | SL |
| A238 | 126–127 | 1 | 2.18038e-06 | 28 | 0.74 | 88.8 | 0.4 | 0.3 | 331 | 12×330 xx×1 | SL |
| A238 | 150–151 | 1 | 5.65989e-08 | 191 | 1.00 | 87.6 | 8.3 | 8.0 | 336 | 12×334 23×1 xx×1 | SL |
| A238 | 153–154 | 1 | 0.00039191 | 95 | 0.97 | 85.5 | 6.5 | 5.7 | 336 | 12×334 23×1 xx×1 | SL |
| A238 | 156–160 | 4 | 1.14727e-13 | 213 | 1.00 | 80.7 | 13.9 | 16.4 | 336 | 12×334 23×1 xx×1 | L |
| A238 | 162–163 | 1 | 3.46805e-07 | 94 | 0.96 | 83.7 | 17.0 | 14.2 | 337 | 12×336 xx×1 | SL |
| A238 | **167–220** | 53 | 0.00161841 | 244 | 1.00 | 82.7 | 57.7 | 60.7 | 333 | 33×329 32×2 31×1 xx×1 | — |
| A238 | **170–215** | 45 | 8.23184e-05 | 228 | 1.00 | 81.9 | 66.7 | 71.4 | 332 | 33×324 32×6 31×1 xx×1 | — |
| A238 | **173–209** | 36 | 5.72088e-06 | 192 | 1.00 | 83.0 | 76.1 | 79.9 | 328 | 33×327 32×1 | — |
| A238 | 177–209 | 32 | 5.04258e-05 | 180 | 1.00 | 88.3 | 60.0 | 63.2 | 326 | 13×326 | — |
| A238 | 210–214 | 4 | 2.12366e-21 | 84 | 0.94 | 85.4 | 2.4 | 1.8 | 330 | 12×324 31×4 13×1 xx×1 | L |
| A238 | 214–215 | 1 | 3.5983e-06 | 164 | 1.00 | 83.7 | 65.1 | 70.3 | 330 | 23×324 12×4 31×1 xx×1 | S |
| A238 | 216–218 | 2 | 1.58628e-09 | 52 | 0.88 | 82.9 | 12.3 | 10.0 | 329 | 12×323 31×3 32×2 xx×1 | SL |
| A238 | 218–232 | 14 | 8.08105e-05 | 46 | 0.86 | 83.6 | 16.1 | 14.2 | 332 | 22×329 12×2 xx×1 | L |
| A238 | 225–226 | 1 | 7.89014e-28 | 69 | 0.91 | 85.1 | 0.6 | 0.3 | 338 | 12×336 23×1 xx×1 | SL |
| A238 | 231–232 | 1 | 1.72737e-07 | 60 | 0.90 | 89.3 | 51.9 | 52.2 | 337 | 12×336 xx×1 | S |
| A238 | 237–238 | 1 | 0.00875287 | 56 | 0.89 | 84.7 | 5.9 | 5.2 | 310 | 12×308 31×2 | SL |
| A238 | 252–253 | 1 | 1.30522e-05 | 163 | 1.00 | 90.6 | 39.9 | 41.7 | 295 | 12×293 31×2 | SL |
| A424 | **33–93** | 60 | 0.0148804 | 12 | 0.42 | 64.4 | 92.9 | 94.7 | 19 | 11×16 33×2 31×1 | — |
| A462 | **83–106** | 23 | 0.035981 | 6 | 0.19 | 91.7 | 93.9 | 92.9 | 14 | 31×14 | — |
| A602 | **93–106** | 13 | 0.00167378 | 10 | 0.36 | 91.8 | 100.0 | 100.0 | 11 | 12×11 | — |

## INFO I9 — Reproduction

Run from the repository root with the existing local environment and complete run bundle. The following commands do not invoke an experiment stage that writes results. The expected terminal line from the Python diagnostics is `replay complete`. The long output includes the pair ledger, all queried model hits, checks of per-cluster thresholds and sample counts.

<details>
<summary>Read-only verification commands and Python diagnostics</summary>

```bash
export PYTHONDONTWRITEBYTECODE=1 GIT_OPTIONAL_LOCKS=0
.venv/bin/python -B scripts/run_h2_discovery.py verify
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 .venv/bin/python -B -m pytest -s -p no:cacheprovider --collect-only -q --ignore=tests/test_discover_pipeline.py
.venv/bin/python -B - <<'PY'
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
import csv, hashlib, json, re, math
D=Path('experiments/20261226-h2-discover-candidates')
O=D/'outputs'
H=Path('experiments/20261226-h3-multirealm-profile')
def read(p): return json.loads(p.read_text())
def sha(p):
    with Path(p).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def tbl(p):
    return [x.split() for x in p.read_text().splitlines() if x.strip() and not x.startswith(('#','no significant pairs'))]
cat={x['id']:x for x in read(O/'candidate_catalog.json')}
five='A107 A238 A424 A462 A602'.split()
items={i:read(O/f'searches/{i}.json') for x in cat.values() for i in x['cluster_ids']}

# H3
import scripts.run_h3_profile as h
import virdec.discover.window_scanner as w
import pandas as pd, polars as pl, numpy as np
from scipy.stats import false_discovery_control
from dataclasses import asdict
import random
c=read(H/'config.json')
met=read(H/'metrics.json')
for k,v in {**c['source_sha256'],**{d['path']:d['sha256'] for d in c['inputs'].values()},**{H/'outputs'/k:v for k,v in met['output_sha256'].items()}}.items(): assert sha(k)==v
panel=w.sample_panel(Path(h.INPUTS['index']))
assert [asdict(g) for g in panel]==c['panel']
seq=w.read_panel_fasta(Path(h.INPUTS['fasta']),panel)
bed=w.read_cds_bed(Path(h.INPUTS['cds']),seq)
a=pd.DataFrame(pl.read_parquet(H/'outputs/h3_window_features.parquet').to_dicts())
wins=[x for acc in seq for x in w.sample_windows(w.grid_windows(acc,seq[acc],bed[acc]))]
winmap={(x.accession,x.start):x for x in wins}
assert len(a)==len(winmap)==len(wins)
hits={k:w.parse_cmsearch(t.splitlines()) for k,t in met['annotation']['cm_tblout'].items()}
for r in a.itertuples():
    x=winmap[r.accession,r.start]
    assert x.end==r.end and x.region_type==r.region_type and x.cds_overlap_bp==r.cds_overlap_bp and x.idx==r.idx and r.is_primary==(r.idx%2==0)
    rng=random.Random(w.derive_sequence_seed(f'{x.accession}:{x.start}:dinuc',x.sequence,c['seed']))
    y=w.dinucleotide_shuffle(x.sequence,rng)
    assert Counter(zip(x.sequence,x.sequence[1:]))==Counter(zip(y,y[1:]))
    for pref,s in [('',x.sequence),('shuf_',y)]:
        for k,v in w.composition(s).items(): assert math.isclose(getattr(r,pref+k),v)
    for k,rows in hits.items():
        st={t.strand for t in rows if t.accession==r.accession and t.start<r.end and t.end>r.start}
        assert bool(st)==getattr(r,'is_known_'+k) and ('+' in st)==getattr(r,'is_known_'+k+'_forward')
p=a[a.is_primary]
print(len(a),len(p),p.taxid.nunique(),p.viral_family.nunique(),p.groupby('group').accession.nunique(),p.groupby('realm').accession.nunique())
print((p.end-p.start).var(),(p.end-p.start).unique(),p.sort_values('start').groupby('accession').start.diff().min(),p.groupby('accession').size().max(),len(p[~p.is_low_complexity & ~p.shuf_is_low_complexity]))
print('boundary',p.query('0<cds_overlap_bp<120').region_type.value_counts())
print('reverse',sum((p.is_known_rfam|p.is_known_fremin)&~(p.is_known_rfam_forward|p.is_known_fremin_forward)))
def bh(ps,qs):
    mask=np.isfinite(ps)
    assert np.allclose(false_discovery_control(np.where(mask,ps,1))[mask],np.array(qs)[mask],atol=1e-13)
    print('BH',len(ps),sum(mask),sum(np.array(qs)<.05))
for name,fn in [('realm_summary',h.realm_summary),('utr_vs_orf',h.region_summary),('coupling',h.coupling_summary),('known_vs_bg',lambda p:h.known_summary(p,c['cv_family_folds']))]:
    t=fn(p)
    pd.testing.assert_frame_equal(t,pd.read_csv(H/f'outputs/h3_{name}.csv'),check_dtype=False,atol=1e-12,rtol=1e-10)
    if name=='realm_summary':
        bh(t.p_value,t.q_bh)
        print(t[t.metric.isin(['mfe_zscore','tree_repair_bits_per_node'])][['group','metric','n_windows','n_accessions','accession_mean_real_minus_shuffle','q_bh']].to_string(index=False))
    if name=='utr_vs_orf':
        bh([*t.p_value,*t.paired_wilcoxon_p],[*t.q_bh,*t.paired_wilcoxon_q_bh])
        print(t.groupby('group').n_paired_accessions.min(),t.q_bh.min(),t.paired_wilcoxon_q_bh.lt(.05).sum())
    if name=='coupling':
        bh(t.p_value,t.q_bh)
        print(t[t.metric=='tree_repair_bits_per_node'].partial_spearman_rho)
        pd.testing.assert_frame_equal(t,pd.DataFrame(met['table_4_coupling']),atol=1e-12)
    if name=='known_vs_bg':
        z=t[t.method=='covariates_mfe_grammar_cv']
        bh([*z.delta_auroc_p_value,*z.delta_auprc_p_value],[*z.delta_auroc_q_bh,*z.delta_auprc_q_bh])
        print(t[t.method.str.startswith('covariates_mfe')].to_string(index=False))

# H2 provenance, catalog and order

import subprocess
from virdec.discover.decompiler_pipeline import family_catalog
from virdec.discover.masking import hits
for key in ['mask','scan','cluster','screen']:
    assert read(D/'metrics.json')[key]==read(O/f'{key}.json')
checks=read(O/'checksums.json')
tracked=set(subprocess.check_output(['git','ls-files','--',str(O)],text=True).splitlines())
print('Tracked',sum(str(O/k) in tracked for k in checks),len(checks))
for stage,block in zip(['mask','scan','cluster','screen','screen-1','screen-2','control','report'],(D/'command.txt').read_text().split('# HEAD ')[1:],strict=True):
    loc=D/'source'/stage
    cfg=read(loc/'config.json') if (loc/'config.json').exists() else read(D/'config.json')
    assert cfg['commit']==block.splitlines()[0]
    assert all(cfg[k]==v for k,v in read(D/'config.json').items() if k not in ['cpu','commit'])
    for l in block.splitlines()[1:-1]:
        _,v,p=l.split()
        assert sha(loc/Path(p).name)==v
    if (loc/'prerequisites.json').exists():
        prev=read(loc/'prerequisites.json')
        change=[k for k,v in prev.items() if checks.get(k)!=v]
        print(stage,len(prev),len(change),change[:4])
for p in [Path('data/cache/Rfam15.2_all.cm'),Path('data/raw/fremin2023/fremin2023_all.cm')]:
    with p.open('rb') as f: print(p,sha(p),sum(l.startswith(b'INFERNAL1/') for l in f))
for src in ('rfam','rfam_ga','fremin'):
    assert (O/f'searches/all_recruited.{src}.tbl').read_text().strip().endswith('# [ok]')
t=tbl(O/'tool_check/searches/FMN_control.rfam_ga.tbl')
print(len(t),len(set(a[0] for a in t)),Counter(a[3] for a in t),[(k,len(v)) for k,v in read(O/'tool_check/control.json').items() if isinstance(v,list)])
print('FMN source',sha(read(O/'tool_check/control.json')['source']))
print('catalog',family_catalog(list(items.values()),.5)==list(cat.values()),family_catalog(list(reversed(items.values())),.5)==list(cat.values()))
for i,x in items.items():
    t=sorted(hits((O/f'searches/{i}.tbl').read_text().splitlines(),.0001),key=lambda r:(r['evalue'],-r['bits'],r['target'],r['start'],r['strand']))
    assert all(all(a[k]==b[k] for k in a) for a,b in zip(t,x['recruits'],strict=True))
    for mode in ['one','two']:
        p=O/f'rscape/{i}/{mode}'
        assert sum(a[0]=='*' for a in tbl(p/'rscape.power'))==x['rscape_'+mode+'set_cov_pairs']
        if mode=='one':
            assert len(tbl(p/'rscape.cov'))==x['rscape_oneset_all_pairs']
            assert sum(a[0]=='*' for a in tbl(p/'rscape.cacofold.power'))==x['rscape_cacofold_cov_pairs']
            assert min((float(a[-7]) for a in tbl(p/'rscape.cov')),default=None)==x['rscape_oneset_min_evalue']
    assert x['classification']==('KNOWN_RFAM' if x['rfam_ga_hits']+x['rfam_elib_hits'] else 'KNOWN_FREMIN2023' if x['fremin_elib_hits'] else 'NOVEL_CANDIDATE')
    if x['classification']=='NOVEL_CANDIDATE':
        print(i,x['rscape_oneset_cov_pairs'],x['rscape_oneset_all_pairs'],min((float(a[-7]) for a in tbl(O/f'rscape/{i}/one/rscape.cov') if a[0]=='*'),default=None))
for p in sorted((O/'searches').glob('A*.*.tbl')):
    i,src,_=p.name.split('.')
    t=tbl(p); z=[a for a in tbl(O/f'searches/all_recruited.{src}.tbl') if a[0].startswith(i+'::')]
    n=4336 if src=='rfam' else 10006
    print(i,src,len(t),len(z),min(float(a[15]) for a in t)*n,items[i][src+'_min_elib'],sum(float(a[15])*n <.01 for a in t),items[i][src+'_elib_hits'],Counter(a[2] for a in t).most_common(2))
    print('missing strong',[(a[2],a[15]) for a in t if float(a[15])*n <.01 and not any(a[0]==b[0].split('::')[-1] and a[2:10]==b[2:10] for b in z)])
print('top',read(D/'metrics.json')['full_screens'])
for i in five:
    x=items[i]
    print(i,[(r['key'],r['target']) for r in x['recruits'] if not r['in_orf']])
print('source snapshot path count',len(list((D/'source').rglob('*.py'))))

from virdec.discover.decompiler_pipeline import clades,locus_key
import numpy as np, gzip
selected=read(O/'selected.json')
pmap=defaultdict(list)
for code in 'ABC':
    with gzip.open(O/f'{code}_pairs.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'): pmap[r['cluster']].append(r)
assert len(pmap)==len(selected)
for x in selected:
    rows=x['members']; n=len(rows); p=pmap[x['id']]
    assert len(p)==n*(n-1)//2 and rows==sorted(rows,key=locus_key)
    assert len({r['target'] for r in rows})==n
    assert math.isclose(sum(float(r['structure']) for r in p)/len(p),x['grammar_cohesion_score'],rel_tol=1e-6)
    assert math.isclose(x['score'],-n*x['mean_mfe_zscore']*x['grammar_cohesion_score'])
    assert np.isclose(x['seed_blastn_lt20_pair_fraction'],sum(float(r['blastn'])<20 for r in p)/len(p))
    mat=np.eye(n,dtype=np.float32)
    for r in p:
        a,b=int(r['seed_a'][1:]),int(r['seed_b'][1:])
        mat[a,b]=mat[b,a]=float(r['assisted' if x['method']=='assisted' else 'structure'])
    def groups(mat,rows):
        cut,sets=clades(mat,rows,2,.1)
        return cut,[[locus_key(rows[k]) for k in s] for s in sets]
    assert groups(mat,rows)==groups(mat[::-1,::-1],rows[::-1])
print('seed checks',len(pmap),sum(map(len,pmap.values())))
print('catalog',Counter(x['classification'] for x in cat.values()))
print('n',Counter(x['cohort'] for x in items.values()))
for s in ['rfam','fremin']:
    print(s,[(a[0],a[2],a[15]) for a in tbl(O/f'{s}.tbl') if float(a[15])>=.01])
for row in csv.DictReader((O/'candidate_catalog.tsv').open(),delimiter='\t'):
    x=cat[row['id']]
    for k,v in row.items():
        exp=x[k]
        assert v==(','.join(exp) if type(exp)==list else '' if exp is None else str(exp)),(k,v,exp)
print('tsv ok')
# Batched tables and sequence provenance
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.Seq import reverse_complement
def fasta(p):
    with p.open() as f: return {k.split()[0]:v.upper().replace('U','T') for k,v in SimpleFastaParser(f)}
gen=fasta(Path('data/raw/refseq_viral/tier1_genomes.fna'))
fa=fasta(O/'searches/all_recruited.fa')
expect={}
for i,x in items.items():
    for k,r in [(f's{n}',r) for n,r in enumerate(x['members'])]+[(r['key'],r) for r in x['recruits']]:
        s=gen[r['target']][r['start']:r['end']]
        assert (s if r.get('strand','+')=='+' else reverse_complement(s))==r['seq'].replace('U','T')
        expect[i+'::'+k]=r['seq'].replace('U','T')
assert expect==fa
bp=Counter()
for k,v in fa.items(): bp[k.split('::')[0]]+=len(v)
total=sum(bp.values())
print(len(fa),total,min(bp.values()),min(bp.values())*4336/total)
for src,n in [('rfam',4336),('fremin',10006),('rfam_ga',0)]:
    t=tbl(O/f'searches/all_recruited.{src}.tbl')
    print(src,len(t))
    for i,x in items.items():
        z=[a for a in t if a[0].startswith(i+'::')]
        if not n:
            assert len(z)==x['rfam_ga_hits']
            continue
        v=[float(a[15])*bp[i]/total*n for a in z]
        assert len(z)==x[src+'_raw_e001_hits'] and sum(e<.01 for e in v)==x[src+'_elib_hits']
        if z:
            assert math.isclose(min(v),x[src+'_min_elib'])
            if x['classification']=='NOVEL_CANDIDATE' or i=='C055':
                print(i,bp[i],len(z),len(set(a[0] for a in z)),len(set(a[2] for a in z)),min(v)/n, min(v),z[v.index(min(v))][2], Counter(a[2] for a in z).most_common(2))
        if i in ['A238','A107','A118','A418','C055','A131']:
            for mod in sorted({a[2] for a in z}):
                rows=[a for a in z if a[2]==mod]
                print(' ',mod,' '.join(f'{a[0].split("::")[1]}{a[9]} {a[14]}/{a[15]}' for a in rows))

# Interval intersections
def overlap(a,b):
    if a['target']!=b['target']: return 0
    return max(0,min(a['end'],b['end'])-max(a['start'],b['start']))
def nr(i): return [r for r in items[i]['recruits'] if r['key'] in items[i]['nr98']]
mask=defaultdict(list)
for src in ['rfam','fremin']:
    for f in tbl(O/(src+'.tbl')):
        a,b=sorted(map(int,f[7:9]))
        mask[f[0]].append(dict(target=f[0],start=a-1,end=b,strand=f[9],model=f[2],E=float(f[15]),src=src))
print('seed mask',sum(overlap(r,m)>0 for x in read(O/'selected.json') for r in x['members'] for m in mask[r['target']]))
for i in items:
    pairs=[(r,m,overlap(r,m)) for r in items[i]['recruits'] for m in mask[r['target']] if overlap(r,m)]
    if pairs or i in five+['A131']:
        print(i,len(items[i]['recruits']),len(nr(i)),Counter(r['strand'] for r in nr(i)),len(pairs),len(set(r['key'] for r,m,d in pairs)),sum(r['key'] in items[i]['nr98'] for r,m,d in pairs), Counter((m['src'],m['model'],r['strand']==m['strand']) for r,m,d in pairs).most_common(5))
        if i in five+['A131']:
            for r,m,d in pairs: print(r['key'],r['strand'],r['start'],r['end'],m,d)
for i,j in combinations(items,2):
    if i not in five and j not in five: continue
    for raw in [True,False]:
        a,b=[items[k]['recruits'] if raw else nr(k) for k in (i,j)]
        shared=set(x['target'] for x in a)&set(y['target'] for y in b)
        z=[(overlap(x,y),overlap(x,y)/max(x['end']-x['start'],y['end']-y['start'])) for x in a for y in b if overlap(x,y)]
        if z or (i in five and j in five and not raw): print(i,j,'raw' if raw else 'nr',len(shared),len(z),max(z,default=None),max([v for d,v in z],default=None))

# Pair and CDS diagnostics
from virdec.discover.masking import low_complexity
from virdec.discover.window_scanner import composition
bed=defaultdict(list)
for l in open('data/raw/refseq_viral/tier1_cds.bed'):
    if not l.startswith('#'):
        acc,s,e,*b=l.rstrip().split('\t')
        bed[acc].append((int(s),int(e),*b))
gff={}
for l in open('data/raw/refseq_viral/tier1_cds.gff3'):
    if not l.startswith('#'):
        a,_,_,s,e,_,strand,phase,attrs=l.rstrip().split('\t')
        gff[a,int(s)-1,int(e),strand]=phase,dict(f.split('=',1) for f in attrs.split(';') if '=' in f).get('product')
def sto(p):
    d=defaultdict(str)
    for t in tbl(p):
        if t[0]!='//': d[t[0]]+=t[1].upper().replace('.','-').replace('T','U')
    return d
for i in five:
    x=items[i]
    root=O/f'rscape/{i}/one'
    msa=sto(O/f'alignments/{i}.sto')
    assert msa==sto(root/'rscape.cacofold.sto')
    assert list(msa)==x['nr98']
    cds={};pos={};partial=lc=alt=tand=0;prod=Counter();outs=[]
    for r in nr(i):
        key=r['key'];s=msa[key]
        assert s.replace('-','')==r['seq'].replace('T','U') and r['strand']=='+'
        a,= [b for b in bed[r['target']] if b[0]<r['end'] and b[1]>r['start']]
        assert a[4:6]==('+','1') and a[7]=='false'
        assert gff[r['target'],a[0],a[1],'+']==('0',a[-1])
        partial+=a[8]=='true';prod[a[-1]]+=1
        if a[-1]!='RNA-directed RNA polymerase':outs.append((key,r['target'],a[-1]))
        cds[key]=a
        pos[key]={j:r['start']+n for n,j in enumerate(k for k,b in enumerate(s,1) if b in 'ACGU')}
        lc+=any(low_complexity(r['seq']))
        alt+=composition(r['seq'].replace('T','U'))['is_low_complexity']
        tand+=bool(re.search(r'(.{2,12})\1{2,}',r['seq']))
    gaps=[col.count('-')/len(msa) for col in zip(*msa.values())]
    print(i,len(msa),len(gaps),sum(v>.5 for v in gaps),partial,lc,alt,tand,prod,outs)
    print('partial locus',sum(not(a[0]<=min(pos[k].values()) and a[1]>max(pos[k].values())) for k,a in cds.items()))
    rows=tbl(root/'rscape.cov')
    assert [a[1:] for a in tbl(root/'rscape.cacofold.cov')]==rows
    assert all(a[0]=='*' for a in tbl(root/'rscape.cacofold.cov'))
    for suff in ['power','cacofold.power']:
        assert [a[1:] for a in tbl(root/('rscape.'+suff)) if a[0]=='*']==[a[-10:-8]+a[-5:] for a in rows if a[0]=='*' or suff!='power']
    counts=Counter();touched=[]
    for row in rows:
        j,k,score,E,p,sub,powr,eff,pct,can=row[-10:]
        j,k=int(j),int(k)
        given=row[0]=='*'
        f=Counter();c=Counter();dist=Counter()
        for r in nr(i):
            name=r['key'];q=pos[name];a=cds[name]
            for m in mask[r['target']]:
                if any(l in q and m['start']<=q[l]<m['end'] for l in [j,k]):
                    touched.append((name,j,k,given,m['model']))
            if j not in q or k not in q:continue
            c[msa[name][j-1]+msa[name][k-1]]+=1
            dist[q[k]-q[j]]+=1
            f[''.join(str(1+(q[l]-a[0])%3) if a[0]<=q[l]<a[1] else 'x' for l in [j,k])]+=1
        n=sum(c.values());raw=sum(c[v] for v in 'AU UA GC CG GU UG'.split())
        flags=('S' if k-j<=3 else '')+('L' if float(can)<50 else '')+('G' if n<.8*len(msa) else '')
        counts['S']+='S' in flags;counts['L']+='L' in flags;counts['either']+=bool(set(flags)&set('SL'))
        print('| '+' | '.join(map(str,[i,('**'+str(j)+'–'+str(k)+'**' if given else f'{j}–{k}'),k-j,E,sub,powr,pct[1:-2],can,f'{100*raw/n:.1f}',n,' '.join(f'{a}×{b}' for a,b in f.most_common()),flags or '—']))+' |')
        if given:print('given',j,k,c,dist.most_common(3),min(dist),max(dist))
    print(counts,'touched',len(touched),[v for v in touched if v[3]],Counter(v[0] for v in touched))

# Alignment identity and hit deduplication
import numpy as np
import gzip
with gzip.open('data/manifests/refseq_tier1_index.tsv.gz','rt') as f: index={r['accession']:r for r in csv.DictReader(f,delimiter='\t')}
for i in five+['A131']:
    x=items[i]
    msa=sto(O/f'alignments/{i}.sto')
    arr=np.array([list(s) for s in msa.values()])
    b=arr!='-'
    lens=b.sum(1)
    same=sum((arr==base).astype(int)@(arr==base).astype(int).T for base in 'ACGU')
    inds=np.triu_indices(len(arr),k=1)
    v=(same/np.minimum.outer(lens,lens))[inds]
    assert abs(v.mean()-x['avg_pid'])<1e-10
    print(i,v.mean(),v.max(),len(set(index[r['target']]['taxid'] for r in nr(i))),Counter(index[r['target']]['tax_class'] for r in nr(i)))
    print('repeats',Counter((len(match[1]),len(match[0])) for r in nr(i) for match in re.finditer(r'(.{2,12})\1{2,}',r['seq'])))
    for r in nr(i):
        c,=[a for a in bed[r['target']] if a[0]<r['end'] and a[1]>r['start']]
        if c[0]>r['start'] or c[1]<r['end']:print(i,r['key'],r['target'],r['start'],r['end'],c)
for i,mod in [('A107','L31-Firmicutes'),('A107','DNAVirus_1781'),('A238','RNAVirus_630'),('A118','RNAVirus_1056'),('A418','RNAVirus_912'),('C055','mir-186'),('A424','DNAVirus_5691'),('A462','RNAVirus_824'),('A602','RNAVirus_710')]:
    x=items[i]
    rows=[r for src in ('rfam','fremin') for r in tbl(O/f'searches/all_recruited.{src}.tbl') if r[0].startswith(i+'::') and r[2]==mod]
    d={f's{j}':r for j,r in enumerate(x['members'])}|{r['key']:r for r in x['recruits']}
    print(i,mod,[(a[0],d[a[0].split('::')[1]]['target'],a[0].split('::')[1] in x['nr98']) for a in rows])
print('hash',sha('data/raw/refseq_viral/tier1_cds.gff3'))
for i in ['A107','A238','A424','A462','A602','A131']:
    print(i,[(j,len({r['target'] for r in items[i]['recruits']} & {r['target'] for r in items[j]['recruits']}),sum(overlap(a,b)>0 for a in items[i]['recruits'] for b in items[j]['recruits'])) for j in five if i!=j])
print('assisted no Rfam',[(i,x['rfam_raw_e001_hits'],x['fremin_raw_e001_hits']) for i,x in cat.items() if x['classification']=='NOVEL_CANDIDATE'])

from virdec.discover.masking import inputs
groups,genomes,_=inputs()
print('Panel reuse',Counter(groups.get(r['accession']) for r in read(H/'config.json')['panel']))
for i in five:
    x=items[i]
    print(i, 'seed overlaps', sum(any(overlap(r,m) for m in x['members']) for r in nr(i)))
for i,j in combinations(cat,2):
    z=[overlap(x,y) for x in nr(i) for y in nr(j) if overlap(x,y)]
    if z: print(i,j,len(z),min(z),max(z))
print('cohorts',Counter(groups.values()),sum(len(genomes[k]) for k in groups))
print('seed mask strict',sum(m['E']<.01 and overlap(r,m)>0 for x in selected for r in x['members'] for m in mask[r['target']]))
print('replay complete')
PY
```

</details>

## Gate remedy and Phase 4 recommendations

1. **CRITICAL C1** — Issue a separately versioned catalog. Record the specified per-model Rfam decision independently of the library-adjusted and GA decisions. Fix and document the search space across comparisons. Preserve every raw failure and uncertain boundary, attribute minima to the actual model and strand, and roll evidence up across merged components. Verify recruit coordinates against the masks and record uncovered accessions. Resolve A107, A118, A238 and B040 as screen failures or unresolved under the written rule. Do not silently redefine the gate after seeing the results. Supply the missing grammar-rule evidence and have an independent check reconstruct the new catalog before advancing.
2. **WARNING W1–W7** — Append corrections to the log without changing the immutable runs. Replace the selection and non-overlap language, correct both A238 minima, and preserve the raw tables and exact source history. Report sensitivity to masked overlaps and duplicated seed/recruit evidence. Adjudicate Rfam, Fremin and annotated CDS/motif matches separately, including the specified BLAST comparisons.
3. **WARNING W8–W10** — Before Phase 4 tests, freeze the candidate universe, primary score, family definition, minimum power, rejection rules and multiplicity families. Use independently sourced and aligned evidence with near-duplicates removed. Report supplied-pair and off-structure results separately, with power, sensitivity to seed reuse and ambiguous CDS annotations, and an alignment-level null such as SISSIz. Keep weak or underpowered results inconclusive.
4. **WARNING W10** — Apply both required shuffle controls with at least 100 replicates, auditing dinucleotide preservation and, for coding loci, amino acids, codon usage and CpG/UpA. Under the plus-one empirical convention, 100 draws give a floor of 1/101 ≈ 0.009901. At BH q < 0.01 across 179,414 folded windows, a rank-one result would require p < 5.58e−8. Predefine a statistically valid resolution and testing plan before interpreting any null result. Include the full selection process, repeat and adapter checks, independent R-scape review, and the 2023–2026 PubMed/bioRxiv audit. Preserve rejected candidates and reasons.

The blocker is missing evidence for the Phase 3 exclusion criterion. The Phase 4 nulls and literature review are pending by design. H3 can stand as an exploratory association analysis with the wording corrections above.

**PHASE 3 GATE VERDICT: FAIL (CRITICAL BLOCKERS)**
