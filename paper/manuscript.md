# Input order distorts viral RNA family retrieval by grammar induction

*VirDec (Viral Genome Decompiler) · An alignment-free benchmark, a fixed-length structural profile and a retrospective discovery audit*

## Abstract

Can a grammar learned from unaligned RNA sequences distinguish distant relatives or identify previously undescribed RNA families? We evaluated this question in a locked Rfam benchmark, a paired analysis of RefSeq windows and an audited genomic screen. Online Sequitur learned from records grouped by family. This ordering raised family-balanced mean average precision below 55% identity from 0.3859 to 0.5000, reversing the ranking against both a flat feature ensemble (0.3990) and BLASTn (0.4600). **We retract the original superiority claim.** Content-based ordering restored permutation invariance for fixed folds. The corrected comparison is strictly exploratory because the holdout had already been examined.

Across 250 accessions, *Leviviricetes* showed the largest observed differences between 120-nt windows and dinucleotide shuffles in both folding stability and tree compression. Adding grammar scores to composition and folding features yielded no detectable improvement in annotation retrieval. In the discovery screen, both grammar filters retained all 50,906 windows that survived thermodynamic screening. **Zero of the three required novel families were confirmed. None of the five frozen components cleared all gates (0/5).** A107 retained covariation under projection of the original structure, but failed strict Rfam exclusion. Changed gap masks, unstable repeat calls, incomplete prior-art coverage and lack of independent replication leave it a blocked exploratory observation. The clearest methodological result is that a family-disjoint split can still leak labels through the order of records within each partition.

## 1. Introduction

An RNA family can preserve a fold while substitutions obscure nucleotide similarity. This creates two distinct problems for comparative analysis. A search must first bring related sequences together. A subsequent test must determine whether evolutionary changes support particular base pairs. Covariance models encode sequence and structural information learned from curated alignments [@rfam; @infernal]. R-scape evaluates covariation relative to phylogenetic expectation on a supplied alignment [@rscape]. Both depend on what enters the alignment.

The size of the search space matters even before validation. Fremin and colleagues reported a catalog of candidate viral and phage RNAs outside Rfam [@fremin]. Their use of sequence similarity to identify potential relatives motivates a measurable question. How many known pairs fall below the initial bit-score criterion, and can structural representations rank them ahead of unrelated sequences?

Alignment-free graph comparison, compression of RNA secondary structure and extraction of shared rules across RNA trees all have precedents [@graphclust; @rnacompress; @zhao]. The appeal of a grammar is that a rule can name a repeated arrangement of smaller units. Its cost includes describing the rule itself. On raw DNA, Cherniavsky and Ladner found that the cost often exceeded the savings [@dnasequitur]. A coarser alphabet can increase repetition while discarding distinctions that matter for homology. Compression, retrieval and evolutionary support therefore require separate tests.

We asked whether VirDec surpassed sequence and flat structural comparators in the identity twilight zone (H1), whether compression carried information beyond folding stability at fixed length (H3), and whether a screen identified at least three independent novel structured RNA families (H2). We report the observational analysis before discovery because it addresses the interpretation of the scores used in the screen. Independent audits changed the interpretation of both the benchmark and the candidate catalog.

## 2. Methods

### 2.1. Data and study design

We pinned Rfam 15.2, RefSeq Viral release 238 and the 10,006 covariance models of Fremin and colleagues [@fremin]. The [resource decision](../docs/decisions/0001-prior-art-and-novelty-bar.md) and [dataset manifests](../data/manifests/) specify the snapshots. The benchmark required at least four seed records and a consensus pair. We grouped 150 families into 32 connected components before splitting by clan and viral lineage. After redundancy reduction and capping, development comprised 1,337 records from 86 families and evaluation comprised 745 records from 64 families. The [partition audit](../docs/audits/phase2_benchmark_skeptic_audit.md) found no shared clan or viral family and no qualifying cross-split BLASTn or covariance-model hits under the recorded thresholds.

We froze composite weights, endpoints and clustering cuts after development [ADR-0002](../docs/decisions/0002-h1-preregistration.md). We retained the original run and analyzed the ordering defect separately [ADR-0003](../docs/decisions/0003-h1-c1-retraction-and-remediation.md). The discovery protocol was frozen **after** catalog inspection and **before** Phase 4 testing [ADR-0004](../docs/decisions/0004-phase3-killcheck1-and-phase4-prereg.md), [ADR-0005](../docs/decisions/0005-phase4-operational-clarifications.md). Retrospective corrections and exclusions are identified below [ADR-0006](../docs/decisions/0006-phase4-remediation-and-paper-scope.md).

### 2.2. Representation and benchmark endpoints

We compared online Sequitur, offline Re-Pair, edit variants and tree grammars [@sequitur; @repairDCC; @repair; @treerepair]. Inputs included nucleotides, paired-state and sequence-context tokens, abstract shapes [@shapes] and ordered trees derived from predicted folds. Recurrent rules provided features for comparison across records. The minimum description length (MDL) criterion charges for the dictionary and its use. TreeRePair savings per node increase as the representation becomes more compressible. Neither a compressed tree nor a token labeled `covar` measures evolutionary covariation.

VirDec-Full combined standardized similarities from raw Sequitur, paired and context channels, and VirDec-Struct with weights 0.30, 0.20, 0.20 and 0.30. VirDec-Struct combined tree edits, string edits and Re-Pair over structural tokens. Flat comparators included k-mers, a hashed neighborhood graph kernel, shape frequencies and normalized compression distance [@ncd]. Flat-Full-Combined used sequence k-mers, sequence–structure graph features and structural k-mers. Both structural ensembles retained some nucleotide information. The neighborhood subgraph pairwise distance kernel (NSPDK) approximates a feature representation from GraphClust [@graphclust]. We did not evaluate the complete GraphClust pipeline. Shared dictionaries, document frequencies and normalization used the evaluation cohort, making retrieval transductive.

We defined positive pairs by Rfam membership and identity by the seed alignment. Same-clan pairs from different families were excluded from negatives. We pooled ranked pairs at tied score thresholds for average precision below 55% identity (AP55), below 45% (AP45) and below BLASTn bit score 20. The last restriction applied only to positives and retained 263,799 negatives. Only 1,547 of its 2,001 evaluation positives also met the twilight criterion. The conditional task disadvantages BLASTn by construction and approximates one criterion in the Fremin study.

For MAP55 we averaged query average precision within family, then weighted the 20 eligible families equally. We used 1,000 family bootstrap replicates for 95% intervals conditional on fitted scores, with approximate binning for densely distributed scores. Paired two-sided Wilcoxon tests compared family means. A sensitivity analysis first averaged differences within split components. Benjamini–Hochberg (BH) adjustment covered 11 contrasts within each metric. We assessed average-linkage clustering by adjusted Rand index (ARI) over the entire evaluation split at development cuts. A separate task distinguished real records from dinucleotide shuffles using the minimum free energy (MFE) z-score and compression measures.

### 2.3. Paired windows and known annotations

We sampled 50 RefSeq accessions per stratum, including segments. The five strata spanned four realms, with 200 *Riboviria*, 35 *Floreoviria*, 12 *Varidnaviria* and 3 *Duplodnaviria*. Each primary window was 120 nt long. We analyzed 4,609 non-overlapping primary windows from 9,149 real–shuffle pairs. Sampling favored untranslated or intergenic regions and capped the contribution at 20 primary windows per accession. Region labels permitted some mixed coding and noncoding sequence.

Dinucleotide matching controls a compositional determinant of folding energy [@workman]. Each real window and its paired shuffle shared an independent set of calibration shuffles. We standardized MFE by subtracting the calibration mean and dividing by its standard deviation. For the paired endpoint, we excluded a pair if either member had low complexity and averaged real-minus-shuffle differences within accession. We tested accession means by Wilcoxon signed ranks with BH adjustment across 40 tests. For region contrasts, we compared untranslated region (UTR) or intergenic means with open reading frame (ORF) means within matched accessions. Regression intercepts estimated the contrast at zero difference in GC, CpG and UpA observed-to-expected ratios, low complexity, trinucleotide entropy and longest homopolymer. Unadjusted and adjusted region tests shared a 100-test BH family. Partial Spearman correlations used residualized ranks of accession means within stratum.

An annotation required at least one nucleotide of overlap on either strand with a match to the subset of 281 Rfam or 1,511 Fremin RNA models. Folding used the deposited strand. We compared ridge logistic models with and without grammar features, retaining composition, group, region and MFE z-score. Five folds separated viral families, with scaling fitted on training data and equal total weight per accession. Paired family resampling held predictions fixed. BH adjustment covered changes in area under the receiver operating characteristic curve (AUROC) and average precision (AUPRC) for the union and each library separately. The [Phase 3 audit](../docs/audits/phase3_discover_skeptic_audit.md) reconstructed the sampling, contrasts and classification results.

### 2.4. Discovery screens and the unit of inference

The initial genomic mask used a subset of known models. The screen scored predicted folds using both string and tree representations. One clustering branch used structure-enriched similarity, the other also incorporated BLAST scores. Upstream redundancy filtering used BLAST in both branches. Subsequent recruitment from the wider RefSeq panel could reintroduce annotated regions. We therefore distinguished initial mask intersections from later full-library searches. We report components under the 50% overlap rule. Different components may share accessions and genomic intervals.

The literal Rfam exclusion failed on any per-model batch E < 0.01 among 4,336 models. We recorded the same raw screen separately for Fremin. The batch contained 1,813 records totaling 231,408 nt. For the exploratory screen, we multiplied the batch E-value by the cluster's fraction of batch length and the number of models in that library. This screen required no adjusted E-value (E_lib) below 0.01 in either library and no Rfam gathering-threshold hit. Cluster rows were combined within component without further rescaling. Standalone and batch searches have different search spaces. A raw match can block a literal exclusion criterion even when its biological identity is uncertain.

We froze five adjusted-negative representatives with significant support for at least one supplied pair. Four controls remained outside the discovery count and multiplicity adjustment. In the 98%-nonredundant records (NR98), `clean` denotes eligibility for the coding analysis only. It required complete coverage by a single eligible RNA-dependent RNA polymerase (RdRp) coding annotation and no initial mask overlap on either strand. Partial annotations entered sensitivity analyses. The component non-seed subset excluded any overlap with a seed of any member cluster in that component.

### 2.5. Null tests, support and multiplicity

We assessed MFE and TreeRePair savings against dinucleotide shuffles and conditional synonymous-codon permutations. The latter preserved translation, the codon multiset and within-locus CpG and UpA counts. Each null supplied 500 draws per eligible locus. Replicates used equally weighted locus means. We oriented standardized effects toward more negative MFE and greater tree savings. For each endpoint we added one to the exceedance count and divided by 501. Missing or inadequate endpoints received p = 1. We required p and BH q below 0.01 for each endpoint and for the maximum of the four p-values, adjusting across the five primaries. Benjamini–Yekutieli (BY) adjustment assessed sensitivity to dependence. The empirical floor of 1/501 applies to these conditional tests.

We distinguished pairs in the supplied reference from other correlated columns. We evaluated the restricted original alignment and projected its pairs by residue correspondence after independent realignment of the rows. A new alignment thus still used the original structural hypothesis. Qualifying pairs required one-set R-scape E < 0.05, column separation >3 and at least 60% canonical or GU pairing. Support required at least two qualifying pairs and an expected count of at least 2.0 in both the eligible fixed and realigned component non-seed subsets. Fewer than five sequences or insufficient expected support made a subset inconclusive. Expected counts describe power under the proposed structure.

For alignment controls we compared the observed qualifying count with 100 draws per tested series. A single draw meeting or exceeding the observed count vetoed advancement. Zero exceedances have a floor of 1/101. We audited row gap masks and loss of power for the synonymous alignment control (`syncodon_aln`) and separate simulated phylogenetic null (`rscape_phylo_null`). The latter is an additional diagnostic distinct from R-scape's own test. We also reviewed repeat definitions, adapter flags, model matches, published comparators and available coordinate evidence. Confirmation required all gates, adequate control of selection across the screen and external replication.

## 3. Results

### 3.1. Twilight-zone retrieval and within-split input-order leakage (H1)

**C1 reversed the ranking.** Although the partitions were disjoint, the loader delivered records grouped by Rfam accession within each partition. Record separators prevented rules from crossing sequence boundaries. They left the online dictionary intact, so successive relatives encountered a dictionary shaped by their family. The affected channels accounted for 0.70 of VirDec-Full's nominal weight. Grouping inflated MAP55 from 0.3859 to 0.5000 and AP55 from 0.2735 to 0.3336. It created an apparent MAP55 lead over Flat-Full-Combined (0.3990) and BLASTn (0.4600). The original MAP55 comparison with BLASTn was itself nonsignificant (p = 0.756). We formally retract the confirmatory claim under ADR-0003.

We ordered streams by SHA-256 of serialized content, used the content itself to resolve ties and restored both matrix axes before comparison. The maximum absolute difference was 0.0 for permutations with seeds 101 and 202. An [independent recheck](../docs/audits/phase2_benchmark_skeptic_recheck.md) using seed 99999 also permuted lookup identifiers and labels and found `max_abs_diff = 0.0`. The result holds for fixed folds. Historical sampling seeds incorporated record identifiers. The replay retained development settings chosen under the defect and reused an observed holdout. **All corrected held-out comparisons are exploratory.**

![Retrieval before and after correction, held-out BLASTn coverage and held-out decoy discrimination](figures/fig1_h1_twilight_and_c1.png)

**Figure 1.** The grouped-order row records the retracted computation. The bit-score panel uses known held-out pairs (`7,601` true pairs across `58` multi-sequence families). The decoy panel asks whether a sequence resembles a real RNA, a different task from identifying its relatives.

**Table 1. Selected exploratory results.** AP columns pool pairs. MAP55 weights families equally. ARI uses all records. A dash denotes an unregistered clustering cut. [Complete table with bootstrap intervals](tables/table1_h1_heldout_exploratory.md).

| Method | AP55 | AP45 | AP at BLAST <20 | MAP55 | ARI |
|---|---:|---:|---:|---:|---:|
| VirDec-Full | 0.2735 | 0.2687 | 0.1106 | 0.3859 | 0.3063 |
| Flat-Full-Combined | 0.3330 | 0.3105 | 0.1176 | 0.3990 | 0.3229 |
| BLASTn | 0.3135 | 0.2148 | 0.0075 | 0.4600 | 0.7079 |
| `kmer_k4_5_6` | 0.3044 | 0.2906 | 0.0905 | 0.3906 | 0.3787 |
| `mfe_feature_rbf` | 0.0395 | 0.0220 | 0.0250 | 0.1195 | 0.1851 |
| VirDec-Struct | 0.3106 | 0.2338 | 0.2472 | 0.3737 | 0.5387 |
| `G3_tree_edit_ens` | 0.2785 | 0.1487 | 0.2902 | 0.3672 | 0.6552 |
| Flat-Struct-Combined | 0.2331 | 0.1055 | 0.3201 | 0.4396 | 0.6204 |
| `length_plus_gc` | 0.1520 | 0.0834 | 0.1156 | 0.4461 | — |
| BLASTn+VirDec-Struct | 0.3840 | 0.2824 | 0.0436 | 0.5708 | 0.7830 |
| BLASTn+Flat-Struct | 0.4923 | 0.2858 | 0.1948 | 0.6458 | 0.8304 |

**H1 failed its broad superiority criterion.** VirDec-Full trailed Flat-Full-Combined on every primary endpoint. Its 95% AP55 family bootstrap interval was 0.1273–0.4922. It won on MAP55 in 10/20 families against Flat-Full-Combined (p = 0.475) and 7/20 against BLASTn (p = 0.227). It exceeded BLASTn on AP45 and conditional AP. Both VirDec-Struct and the edit-tree model exceeded Flat-Struct-Combined on AP55 and AP45, but trailed on conditional AP and MAP55. The edit-tree model had the highest standalone alignment-free ARI (0.6552). Adding flat structural features to BLASTn yielded higher scores than adding VirDec-Struct on every displayed measure.

Length alone reached MAP55 of 0.4190 and length plus GC reached 0.4461. Curated seed boundaries thus carried substantial predictive information. ROOL and GOLLD contributed 777/2,518 twilight positives and, by rank, 63.6% of VirDec-Full's pooled AP55 **in the retracted run only**. Their larger component, CC23, supplied 1,594/2,518 positives. Pair counts persist after correction, whereas shares of AP depend on the ranking. The 20 families occupied only six components. No component-level MAP55 contrast survived global BH adjustment across the 11 contrasts (minimum q = 0.1719). This sensitivity analysis has limited power.

On held-out data (Figure 1, right top), 26.33% (`2,001/7,601`) of true pairs fell below the 20-bit criterion overall, 8.93% (`454/5,083`) at 55–95% identity, 61.44% (`1,547/2,518`) below 55% identity, and 66.61% (`770/1,156`) below 45%. On development data (`14,805` true pairs), the corresponding fractions were 22.54% overall, 9.50% at 55–95%, 74.32% below 55% identity, and 88.02% below 45%. This measures potential loss of direct links. Indirect links may remain. On the separate held-out decoy task, MFE z alone reached AUROC 0.8778, compared with 0.6703 for tree savings and 0.8618 for the best recorded blend. The MFE retrieval row in Table 1 uses six features.

The [development compression check](README.md#development-compression-check) qualitatively reproduced the raw-sequence limitation reported by Cherniavsky and Ladner [@dnasequitur]. Neither raw Sequitur nor exact Krichevsky–Trofimov MDL Re-Pair beat the two-bit nucleotide baseline. Selected discrete context and fold alphabets yielded substantial savings against their own token streams. Changing the alphabet changes what must be encoded. Savings on predicted structures cannot be read as lossless compression of the original genomes.

### 3.2. Fixed-length compression and structure across viral groups (H3)

All 250 accessions contributed to the 4,444 pairs retained after low-complexity exclusion. *Leviviricetes* showed the largest observed real-minus-shuffle differences in both MFE z (−2.348, q = 2.37e-14) and TreeRePair savings (+0.317 bits/node, q = 1.66e-13). The ordering of the other strata depended on the endpoint. Small DNA phages had a larger MFE shift than dsRNA, while dsRNA had a larger tree shift.

**Table 2. Paired differences by stratum.** Rows are ordered by the MFE difference. Counts are retained pairs. Partial ρ uses composition-adjusted ranks of primary-window accession means. [Full results and annotation counts](tables/table2_h3_multirealm.md).

| Stratum | Pairs | ΔMFE z | BH q | Δbits saved/node | BH q | Partial ρ |
|---|---:|---:|---:|---:|---:|---:|
| *Leviviricetes* | 991 | −2.348 | 2.37e-14 | +0.317 | 1.66e-13 | −0.626 |
| Eukaryotic +ssRNA | 958 | −0.681 | 1.41e-9 | +0.072 | 0.002646 | −0.603 |
| Small DNA phage | 922 | −0.534 | 4.03e-10 | +0.048 | 0.04026 | −0.593 |
| dsRNA | 676 | −0.268 | 0.06663 | +0.063 | 0.03976 | −0.601 |
| −ssRNA | 897 | −0.068 | 0.48346 | +0.0005 | 0.83328 | −0.545 |

![Accession-averaged paired differences, adjusted correlations and classification of known windows](figures/fig2_h3_multirealm_profile.png)

**Figure 2.** Negative energy differences indicate more stable predicted folds in real windows. Positive tree differences indicate larger coding savings. Stars mark BH q < 0.05. Classification uses the full primary panel.

Energy and tree savings remained closely coupled after adjustment (partial Spearman ρ from −0.626 to −0.545). Across all score combinations, 34/35 correlations passed BH adjustment. Of the UTR/intergenic versus ORF contrasts, 6/50 unadjusted and 0/50 composition-adjusted comparisons passed (minimum adjusted q = 0.0746).

The 51 Rfam and 137 Fremin overlaps shared two windows, yielding 186 positives. Of these, 51 were reverse-only and 43 of those occurred in *Leviviricetes*. With viral families held out, adding grammar scores changed pooled AUROC from 0.8357 to 0.8327 and AUPRC from 0.1466 to 0.1442. Neither change passed correction (q = 0.08991 and 0.26673, respectively). Across the annotation tasks, 0/6 tests passed. We detected no classification gain under this overlap definition. The comparison cannot establish equivalence.

### 3.3. De novo screening and adversarial falsification (H2)

**Zero of the three required novel viral structured RNA families were confirmed. All five frozen primaries were blocked (0/5 cleared all gates).** The [independent audit](../docs/audits/phase4_falsify_skeptic_audit.md) reconstructed the verdict from the subset and veto results. This distinction matters because the historical runner also emitted a constant zero for discoveries.

#### From windows to components

The screen covered 1,745 RefSeq genomes or segments (8.38 Mb), comprising 941 *Leviviricetes*, 196 small DNA phages and 608 Rfam-sparse positive-strand RNA records. The initial screen recorded 151 viral Rfam and 2,418 Fremin matches. Of 179,414 unmasked 120-nt windows folded, 50,906 survived the final thermodynamic filter (`z30`). **All 50,906 passed both grammar filters.** Neither filter removed a single survivor. Merging retained the most negative z-score in each connected group. These data provide no evidence of incremental discovery gain over thermodynamic triage.

The resulting 16,303 loci formed 1,368 clusters. Recruitment yielded 22 clusters, or 21 components after merging A107 with A131. The adjusted and gathering-threshold screens flagged one Rfam and eight Fremin components. Of 12 adjusted negatives, eight also passed strict raw batch Rfam exclusion. Five adjusted negatives had supplied-pair support and entered Phase 4. All were *Leviviricetes* with coding overlap. [Catalog reinspection](../docs/audits/phase3_discover_skeptic_recheck.md) established that the reported grammar productions describe recruited folds after selection.

![Screening counts and evidence by primary component and known control](figures/fig3_h2_funnel_and_phase4_gauntlet.png)

**Figure 3.** The units change from windows to loci, clusters and components. The matrix shows the primaries and known Fremin controls. Underpowered subsets and altered gap masks leave a test inconclusive. Controls are excluded from the discovery denominator.

**Table 3. Evidence for each primary and calibration control.** Counts in the alignment columns are qualifying pairs / expected covarying pairs. A dash denotes an unavailable test. Raw rows are batch Rfam / Fremin counts. [All screens, adjustments and alignment results](tables/table3_h2_phase4_gauntlet.md).

| Component | NR98 | Eligible | Non-seed | Raw rows | Fixed | Non-seed realigned | Decisive observation |
|---|---:|---:|---:|---:|---:|---:|---|
| A107 + A131 | 160 | 147 | 121 | 7 / 39 | 4 / 6.4 | 3 / 6.3 | Strict Rfam failure |
| A238 | 339 | 294 | 283 | 4 / 39 | 2 / 6.0 | 1 / 5.9 | Powered failure |
| A424 | 19 | 14 | 9 | 0 / 2 | 1 / 1.6 | 0 / 0.8 | Alignment veto |
| A462 | 14 | 14 | 6 | 0 / 2 | 1 / 4.5 | 1 / 1.2 | Powered fixed failure |
| A602 | 11 | 9 | 0 | 0 / 2 | 1 / 0.4 | — | Insufficient power |
| A118 | 44 | 1 | 0 | 3 / 16 | — | — | Off-structure control |
| A418 | 13 | 0 | 0 | 0 / 2 | — | — | Off-structure control |
| A144 | 204 | 124 | 110 | 5 / 105 | 3 / 2.6 | 3 / 2.6 | Known Fremin control |
| A152 | 197 | 150 | 143 | 8 / 127 | 2 / 6.4 | 2 / 6.4 | Alignment-sensitive control |

Across primaries and controls, both locus nulls covered 822/1,001 NR98 rows, including 753 eligible and 69 partial-annotation rows. A107, A238, A424 and A462 each attained the empirical floor for the maximum p-value (1/501, BH q = 0.002495, BY q = 0.005697). Only A107 also met both projected support criteria and avoided synonymous alignment vetoes in both subsets. All ten evaluated phylogenetic-null series changed row gap masks in 100/100 draws each. Every such series was **inconclusive**. Artifact clearance, homology and novelty remain unresolved for every primary.

#### A107 retains projected support but remains blocked

**Table 4. A107 across 147 eligible RdRp loci.** Null summaries are means ± standard deviations of family means. Positive z favors enrichment under the prespecified direction. [Pair evidence, exclusion analyses and calibration controls](tables/table4_a107_exploratory_and_controls.md) and [numeric null summaries](tables/paper_numbers.json).

| Null | Endpoint | Observed | Null | Oriented z |
|---|---|---:|---:|---:|
| Dinucleotide | MFE (kcal/mol) | −51.01 | −33.30 ± 0.30 | +58.20 |
| Dinucleotide | Tree savings/node | 1.868 | 1.134 ± 0.034 | +21.86 |
| Conditional synonymous | MFE (kcal/mol) | −51.01 | −35.69 ± 0.33 | +46.08 |
| Conditional synonymous | Tree savings/node | 1.868 | 1.236 ± 0.031 | +20.35 |

The eligible fixed alignment retained four qualifying supplied pairs (minimum E = 1.80e-10). Projection onto the realigned 121 component non-seeds retained three (minimum E = 1.22e-10, expected 6.3). At the diagnostic threshold 0.05/22, the corresponding counts were three and two. Neither synonymous series reproduced the observed count (0/100 in each, no power collapse). Individual pairs still appeared in 11 fixed and three non-seed draws. The large locus z-scores describe distance from a distribution of means. They cannot increase empirical tail resolution.

![A107 family means against locus nulls and sensitivity of supplied pairs to exclusions](figures/fig4_a107_exploratory_dossier.png)

**Figure 4.** A107 is a blocked exploratory observation. The left panel compares observed means with the two conditional distributions. The right panel shows dependence on the subset and flags removed. The exclusion analyses did not repeat the alignment vetoes.

**Prior matches.** A107+A131 failed the literal batch Rfam criterion with seven rows at E < 0.01. The separate standalone searches returned 31 Rfam and 205 Fremin rows. Batch seed BLASTn reached E = 0.003 against Rfam and 0.001 against Fremin. In the standalone evidence, `A107::s14`, outside NR98, matched `RNAVirus_356` by BLASTn (5.39e-6) and `RNAVirus_913` by reverse-frame tBLASTx (6.85e-7). These observations remain `RAW_ONLY_UNRESOLVED`. No primary had an adjusted or gathering-threshold hit, yet each had raw Fremin matches.

**Reference dependence and sample reuse.** The fresh consensus predictions excluding lonely pairs (`clean_denovo_noLP` and its non-seed counterpart) supplied zero pairs, with zero expected. The correlations reappeared off-structure at identical E-values. This leaves the proposed pairing dependent on the original reference. Other clusters' seeds in the frozen H2 selection (`selected.json`) intersected 54/121 A107 and 152/283 A238 non-seeds. The components shared 145 eligible accessions. At least one synonymous draw changed CpG or UpA counts at the external genomic boundaries in 79/147 A107 and 1/294 A238 loci. The within-locus constraint did not extend to flanking genomic bases.

**Repeat sensitivity.** No DUST-masked bases or homopolymers of at least six nucleotides were detected across the 1,001 loci. Shorter repeats changed the assessment substantially. The literal ADR-0005 definition flagged 160/160 A107 loci, including 159 exact homotriplets. Excluding period one reduced the count to 59/160. The exploratory TRF-style span floor reduced it to 22/160. The literal rule also saturated both known positive controls.

**Table 5. Flagged loci under alternate repeat definitions.** The last column uses the historical exploratory minimum span. [All components, controls and comparator coverage](tables/table5_prior_art_and_repeat_sensitivity.md).

| Primary | Period 1–30 | Period 2–30, no span floor | Period 2–30, ≥12 nt |
|---|---:|---:|---:|
| A107 | 160/160 | 59/160 | 22/160 |
| A238 | 336/339 | 115/339 | 40/339 |
| A424 | 19/19 | 3/19 | 0/19 |
| A462 | 14/14 | 4/14 | 2/14 |
| A602 | 11/11 | 5/11 | 0/11 |

We withdrew the unregistered 25% family cutoff. All primaries remain `UNRESOLVED_REPEAT_DEFINITION_SENSITIVE`. Removing the union of exploratory flags and partial annotations left four qualifying fixed and two realigned A107 pairs among 125 rows, and two realigned non-seed pairs among 102 rows. This post hoc sensitivity analysis establishes neither contamination nor clearance.

**Published comparators.** Only the h18 representative supported the protein-coordinate comparison. Projected overlaps were 41 and 43 nt for the MS2 M2b windows and 96 nt for the Qβ M-site, including just 1 nt of its core. No qualifying direct nucleotide match to the canonical panel supported A107. A positional overlap from one protein projection cannot establish common RNA ancestry. Context-dependent folding of MS2 hairpins further complicates interpretation [@bukina].

We did not intersect local coordinates with Synplot2 (PMID 25326325) or RNAStructuromeDB/ScanFold [@firth; @scanfold]. The [coverage audit](../experiments/20261226-phase4-novelty-v2/outputs/comparator_coverage_audit.json) records unavailable coordinates and unverified coverage. The [literature search](../experiments/20261226-phase4-novelty/outputs/literature_queries.json) returned 175 keyed records with 173 distinct DOI-or-ID keys, including preprints and journal versions. Eight Crossref queries stopped at 75 rows each. Direct bioRxiv requests covered only two days. Absence from these results cannot establish novelty. Together with unresolved phylogenetic calibration, genome-wide multiplicity and missing replication outside RefSeq 238, these limitations preclude confirmation or Rfam submission.

#### Other primaries and controls

**A238 failed a powered test.** Only one pair qualified among 283 realigned non-seeds (5.9 expected). The strongest original correlation occurred outside the supplied structure at adjacent columns 225–226 (E = 7.89e-28). Only 0.6% of rows were canonical and 336/338 complete rows occupied codon positions 1:2. This coding-associated correlation was excluded from structural support. The original supplied-pair minimum was 5.72e-6.

A238 failed strict Rfam exclusion with four rows. Eleven recruits overlapped initial Fremin annotations. Of six plus-strand `RNAVirus_630` batch matches, only h221 intersected that model in the initial mask. Four of six had tBLASTx high-scoring segment pairs (HSPs). A single query, h255, supplied both minima (tBLASTx E = 1.7e-6 and BLASTn E = 8.34e-5). The best E_lib for this model was 0.040953. The lower 0.014743 belonged to reverse-strand `DNAVirus_4811`. All 223/223 annotated Motif A sites overlapped the region. Twelve canonical-panel HSPs came from eight queries. Coding conservation is plausible and the raw matches leave RNA homology unresolved.

**A424 incurred an alignment veto.** Two of 100 synonymous draws reproduced the fixed count (p = 0.0297). The realigned non-seed subset had zero qualifying pairs and 0.8 expected. The veto applies independently of this lack of power.

**A462 failed with adequate power** in the fixed subset (one pair, 4.5 expected). Realignment of eligible rows yielded zero pairs with 4.3 expected. The non-seed subset was underpowered.

**A602 was inconclusive.** The expectation was 0.4 in the eligible alignment, with no eligible non-seeds. The conjunction was dependence-sensitive (BH q = 0.007984, BY q = 0.0182).

**Controls provided limited calibration.** A118 and A418 had one and zero eligible rows, respectively, precluding informative alignment tests. Known Fremin controls A144 and A152 retained three and two pairs, respectively, in both fixed and realigned non-seed analyses with 0/100 synonymous exceedances in each series. Realigning all eligible A152 rows yielded only one pair against 6.6 expected. This powered failure limits sensitivity claims based on two selected controls.

## 4. Discussion and limitations

**Zero of the three required novel families were confirmed, and 0/5 frozen primaries cleared all gates.** This result describes the evidence available after selection. It cannot establish the absence of conserved RNA structure at the screened loci. A powered shortfall, an alignment veto and a lack of informative sequences each have different implications. A107 illustrates a further possibility. A statistical association may persist under stringent within-locus controls while its interpretation as a particular conserved fold remains dependent on the supplied reference.

The strongest inference from H1 concerns evaluation design. A split audit asks whether the same information appears on both sides of a partition. An order audit asks whether records inside a partition arrive in a sequence predictive of the answer. Both checks matter when earlier examples change later parses. A useful regression test fixes input content, perturbs order and identifiers, restores row correspondence and compares the entire score matrix. A favorable aggregate score alone would miss changes that cancel across families. The corrected comparisons also show how weighting alters the scientific question. Retrieval of many pairs from a few large families can coexist with mediocre performance on the typical family.

A grammar describes repeated features of its input. Here, structural tokens derived from the same predicted ensembles as the thermodynamic scores. The coupling observed at fixed length is compatible with both measures tracking common properties of the folds. Different feature sets in the flat and grammar ensembles prevent attributing between-model differences to hierarchy alone. The failure of either grammar filter to remove a thermodynamic survivor further limits attribution in H2. Later clustering may change which records meet, but the study provides no matched estimate of a discovery increment from grammar induction.

The pronounced *Leviviricetes* differences are consistent with a preprint describing stable RNA secondary structures in metatranscriptomic bacteriophages [@villarreal]. Our paired comparison addresses a different sample and endpoint. Shuffling can change encoded proteins, windows were sampled unevenly across regions, and ancestry remains shared among accessions. H2 and H3 also shared 125 accessions. These observations do not identify a causal selection mechanism or support extrapolation to all viruses. Incomplete annotation and reverse-only matches further restrict the classification result.

Finally, adjustment across five selected components does not estimate the false discovery rate over 179,414 windows. The empirical floors, BY sensitivity and stricter pair threshold cannot account for prior merging, recruitment and choice of structure. The component non-seeds remained part of the original screen. Without external replication, a valid fixed-gap null and resolution of prior matches and repeat sensitivity, A107 remains exploratory. We propose no functional assignment, novel family or Rfam-ready alignment.

## 5. Data, code and reproducibility availability

The [reproduction guide](README.md) gives the environment, commands and expected manifest digest. The [artifact builder](scripts/build_paper_artifacts.py) reads frozen results identified by SHA-256 in the [manifest](manifest.json). It regenerates the figures, paired Markdown and CSV tables, [numerical summaries](tables/paper_numbers.json) and [exploratory alignment copies](exploratory_alignments/README.md). The [locked split](../data/splits/rfam_viral_split.json) has SHA-256 `de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`. Historical [benchmark](../scripts/run_h1_benchmark.py), [profile](../scripts/run_h3_profile.py), [screen](../scripts/run_h2_discovery.py) and [falsification](../scripts/run_phase4_falsification.py) drivers accompany the [experiment records](../experiments/). The [findings log](../docs/findings-log.md) preserves superseded entries alongside their corrections. The decisions and independent rechecks cited above govern interpretation.

Two gaps limit historical reconstruction. **Phase 3 W4.** The original recruitment BLAST matrices are missing. Preserved stage summaries and searches permit catalog checks but cannot independently reproduce those scores or the entire interrupted discovery history. **Phase 4 W1.** The intermediate evidence runner pinned at `668b0529…` is unavailable. The runner at audit hashed to `827272fc…`. The evidence-stage scoring and covariation modules match their recorded hashes, and the distinct earlier copies in `score_source.zip` match the score-start record. The 103 scores reused on resumption lack a contemporaneous interruption manifest. The [independent recheck](../docs/audits/phase4_falsify_skeptic_recheck.md) reports that strict historical source verification fails on the missing runner. Rebuilding the paper artifacts verifies the preserved record without closing either gap.

## References

[Complete BibTeX records](references.bib) · [Verified literature index](../literature/README.md)

