# ADR-0005 — Operational Clarifications for Phase 4 (`falsify`) Protocol

**2026-12-26 · Prospective amendment to ADR-0004 (locked prior to any Phase 4 null execution)**

The independent Phase 3 Skeptic re-check (`docs/audits/phase3_discover_skeptic_recheck.md`, **PASS WITH WARNINGS**) closed C1 and cleared advancement to exploratory Phase 4 falsification while requesting four operational clarifications prior to observing any Phase 4 null outcomes. This ADR locks those operational rules and local toolchain substitutions prospectively before any Phase 4 null simulation or literature adjudication runs.

All provisions of [ADR-0004](0004-phase3-killcheck1-and-phase4-prereg.md) remain in force except where tightened or explicitly clarified below. No candidate universe member, endpoint, or negative-control bar is relaxed.

---

## 1. Eligibility, Clean Subset, and Missingness Rules

1. **Frozen candidate universe ($K = 5$):** `A107` (component `A107+A131`), `A238`, `A424`, `A462`, and `A602`. Exploratory off-structure controls (`A118`, `A418`) and known-Fremin positive controls (`A144`, `A152`) are evaluated alongside for calibration and kept strictly outside the 5-component multiplicity denominator.
2. **Primary clean coding subset (`clean`):** Within each frozen representative's NR98 alignment, retain a locus iff:
   - it has **zero** Stage-1 Fremin or Rfam mask intersections on either strand (using half-open BED coordinates and conservatively including the printed `E = 0.01` boundary);
   - it overlaps exactly one plus-strand, single-interval RefSeq CDS (`strand == '+'`, `phase == 0`, `codon_start == 1`) annotated as RNA-dependent RNA polymerase / replicase / polymerase (`RdRp` class; excluding maturation, coat, lysis, and hypothetical products);
   - the CDS annotation is **complete** (not marked `partial=true` in `tier1_cds.gff3`) and covers 100% of the locus (`cds_cov_frac == 1.0`, zero non-coding overhang).
   Every excluded locus is logged by accession, coordinates, and explicit exclusion reason.
3. **Partial-annotation sensitivity subset (`clean_with_partial`):** Repeat primary scoring and R-scape on the subset satisfying (a) and (b) above while retaining partial CDS annotations (`partial=true`, `phase == 0`, `codon_start == 1`, `cds_cov_frac == 1.0`).
4. **Adequate conditional synonymous variation (Kill-Check #3):**
   - For each eligible coding locus, generate $N = 500$ conditional synonymous permutations using deterministic RNG streams keyed by `(seed=20261226, family_id, locus_key, null_name, rep_idx)`.
   - Boundary incomplete codons (5′ or 3′ partial codons when locus boundaries do not fall on codon boundaries) remain fixed; all complete in-frame codons are permuted within the locus subject to **exact amino-acid identity**, **exact codon frequency multiset**, and **exact CpG and UpA counts** (including across the 5′/3′ boundary junctions).
   - Every draw is deterministically verified for exact length, amino-acid translation, codon multiset, and CpG/UpA counts. An invalid draw is a hard failure (never silently dropped).
   - **Locus adequacy threshold:** A locus has adequate conditional variation iff the 500 draws yield **$\ge 10$ distinct verified sequences** (and non-zero MFE variance across draws).
   - **Family adequacy threshold:** A family test is adequate iff **$\ge 50\%$ of its clean eligible loci** are adequate AND the family-mean null distribution has strictly positive standard deviation ($\mathrm{SD} > 0$). Any family failing adequacy is marked `INCONCLUSIVE`, assigned $p = 1.0$ in multiplicity adjustment, and blocked from positive promotion.
5. **Literal Rfam failure rule:** Retain `component_passes_strict_raw_rfam_e001` permanently. `A107` and `A238` remain literal strict-Rfam-batch failures regardless of biological adjudication, while still undergoing complete Kill-Check #1–#5 adjudication (along with the 2 raw Fremin rows each in `A424`, `A462`, and `A602`).

---

## 2. Alignment Decisions, Full Component Seed Union, and Alignment Nulls

1. **Full component seed union (`clean_non_seed`):** Define `clean_non_seed` as all loci in `clean` that have **zero** base-pair overlap on the same accession (either strand) with any seed locus belonging to **any** cluster in the component (`A107+A131` excludes `26/160` before other filters; `A238` `14/339`; `A424` `8/19`; `A462` `8/14`; `A602` `10/11`).
2. **Supplied-pair reference and realignment mapping:**
   - **Frozen reference structure:** Take the exact base-pair set $S_0$ from `#=GC SS_cons` in `experiments/20261226-h2-discover-candidates/outputs/alignments/<id>.sto`.
   - **Clean subset (fixed-frame projection):** Subset the frozen alignment to `clean` rows, drop all-gap columns, preserve every surviving pair in $S_0$ (recording any pair with a dropped column as `LOST`), and run one-set R-scape (`-s --nofigures`).
   - **De novo realigned `clean` and `clean_non_seed`:** Realign ungapped sequences de novo using `mafft --auto` (no seed CM guidance). Project each original pair $(i, j) \in S_0$ onto the de novo alignment by mapping each shared sequence's ungapped residue index at column $i$ (and $j$) to its de novo column and taking the modal column pair across shared non-gap rows (marking any pair with `<50%` modal agreement or collision as `UNMAPPED`). Run one-set R-scape with the projected `SS_cons`, AND report sensitivity with a fresh `RNAalifold --noLP` `SS_cons` on the de novo alignment.
   - **Support and power thresholds:** Require $\ge 2$ qualifying supplied pairs (one-set $E < 0.05$, column separation $d > 3$, reported canonical WC+GU $\ge 60\%$) AND expected supplied covarying count $\ge 2.0$ in **both** `clean` and `clean_non_seed` (with at least 2 qualifying pairs matching projected reference pairs in `clean_non_seed`). Subsets with `< 5` sequences or `expected_cov < 2.0` are labeled `UNDERPOWERED_INCONCLUSIVE` rather than a powered failure.
3. **Alignment-level null vetoes (Toolchain lock prior to execution):**
   - `SISSIz` is not installed in `.tools/bin` or Homebrew on this arm64 macOS host. Rather than performing an ad-hoc post-hoc substitution, we lock two locally verified, deterministic 100-draw alignment nulls applied to `clean` (and to `clean_non_seed` whenever `clean_non_seed` has $\ge 2$ qualifying supplied pairs):
     1. **Protein-alignment-preserving synonymous-codon alignment null (`syncodon_aln`, $N = 100$):** Apply exact per-locus conditional synonymous-codon permutation (preserving each sequence's exact aligned amino-acid sequence, gap mask, codon counts, and CpG/UpA counts, while randomizing synonymous codon placement across aligned positions) and re-run identical one-set R-scape with fixed supplied pairs.
     2. **Phylogenetic non-covarying alignment null (`rscape_phylo_null`, $N = 100$):** Generate 100 synthetic phylogenetic alignments along the inferred FastTree phylogeny using the installed native R-scape simulator (`R-scape --outnull --profmark --nshuffle 100 --seed 20261226`), preserving tree topology, branch lengths, site conservation, gap mask, and `SS_cons` with zero base-pair covariation, then evaluate each synthetic alignment with identical one-set R-scape and qualifying-pair filters.
   - **Null adequacy audit:** For each 100-draw series, record mean pairwise identity, gap fraction, and mean R-scape `expected_cov` power across draws; flag any series whose mean `expected_cov` falls below 50% of the observed alignment's `expected_cov` so power collapse is distinguished from structural selection.
   - **Veto rule:** Count the number of null draws with qualifying supplied pairs $\ge$ observed. Any draw reproducing the observed qualifying count vetoes advancement; zero exceedances ($p = 1/101$) is sensitivity evidence only, not a multiplicity-adjusted positive proof.

---

## 3. Multiplicity, Dependence, and Interpretation

1. **Binding conjunction test:** For each of the 5 frozen components $i \in \{1..5\}$ and the 4 prespecified `(score, null)` combinations $e \in \{\text{MFE}\times\text{dinuc},\ \text{TreeRePair}\times\text{dinuc},\ \text{MFE}\times\text{syncodon},\ \text{TreeRePair}\times\text{syncodon}\}$, compute plus-one empirical p-values $p_{i,e} = (1 + c_{i,e}) / (1 + 500)$ (assigning $p_{i,e} = 1.0$ if missing or inadequate). Define the binding conjunction statistic:
   $$p_{\mathrm{conj}, i} = \max_{e \in \{1..4\}} p_{i,e}.$$
   Require **$p_{\mathrm{conj}, i} < 0.01$ AND BH-adjusted $q_{\mathrm{conj}, i} < 0.01$** across all 5 frozen components, in addition to each of the 4 marginal BH lists passing at $q < 0.01$.
2. **Dependence sensitivity (Benjamini–Yekutieli):** Report BY-adjusted $q_{\mathrm{conj}, i}^{\mathrm{BY}}$ alongside BH. Any candidate clearing BH ($q < 0.01$) but not BY is labeled `BH_ONLY_DEPENDENCE_SENSITIVE`. Note that at $N = 500$ draws ($1/501 = 0.001996$), rank-1 BH is $5/501 = 0.009980 < 0.01$ (requiring zero exceedances), while rank-1 BY is $0.02279 > 0.01$ (a fixed resolution property of $N = 500$ draws, transparently reported).
3. **Exploratory ceiling:** Because candidate-level adjustment across $K = 5$ does not calibrate the 179,414-window selection funnel (rank-1 BH threshold $5.57 \times 10^{-8}$) and `clean_non_seed` still draws from RefSeq Viral 238, any surviving candidate in Phase 4 is classified strictly as **`EXPLORATORY_SURVIVOR_PENDING_EXTERNAL_REPLICATION`** (never a confirmed genome-wide H2 discovery without external non-RefSeq-238 replication and literal strict-Rfam clearance).

---

## 4. Kill-Check #5 Artifact & Prior-Art Toolchain Lock

- **Low-complexity screening:** Installed NCBI `dustmasker` (`-level 20`, reporting masked nt and fraction per locus and family).
- **Tandem repeat screening:** `trf` is not installed on this host; replace deterministically with a unit-tested exact + approximate tandem repeat scanner (`period 1..30 nt`, minimum 3 copies or $\ge 18\text{ nt}$ span, mismatch tolerance $\le 10\%$) implemented in `src/virdec/falsify/artifacts.py`, plus homopolymer run audit (`>= 6 nt`).
- **Adapter / vector / chimera screening:** Local `blastn -task blastn-short` against a committed curated panel of standard Illumina/Nextera/TruSeq/ONT adapters, sequencing primers, poly-A/T tails, and cloning vector linkers, plus checking RefSeq GenBank/GFF3 record metadata for chimeric/synthetic/unverified flags.
- **2023–2026 literature novelty audit:** Systematic reproducible queries against NCBI E-utilities (PubMed/PMC), Europe PMC, and Crossref/bioRxiv for *Leviviricetes* / ssRNA bacteriophage internal RdRp structured RNAs (including Neri et al. 2022, Callanan et al. 2020/2021, Fremin et al. 2023, Weinberg lab surveys, and 2023–2026 publications), archiving exact queries, timestamps, returned DOIs/PMIDs, and per-candidate adjudications in `experiments/20261226-phase4-falsification/` and updating `literature/README.md`.
