# ADR-0006 — Phase 4 corrections and manuscript limits

**2026-12-26 · Retrospective correction, pending independent recheck**

The [Skeptic audit](../audits/phase4_falsify_skeptic_audit.md) supersedes the unqualified
interpretations of Phase 4. We retain the five frozen primaries and four controls from
[ADR-0004](0004-phase3-killcheck1-and-phase4-prereg.md). **Zero confirmed H2 discoveries.**
This decision leaves the phase gate with the independent reviewer.

The [v2 run](../../experiments/20261226-phase4-novelty-v2/) pins the inputs, source overlay
and seed in its [config](../../experiments/20261226-phase4-novelty-v2/config.json).
Its output manifest SHA-256 is `01cdd925f2afd61b713a0c6522dbfc58772f4ff219c4ea4492058989a43f8532`.
From the repository root with the pinned data and local tools, run
`uv run python scripts/build_phase4_remediation.py --verify` and
`uv run pytest -q tests/test_phase4_remediation.py`. The latter rebuilds into a fresh directory
and compares every output byte. The historical runs remain frozen.

## C1 · Withdraw artifact clearance

The [repeat table](../../experiments/20261226-phase4-novelty-v2/outputs/repeat_screen_v2.tsv)
compares all 1,001 NR98 loci with the same scanner, majority mismatch limit and two-copy floor.
Minimum period and minimum span are (1, 1) for literal ADR-0005, (2, 1) without period 1 and
(2, 12) for the exploratory historical implementation. A107 flags 160, 59 and 22 of 160
respectively, including 159 exact homotriplets. The literal rule saturates both positive controls.
The historical 25% family cutoff was unpreregistered. Withdraw it and all primary clean labels.
All five remain `UNRESOLVED_REPEAT_DEFINITION_SENSITIVE`. Instability cannot establish contamination.

The [descriptive A107 sensitivity](../../experiments/20261226-phase4-novelty-v2/outputs/a107_flag_excluded_rscape.tsv)
removes 24 exploratory sequence flags and 13 partial CDS rows with two in common. The 125 remaining
rows give four qualifying supplied pairs fixed and two realigned. The 102 realigned non-seeds
give two. Removing only two adapters gives four on 158 full fixed rows, four on 145 eligible
rows fixed or realigned and three on 119 realigned non-seeds. RFview failed to render figures
in all seven runs. Numeric reports and stderr are archived. No vetoes were rerun.
Shared assembly provenance and post-selection prevent clearance.

## C2 · Coverage and identity are separate

The [30-row review](../../experiments/20261226-phase4-novelty-v2/outputs/prior_art_coverage_v2.tsv)
and [adjudication](../../experiments/20261226-phase4-novelty-v2/outputs/prior_art_adjudication_v2.md)
account for six comparators per primary. **Novelty and homology remain unresolved for all five.**

- Strict raw batch Rfam fails A107+A131 (7 rows) and A238 (4). The other three pass at batch scale.
  All five fail raw Fremin (39, 39, 2, 2, 2 in frozen order). All have zero batch GA and zero
  adjusted hits. Standalone evidence exists only for A107+A131 (31 Rfam, 205 Fremin).
  Its Fremin minimum E_lib is 0.371024 in batch and 0.370222 standalone. Batch seed BLASTn
  reaches E=0.003 in Rfam and 0.001 in Fremin. Standalone non-NR98 A107::s14 matches
  RNAVirus_356 (20 nt, 5.39e-6) and RNAVirus_913 (reverse-frame tBLASTx, 26 aa, 6.85e-7).
  The raw matches remain `RAW_ONLY_UNRESOLVED`.
- A238 has six plus-strand RNAVirus_630 CM rows on six accessions (best E_lib 0.040953).
  Both model minima come from h255 alone (16 aa tBLASTx 1.7e-6, 30 nt BLASTn 8.34e-5).
  Four rows have tBLASTx HSPs and only h221 overlaps that Stage-1 model. This cannot confirm
  functional RNA homology across six accessions. The strongest adjusted row is reverse DNAVirus_4811.
- The [date and coverage audit](../../experiments/20261226-phase4-novelty-v2/outputs/comparator_coverage_audit.json)
  joins 361 distinct accessions to RefSeq 238 submission metadata and NCBI creation dates.
  [Firth 2014](https://doi.org/10.1093/nar/gku981) is PMID 25326325, covering about 700 RNA virus
  species. PMID 24709172 is unrelated. NC_073/074 records here date to 2023, with 2020 taxonomy
  submissions. The historical archive includes Starr 2019 and Callanan/Stockdale provenance.
  It does not document a Starr, Callanan 2020 or Neri 2022 source for every accession.
  A238 includes GA (NC_001426.1, 1986), PRR1 (NC_008294.1, 2006) and Hgal1 (NC_019922.1, 2012).
  The other components have no creation date by 2014. Later records cannot exclude earlier taxa
  under different names. No local Synplot2 coordinates were intersected for any component.
- The [RNAStructuromeDB download](https://structurome.bb.iastate.edu/downloads) request timed out.
  The archived Europe PMC title/abstract query returned zero results. Leviviricetes coverage
  in published ScanFold surveys remains unverified. No coordinate comparison was available.
- A107 h18 alone (aa 91–135) projects 37/45 residues to MS2 at 18.9% identity and 32/45 to Qβ
  at 25%. M2b windows overlap by 41 and 43 nt, M-site by 96 nt and its core by just 1 nt.
  A238 has 12 HSPs from eight queries, nine against genomes and three against broad references.
  All 223 Motif A annotations overlap, making coding conservation plausible. These comparisons
  establish neither common RNA ancestry nor novelty.

## W1–W6 · Evidence limits

1. **W1.** The intermediate evidence runner pinned at
   `668b05298e0be8f68010972892cf5e2760ef028e9bd6b92008c5a262e0dda4e6`
   is unavailable. At audited commit `8ae31b7` the runner hashed to
   `827272fcef55302e9fe68472ee5fcf6b1da577a373dcabd2ca3b82dc8646d1cb`.
   The first 103 scores lack a contemporaneous interruption manifest. The evidence-stage
   `nulls.py` and `covariation.py` match the [config](../../experiments/20261226-phase4-falsification/config.json).
   The earlier copies in `score_source.zip` match [score_start.json](../../experiments/20261226-phase4-falsification/outputs/score_start.json).
   These are distinct revisions. Historical `verify` warns only for the missing runner at that
   exact config. `verify --check-sources` fails on it. New runs enforce all source pins.
2. **W2.** Future novelty runs refuse nonempty destinations without explicit overwrite, accept
   wrapped and bare offline archives and record invocation, source, archive, alignment, GenBank
   and FASTA hashes. The offline replay test compares both artifact TSVs to the originals.
3. **W3.** Both locus nulls used the 822 eligible rows including partial sensitivity, leaving
   179 NR98 rows outside scoring. Synonymous permutations condition on **within-locus** CpG/UpA
   counts including internal junctions. At least one draw changed external boundary counts
   for 79/147 eligible A107 and 1/294 A238 loci. External preservation is unresolved.
4. **W4.** Non-seed exclusion is component-local. Other clusters in H2 `selected.json` intersect
   54/121 A107 and 152/283 A238 non-seeds. The two components share 145 clean accessions.
   Both fresh A107 noLP structures, including `clean_denovo_noLP`, supply zero pairs with zero
   expected. Correlations reappear off-structure. Projected support depends on the original
   reference and lacks independent validation.
5. **W5.** All ten evaluated `rscape_phylo_null` series changed row gap masks in 100/100 draws
   each. Every series is **INCONCLUSIVE** (`MASK_MISMATCH_INCONCLUSIVE`). The summaries cannot
   establish a fixed-gap phylogenetic-null pass.
6. **W6.** The bounded search returned **175 keyed records (173 distinct DOI-or-ID keys, including
   preprints and journal versions)**. Eight Crossref searches stop at 75 rows each. Direct
   bioRxiv queries cover December 25–26 only, with supplemental topic and DOI lookups.
   Selected metadata and response hashes cannot establish absence.

## Phase 5 manuscript limits

- **H1.** Preserve the input-order leakage retraction. Corrected held-out results are exploratory
  (pooled AP55 0.2735 VirDec-Full, 0.3330 flat combined, 0.3135 BLASTn). Separate pooled AP,
  macro retrieval, clustering and subsets. Report trimmed-length confounding, dependence and uncertainty.
- **H3.** Describe observational paired-window associations across 250 accessions, five strata
  and four realms. Of 4,609 primary windows, 186 overlap annotations and 51 are reverse-only.
  Adding grammar changes AUROC 0.8357 → 0.8327 and AUPRC 0.1466 → 0.1442. Zero of 50 adjusted
  region contrasts clear BH 0.05. Avoid causal selection, equivalence and pan-viral claims.
- **H2.** Zero of three required discoveries. A107 is a blocked exploratory observation despite
  four locus endpoints, projected support and zero synonymous veto exceedances. A238 and A462
  fail powered criteria, A424 is vetoed and underpowered, A602 inconclusive. Controls cannot
  substitute for primaries. No inference of structural absence, function, novelty or Rfam readiness.
- **Multiplicity.** Retain all 179,414 folded windows and 50,906 z30 survivors, all of which
  passed grammar filtering. Five conditional comparisons, BY sensitivity, 0.05/22 diagnostics
  and empirical floors of 1/501 and 1/101 establish neither screening gain nor genome-wide FDR.
  Independent external replication is absent.
