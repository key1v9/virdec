# H2 comparative annotation

The separate FMN tutorial tool check is excluded from all cohort counts.

| Cohort | Records | bp | Folded | Grammar pass | Loci | NR95 | Clusters | Recruited |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| leviviricetes | 941 | 3684787 | 80514 | 40676 | 10579 | 10575 | 873 | 18 |
| small_dna_phage | 196 | 1485792 | 30635 | 1998 | 1348 | 1198 | 91 | 2 |
| rfam_sparse_riboviria | 608 | 3209795 | 68265 | 8232 | 4376 | 4320 | 404 | 2 |

22 clusters qualified for both full libraries and both R-scape modes. After merging overlapping families, 21 remain, including 12 without a known-family hit.

These results are exploratory. Novel candidates still need independent null controls,
multiple-testing correction, repeat and literature audits. No H2 discovery is claimed.

- Coordinates are zero-based and half-open. Records count accessions, including segments.
  Windows follow the deposited strand. CM searches cover both orientations.
  Any CDS overlap counts as in-ORF. Positive controls are initial database matches.
- Filter on MFE and paired fraction, both nested shuffle z-scores, then positive savings
  for both grammar scores. Retain the most negative z30 per connected overlap.
  NR95 joins full-window edit or BLAST identity at least 95% on either strand.
- Average linkage uses the 10th percentile of pairwise distances within each cohort.
  Structure combines VirDec-Struct with covariation-token NCD (75/25) without BLAST.
  Assisted combines log1p BLAST with VirDec-Struct (60/40). Missing BLAST hits score zero.
  Seed cohesion and mean z refer to input windows. PID and fractions are on a 0–1 scale.
  Pair tables use seed order in ranked JSON. Matrix hashes cover contiguous row-major
  arrays ordered by NR95 indices into each cohort sorted by sequence, accession and start.
- Infernal refines the seed alignment by EM. The best clean recruit per accession
  enters NR98. All raw recruits and seeds enter each qualifying cluster's library searches.
  A known Rfam match takes priority. E-values use the reported cmsearch table precision.
- Family components require at least 50% reciprocal interval overlap on at least half
  of the smaller NR98 genome set. Prefer known classifications, then larger NR98 sets.
  All cluster dispositions and individual search records are retained.
- One-set and two-set counts refer to the supplied structure. One-set all-pairs and
  minimum E include off-structure significant pairs. Missing minimum means no reported pair.
  Two-set results are exploratory because the structure was inferred from sequence data.
  The 10/30 shuffle screen does not replace Phase 4 controls.

