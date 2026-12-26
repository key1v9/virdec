# H3 fixed-length comparative profile

The unit of sampling is one CDS-annotated RefSeq accession per taxon. A segmented
taxon contributes one segment. Group labels identify five strata. The RNA strata
share Riboviria. The small DNA phage stratum includes DNA records from multiple
realms. Coordinates are zero-based and half-open on the stored RefSeq strand.

Primary windows are even positions on the 60 nt grid. The primary cap is 20 per
accession. Eligible UTR/intergenic windows take priority, followed by a uniform
sample of eligible ORF windows without replacement. If more than 20 UTR windows
are eligible, the same cap applies by seeded random sampling. Each retained even
window contributes the next odd grid position when complete and unambiguous.
Odd positions provide overlapping descriptive records. Primary tests use even
positions only. CDS overlap is computed against the union of BED intervals.

Rfam 15.2 viral CMs and Fremin RNA CMs were searched against identical sampled
FASTA records, independently, with Infernal default filters and per-model
reporting E <= 0.01. Any same-accession overlap of at least 1 nt on either strand
labels a window, with forward overlap recorded for audit. Folding uses the
stored strand of each accession. Opposite-strand hits and motifs extending
beyond the local window can weaken association with local predictions. DNA-model
Fremin coverage is absent from this RNA-model overlay. Background labels mean
no overlap with the two search sets. Raw tabular search outputs are in metrics.json.

The true window and one exact dinucleotide shuffle each receive 20 Boltzmann
samples at 37 C. They share 20 additional independent shuffle draws for MFE
calibration. Z-scores use population SD and are missing at zero null variance.
Repeated draws are retained. Shape entropy is the mean of L5 and L3 Shannon
entropies in bits. Tree bits per node measure MDL savings per node. The zstd
ratio is compressed bytes divided by encoded bytes for MFE covariation tokens.
Lower MFE z and lower zstd ratios favor the positive scoring direction.
CpG/UpA O/E uses mononucleotide frequencies, with zero when a base is absent.
Low complexity means trinucleotide entropy below 4 bits or a homopolymer of
at least 8 nt.

Table 1 excludes pairs flagged as low complexity in either member and uses
accession means for summaries, Wilcoxon tests and paired effects. Table 2
uses one UTR/intergenic minus in-ORF mean difference per matched accession.
The OLS intercept estimates the region contrast at zero difference in GC,
CpG, UpA, low complexity, trinucleotide entropy and homopolymer length.
Table 4 ranks accession means within each stratum and correlates ranks after
projecting off the same covariates' ranks. Tables 2 and 4 use HC1 t tests for
the adjusted coefficient. BH adjusts across all planned tests within each
table, including unavailable estimates in the correction denominator.
Ancestry may still induce dependence across accessions. Region contrasts in
strata with few matched accessions warrant particular caution.

Table 3 compares any-hit, Rfam-hit, and Fremin-hit windows with double-negative
windows on the same complete-feature cohort. AUROC and average precision are
tie-aware. Each accession has unit total weight in scoring and model fitting.
Fixed feature directions apply to single-score rows. Ridge models
use five preassigned, viral-family-disjoint folds, train-only scaling, and an
intercept with L2 penalty on slopes only (lambda 1). The covariate baseline also
includes group and region. Comparisons of fixed cross-validated predictions
use a paired family bootstrap (1,000 draws), with the two combined models
differing only by the inclusion of grammar scores. Percentile intervals and
two-sided centered-bootstrap p-values condition on fitted predictions. BH
adjusts the six AUROC and AUPRC delta tests. Sparse positives limit family-held-out
classification and make AUPRC sensitive to accession-weighted prevalence.

This observational benchmark measures associations with predicted folds and
CM overlap. Claims about selection and evolutionary covariation require
independent evidence. ORF contrasts may reflect amino-acid or codon constraints.
The dinucleotide null permits changes to codons and higher-order repeats.
