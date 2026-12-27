# Phase 4 correction · ADR-0006

This offline replay preserves the original runs. Inputs include a dated metadata extract and
the frozen output manifests, which authenticate all Phase 4 files. Root checksums cover
the run metadata and output tree. The output manifest excludes itself.

The unchanged scanner uses majority mismatch ≤10%, at least two full copies, periods up
to 30 and the three explicit period/span settings in config. Sequence unions include DUST,
homopolymers ≥6 and archived adapters. Partial CDS comes from eligibility, separate from
record warnings. The original 25% cutoff was unpreregistered and is withdrawn.

A107 sensitivities exclude adapters alone or exploratory sequence flags plus partial CDS.
Full and clean coincide after union exclusion. Fixed subsets drop all-gap columns. Realigned
subsets use MAFFT --auto and project the original supplied pairs. One-set R-scape uses
E < 0.05, separation >3 and ≥60% canonical. The sensitivity column uses 0.05/22.
RFview rendering errors are preserved with each numeric report. No alignment nulls were
repeated. These exploratory counts resolve neither artifacts nor novelty. All phylogenetic
series remain inconclusive. There are zero confirmed H2 discoveries.
