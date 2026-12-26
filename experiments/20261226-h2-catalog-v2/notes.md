# H2 catalog v2

Read alongside ADR-0004. All classifications from v1 are historical. No novelty or phase
advancement follows from these screens. No Phase 4 nulls were run. The command builds once
and then verifies a temporary rebuild byte for byte. The seed is inherited and unused.

## Evidence

Unprefixed columns describe the representative, including its one-set R-scape alignment.
Component fields pool all batch rows, preserving each cluster's own E scaling. See
`cluster_evidence.tsv` for individual decisions, standalone diagnostics and coverage.
Strict raw counts use printed batch E < 0.01 on 231,408 nt. E_lib uses printed E times
cluster nt / 231,408 times model count. GA is a separate Rfam search. The modal model
uses descending row count then lexical name. Minimum ties use model, label, strand.
Strands in the batch are relative to the submitted sequence. Counts can reuse accessions.
The archive preserves H2 source snapshots and stage metadata, A131 and the original
standalone and batch tables. Recover representative sequences and seed scores by ID
from the pinned H2 candidate_catalog.json. Alignment paths are relative to experiments/.
This is a replay of saved evidence. Missing historical BLAST matrices remain unavailable.

Stage 1 uses versioned accessions, both strands and nonempty BED intersections. Counts
ending in overlaps count distinct recruits, intersections count recruit-hit pairs.
The equality row is included for sensitivity and flagged if intersecting. Uncovered
accessions lack a Stage 1 negative. Pair coordinates are one-based MSA columns.
S/L flags mean d <= 3 or reported canonical percentage < 50. Empty minima mean no rows.
CaCoFold reuses one-set evidence. A131 is not a second independent family.

## Grammar dictionary

One deterministic ViennaRNA MFE structure per representative NR98 recruit. The pooled
corpus concatenates documents without crossing their boundaries. Each scope has its own
dictionary. Locus keys join to H2 recruits. Each locus maps rule IDs to exact activation
counts including nested uses. Empty maps are retained. Seed reuse counts NR98 loci
intersecting a seed in their cluster. Document frequency counts loci
with at least one activation. TSV lists up to ten recurring rules per grammar and scope
by decreasing document frequency, decreasing signed savings, then ID. JSON retains all
rules, expansions and loci. MDL changes are incremental bits rounded to eight decimals.

TreeRePair uses topology labels and MDL-gated LCFTG digrams. Terminal @mask bits 2 and 1
indicate first child and next sibling, in argument order. Expanded node counts omit
argument holes and synthetic forest wrappers. Structural Re-Pair uses quantized split
helix tokens and ordinary frequency stopping, so negative KT savings are retained.
Depth counts hierarchical contractions. Both grammars round-trip checked. These are
post hoc descriptions of recruited folds and cannot show that grammar improved triage.
