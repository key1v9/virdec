# Phase 4 Kill-Check #5 Notes

- Deterministic TRF-style tandem repeat scanner uses `period=2..30`, `min_span=12` (`>=3` copies for `p=2..5`, `>=18 nt` & `>=2` copies for `p=6..30`, `<=10%` mismatches); period-1 homopolymers are screened separately at `>=6 nt`.
- All NCBI/Europe PMC/Crossref/bioRxiv queries and RefSeq/INSDC/SRA upstream provenance lookups are archived verbatim in `outputs/literature_queries.json`.
