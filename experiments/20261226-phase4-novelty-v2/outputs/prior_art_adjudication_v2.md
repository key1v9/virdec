# Phase 4 prior-art correction

All five components remain blocked. Coverage describes evidence availability. No comparator establishes novelty or functional RNA identity.

Raw means printed E < 0.01 per model. Batch and standalone searches have different search spaces. HSP counts use CM rows, including repeated queries. Minima are model-specific seed comparisons, with a representative shown for ties. See the frozen falsification killcheck1_cm_adjudication.tsv and killcheck1_summary.tsv, catalog v2 stage1_recruit_overlaps.tsv, novelty candidate_novelty_dossiers.json and literature_queries.json. The v2 comparator_coverage_audit.json records requests, date evidence and missing checks.

## A107 · UNRESOLVED

### Rfam 15.2 (4,336 CMs)

CHECKED · STRICT_RAW_BATCH_FAIL · RAW_ONLY_UNRESOLVED

batch raw 7 (FAIL), E_lib < 0.01 count 0, E_lib range 0.04486874092511927–4.158559925326696. Seed blastn 7/7, min E=0.003 (A107::h5, mir-3118, 11 nt), tblastx 6/7, min E=0.017 (A131::h140, IRES_Bip, 17 aa). standalone raw 31 (FAIL), E_lib < 0.01 count 0, E_lib range 0.04336–42.9264. Seed blastn 31/31, min E=0.003 (A107::h5, mir-3118, 11 nt), tblastx 19/31, min E=0.006 (A107::h140, ZNRD1-AS1_2, 12 aa). Stage-1 NR98 overlaps 0/160. Batch GA 0. A107+A131 batch covers three accessions (truncated IRES_Bip, reverse L31-Firmicutes, mir-3118). The batch seed BLASTn minimum of 0.001 is in Fremin.

### Fremin 2023 (10,006 CMs)

CHECKED · STRICT_RAW_BATCH_FAIL · RAW_ONLY_UNRESOLVED

batch raw 39 (FAIL), E_lib < 0.01 count 0, E_lib range 0.3710242683917583–9.596529200373368. Seed blastn 35/39, min E=0.001 (A131::s2, DNAVirus_1628, 12 nt), tblastx 11/39, min E=0.012 (A131::h139, RNAVirus_1347, 10 aa). standalone raw 205 (FAIL), E_lib < 0.01 count 0, E_lib range 0.370222–99.05940000000001. Seed blastn 192/205, min E=5.39e-06 (A107::s14, RNAVirus_356, 20 nt), tblastx 41/205, min E=6.85e-07 (A107::s14, RNAVirus_913, 26 aa). Stage-1 NR98 overlaps 0/160. Standalone non-NR98 seed A107::s14 matches RNAVirus_356 (BLASTn 5.39e-6, 20 nt) and RNAVirus_913 (reverse-frame tBLASTx 6.85e-7, 26 aa).

### Firth 2014 Synplot2

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_AND_POST_2014_TAXA · UNRESOLVED

PMID 25326325, approximately 700 RNA virus species. 0/160 NCBI creation dates by 2014 (none). 160/160 NC_073/074. No local coordinate intersection. Dates alone cannot establish species absence or homology.

### RNAStructuromeDB / ScanFold

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_COVERAGE_UNVERIFIED · UNRESOLVED

Europe PMC title/abstract query returned 0 records. Downloads request timed out. Leviviricetes genome coverage unverified. No coordinate intersection.

### Canonical Leviviricetes panel

CHECKED · BOUNDED_PANEL · UNRESOLVED

MS2, Qβ, PP7, AP205 and Cute operator panel. 0 HSPs from 0 queries. Single representative A107::h18 aa 91–135. MS2 37/45 residues (18.9% identity). Qbeta 32/45 residues (25.0% identity). MS2 M2b windows overlap by 41 and 43 nt. Qbeta_M_site overlaps by 96 nt, but only 1 nt touches Qbeta_M_core. Broad projection establishes neither common RNA ancestry nor novelty.

### 2023–2026 literature sweep

PARTIAL_COVERAGE · BOUNDED_SEARCH · UNRESOLVED

175 keyed records (173 distinct DOI-or-ID keys, including preprints and journal versions). Eight Crossref searches truncated at 75 rows each. Direct bioRxiv server window 25–26 December 2026 (two days), supplemented by topic and DOI searches. Absence cannot establish novelty.

## A238 · UNRESOLVED

### Rfam 15.2 (4,336 CMs)

PARTIAL_COVERAGE · STRICT_RAW_BATCH_FAIL · RAW_ONLY_UNRESOLVED

batch raw 4 (FAIL), E_lib < 0.01 count 0, E_lib range 0.5856388135241651–2.4845282997994884. Seed blastn 3/4, min E=0.035 (A238::h9, mir-11, 11 nt), tblastx 2/4, min E=0.15 (A238::h9, mir-11, 12 aa). standalone NA (unavailable). Stage-1 NR98 overlaps 0/339. Batch GA 0.

### Fremin 2023 (10,006 CMs)

PARTIAL_COVERAGE · STRICT_RAW_BATCH_FAIL · RAW_ONLY_UNRESOLVED

batch raw 39 (FAIL), E_lib < 0.01 count 0, E_lib range 0.014743128064716865–20.27180108898569. Seed blastn 34/39, min E=8.32e-09 (A238::h327, RNAVirus_551, 21 nt), tblastx 17/39, min E=8.01e-10 (A238::h197, RNAVirus_1054, 24 aa). standalone NA (unavailable). Stage-1 NR98 overlaps 11/339. RNAVirus_630 has 6 plus-strand rows across 6 accessions, best E_lib 0.040953. tblastx 4/6, min E=1.7e-06 (A238::h255, RNAVirus_630, 16 aa), blastn 6/6, min E=8.34e-05 (A238::h255, RNAVirus_630, 30 nt). Both model minima come from h255 alone. 1/6 overlap this Stage-1 mask (h221). The lower reverse DNAVirus_4811 E_lib belongs to another model. Six matches cannot establish independent RNA confirmations.

### Firth 2014 Synplot2

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_PRE_2014_RECORDS_PRESENT · UNRESOLVED

PMID 25326325, approximately 700 RNA virus species. 3/339 NCBI creation dates by 2014 (NC_001426.1, NC_008294.1, NC_019922.1). 323/339 NC_073/074. No local coordinate intersection. Dates alone cannot establish species absence or homology.

### RNAStructuromeDB / ScanFold

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_COVERAGE_UNVERIFIED · UNRESOLVED

Europe PMC title/abstract query returned 0 records. Downloads request timed out. Leviviricetes genome coverage unverified. No coordinate intersection.

### Canonical Leviviricetes panel

CHECKED · BOUNDED_PANEL · UNRESOLVED

MS2, Qβ, PP7, AP205 and Cute operator panel. 12 HSPs from 8 queries. 9 whole RefSeq genome and 3 broad genomic/3′-fold hits. 223/223 annotated Motif A loci overlap (336 polymerase loci). Conserved RdRp coding sequence plausibly explains similarity.

### 2023–2026 literature sweep

PARTIAL_COVERAGE · BOUNDED_SEARCH · UNRESOLVED

175 keyed records (173 distinct DOI-or-ID keys, including preprints and journal versions). Eight Crossref searches truncated at 75 rows each. Direct bioRxiv server window 25–26 December 2026 (two days), supplemented by topic and DOI searches. Absence cannot establish novelty.

## A424 · UNRESOLVED

### Rfam 15.2 (4,336 CMs)

PARTIAL_COVERAGE · STRICT_RAW_BATCH_PASS · UNRESOLVED

batch raw 0 (PASS), E_lib < 0.01 count 0. standalone NA (unavailable). Stage-1 NR98 overlaps 0/19. Batch GA 0.

### Fremin 2023 (10,006 CMs)

PARTIAL_COVERAGE · STRICT_RAW_BATCH_FAIL · RAW_ONLY_UNRESOLVED

batch raw 2 (FAIL), E_lib < 0.01 count 0, E_lib range 0.22648926571250777–0.22648926571250777. Seed blastn 2/2, min E=0.3 (A424::s7, DNAVirus_5691, 8 nt), tblastx 2/2, min E=0.004 (A424::s7, DNAVirus_5691, 12 aa). standalone NA (unavailable). Stage-1 NR98 overlaps 2/19.

### Firth 2014 Synplot2

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_AND_POST_2014_TAXA · UNRESOLVED

PMID 25326325, approximately 700 RNA virus species. 0/19 NCBI creation dates by 2014 (none). 18/19 NC_073/074. No local coordinate intersection. Dates alone cannot establish species absence or homology.

### RNAStructuromeDB / ScanFold

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_COVERAGE_UNVERIFIED · UNRESOLVED

Europe PMC title/abstract query returned 0 records. Downloads request timed out. Leviviricetes genome coverage unverified. No coordinate intersection.

### Canonical Leviviricetes panel

CHECKED · BOUNDED_PANEL · UNRESOLVED

MS2, Qβ, PP7, AP205 and Cute operator panel. 0 HSPs from 0 queries.

### 2023–2026 literature sweep

PARTIAL_COVERAGE · BOUNDED_SEARCH · UNRESOLVED

175 keyed records (173 distinct DOI-or-ID keys, including preprints and journal versions). Eight Crossref searches truncated at 75 rows each. Direct bioRxiv server window 25–26 December 2026 (two days), supplemented by topic and DOI searches. Absence cannot establish novelty.

## A462 · UNRESOLVED

### Rfam 15.2 (4,336 CMs)

PARTIAL_COVERAGE · STRICT_RAW_BATCH_PASS · UNRESOLVED

batch raw 0 (PASS), E_lib < 0.01 count 0. standalone NA (unavailable). Stage-1 NR98 overlaps 0/14. Batch GA 0.

### Fremin 2023 (10,006 CMs)

PARTIAL_COVERAGE · STRICT_RAW_BATCH_FAIL · RAW_ONLY_UNRESOLVED

batch raw 2 (FAIL), E_lib < 0.01 count 0, E_lib range 0.6165541122173823–0.6165541122173823. Seed blastn 2/2, min E=0.013 (A462::s3, RNAVirus_824, 11 nt), tblastx 0/2. standalone NA (unavailable). Stage-1 NR98 overlaps 0/14.

### Firth 2014 Synplot2

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_AND_POST_2014_TAXA · UNRESOLVED

PMID 25326325, approximately 700 RNA virus species. 0/14 NCBI creation dates by 2014 (none). 14/14 NC_073/074. No local coordinate intersection. Dates alone cannot establish species absence or homology.

### RNAStructuromeDB / ScanFold

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_COVERAGE_UNVERIFIED · UNRESOLVED

Europe PMC title/abstract query returned 0 records. Downloads request timed out. Leviviricetes genome coverage unverified. No coordinate intersection.

### Canonical Leviviricetes panel

CHECKED · BOUNDED_PANEL · UNRESOLVED

MS2, Qβ, PP7, AP205 and Cute operator panel. 0 HSPs from 0 queries.

### 2023–2026 literature sweep

PARTIAL_COVERAGE · BOUNDED_SEARCH · UNRESOLVED

175 keyed records (173 distinct DOI-or-ID keys, including preprints and journal versions). Eight Crossref searches truncated at 75 rows each. Direct bioRxiv server window 25–26 December 2026 (two days), supplemented by topic and DOI searches. Absence cannot establish novelty.

## A602 · UNRESOLVED

### Rfam 15.2 (4,336 CMs)

PARTIAL_COVERAGE · STRICT_RAW_BATCH_PASS · UNRESOLVED

batch raw 0 (PASS), E_lib < 0.01 count 0. standalone NA (unavailable). Stage-1 NR98 overlaps 0/11. Batch GA 0.

### Fremin 2023 (10,006 CMs)

PARTIAL_COVERAGE · STRICT_RAW_BATCH_FAIL · RAW_ONLY_UNRESOLVED

batch raw 2 (FAIL), E_lib < 0.01 count 0, E_lib range 1.255938757519187–1.255938757519187. Seed blastn 2/2, min E=0.38 (A602::s10, RNAVirus_710, 8 nt), tblastx 2/2, min E=0.69 (A602::h6, RNAVirus_710, 11 aa). standalone NA (unavailable). Stage-1 NR98 overlaps 0/11.

### Firth 2014 Synplot2

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_AND_POST_2014_TAXA · UNRESOLVED

PMID 25326325, approximately 700 RNA virus species. 0/11 NCBI creation dates by 2014 (none). 11/11 NC_073/074. No local coordinate intersection. Dates alone cannot establish species absence or homology.

### RNAStructuromeDB / ScanFold

NOT_COVERED_OR_UNAVAILABLE · NOT_TESTED_NO_LOCAL_DB_COVERAGE_UNVERIFIED · UNRESOLVED

Europe PMC title/abstract query returned 0 records. Downloads request timed out. Leviviricetes genome coverage unverified. No coordinate intersection.

### Canonical Leviviricetes panel

CHECKED · BOUNDED_PANEL · UNRESOLVED

MS2, Qβ, PP7, AP205 and Cute operator panel. 0 HSPs from 0 queries.

### 2023–2026 literature sweep

PARTIAL_COVERAGE · BOUNDED_SEARCH · UNRESOLVED

175 keyed records (173 distinct DOI-or-ID keys, including preprints and journal versions). Eight Crossref searches truncated at 75 rows each. Direct bioRxiv server window 25–26 December 2026 (two days), supplemented by topic and DOI searches. Absence cannot establish novelty.
