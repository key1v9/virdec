# ADR-0001: Pin Rfam 15.2, Amend Novelty Kill-Check #1 (Fremin 2023), and Harden H1 Baselines

- **Date:** 2026-12-24
- **Phase:** `explore`
- **Status:** Accepted
- **Evidence:** [`literature/notes/prior_art_and_gaps.md`](../../literature/notes/prior_art_and_gaps.md), [`data/manifests/rfam_manifest.json`](../../data/manifests/rfam_manifest.json)

## Context

The Phase 1 literature audit (`exp-lit`) uncovered four findings that directly reshape our benchmark and discovery guardrails:

1. **Rfam release drift:** `Rfam CURRENT` is **15.2** (4,336 families, 132 clans), whereas `docs/spec.md` only specified "Rfam 15".
2. **Missing 2023 viral csRNA catalog:** Fremin, Bhatt & Kyrpides (2023, *CSBJ* 21:5630–5639) published **10,006 covariance models** of candidate structured RNAs across IMG/VR 3.0 (intergenic DNA viruses/phages) and NCBI/metatranscriptome RNA viruses, explicitly excluding Rfam. Checking only Rfam 15.2 would risk rediscovering published 2023 csRNAs. Crucially, Fremin et al.'s clustering pipeline relies on all-vs-all **HS-BLASTN with bit scores 20–200** (missing twilight-zone structural homologs below bit score 20) and skipped **in-ORF DNA phage** regions entirely.
3. **Donor-field negative result & structural baselines:** Cherniavsky & Ladner (2004) showed exact-match grammar compression (DNASequitur) fails to compress raw DNA/viral genomes (`>2.0 bits/symbol`), pointing to **abstract structural alphabets (RNAshapes)** and **approximate/edit grammars**. Meanwhile, **GraphClust / GraphClust2** (Heyne et al. 2012; Miladi et al. 2019) already established alignment-free flat graph-kernel clustering of RNA structures.
4. **Rfam viral seed structure:** Rfam 15.2 viral families have low median seed depth, 9 HCV families derived from a single 57-genome alignment (Triebel et al. 2024), and 34+ herpesvirus pre-miRNA hairpins.

## Decisions

1. **Pin Rfam 15.2** explicitly in all manifests and masking pipelines (`https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/`).
2. **Amend Kill-Check #1 (Known-Family Masking):** In addition to `cmsearch` against all 4,336 Rfam 15.2 CMs (`E < 0.01`), every Phase 3/4 candidate MUST also be screened against the **Fremin et al. (2023)** viral/phage csRNA covariance models (10,006 CMs) and checked for overlap against **Firth (2014) Synplot2** and published ScanFold/RNAStructuromeDB surveys.
3. **Harden H1 Baselines & Metrics:** In addition to BLASTn/k-mer and ScanFold-style MFE z-score, H1 MUST benchmark against **flat alignment-free structural baselines** (GraphClust2-style neighborhood graph-kernel / NSPDK features over MFE/Boltzmann graphs, RNAshapes frequency vectors, and structural NCD) and explicitly measure the fraction of true viral homolog pairs invisible to HS-BLASTN (`bit score < 20`, Fremin et al.'s threshold). Report macro-averaged per-family metrics (collapsing/stratifying HCV pseudo-replicates and herpesvirus miRNAs) and family-level bootstrap 95% CIs.
4. **Scope H1 Prototyping Arms:** Include (A) raw-nucleotide Re-Pair/Sequitur (negative baseline replicating Cherniavsky & Ladner 2004), (B) structural/RNAshapes-probability grammar induction, (C) tree-grammar / DAG compression on secondary-structure trees, (D) **approximate/edit grammar induction** over structural/dual alphabets, (E) dual coding+structure representation for in-ORF elements, and (F) flat structural NCD (separating compression from recursive hierarchy).
5. **Prioritize Phase 3 Discovery Targets:** Focus on documented gaps with high isolate diversity for R-scape power: (1) *Leviviricetes* ssRNA phages (only 1 Rfam family, 941 RefSeq genomes in Tier 1 + broad NCBI/metatranscriptome diversity) and (2) under-studied *Riboviria* & in-ORF viral/phage regions masked against both Rfam 15.2 and Fremin 2023.
