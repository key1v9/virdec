# virdec — Research Spec & Decision Page

> **How to read this page:** Every foundational decision below is proposed top-down, most basic first. Read until the first thing that feels wrong and override it—everything downstream adjusts. Once you're happy with this page, unleash the swarm.

---

## 1. Core Thesis & Research Questions

Existing discovery of viral structured RNAs (Rfam 15, R-scape/CaCoFold, Infernal, ScanFold) hits a **chicken-and-egg bottleneck**:
- **R-scape / CaCoFold** provide the gold-standard phylogenetic covariation test, *but require a pre-built Multiple Sequence Alignment (MSA)*.
- **Sequence alignment** collapses in the viral **twilight zone (`<55%` nucleotide identity)**, where rapidly mutating RNA viruses and phages preserve RNA secondary/tertiary structure while diverging heavily at the primary sequence level.
- **Single-sequence thermodynamic folding (MFE z-scores)** is noisy and blind to higher-order syntactic structure (modular multi-stem grammars, packaging signal repeats, long-range interactions, and dual coding+structure constraints).

**Cross-field bet (Compiler Theory & MDL → Viral Genomics):**  
Treat viral genomes (and their local/sampled structural representations, e.g., dot-bracket strings, abstract RNA shapes, or dual codon+structure streams) as **compiled bytecode**. Use **alignment-free grammar induction and minimum description length (MDL) compression** to extract recurring hierarchical "idioms" (non-terminal grammar rules) across unaligned viral genomes, then test whether those idioms cluster twilight-zone homologs and uncover unannotated functional RNA structures.

### Primary Falsifiable Hypotheses

| ID | Hypothesis | Falsification / Success Bar |
|---|---|---|
| **H1 (Twilight-Zone Recovery)** | Alignment-free grammar/MDL representations recover known viral Rfam families and cluster distant homologs (`<55%` sequence identity) better than primary-sequence baselines (BLASTn/MMseqs2/k-mer) and single-sequence MFE z-score baselines. | Measured by AUPRC / Recall@K / Adjusted Rand Index on a **locked, held-out** split of viral Rfam 15 families, with bootstrap 95% CIs. Must beat all baselines by a non-trivial margin on `<55%` identity pairs. |
| **H2 (De Novo Viral Dark Matter)** | Scanning unannotated regions of RefSeq RNA viruses and bacteriophages (after masking all known Rfam 15 hits via `cmsearch`) surfaces high-compression / recurrent grammar idioms that assemble into **novel, evolutionarily validated RNA structures**. | At least **3 independent candidate families** that: (a) have zero Rfam 15 `cmsearch` hit (`E > 0.01`), (b) pass **R-scape** covariation (`E < 0.05` on phylogenetic null, with sufficient alignment power), (c) clear dinucleotide- and codon-shuffled negative controls (`FDR < 0.01`), and (d) survive an independent literature novelty audit (PubMed/bioRxiv). |
| **H3 (Compression-Structure Coupling / Negative-Result Value)** | Even where novel families are scarce, MDL grammar-rule complexity profiles across viral genomes quantify where selection acts on *hierarchical syntactic constraint* vs. *raw thermodynamic stability*. | Clean, reproducible characterization across at least 3 distinct viral realms/families (e.g., *Riboviria* +ssRNA, -ssRNA, dsDNA/ssRNA phages) with ablation tables. |

---

## 2. Dataset Scope (100% Public, Local CPU-Friendly)

Starting small and clean beats drowning in terabytes:

1. **Positive-Control Gold Standard (Benchmark):**
   - **Rfam 15** viral RNA families (seed alignments + covariance models). Include diverse classes:
     - Flavivirus 3' UTR xrRNAs & dumbbells
     - Coronavirus 3' UTR s2m & programmed ribosomal frameshift (PRF) pseudoknots
     - Picornavirus IRES & cis-acting replication elements (CRE)
     - Tombusvirus / plant virus 3' CITEs
     - Leviviridae / ssRNA phage operator & packaging hairpins
   - **Strict split:** Partition Rfam viral families into `dev` (algorithm design/tuning) and `held_out` (touched **once** for H1 evaluation) *by viral family/clan* so homologous structures never leak across splits.

2. **Discovery Corpus (Unannotated Viral Dark Matter):**
   - **Tier 1 (Pilot — tens of MB, fast iteration):** NCBI **RefSeq Viral** complete RNA virus genomes (*Riboviria*, ~6,000–8,000 genomes) + RefSeq ssRNA/small DNA bacteriophages.
   - **Tier 2 (Scale-up if Tier 1 succeeds):** Targeted viral families from **NCBI GenBank / Serratus / IMG/VR** (especially under-studied RNA virus clades: *Nidovirales*, *Picornavirales*, *Tombusviridae*, *Leviviricetes* phages, *Bunyavirales*) to give R-scape enough evolutionary divergence/alignment depth to detect covariation!
   - *Important biological note:* R-scape needs **evolutionary variation** (an alignment of ~15–200 related-but-divergent isolates, not 1 sequence and not 100 identical isolates). The discovery pipeline must explicitly check **alignment power** (`R-scape` power analysis) so low-power clades aren't confused with negative results.

---

## 3. Local Compute & Tooling Envelope

- **Machine:** Apple M5, 10 CPU cores, 16 GB RAM, macOS (no GPU required, no paid LLM/API calls).
- **Primary languages:** Python 3.11 (`uv`) + optional Rust (`cargo` already installed) for fast grammar induction / k-mer / suffix-array / tree-compression inner loops.
- **External bioinformatics binaries** (installable locally via `conda`/bioconda or source build during `explore`):
  - **ViennaRNA** (`viennarna` Python bindings / `RNAfold`, `RNAplfold`, `RNAalifold`)
  - **Infernal** (`cmsearch`, `cmbuild`, `cmcalibrate`) — required for masking known Rfam 15 families and building covariance models for novel candidates
  - **R-scape** (and `CaCoFold`) — the non-negotiable phylogenetic covariation oracle
  - **MAFFT / LocARNA** (optional, for structural refinement of discovered candidate clusters)
  - *Fallback rule:* If any native macOS ARM64 binary (e.g., `R-scape`) needs compilation from source, build it cleanly from Eddy/Rivas lab release tarball and verify against R-scape's bundled test suite before trusting any p-value.

---

## 4. Candidate Method Space (Open to the Swarm)

Per the Bitter Lesson, this spec does **not** lock the swarm to a single algorithm. Promising families to prototype and benchmark head-to-head in `benchmark`:
- **String grammar induction** (Re-Pair, Sequitur, BPE/MDL) on:
  - Raw primary sequence (negative/baseline check)
  - Predicted local dot-bracket / RNA abstract shapes (`RNAshapes` levels 1–5)
  - Joint/factorized **sequence + base-pair-probability / accessibility** alphabets
  - **Dual-channel coding streams** (synonymous-site variation + local structure, to find functional RNAs embedded inside viral ORFs like frameshift signals and CREs)
- **Tree-grammar compression** (TreeRePair / DAG compression on RNA secondary structure trees)
- **Normalized Compression Distance (NCD) / Conditional MDL** across structural strings to cluster twilight-zone homologs without alignment
- **Stochastic Context-Free Grammar (SCFG) induction** / grammar-guided motif extraction

---

## 5. Adversarial Falsification Bar ("How We Prevent Fooling Ourselves")

Every claimed discovery must survive **five** kill checks run by an independent Skeptic agent:

1. **Known-Family Masking:** `cmsearch` against the full **Rfam 15** database (`E < 0.01`) + BLASTn/tBLASTx against known annotated viral CDS/motifs. Anything already in Rfam is a *positive control*, never a novel discovery.
2. **Dinucleotide-Preserving Shuffle Control:** Generate ≥100 dinucleotide-matched shuffled controls (Altschul-Erickson / `ushuffle`) per genomic locus. Grammar/MDL anomaly score must exceed the empirical null (`FDR < 0.01`, Benjamini-Hochberg across all scanned windows).
3. **Synonymous-Codon-Preserving Control (for in-ORF hits):** When a candidate overlaps a viral protein-coding gene, shuffle synonymous codons preserving amino-acid sequence, dinucleotide bias (CpG/UpA), and codon usage bias. If the signal disappears, it was protein-coding constraint, not RNA structure.
4. **Phylogenetic Covariation (R-scape):** Build alignments from independent viral isolates (excluding near-duplicates `>98%` identity). Require R-scape significant covarying base pairs (`E < 0.05` on the phylogenetic null, not just raw mutual information) and report R-scape's **power** metric.
5. **Literature & Repeat Audit:** Check candidates against tandem repeats, poly-A/low-complexity tracts, sequencing-adapter contamination, and recent PubMed/bioRxiv papers (2023–2026) that may not yet be curated in Rfam 15.

---

## 6. Phases & Exit Gates (Mirrored in `.swarm/events.jsonl` & GitHub Milestones)

| Phase | Goal | Exit Proof Gate |
|---|---|---|
| **1. `explore`** | Install/verify local bio tools (`ViennaRNA`, `Infernal`, `R-scape`), download RefSeq Viral + Rfam 15 viral subset with checksums, audit prior art (`literature/README.md`), and lock `dev` vs `held_out` Rfam splits. | Reproducible tool-verification script passes (`exit 0`); manifest checksums committed; locked split file hashed and frozen. |
| **2. `benchmark`** | Implement baselines (BLAST/k-mer, MFE z-score) + ≥3 distinct grammar-induction / MDL decompiler prototypes; evaluate on `dev`, then run **one** clean evaluation on `held_out` for **H1**. | All tests pass; reproducible benchmark table with 95% CIs; Skeptic audit confirms zero split leakage. |
| **3. `discover`** | Run the winning decompiler(s) across Rfam-masked viral dark matter (RefSeq RNA viruses & phages + expanded homologous clades for alignment depth) to generate ranked novel candidates. | Candidate catalog with exact genomic coordinates, grammar rules, compression scores, Rfam-15-negative verification, and alignments. |
| **4. `falsify`** | Independent Skeptic/Reviewer-2 gauntlet: run all 5 kill checks (dinucleotide null, synonymous-codon null, R-scape covariation + power, artifact/repeat checks, PubMed/bioRxiv novelty audit). | Zero open `critical` audit items in `.swarm/events.jsonl`; every surviving candidate has an explicit falsification dossier (and killed candidates are documented honestly). |
| **5. `paper`** | Synthesize surviving results (or a sharp, rigorous negative/characterization result under H3) into `paper/` with reproducible figure-generation scripts, full ablations, and Rfam-ready Stockholm alignments. | One command regenerates every table and figure from raw/derived artifacts; independent reproducibility check passes. |

---

## 7. Open Decisions (For You to Override Anytime)

1. **Scope of Tier 1 discovery corpus:** Defaulting to **RefSeq RNA viruses (*Riboviria*) + ssRNA/small DNA phages** first (small, high density of structured RNAs, rich isolate diversity for R-scape). *Override if you'd rather focus strictly on bacteriophages (IMG/VR) or strictly on human-pathogenic RNA viruses.*
2. **Rust vs. pure Python:** Allowing Python (`uv`) by default with Rust (`cargo`) optional only where profiling proves a bottleneck.
3. **What counts as "done":** A reproducible preprint draft in `paper/` + open-source benchmark & decompiler code + Rfam-ready candidate Stockholm alignments (or an honest, publishable characterization paper if H2 yields 0 surviving families after the Skeptic gauntlet).
