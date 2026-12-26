# Literature & Prior Art Index

Answer claims about a paper from its actual text with page or section citations.
Every entry below carries an explicit verification tag:

| Tag | Meaning |
|---|---|
| `[verified full-text]` | Full text read during this audit; methods/numbers quoted below are from the text. |
| `[verified record+abstract]` | Bibliographic record confirmed against PubMed/Crossref **and** the published abstract read. Do **not** cite section numbers or internal figures from these without reading the full text first. |
| `[unread — verify before citing]` | Not yet verified. Do not cite. |

**Audit performed:** 2026-12-24/25 (Phase 1 `explore`, task `exp-lit`).
**Sources used:** NCBI E-utilities (`esearch`/`esummary`/`efetch`), Crossref REST API,
Europe PMC REST full-text API, Rfam FTP `database_files/`.
**Synthesis & strategic implications:** [`notes/prior_art_and_gaps.md`](notes/prior_art_and_gaps.md).

> ⚠️ **Two corrections to the previous version of this file are recorded in
> [§ Corrections](#corrections-to-the-pre-audit-seed-list).** The most important: CaCoFold-R3D is
> **Karan & Rivas**, not "Rivas & Eddy".

---

## 1. Covariation & Structured RNA Discovery (The Verification Oracle)

### R-scape — Rivas, Clements & Eddy (2017) `[verified record+abstract]`
*A statistical test for conserved RNA structure shows lack of evidence for structure in lncRNAs.*
**Nat Methods** 14(1):45–48. PMID [27819659](https://pubmed.ncbi.nlm.nih.gov/27819659/) · PMC5554622 · DOI [10.1038/nmeth.4066](https://doi.org/10.1038/nmeth.4066)

- Method: **R-scape** = "RNA Structural Covariation Above Phylogenetic Expectation". Quantitatively tests
  whether covariation in an input alignment supports a *proposed* conserved secondary structure.
- Headline application: finds **no statistically significant support** for the proposed structures of
  lncRNAs HOTAIR, SRA and Xist.
- **Load-bearing constraint for virdec:** R-scape *scores a structure on an alignment you supply*. It is a
  test, not a discovery engine, and it inherits every error in the alignment. See
  `notes/prior_art_and_gaps.md` §3.4 on alignment-power blindspots.
- Tool: `eddylab.org/R-scape`.

### CaCoFold — Rivas (2020) `[verified record+abstract]`
*RNA structure prediction using positive and negative evolutionary information.*
**PLoS Comput Biol** 16(10):e1008387. PMID [33125376](https://pubmed.ncbi.nlm.nih.gov/33125376/) · PMC7657543 · DOI [10.1371/journal.pcbi.1008387](https://doi.org/10.1371/journal.pcbi.1008387)

- **Cascade variation/covariation Constrained Folding**. Three ingredients: (i) uses significant covariation
  and removes covariation explainable by phylogeny; (ii) uses **negative** evolutionary information —
  base pairs that vary but do *not* significantly covary are **forbidden**; (iii) cascades probabilistic
  folding so that *all* positive base pairs land in one structure.
- Produces a nested structure from a maximal subset of positive pairs, then recursively adds the remaining
  positive pairs as alternative helices — pseudoknots, competing structures, base triples, non-antiparallel 3D contacts.
- Validation claim: predictions "consistent with structures modeled from crystallography".

### CaCoFold-R3D — Karan & Rivas (2025) `[verified record+abstract]`
*All-at-once RNA folding with 3D motif prediction framed by evolutionary information.*
**Nat Methods** 22(10):2094–2106. PMID [41044256](https://pubmed.ncbi.nlm.nih.gov/41044256/) · PMC12510878 · DOI [10.1038/s41592-025-02833-w](https://doi.org/10.1038/s41592-025-02833-w)
Preprints: bioRxiv [10.1101/2024.12.17.628809](https://doi.org/10.1101/2024.12.17.628809) · Res Sq [10.21203/rs.3.rs-5664139/v1](https://doi.org/10.21203/rs.3.rs-5664139/v1)

- **Authorship correction:** Akshay Karan & Elena Rivas (equal contribution). **Not** "Rivas & Eddy".
- A **probabilistic grammar** ("R3D grammars") predicting recurrent 3D motifs/modules jointly with secondary
  structure, over a sequence *or* an alignment. Covariation fixes the canonical helices (pseudoknots included);
  helix covariation then constrains the placement of the mostly **non-covarying** 3D motifs.
- Scope: >50 known motifs ("everything"), any non-helical loop including 3-/4-way and higher junctions
  ("everywhere"), one joint grammar ("all-at-once").
- **Direct relevance to virdec:** this is the strongest existing evidence that *probabilistic grammars over
  RNA structure* are a productive formalism in this field — and it is from the oracle's own lab. It is a
  grammar used **for folding a known alignment**, not for alignment-free homology detection across unaligned
  genomes. That gap is virdec's claimed niche; it is also a reviewer's first "why is this new?" question.

### Rfam 15 — Ontiveros-Palacios et al. (2025) `[verified record+abstract]`
*Rfam 15: RNA families database in 2025.*
**Nucleic Acids Res** 53(D1):D258–D267. PMID [39526405](https://pubmed.ncbi.nlm.nih.gov/39526405/) · PMC11701678 · DOI [10.1093/nar/gkae1023](https://doi.org/10.1093/nar/gkae1023)
Authors: Ontiveros-Palacios N, Cooke E, Nawrocki EP, Triebel S, Marz M, Rivas E, Griffiths-Jones S, Petrov AI, Bateman A, Sweeney B.

Verified contents of release 15.0:
- Rfamseq expanded to **26 106 genomes** (a **76%** increase), adding latest UniProt reference proteomes **and additional viral genomes**.
- **65** families improved using experimentally determined **3D structures**; **R-scape covariation analysis used to refine 26 families**.
- **14 new Hepatitis C Virus RNA families**; microRNA synchronisation with miRBase → **1603** miRNA families.
- **FULL alignments** introduced as a new data type.
- GO term coverage raised to 75% of families.

> **Scope correction.** The pre-audit note described Rfam 15 as an "expanded viral ncRNA families" release.
> That overstates it. The *only* enumerated new viral families are the **14 HCV** ones; the viral contribution
> is otherwise an **Rfamseq genome-set** expansion, not a family expansion. See
> `notes/prior_art_and_gaps.md` §2.1 for the measured family census.

**Release drift — action required.** Rfam `CURRENT` is **15.2** as of this audit
(`version.txt` = `2026-12-21 | 4336 families | 132 clans | 15.2`). "Rfam 15" in `docs/spec.md` is ambiguous.
Phase 1 must pin an explicit release directory (`.../Rfam/15.0/`) in `data/manifests/`, never `CURRENT`.

---

## 2. Viral Structured RNA Scanning & Synonymous-Site Constraint (Direct Baselines)

### ScanFold — Andrews, Roche & Moss (2018) `[verified record+abstract]`
*ScanFold: an approach for genome-wide discovery of local RNA structural elements — applications to Zika virus and HIV.*
**PeerJ** 6:e6136. PMID [30627482](https://pubmed.ncbi.nlm.nih.gov/30627482/) · PMC6317755 · DOI [10.7717/peerj.6136](https://doi.org/10.7717/peerj.6136)

- Sliding analysis windows; **all base pairs from all windows are pooled and weighted by favourable folding**,
  yielding unique (non-conflicting) base pairing genome-wide instead of one model per window.
- Regions ranked by propensity to form unusually thermodynamically stable folds (z-score vs. randomised sequence).
- Recovers the known functional structures in ZIKV and HIV-1 and nominates additional regions.
- Data archived at RNAStructuromeDB (`structurome.bb.iastate.edu`).

### ScanFold 2.0 — Andrews, Rouse, O'Leary, Booher & Moss (2022) `[verified record+abstract]`
*ScanFold 2.0: a rapid approach for identifying potential structured RNA targets in genomes and transcriptomes.*
**PeerJ** 10:e14361. PMID [36389431](https://pubmed.ncbi.nlm.nih.gov/36389431/) · PMC9651051 · DOI [10.7717/peerj.14361](https://doi.org/10.7717/peerj.14361)

- Key change: the randomised-sequence folding energy is no longer explicitly computed but **estimated with a
  machine-learning model** → **>100-fold speedup** at high randomisation numbers.
- Re-evaluated on Zika, HIV and SARS-CoV-2; SARS-CoV-2 predictions compared against biochemical probing datasets.
- **This is the single most important baseline for H1's "naive MFE" arm** — and it is fast enough that
  "we couldn't run it at scale" is not an acceptable excuse.

### Synplot2 — Firth (2014) `[verified record+abstract]`
*Mapping overlapping functional elements embedded within the protein-coding regions of RNA viruses.*
**Nucleic Acids Res** 42(20):12425–12439. PMID [25326325](https://pubmed.ncbi.nlm.nih.gov/25326325/) · PMC4227794 · DOI [10.1093/nar/gku981](https://doi.org/10.1093/nar/gku981)

- Detects regions with a **statistically significant reduction in synonymous-site variability** — the signature
  of purifying selection on something *other than* the protein.
- Applied to alignments for **~700 RNA virus species**, identifying **hundreds** of such regions, many previously undescribed.
- Prior experimental verification of discoveries in selected viruses is cited by the author as validation of the technique.
- **Why this matters for virdec:** H2's synonymous-codon-preserving control is essentially *this paper's statistic
  used as a null*. Any in-ORF candidate virdec reports must be cross-checked against Firth's published regions,
  or a reviewer will ask whether virdec merely rediscovered them.

### RNAz — Washietl, Hofacker & Stadler (2005) `[verified record+abstract]`
*Fast and reliable prediction of noncoding RNAs.*
**PNAS** 102(7):2454–2459. PMID [15665081](https://pubmed.ncbi.nlm.nih.gov/15665081/) · PMC548974 · DOI [10.1073/pnas.0409169102](https://doi.org/10.1073/pnas.0409169102)

- Two components: (i) a structure-conservation measure from a consensus secondary structure; (ii) a
  thermodynamic stability z-score **normalised for both sequence length and base composition**, computed
  without sampling shuffled sequences.
- **Critical precedent for virdec's confound list:** the authors normalised away length and base composition
  *in 2005*. Any virdec compression statistic that is not similarly normalised will be dismissed. See
  `notes/prior_art_and_gaps.md` §3.2.

### RNAz 2.0 — Gruber, Findeiß, Washietl, Hofacker & Stadler (2010) `[verified record+abstract]`
*RNAz 2.0: improved noncoding RNA detection.*
**Pac Symp Biocomput** 2010:69–79. PMID [19908359](https://pubmed.ncbi.nlm.nih.gov/19908359/)
(No DOI in the Crossref/PubMed record; cite by PMID.)

### Infernal 1.1 — Nawrocki & Eddy (2013) `[verified record+abstract]`
*Infernal 1.1: 100-fold faster RNA homology searches.*
**Bioinformatics** 29(22):2933–2935. PMID [24008419](https://pubmed.ncbi.nlm.nih.gov/24008419/) · PMC3810854 · DOI [10.1093/bioinformatics/btt509](https://doi.org/10.1093/bioinformatics/btt509)

- Builds **covariance models** (profile SCFGs) of sequence + secondary structure from structurally annotated MSAs.
- v1.1's filter pipeline (accelerated profile-HMM + HMM-banded CM alignment) gives ~100× over v1.0 and
  ~10 000× over unfiltered CM search.
- **Note the formalism:** a CM *is* a stochastic context-free grammar. virdec is not introducing grammars to
  RNA homology search; it is proposing to *induce* them without an alignment. Frame the contribution accordingly.

### LocARNA — Will, Reiche, Hofacker, Stadler & Backofen (2007) `[verified record+abstract]`
*Inferring noncoding RNA families and classes by means of genome-scale structure-based clustering.*
**PLoS Comput Biol** 3(4):e65. PMID [17432929](https://pubmed.ncbi.nlm.nih.gov/17432929/) · PMC1851984 · DOI [10.1371/journal.pcbi.0030065](https://doi.org/10.1371/journal.pcbi.0030065)

- A fast variant of the **Sankoff** simultaneous-alignment-and-folding algorithm, scaled to several thousand sequences.
- Explicitly robust to input contaminated with unstructured/non-conserved sequence.
- Benchmarked on **Rfam seed alignments**, then applied to 3 332 predicted structured elements in
  *Ciona intestinalis*; recovers tRNA as a structure-based class and proposes novel ncRNA classes.
- **This is the "structure-aware clustering of Rfam seeds" benchmark design virdec's H1 is re-running.** Read the
  full text before claiming a novel evaluation protocol.

### LocARNA-P — Will, Joshi, Hofacker, Stadler & Backofen (2012) `[verified record+abstract]`
*LocARNA-P: accurate boundary prediction and improved detection of structural RNAs.*
**RNA** 18(5):900–914. PMID [22450757](https://pubmed.ncbi.nlm.nih.gov/22450757/) · PMC3334699 · DOI [10.1261/rna.029041.111](https://doi.org/10.1261/rna.029041.111)

- Motivation quoted: existing methods "rely on sequence-based multiple sequence alignments, which **regularly
  misalign RNA structure**" — the twilight-zone problem, stated by the field in 2012.
- Introduces **STARs** (structure-based alignment reliabilities), columnwise and global.
- Measured gains: improves RNAz boundary prediction **~3×** (median deviation 47 nt → 13 nt); post-processing
  RNAz with the STAR score lifts discrimination from **AUC 0.71 → 0.87**.
- **Use these as the bar for H1 effect sizes.** An AUC improvement smaller than LocARNA-P's 2012 result is not
  a publishable twilight-zone advance.

### GraphClust — Heyne, Costa, Rose & Backofen (2012) `[verified record+abstract]`
*GraphClust: alignment-free structural clustering of local RNA secondary structures.*
**Bioinformatics** 28(12):i224–i232. PMID [22689765](https://pubmed.ncbi.nlm.nih.gov/22689765/) · PMC3371856 · DOI [10.1093/bioinformatics/bts224](https://doi.org/10.1093/bioinformatics/bts224)

- **Linear-time, alignment-free** comparison/clustering of RNAs by sequence *and* structure; graph-kernel
  (NSPDK) features over structure graphs, hashed to a sparse vector.
- Scales to hundreds of thousands of sequences; cluster quality "comparable to state-of-the-art
  sequence-structure methods" at **several orders of magnitude** speedup.
- **⚠️ This is virdec's nearest methodological competitor for H1.** "Alignment-free structural clustering of RNA"
  is a solved-and-published framing. virdec must beat GraphClust/GraphClust2 head-to-head, not just BLASTn.

### GraphClust2 — Miladi, Sokhoyan, Houwaart, Heyne, Costa, Grüning & Backofen (2019) `[verified record+abstract]`
*GraphClust2: Annotation and discovery of structured RNAs with scalable and accessible integrative clustering.*
**GigaScience** 8(12):giz150. PMID [31808801](https://pubmed.ncbi.nlm.nih.gov/31808801/) · PMC6897289 · DOI [10.1093/gigascience/giz150](https://doi.org/10.1093/gigascience/giz150)

- Galaxy-packaged, integrates structure-probing data, handles large datasets.
- Ships an **off-the-shelf procedure for identifying locally conserved structure candidates in long RNAs** —
  i.e. the exact scanning task of H2, already productised.
- Demonstrates motif discovery "under the presence of biological and methodological biases" — read the full
  text for their bias-control design before writing virdec's.

---

## 3. Grammar Induction, Compression & RNA Trees (The Donor Field)

### Sequitur — Nevill-Manning & Witten (1997) `[verified record+abstract]`
*Identifying Hierarchical Structure in Sequences: A linear-time algorithm.*
**J Artif Intell Res (JAIR)** 7:67–82. DOI [10.1613/jair.374](https://doi.org/10.1613/jair.374)
Earlier/related: *Linear-time, incremental hierarchy inference for compression*, DCC '97, pp. 3–11, DOI [10.1109/dcc.1997.581951](https://doi.org/10.1109/dcc.1997.581951).

- Online, linear-time CFG inference maintaining two invariants: **digram uniqueness** (no adjacent symbol pair
  appears twice in the grammar) and **rule utility** (every non-start rule is used ≥2×).
- Not indexed in PubMed; cite the JAIR DOI.

### Re-Pair — Larsson & Moffat (2000) `[verified record+abstract]`
*Off-line dictionary-based compression.*
**Proceedings of the IEEE** 88(11):1722–1732. DOI [10.1109/5.892708](https://doi.org/10.1109/5.892708)
Conference version: *Offline dictionary-based compression*, DCC '99, pp. 296–305, DOI [10.1109/dcc.1999.755679](https://doi.org/10.1109/dcc.1999.755679).

- Offline greedy: repeatedly replace the **most frequent digram** with a new non-terminal until no replacement
  reduces representation cost.
- **Cite the 2000 Proc. IEEE paper for the journal version and the 1999 DCC paper for the algorithm's debut** —
  the pre-audit list gave only "Larsson & Moffat (2000)", which is the journal version.

### TreeRePair — Lohrey, Maneth & Mennicke (2013) `[verified record+abstract]`
*XML tree structure compression using RePair.*
**Information Systems** 38(8):1150–1167. DOI [10.1016/j.is.2013.06.006](https://doi.org/10.1016/j.is.2013.06.006)
Conference version: *Tree Structure Compression with RePair*, DCC 2011, pp. 353–362, DOI [10.1109/dcc.2011.42](https://doi.org/10.1109/dcc.2011.42).
Companion: Lohrey, Maneth & Noeth, *XML compression via DAGs*, ICDT 2013, pp. 69–80, DOI [10.1145/2448496.2448506](https://doi.org/10.1145/2448496.2448506).

- Grammar-based compression of **ordered ranked trees** (straight-line linear context-free tree grammars).
- Directly applicable to RNA secondary-structure trees — but see §3 of the synthesis note: **RNA tree grammar
  compression has already been published** (Zhao et al. 2015, below), so TreeRePair-on-RNA is not novel per se.

### RNAshapes / abstract shapes — Giegerich, Voss & Rehmsmeier (2004) `[verified record+abstract]`
*Abstract shapes of RNA.*
**Nucleic Acids Res** 32(16):4843–4851. PMID [15371549](https://pubmed.ncbi.nlm.nih.gov/15371549/) · PMC519098 · DOI [10.1093/nar/gkh779](https://doi.org/10.1093/nar/gkh779)

- Formalises **abstract shapes**: each shape is an equivalence class of similar structures with a
  minimum-free-energy representative.
- Measured result: for a given energy range the number of *shapes* is considerably smaller than the number of
  *structures*, and in all tested cases the **native structure was among the top shape representatives**.
- **This is the justification for virdec's structural alphabet**: shapes turn noisy near-degenerate MFE output
  into a small, discrete, grammar-friendly vocabulary.
- Companion tools (cite as appropriate, all `[verified record+abstract]`):
  - Steffen, Voß, Rehmsmeier, Reeder & Giegerich (2006) *RNAshapes: an integrated RNA analysis package based on abstract shapes*, **Bioinformatics** 22(4):500–503, DOI [10.1093/bioinformatics/btk010](https://doi.org/10.1093/bioinformatics/btk010)
  - Voß, Giegerich & Rehmsmeier (2006) *Complete probabilistic analysis of RNA shapes*, **BMC Biol** 4:5, PMID [16480488](https://pubmed.ncbi.nlm.nih.gov/16480488/), DOI [10.1186/1741-7007-4-5](https://doi.org/10.1186/1741-7007-4-5) — **shape probabilities**, i.e. a principled way to get a *distribution* over shapes per window rather than one MFE string.
  - Janssen & Giegerich (2015) *The RNA shapes studio*, **Bioinformatics** 31(3):423–425, PMID [25273103](https://pubmed.ncbi.nlm.nih.gov/25273103/), DOI [10.1093/bioinformatics/btu649](https://doi.org/10.1093/bioinformatics/btu649) — the maintained implementation; prefer this over the 2006 binary.

### NCD — Cilibrasi & Vitányi (2005) `[verified record+abstract]`
*Clustering by Compression.*
**IEEE Trans Inf Theory** 51(4):1523–1545. DOI [10.1109/tit.2005.844059](https://doi.org/10.1109/tit.2005.844059)

- Normalized Compression Distance: alignment-free, parameter-free similarity from any real compressor.
- **Already applied to viral genomes by the same authors:** Cilibrasi & Vitányi, *Fast Whole-Genome Phylogeny by
  Compression: the COVID-19 case* — preprints only as far as this audit could verify
  (bioRxiv [10.1101/2020.07.22.216242](https://doi.org/10.1101/2020.07.22.216242), TechRxiv
  [10.36227/techrxiv.14724741](https://doi.org/10.36227/techrxiv.14724741), Research Square
  [10.21203/rs.3.rs-851224/v1](https://doi.org/10.21203/rs.3.rs-851224/v1)). `[unread — verify before citing]`
  **No peer-reviewed version located.** If virdec cites NCD-on-viral-genomes as precedent, say "preprint".

---

## 4. Prior Art the Pre-Audit List Missed (added by this audit)

These were **not** in the seed list and materially change virdec's novelty claim. Full discussion in
[`notes/prior_art_and_gaps.md`](notes/prior_art_and_gaps.md) §1 and §2.

### ⚠️ Fremin, Bhatt & Kyrpides (2023) — 10 006 candidate structured RNAs in viruses and phages `[verified full-text]`
*Identification of over ten thousand candidate structured RNAs in viruses and phages.*
**Comput Struct Biotechnol J** 21:5630–5639. PMID [38047235](https://pubmed.ncbi.nlm.nih.gov/38047235/) · PMC10690425 · DOI [10.1016/j.csbj.2023.11.010](https://doi.org/10.1016/j.csbj.2023.11.010)
Code: https://github.com/bfremin-lbl/csRNAs-in-Viruses-and-Phage

**This is the closest competitor to H2 and it is not in Rfam.** Full methods/numbers in the synthesis note §1.1.
Non-negotiable consequence: **the H2 novelty audit must `cmsearch` against Fremin's 10 006 published covariance
models, not only against Rfam.** A candidate that is Rfam-negative but matches `DNAVirus_*`/`RNAVirus_*` is not novel.

### Weinberg-lineage comparative-genomics pipeline (the method Fremin reuses) `[verified record+abstract]`
- Weinberg Z, Barrick JE, Yao Z, Roth A, Kim JN, Gore J, Wang JX, Lee ER, Block KF, Sudarsan N, *et al.* (2007)
  *Identification of 22 candidate structured RNAs in bacteria using the CMfinder comparative genomics pipeline.*
  **Nucleic Acids Res** 35(14):4809–4819. PMID [17621584](https://pubmed.ncbi.nlm.nih.gov/17621584/) · DOI [10.1093/nar/gkm487](https://doi.org/10.1093/nar/gkm487)
- Fremin BJ & Bhatt AS (2021) *Comparative genomics identifies thousands of candidate structured RNAs in human microbiomes.*
  **Genome Biol** 22(1):100. PMID [33845850](https://pubmed.ncbi.nlm.nih.gov/33845850/) · DOI [10.1186/s13059-021-02319-w](https://doi.org/10.1186/s13059-021-02319-w)

### RNACompress — Liu, Yang, Chen, Bu, Zhang & Ye (2008) `[verified record+abstract]`
*RNACompress: Grammar-based compression and informational complexity measurement of RNA secondary structure.*
**BMC Bioinformatics** 9:176. PMID [18373878](https://pubmed.ncbi.nlm.nih.gov/18373878/) · PMC2335284 · DOI [10.1186/1471-2105-9-176](https://doi.org/10.1186/1471-2105-9-176)

- **Grammar-based compression of RNA sequence + secondary structure jointly**, and an *informational complexity*
  measure derived from the compressed size.
- Beats GenCompress, WinRAR and gzip on RNA structural data; the complexity measure is shown to track the
  **activity** of GTP-binding aptamers.
- **This is the closest published instance of virdec's core idea** ("compressibility of RNA structure as a
  functional signal"), 18 years old. virdec's differentiator must be *discovery across unaligned genomes*, not
  "compression measures RNA complexity".

### Zhao, Hayashida, Cao, Hwang & Akutsu (2015) — common grammar rules across RNA trees `[verified record+abstract]`
*Grammar-based compression approach to extraction of common rules among multiple trees of glycans and RNAs.*
**BMC Bioinformatics** 16:128. PMID [25907438](https://pubmed.ncbi.nlm.nih.gov/25907438/) · PMC4419412 · DOI [10.1186/s12859-015-0558-4](https://doi.org/10.1186/s12859-015-0558-4)

- Integer-programming methods (`MinSEOTGMul`, `MinSEUTGMul`) for the **minimum grammar generating multiple
  ordered/unordered trees**, applied to glycans **and RNA secondary structures**.
- Stated aim: "provide clues for the determination of hierarchical structures ... **beyond the extraction of
  frequent patterns**."
- **Consequence:** "shared grammar rules across multiple RNA structure trees" is published prior art. virdec's
  tree-grammar arm is an application at viral-genome scale, not a new idea.

### ⚠️ Cherniavsky & Ladner (2004) — grammar compression of DNA **fails** `[verified full-text]`
*Grammar-based Compression of DNA Sequences.* **University of Washington CSE Technical Report 2007-05-02**,
dated May 28 2004. PDF: https://personal.broadinstitute.org/neva/publications/dnasequitur.pdf
(Not in Crossref or PubMed. Cite as a UW CSE technical report.)

- Built **DNASequitur**: Sequitur extended with **reverse-complement uniqueness and utility** invariants, plus
  three grammar-encoding schemes and a custom arithmetic coder.
- **Measured result (Table 3, bits/symbol; baseline 2.0):**

  | Sequence | Sequitur | Marker | LZ77-style | bzip2 | arith | DNACompress |
  |---|---|---|---|---|---|---|
  | HUMDYSTROP | 2.34 | **2.20** | 2.20 | 2.18 | 1.95 | **1.91** |
  | HUMGHCSA | 1.86 | 1.74 | 1.77 | 1.73 | 2.00 | **1.03** |
  | MIPACGA | 2.16 | 2.10 | 2.10 | 2.12 | 1.88 | **1.86** |
  | MPOCPCG | 2.13 | 2.07 | 2.07 | 2.12 | 1.87 | **1.67** |
  | VACCG *(a complete virus genome)* | 2.11 | 2.06 | 2.06 | 2.09 | 1.92 | **1.76** |

  Their methods **fail to compress at all on 4 of 5 files** (>2 bits/symbol). The corpus is the
  Grumbach–Tahi benchmark set; the paper describes VACCG and HEHCMVCG only as "the complete genomes of two
  viruses" and does not name the species in text, so cite VACCG by locus, not by species.
- Verbatim conclusion: *"Though grammars are good at capturing long repetitions that occur far apart in the data,
  DNA does not seem to have enough exact matches for the grammars to exploit. Even when both exact matches and
  reverse complement matches are considered, there is simply not enough repetition to make up for the expansion
  that using a grammar causes."* And from the abstract: *"ultimately, our algorithm fails to achieve better
  compression than the best competitor."*
- Suggested future direction: **edit grammars** (`A → X[editop]`), citing Charikar et al. (STOC 2002).
- **This is the most important negative result in virdec's donor field, and one of its five reported test
  genomes is a complete virus genome.** It does *not* sink the project — it sharply constrains it. See synthesis note §1.3 and §3.1:
  the raw-nucleotide Re-Pair/Sequitur arm is a **known-weak baseline**, and virdec's bet must rest on
  *structural / abstract-shape* alphabets, approximate (edit) grammars, or both.

### Alignment-free RNA structural comparison (additional H1 baselines) `[verified record+abstract]`
- Kato Y, Gorodkin J & Havgaard JH (2017) *Alignment-free comparative genomic screen for structured RNAs using
  coarse-grained secondary structure dot plots.* **BMC Genomics** 18(1):935. PMID [29197323](https://pubmed.ncbi.nlm.nih.gov/29197323/) · DOI [10.1186/s12864-017-4309-y](https://doi.org/10.1186/s12864-017-4309-y)
  — **DotcodeR**: all-against-all window-pair scan between two genomes with no alignment, comparing
  coarse-grained dot plots at **string level**. Positioned by the authors as a **pre-filter**. Structurally the
  closest thing to "compare structure strings without aligning" that exists.
- Glouzon JS, Perreault JP & Wang S (2017) *The super-n-motifs model: a novel alignment-free approach for
  representing and comparing RNA secondary structures.* **Bioinformatics** 33(8):1169–1178. PMID [28088762](https://pubmed.ncbi.nlm.nih.gov/28088762/) · DOI [10.1093/bioinformatics/btw773](https://doi.org/10.1093/bioinformatics/btw773)
  — latent vector representation over motifs + adjacency relations; explicitly benchmarked **against ordered-tree,
  arc-annotated and string representations**; up to 4 orders of magnitude faster, handles pseudoknots and G4s.
  **Read this paper's comparison table before designing virdec's representation ablation — it has already been run.**
- Höchsmann M, Töller T, Giegerich R & Kurtz S (2003) *Local similarity in RNA secondary structures.*
  **Proc IEEE CSB** 2:159–168. PMID [16452790](https://pubmed.ncbi.nlm.nih.gov/16452790/) — RNAforester tree alignment (the alignment-based structural comparator to beat).
- Glouzon JS, Perreault JP & Ouangraoua A (2018) *aliFreeFold.* **Bioinformatics** 34(15):2615–2623. DOI [10.1093/bioinformatics/bty234](https://doi.org/10.1093/bioinformatics/bty234); Bossanyi MA *et al.* (2020) *aliFreeFoldMulti.* **NAR Genom Bioinform** 2(4):lqaa086. DOI [10.1093/nargab/lqaa086](https://doi.org/10.1093/nargab/lqaa086)

### Null-model and control tooling `[verified record+abstract]`
- **Rivas E & Eddy SR (2000)** *Secondary structure alone is generally not statistically significant for the
  detection of noncoding RNAs.* **Bioinformatics** 16(7):583–605. DOI [10.1093/bioinformatics/16.7.583](https://doi.org/10.1093/bioinformatics/16.7.583)
  — **the field's foundational negative result.** Read before writing any single-sequence anomaly score.
- Workman C & Krogh A (1999) *No evidence that mRNAs have lower folding free energies than random sequences with
  the same dinucleotide distribution.* **Nucleic Acids Res** 27(24):4816–4822. PMID [10572183](https://pubmed.ncbi.nlm.nih.gov/10572183/) · DOI [10.1093/nar/27.24.4816](https://doi.org/10.1093/nar/27.24.4816)
  — why the shuffle must preserve **dinucleotides**, not mononucleotides.
- Clote P, Ferré F, Kranakis E & Krizanc D (2005) *Structural RNA has lower folding energy than random RNA of the
  same dinucleotide frequency.* **RNA** 11(5):578–591. PMID [15840812](https://pubmed.ncbi.nlm.nih.gov/15840812/) · DOI [10.1261/rna.7220505](https://doi.org/10.1261/rna.7220505) — the partial rebuttal; the signal exists but is small.
- Jiang M, Anderson J, Gillespie J & Mayne M (2008) *uShuffle: a useful tool for shuffling biological sequences
  while preserving the k-let counts.* **BMC Bioinformatics** 9:192. PMID [18405375](https://pubmed.ncbi.nlm.nih.gov/18405375/) · DOI [10.1186/1471-2105-9-192](https://doi.org/10.1186/1471-2105-9-192)
- Gesell T & Washietl S (2008) *Dinucleotide controlled null models for comparative RNA gene prediction.*
  **BMC Bioinformatics** 9:248. PMID [18505553](https://pubmed.ncbi.nlm.nih.gov/18505553/) · DOI [10.1186/1471-2105-9-248](https://doi.org/10.1186/1471-2105-9-248)
  — **SISSIz**; shuffles *alignments* while controlling dinucleotide content and phylogeny. This is what Fremin
  et al. used for FDR. virdec needs it too (genome-level shuffling alone is not the same null).
- Washietl S, Findeiß S, Müller SA, Kalkhof S, von Bergen M, Hofacker IL, Stadler PF & Goldman N (2011)
  *RNAcode: robust discrimination of coding and noncoding regions in comparative sequence data.* **RNA**
  17(4):578–594. PMID [21357752](https://pubmed.ncbi.nlm.nih.gov/21357752/) · DOI [10.1261/rna.2536111](https://doi.org/10.1261/rna.2536111)
  — the standard coding/non-coding discriminator for in-ORF candidates.

---

## 5. Novelty Watchlist — 2023–2026 Viral Structured RNA Landscape

**Purpose.** Before any Phase 3/4 candidate is called novel it must be checked against *every* resource in
§5.1, not just Rfam. Rfam 15 lags the literature by years, and the largest viral csRNA catalogue in existence
(Fremin 2023) was never deposited in Rfam.

### 5.1 Mandatory novelty-check resources (beyond Rfam `cmsearch`)

| # | Resource | What to run | Status |
|---|---|---|---|
| 1 | **Rfam** (pinned release) | `cmsearch` all CMs, `E < 0.01` | Required by `docs/spec.md` |
| 2 | **Fremin et al. 2023** — 10 006 viral/phage csRNAs (8 495 from IMG/VR + 1 511 from RNA-virus sets) | `cmsearch` their published `.cm` files (Supplementary Files 2, 4; GitHub repo) | **Added by this audit — was missing** |
| 3 | **Fremin & Bhatt 2021** — human-microbiome csRNAs | `cmsearch`; Fremin 2023 removed 71 overlaps with this set | **Added by this audit** |
| 4 | **Firth 2014 (Synplot2)** — synonymous-constraint regions across ~700 RNA virus species | coordinate overlap for in-ORF candidates | **Added by this audit** |
| 5 | **RNAStructuromeDB / ScanFold results** (ZIKV, HIV, SARS-CoV-2, RSV…) | coordinate overlap | **Added by this audit** |
| 6 | **PubMed + bioRxiv** 2023–2026 keyword sweep | per-candidate literature audit | Required by `docs/spec.md` §5.5 |

### 5.2 Verified 2023–2026 landmarks `[verified record+abstract]`

**Discovery-corpus expansions (these are where H2's isolate diversity will come from):**
- **Neri U, Wolf YI, Roux S, Camargo AP, … Krupovic M, Dolja VV, Kyrpides NC, Koonin EV, Gophna U (2022)**
  *Expansion of the global RNA virome reveals diverse clades of bacteriophages.* **Cell** 185(21):4023–4037.e18.
  PMID [36174579](https://pubmed.ncbi.nlm.nih.gov/36174579/) · DOI [10.1016/j.cell.2022.08.023](https://doi.org/10.1016/j.cell.2022.08.023)
- **Zayed AA, Wainaina JM, Dominguez-Huerta G, … Sullivan MB (2022)** *Cryptic and abundant marine viruses at
  the evolutionary origins of Earth's RNA virome.* **Science** 376(6589):156–162.
  PMID [35389782](https://pubmed.ncbi.nlm.nih.gov/35389782/) · DOI [10.1126/science.abm5847](https://doi.org/10.1126/science.abm5847)
- **Hou X, He Y, Fang P, … Holmes EC, Li ZR, Shi M (2024)** *Using artificial intelligence to document the
  hidden RNA virosphere.* **Cell** 187(24):6929–6942.e16.
  PMID [39389057](https://pubmed.ncbi.nlm.nih.gov/39389057/) · DOI [10.1016/j.cell.2024.09.027](https://doi.org/10.1016/j.cell.2024.09.027)
  — **LucaProt**; **161 979** candidate RNA virus species and **180 supergroups** from 10 487 metatranscriptomes;
  genomes up to **47 250 nt**.
- **Edgar RC, Taylor B, Lin V, … (2022)** *Petabase-scale sequence alignment catalyses viral discovery.*
  **Nature** 602(7895):142–147. PMID [35082445](https://pubmed.ncbi.nlm.nih.gov/35082445/) · DOI [10.1038/s41586-021-04332-2](https://doi.org/10.1038/s41586-021-04332-2) — **Serratus**.
- **Chikhi R, … Babaian A (2025)** *Logan: Planetary-Scale Genome Assembly Surveys Life's Diversity.*
  bioRxiv [10.1101/2024.07.30.605881](https://doi.org/10.1101/2024.07.30.605881) `[unread — verify before citing]`

**Novel structured-RNA / viroid-like agents (prime rediscovery hazards):**
- **Zheludev IN, Edgar RC, Lopez-Galiano MJ, de la Peña M, Babaian A, Bhatt AS, Fire AZ (2024)**
  *Viroid-like colonists of human microbiomes.* **Cell** 187(23):6521–6536.e18.
  PMID [39481381](https://pubmed.ncbi.nlm.nih.gov/39481381/) · DOI [10.1016/j.cell.2024.09.033](https://doi.org/10.1016/j.cell.2024.09.033)
  — **"Obelisks"**: circular, rod-like predicted-RNA-secondary-structure elements. Follow-ups:
  López-Simón J *et al.* (2025) **ISME J** DOI [10.1093/ismejo/wraf033](https://doi.org/10.1093/ismejo/wraf033) (ocean; exceed RNA-virus abundance in the prokaryotic fraction);
  Urayama SI *et al.* (2026) **Nat Commun** DOI [10.1038/s41467-026-71096-6](https://doi.org/10.1038/s41467-026-71096-6) (hot springs; superfamily expansion);
  Maddamsetti R *et al.* (2025) **J Mol Evol** DOI [10.1007/s00239-025-10250-y](https://doi.org/10.1007/s00239-025-10250-y).
- **Kuhn JH, … Turina M (2024)** *Ambiviricota, a novel ribovirian phylum for viruses with viroid-like properties.*
  **J Virol** DOI [10.1128/jvi.00831-24](https://doi.org/10.1128/jvi.00831-24)
- **Gezelle JG, Korn SM, McDonald JT, … Wimberly BT, Steckelberg AL (2025)** *A conserved viral RNA fold enables
  nuclease resistance across kingdoms of life.* **Nucleic Acids Res** 53(16):gkaf840.
  PMID [40884403](https://pubmed.ncbi.nlm.nih.gov/40884403/) · DOI [10.1093/nar/gkaf840](https://doi.org/10.1093/nar/gkaf840)
  — ⭐ **The single best motivating citation for virdec's thesis.** A plant-virus xrRNA and a human flavivirus
  xrRNA share a core "protective ring" motif **"despite lacking sequence similarity"**; the authors identify
  **hundreds** of related structures across multiple virus families. Structure conserved, sequence gone — the
  twilight zone, demonstrated.
- **Langeberg CJ, … Kieft JS (2025)** *Tick-borne flavivirus exoribonuclease-resistant RNAs contain a double loop
  structure.* **Nat Commun** DOI [10.1038/s41467-025-59657-7](https://doi.org/10.1038/s41467-025-59657-7)

**Per-virus conserved-structure surveys (saturation evidence — do not re-scan these):**
- **Triebel S, Lamkiewicz K, Ontiveros N, Sweeney B, Stadler PF, Petrov AI, Niepmann M, Marz M (2024)**
  *Comprehensive survey of conserved RNA secondary structures in full-genome alignment of Hepatitis C virus.*
  **Sci Rep** 14(1):15145. PMID [38956134](https://pubmed.ncbi.nlm.nih.gov/38956134/) · DOI [10.1038/s41598-024-62897-0](https://doi.org/10.1038/s41598-024-62897-0)
  — 57 representative genomes chosen by k-mer clustering + dimension reduction; conserved structure concentrated
  in the **core coding region, C-terminal NS5A and NS5B**, and "largely absent from other regions".
  **This survey is the direct upstream source of Rfam 15's 14 new HCV families** (shared authorship with Rfam 15).
  HCV is saturated; treat it as positive control only.
- **Dabiri DK, Rouse WB, Moss WN (2025)** *Identification of conserved RNA secondary structures in human
  respiratory syncytial virus A (hRSV A).* **NAR Genom Bioinform** 7(4):lqaf193.
  DOI [10.1093/nargab/lqaf193](https://doi.org/10.1093/nargab/lqaf193)
  — ScanFold + RNAfold; **123** stable structures in the antigenome, **113** in the genome (103 and 98
  structurally conserved); uses stem-vs-loop **transition/transversion ratios** as an orthogonal evidence channel.
  ⭐ Note the ti/tv idea — a cheap, alignment-light conservation signal worth adding to virdec's evidence stack.
- **Hernández-Marín M, … Gallego J (2024)** *Sarbecovirus programmed ribosome frameshift RNA element folding
  studied by NMR spectroscopy and comparative analyses.* **Nucleic Acids Res** 52.
  DOI [10.1093/nar/gkae704](https://doi.org/10.1093/nar/gkae704)
- SARS-CoV-2 structurome work (Rouskin, Moss, Incarnato labs) — coronaviruses are **saturated**; see synthesis §2.2.

**Phase 4 Kill-Check #5 additions — *Leviviricetes* / ssRNA phage RNA structure & provenance (archived in `experiments/20261226-phase4-novelty/outputs/literature_queries.json`) `[verified record+abstract]`:**
- **Villarreal DA, Makasarashvili N, Kapoor A, Root M, Campbell M *et al.* (2026)** *Screening metatranscriptomes for ultrastable RNA secondary structures reveals hidden bacteriophages and novel capsid nanomaterials.* **bioRxiv** (2026-04-07). PMID [41993428](https://pubmed.ncbi.nlm.nih.gov/41993428/) · DOI [10.64898/2026.04.05.716407](https://doi.org/10.64898/2026.04.05.716407) — independently demonstrates that extreme genomic RNA secondary-structure stability distinguishes ssRNA bacteriophages (*Leviviricetes*) from background metatranscriptomic contigs (directly relevant to H3 and H2).
- **Kim JS, Shenasa H, Fire AZ, Martinez NM (2026)** *A host enzyme pseudouridylates an RNA bacteriophage genome and accelerates virus production.* **bioRxiv** (2026-10-16). PMID [42999053](https://pubmed.ncbi.nlm.nih.gov/42999053/) · DOI [10.64898/2026.10.15.759028](https://doi.org/10.64898/2026.10.15.759028) — nanopore direct RNA sequencing of MS2 genomic RNA modifications and structure-linked replication effects.
- **Rastandeh A, Makasarashvili N, Dhaliwal HK, Baker S, Subramanian S *et al.* (2025)** *Measuring the selective packaging of RNA molecules by viral coat proteins in cells.* **PNAS** (2025-08-19). PMID [40789029](https://pubmed.ncbi.nlm.nih.gov/40789029/) · DOI [10.1073/pnas.2505190122](https://doi.org/10.1073/pnas.2505190122) — in-cellulo MS2 selective RNA packaging and distributed hairpin packaging-signal architecture.
- **Bukina V & Božič A (2024)** *Context-dependent structure formation of hairpin motifs in bacteriophage MS2 genomic RNA.* **Biophys J** (2024-10-01). PMID [39118324](https://pubmed.ncbi.nlm.nih.gov/39118324/) · DOI [10.1016/j.bpj.2024.08.004](https://doi.org/10.1016/j.bpj.2024.08.004) — surveys context-dependent hairpin folding across MS2 genomic windows including the RdRp coding region.
- **Lobodin KV, Chetverina HV, Chetverin AB (2024)** *Probing the legitimate initiation of RNA synthesis by Qβ replicase with oligonucleotide primers.* **FEBS Lett** (2024-03). PMID [38408766](https://pubmed.ncbi.nlm.nih.gov/38408766/) · DOI [10.1002/1873-3468.14833](https://doi.org/10.1002/1873-3468.14833) — functional probing of Qβ replicase-interacting template hairpins.
- **Callanan J, Stockdale SR, Adriaenssens EM, Kuhn JH, Rumnieks J *et al.* (2021)** *Leviviricetes: expanding and restructuring the taxonomy of bacteria-infecting single-stranded RNA viruses.* **Microb Genom** 7(11):000686. PMID [34747690](https://pubmed.ncbi.nlm.nih.gov/34747690/) · DOI [10.1099/mgen.0.000686](https://doi.org/10.1099/mgen.0.000686) — TPA taxonomy source underlying RefSeq Viral 238 *Leviviricetes* accessions.
- **Callanan J, Stockdale SR, Shkoporov A, Draper LA, Ross RP *et al.* (2020)** *Expansion of known ssRNA phage genomes: From tens to over a thousand.* **Sci Adv** 6(6):eaay5981. PMID [32083183](https://pubmed.ncbi.nlm.nih.gov/32083183/) · DOI [10.1126/sciadv.aay5981](https://doi.org/10.1126/sciadv.aay5981) — primary metatranscriptomic expansion of ssRNA phages (alongside Starr *et al.* 2019 soil metatranscriptomes).

### 5.3 Rfam viral coverage — measured, this audit

Derived table: [`data/rfam15.2_virus_only_families.tsv`](data/rfam15.2_virus_only_families.tsv)
Script: [`notes/rfam_viral_census.py`](notes/rfam_viral_census.py) (snapshot URLs + sha256 in its docstring)

| Measure (Rfam 15.2, 2026-12-21) | Value |
|---|---|
| Total Rfam families / clans | 4 336 / 132 |
| Families touching ≥1 viral taxid | 363 |
| **Virus-only families** (every assigned taxid viral) | **144** |
| …of those, in an Rfam **clan** | **19** |
| `num_seed` min / **median** / mean / max | 2 / **4** / 16.6 / 338 |
| Virus-only families with `num_seed < 5` | **74 (51%)** |
| Virus-only families with `num_seed < 20` | 117 (81%) |
| Herpesvirus miRNA precursors among the 144 | 34 |
| Flaviviridae families that are HCV/pestivirus | 13 of 14 |
| …of those, sharing `num_seed` = 57 (one HCV alignment) | **9** |
| Leviviridae (ssRNA phage) families | **1** |

Interpretation and the consequences for H1's split, power and metrics: **`notes/prior_art_and_gaps.md` §2.1 and §3.5.**

---

## Corrections to the pre-audit seed list

1. **CaCoFold-R3D authorship.** Listed as "Rivas & Eddy (2024/2025)". Correct: **Karan A & Rivas E (2025)**,
   Nat Methods 22(10):2094–2106. Sean Eddy is not an author.
2. **Rfam 15 viral scope.** Listed as "expanded viral ncRNA families and Rfamseq viral integration". The paper
   enumerates only **14 new HCV families**; the broader viral change is an Rfamseq **genome-set** expansion
   (26 106 genomes, +76%). Do not claim a general viral family expansion.
3. **RNAshapes year/venue.** "Giegerich, Voss & Rehmsmeier (2004)" is correct — NAR 32(16):4843–4851. (The 2006
   *RNAshapes* software paper is Steffen *et al.*, Bioinformatics 22(4):500–503; do not conflate them.)
4. **Re-Pair citation.** The 2000 *Proceedings of the IEEE* paper is the journal version; the algorithm debuted
   at DCC '99. Cite both where the algorithm itself is the claim.
5. **Missing prior art.** Six categories of directly relevant prior work were absent: Fremin 2023 (viral csRNA
   catalogue), GraphClust/GraphClust2 (alignment-free structural clustering), RNACompress (grammar compression
   of RNA structure), Zhao 2015 (common grammar rules across RNA trees), Cherniavsky & Ladner 2004 (grammar
   compression of DNA **fails**), and the alignment-free RNA structure comparators (DotcodeR, super-n-motifs).
   All are now in §3–§4.
