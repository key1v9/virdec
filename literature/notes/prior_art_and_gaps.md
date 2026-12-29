# Prior Art & Gaps — Phase 1 (`explore`) literature audit

**Task:** `exp-lit` · **Date:** 2026-12-24/25 · **Scope:** prior-art verification, 2023–2026 viral
structured-RNA novelty landscape, and baseline/confound design for Phase 2 (`benchmark`).
**Companion:** [`../README.md`](../README.md) holds the verified citation index. This note holds the
argument. Every bibliographic detail cited here is verified there; nothing below is cited from memory.

---

## TL;DR — the five things that change the plan

1. **H2's novelty bar is wrong as written.** `docs/spec.md` requires only "zero Rfam 15 `cmsearch` hit". But
   **Fremin, Bhatt & Kyrpides (2023)** already published **10 006 covariance models** of candidate structured
   RNAs from viruses and phages, explicitly *excluding* those already in Rfam. Rfam-negative ≠ novel.
   `cmsearch` against their CMs must become kill-check #1.
2. **But their pipeline has a precisely locatable blind spot, and it is exactly virdec's thesis.** Fremin et al.
   build homologous groups with all-versus-all **HS-BLASTN**, retaining only hits with **bit score between 20
   and 200**. Below 20 is undetectable; above 200 is discarded as too similar. Their own text concedes the
   tradeoff. Everything structurally homologous but BLASTN-invisible is outside their search space. **This is
   virdec's niche, and it is now stated in the competitor's own words.**
3. **Grammar compression of raw nucleotides is a published negative result** — Cherniavsky & Ladner (2004)
   failed to beat 2 bits/symbol on 4 of 5 genomes, one of them a complete virus genome. The raw-sequence Re-Pair/Sequitur
   arm in `docs/spec.md` §4 is therefore correctly labelled a *negative/baseline check* and must stay that way.
   virdec's bet has to rest on **structural / abstract-shape alphabets** and/or **approximate (edit) grammars**.
4. **The H1 positive-control benchmark is far smaller and shallower than the spec assumes.** Measured on Rfam
   15.2: only **144 virus-only families**, **median seed depth 4**, **51% with fewer than 5 seed sequences**,
   and only **19 in any clan**. Splitting "by family/clan" is not possible as written, R-scape has near-zero
   power on most viral seeds, and 95% CIs over ~100 families will be wide. H1's evaluation design needs
   rebuilding around **deep alignments virdec constructs itself**, not Rfam SEEDs.
5. **The strongest motivating result in the field landed in 2025 and is not yet in the spec.** Gezelle et al.
   (NAR 2025) show a plant-virus xrRNA and a human flavivirus xrRNA share a core "protective ring" motif
   **"despite lacking sequence similarity"**, with **hundreds** of related structures across virus families.
   That is the twilight-zone phenomenon demonstrated experimentally. Lead with it.

---

## 1. Grammar / compression × RNA structure — what already exists

### 1.1 The direct competitor for H2: Fremin, Bhatt & Kyrpides (2023) `[verified full-text]`

*Comput Struct Biotechnol J* 21:5630–5639 · DOI [10.1016/j.csbj.2023.11.010](https://doi.org/10.1016/j.csbj.2023.11.010) ·
code at https://github.com/bfremin-lbl/csRNAs-in-Viruses-and-Phage

**Corpus.**
- *DNA viruses:* **IMG/VR 3.0** — 2 377 994 contigs, 48 566 528 056 bp. MetaProdigal predicted 51 642 570 genes;
  **16 551 965 intergenic regions** (≥30 bp, contig ends ignored) totalling 2 640 080 124 bp.
- *RNA viruses:* ssRNA phages (Callanan et al. supplementary), RNA aquatic viruses (Zayed et al. 2022), **all NCBI
  Virus RNA-virus nucleotides as of March 2021 (3 367 662 sequences)**, and the Neri et al. 2022 five-fold virome
  expansion — combined **8 706 281 652 bp**. For RNA viruses they did **not** mask coding regions; the whole
  sequence was searched.

**Pipeline (identical for both corpora apart from gene masking).**
1. all-versus-all **HS-BLASTN**; keep hits ≥30 bp, **<100% identical**, **bit score ∈ [20, 200]**.
2. single-linkage clustering with **overcluster2** (Weinberg, unpublished) → 565 438 clusters (DNA) / 60 439 (RNA).
3. **CMfinder 0.4.1** structural alignment → 386 777 / 35 340 clusters with ≥1 candidate structure.
4. **RNAphylo** phylogenetic scoring, keep p-score ≥ 10 → 110 109 / 4 093 clusters.
5. **R-scape**, default settings, **E < 0.05**, keep ≥1 significant covarying pair → **52 780 / 2 827**.
6. **`cmsearch` E < 1×10⁻⁶** matching **≥3 unique regions**; de-duplicate by keeping the longest → 8 890 / 1 551.
7. Remove those already in **Rfam** (324 DNA, 40 RNA) and in Fremin & Bhatt 2021 human-microbiome set (71 DNA)
   → **8 495 + 1 511 = 10 006 novel csRNAs**.

**Results.** Lengths 29–151 nt (mean 67, median 65). 14 viral phyla; **6 796 in Uroviricota**; by realm
6 796 Duplodnaviria / 351 Varidnaviria / 71 Monodnaviria / 1 Anelloviridae / 1 398 unclassified. Of the 1 511
RNA-virus csRNAs, **670 likely coding** (BLASTx vs nr at E<0.05 and/or RNAcode p<0.05) and **841 likely
noncoding**. Transcriptional evidence (>20 RPKM, small RNA-seq, 4 human faecal samples) for **206**.
Recovered **364** structures already in Rfam as a sanity check, including Sarbecovirus-3UTR and HIV_GSL3.

**Controls.** FDR by shuffling ClustalW alignments with **SISSIz**, then re-running CMfinder + RNAphylo + R-scape:
18/8 495 (**FDR 0.0021**) for DNA viruses, 13/1 511 (**0.009**) for RNA viruses, 7/670 (0.01) coding, 6/841 (0.007)
noncoding.

**Author-stated limitations (near-verbatim).** (i) No experimental validation for the majority. (ii) *"high
false-negative rate considering that we employ stringent scoring metrics based on phylogeny and covariation. If a
structured RNA is strongly conserved or relatively rare, it will likely not be identified."* (iii) *"the
false-positive rate of our analysis is likely higher than our calculations. Random shuffling of alignments followed
by rescoring the structures is unlikely to model all biological features ... and does not represent the full
metagenomic search space."* They also state the FDR *"is likely substantially underestimated."* (iv) Function
cannot be assigned without experiment.

**Consequences for virdec — four of them, all actionable.**

| # | Consequence | Action |
|---|---|---|
| 1 | Rfam-negativity is insufficient for novelty. | Add their 10 006 CMs (Supplementary Files 2 & 4) to the Phase 3/4 masking step. Kill-check #1 in `docs/spec.md` §5 must be amended. |
| 2 | **Their homology detection is BLASTN bit-score-bounded (20–200).** They acknowledge *"some sequences may be too highly divergent and align poorly."* | This is H1's quantitative target. Phase 2 should measure, on the Rfam positive controls, **what fraction of true homologous pairs fall below HS-BLASTN bit score 20** — that number is virdec's addressable market, and it is a headline figure for the paper. |
| 3 | For DNA viruses they searched **intergenic regions only**. In-ORF structured RNAs in DNA viruses/phages were never examined. | A genuinely uncontested niche. Combined with the synonymous-codon null, this is arguably a *safer* H2 target than RNA viruses. |
| 4 | They require **≥3 unique `cmsearch` regions at E<1e-6** and **≥1 R-scape significant pair at E<0.05**. | Match or exceed these thresholds, or expect "weaker evidence than the 2023 catalogue" in review. |

### 1.2 Compression and grammars applied to RNA structure — already published

- **RNACompress** (Liu et al. 2008, BMC Bioinformatics 9:176) — grammar-based joint compression of RNA sequence +
  secondary structure, plus an **informational complexity** measure from compressed size, shown to track the
  activity of GTP-binding aptamers. *This is virdec's "compressibility of structure is a functional signal"
  premise, published in 2008.* virdec's novelty cannot be the premise; it must be **discovery across unaligned
  viral genomes at scale**.
- **Zhao, Hayashida, Cao, Hwang & Akutsu (2015)**, BMC Bioinformatics 16:128 — integer programming for the
  **minimum grammar generating *multiple* RNA/glycan trees**, explicitly aimed "beyond the extraction of frequent
  patterns". *"Common grammar rules shared across several RNA structure trees" is prior art.* The tree-grammar
  arm (TreeRePair/DAG) is an engineering scale-up, not a conceptual first.
- **CaCoFold-R3D** (Karan & Rivas 2025, Nat Methods) — a probabilistic grammar over RNA 3D motifs + secondary
  structure, from the oracle's own lab. Grammars over RNA structure are mainstream in this field. Note also that
  **Infernal's covariance models already are SCFGs**: virdec is proposing *induction without alignment*, which is
  the only defensible framing.
- **NCD on viral genomes** — Cilibrasi & Vitányi's COVID-19 whole-genome compression phylogeny exists only as
  preprints (bioRxiv/TechRxiv/Research Square) as far as this audit could verify. Cite as preprint, and note it
  operates on **raw nucleotides**, which §1.3 shows is the weak regime.

### 1.3 The donor field's own negative result: Cherniavsky & Ladner (2004) `[verified full-text]`

UW CSE Technical Report 2007-05-02 (dated 2004-05-28). They built **DNASequitur** — Sequitur plus
**reverse-complement uniqueness and utility** invariants — then optimised grammar encoding (marker and LZ77-style
symbol streams) and wrote a custom arithmetic coder. Measured bits/symbol against a 2.0 baseline:

| Sequence | Sequitur | Marker | LZ77-style | bzip2 | arith | DNACompress |
|---|---|---|---|---|---|---|
| HUMDYSTROP | 2.34 | 2.20 | 2.20 | 2.18 | 1.95 | **1.91** |
| HUMGHCSA | 1.86 | 1.74 | 1.77 | 1.73 | 2.00 | **1.03** |
| MIPACGA | 2.16 | 2.10 | 2.10 | 2.12 | 1.88 | **1.86** |
| MPOCPCG | 2.13 | 2.07 | 2.07 | 2.12 | 1.87 | **1.67** |
| **VACCG** (a complete virus genome) | 2.11 | 2.06 | 2.06 | 2.09 | 1.92 | **1.76** |

Their methods **expand** 4 of 5 files. Verbatim: *"Though grammars are good at capturing long repetitions that
occur far apart in the data, DNA does not seem to have enough exact matches for the grammars to exploit. Even
when both exact matches and reverse complement matches are considered, there is simply not enough repetition to
make up for the expansion that using a grammar causes."*

**Read this as a design constraint, not a refutation.** It says three useful things:
1. **Exact-match digram grammars are the wrong tool for raw nucleotides.** Expect the raw-sequence arm to lose.
   Keep it — `docs/spec.md` already calls it a negative/baseline check — and report it honestly as a *replication*
   of Cherniavsky & Ladner on viral genomes. A clean replication is a real contribution to §H3.
2. **The problem is inexactness.** DNACompress wins because it captures **approximate** matches. Their own
   recommended future direction is **edit grammars** (`A → X[editop]`, Charikar et al. STOC 2002).
   *Recommendation: treat edit/approximate grammars as a first-class prototype in Phase 2, not an afterthought.*
3. **Abstraction is the escape hatch.** Abstract shapes (Giegerich et al. 2004) collapse near-degenerate MFE
   structures into a small discrete vocabulary — precisely manufacturing the exact-repeat regularity that raw DNA
   lacks. The shape-probability machinery (Voß et al. 2006) gives a *distribution* over shapes per window, which
   is more robust than a single MFE string.

### 1.4 Alignment-free structural RNA comparison — the real H1 competitors

The pre-audit list framed H1's competitors as "BLASTn/MMseqs2/k-mer" and "MFE z-score". That understates the
field badly. The genuine state of the art is:

- **GraphClust** (Heyne et al. 2012) and **GraphClust2** (Miladi et al. 2019) — *linear-time, alignment-free*
  clustering of RNAs by sequence **and** structure via graph kernels; scales to 10⁵–10⁶ sequences; quality
  "comparable to state-of-the-art sequence-structure methods". GraphClust2 even ships an off-the-shelf
  **locally-conserved-structure discovery** procedure for long RNAs.
- **DotcodeR** (Kato, Gorodkin & Havgaard 2017) — all-against-all genomic window-pair scanning with **no
  alignment**, comparing coarse-grained secondary-structure **dot plots at string level**. Conceptually the
  nearest neighbour to "compare structure strings directly".
- **super-n-motifs** (Glouzon, Perreault & Wang 2017) — alignment-free vector representation of secondary
  structures over motifs + adjacency, **explicitly benchmarked against ordered-tree, arc-annotated and string
  representations**, up to 4 orders of magnitude faster, pseudoknot- and G4-aware.
- **LocARNA / LocARNA-P** (Will et al. 2007, 2012) — the alignment-based structural clustering gold standard,
  benchmarked on **Rfam seed alignments**, with the measured bar: RNAz boundary error 47→13 nt, discrimination
  AUC 0.71→0.87.

**Blunt assessment.** "Alignment-free structural clustering of RNA" is not an open problem; it is a 2012 paper with
a 2019 sequel. virdec's differentiators must be stated precisely and defended with measurements:

| Claimed differentiator | Does it survive contact with prior art? |
|---|---|
| Alignment-free | **No.** GraphClust (2012) is alignment-free. |
| Structure-aware, not sequence-only | **No.** GraphClust, LocARNA, DotcodeR all are. |
| **Hierarchical / recursive grammar structure** (multi-stem modular idioms, nested rules) rather than flat k-mer/graph-kernel features | **Plausibly yes.** Graph kernels use fixed-radius neighbourhood subgraphs; grammar induction recovers *recursive, variable-depth* rules. This is the one representational claim with real daylight. |
| **MDL/description-length as the objective**, rather than a similarity score fed to a clusterer | **Plausibly yes** — model selection is intrinsic rather than a tuned threshold. Note RNACompress (2008) already used compressed size as a complexity statistic, so cite it. |
| **Dual coding+structure alphabets** for in-ORF elements | **Yes, with a caveat.** No alignment-free structural clusterer handles this; but Firth's Synplot2 (2014) already mines the same signal with synonymous-site statistics, so position it as *complementary*, not *novel*. |

**Recommendation.** Rewrite H1's claim as *"hierarchical grammar/MDL representations beat flat alignment-free
structural features (graph kernels, shape-frequency vectors, NCD) in the `<55%` identity regime"*, and make
GraphClust2 the headline baseline. Beating only BLASTn would be a straw-man result and a reviewer will say so.

---

## 2. The 2023–2026 viral structured-RNA landscape

### 2.1 Rfam viral coverage — measured, not assumed

Script [`rfam_viral_census.py`](rfam_viral_census.py) · derived table
[`../data/rfam15.2_virus_only_families.tsv`](../data/rfam15.2_virus_only_families.tsv) · snapshot URLs and
sha256 in the script docstring. Rfam `CURRENT` = **15.2** (`version.txt`: `2026-12-21 | 4336 | 132 | 15.2`).
A family counts as *virus-only* when every NCBI taxid in Rfam's `family_ncbi` table resolves to a `Viruses…`
tax-string — conservative, so these are floors.

```
virus-only families ............... 144    (of 4336 total; 363 touch ≥1 viral taxid)
  ...in an Rfam clan ..............  19
num_seed  min / median / mean / max   2 / 4 / 16.6 / 338
  num_seed < 5 .................... 74 (51%)
  num_seed < 10 ................... 97 (67%)
  num_seed < 20 .................. 117 (81%)
```

RNA type: 71 `Cis-reg`, **35 `Gene; miRNA`**, 12 `Gene; sRNA`, 11 `Cis-reg; frameshift_element`,
8 `Cis-reg; IRES`, 4 `Gene; ribozyme`, 3 other.

Per-clade (top): **Herpesviridae 38**, Flaviviridae 14, Coronaviridae 13, Tombusviridae 11, **Suoliviridae 11**,
Virgaviridae 10, Picornaviridae 6, Retroviridae 5, Closteroviridae 4, Luteoviridae 4 … **Leviviridae 1**.

**Five consequences, each a direct hit on the current benchmark plan.**

1. **The "split by family/clan" rule in `docs/spec.md` §2.1 cannot be executed as written.** Only 19 of 144
   virus-only families belong to any clan. Splitting must be done by **virus taxon** plus an explicit
   **structure-identity check**, not by clan.
2. **There is a concrete, named leakage trap.** Rfam's coronavirus coverage is ten per-genus splits of *two*
   elements: `aCoV-5UTR / bCoV-5UTR / gCoV-5UTR / dCoV-5UTR / Sarbecovirus-5UTR` (clan **CL00116**) and the five
   matching 3'UTR families (clan **CL00117**). Put `bCoV-5UTR` in `dev` and `Sarbecovirus-5UTR` in `held_out`
   and the split is leaking by construction. Same pattern: `IRES_HCV`/`IRES_Pesti` (CL00017),
   `IRES_Cripavirus`/`IRES_Aparavirus` (CL00159). **Split on clans where they exist, and hand-audit the rest.**
3. **Rfam 15's viral expansion is HCV, and HCV is a pseudo-replication hazard.** **13 of the 14** Flaviviridae
   virus-only families are HCV/pestivirus (`IRES_HCV`, `HepC_CRE`, `HCV_SLVII`, `HCV_X3`, `HCV_ARF_SL`,
   `HCV_5BSL1`, `HCV_J750`, `HCV_SL588`, `HCV_SL669`, `HCV_SL8670`, `HCV_SL2531-SL2549`, `HCV_J7880`,
   `Pestivirus-3UTR-SLIV-SLII-BVDV-1`); the fourteenth is `DENV_SLA`.
   **Smoking gun:** nine of them (`HCV_SLVII`, `HCV_ARF_SL`, `HCV_5BSL1`, `HCV_J750`, `HCV_SL588`, `HCV_SL669`,
   `HCV_SL8670`, `HCV_SL2531-SL2549`, `HCV_J7880`) have **`num_seed` = 57 — exactly the "57 representative
   genomes" Triebel et al. (2024) selected.** These are nine structures carved out of *one* alignment of *one*
   virus species. Counting them as nine independent benchmark families inflates *n* ninefold.
   **Collapse the HCV set to a single benchmark unit, or report results with and without it.**
4. **Drop or quarantine the 34 herpesvirus miRNA precursors.** They are short hairpins from large dsDNA viruses
   with low isolate divergence — not twilight-zone structured RNAs, and they are 24% of the family count. Leaving
   them in lets a method win H1 by being good at miRNA hairpins.
5. **Median seed depth 4 means R-scape has essentially no power on most viral Rfam SEEDs.** Rfam SEEDs cannot
   serve as covariation positive controls, and 4-sequence families cannot test "clustering distant homologs".
   **H1 must build its own deep alignments** — `cmsearch` each family's CM against a large viral corpus
   (NCBI Virus / RefSeq Viral / the metatranscriptome sets in §2.3), deduplicate at >98% identity per the spec,
   and use *those* as the evaluation alignments. Rfam 15's new **FULL alignments** are the natural starting point.
   Note Rfam's own `num_full` is small (e.g. `Corona_pk3`: 52 seed, 28 full, 78 species) because full regions are
   restricted to the 26 106 Rfamseq genomes — so expansion beyond Rfamseq is required, not optional.

### 2.2 Saturated clades — do not expect novelty here

| Clade | Why it is saturated |
|---|---|
| **Coronaviridae / Nidovirales** | SARS-CoV-2 structurome mapped repeatedly by SHAPE-MaP/DMS-MaPseq and ScanFold; Rfam has per-genus 5'UTR and 3'UTR clans; sarbecovirus PRF element solved by NMR (Hernández-Marín et al. 2024). 13 Rfam families, 15 Nidovirales. |
| **Flaviviridae — HCV in particular** | Triebel et al. 2024 did a *full-genome* conserved-structure survey across 57 representative genomes and fed 14 new families straight into Rfam 15. Their finding that conserved structure is concentrated in core/NS5A/NS5B and *"largely absent"* elsewhere is itself a strong prior against new HCV discoveries. |
| **Flavivirus xrRNA / dumbbells** | Intense structural-biology attention 2023–2026 (Kieft, Steckelberg, Woodside, Gamarnik labs). Hundreds of related folds already enumerated by Gezelle et al. 2025. |
| **Picornavirus IRES** | Classified into types; type IV systematically reviewed 2024. 6 Rfam families + 9 Picornavirales. |
| **HIV-1 / retroviruses** | ScanFold's original demonstration target; packaging and frameshift elements extensively characterised. |
| **Human respiratory viruses (RSV, IAV)** | RSV scanned genome-wide by Dabiri, Rouse & Moss (2025): 123 + 113 stable structures. Influenza A probed in vivo (Mirska et al. 2023). |
| **Phage intergenic regions** | Fremin et al. 2023 — 8 495 candidates from IMG/VR intergenic space, 6 796 in Uroviricota. Plus the 11 Rfam **RAGATH** families (Suoliviridae). This is now a picked-over field. |

### 2.3 Under-studied viral dark matter with plausible R-scape power

Ranked by (isolate diversity available) × (Rfam/literature coverage absent) × (CPU-tractability on 10 cores/16 GB).

| Rank | Target | Case for it | Case against / risk |
|---|---|---|---|
| **1** | **Leviviricetes / ssRNA phages** (*Fiersviridae*, *Steitzviridae*, *Atkinsviridae* and the Neri 2022 clades) | **Rfam has exactly 1 Leviviridae family.** Neri et al. 2022 expanded ssRNA phage diversity enormously; thousands of isolates at wide divergence = real R-scape power. Genomes ~3.5–4.5 kb → trivially CPU-tractable. Known to carry operator hairpins, packaging signals, lysis-gene frameshift/readthrough elements. | Fremin's **RNA-virus** arm did include ssRNA phages and did *not* mask coding regions, so the intergenic-plus-coding space has had one pass at BLASTN bit-score 20–200. Must `cmsearch` against `RNAVirus_*` first. |
| **2** | **In-ORF regions of dsDNA phages (Caudoviricetes / Uroviricota)** | **Fremin et al. explicitly restricted the IMG/VR arm to intergenic regions** — coding regions of 2.38 M contigs were never searched. Vast, untouched, and the synonymous-codon null is exactly the right control. IMG/VR gives deep isolate sampling per group. | Needs the dual coding+structure alphabet to work; and the synonymous-codon control is the hardest of the five kill checks to get right. Protein-level constraint will generate many false positives. |
| **3** | **Tombusviridae / plant-virus 3′ CITEs beyond the described classes** | 11 Rfam families already (`Virus_CITE_1`–`_5`, `_8`, PTE, BTE…) proves the element class is real and diverse; CITEs are structurally varied but sequence-divergent — the twilight-zone signature. Good isolate sampling in GenBank. | Partially saturated; the described CITE classes are the obvious ones. Novel finds will be marginal variants, which reviewers will call re-descriptions. |
| **4** | **Ambiviricota / "Obelisk"-adjacent viroid-like agents** | Brand-new phylum (Kuhn et al. 2024); Obelisks expanding fast (ocean, hot springs, 2025–2026). Whole genome is structured RNA. | **Fast-moving rediscovery hazard** — three Obelisk follow-ups landed in 2025–2026 alone. Also often circular/rod-like, poorly served by linear window scanning. |
| **5** | **Bunyavirales / segmented −ssRNA panhandles & *Nidovirales* non-corona families** | Only 2 Rfam Bunyavirales families; terminal panhandles are a known structured element class with many segments × many isolates. | −ssRNA genomes are less structure-dense than +ssRNA; and segment termini are short, limiting what a grammar can find. |
| — | **Newly-discovered RdRP supergroups (LucaProt / Serratus / Logan)** | 161 979 candidate species, 180 supergroups, genomes to 47 250 nt. Completely unannotated for structure. | ⚠️ **Assembly-artifact and chimera risk**, plus unknown isolate redundancy. Covariation on metatranscriptome assemblies can be driven by assembly error. Treat as Tier 2 only, and only after the Tier 1 pipeline is validated. |

**Recommendation for Phase 3 scoping:** make **Leviviricetes** the primary H2 target and **in-ORF dsDNA phage
regions** the secondary. Both have the two properties H2 actually needs — isolate diversity sufficient for
R-scape power, and a documented gap in the competitor's search space.

---

## 3. Phase 2 (`benchmark`) — concrete recommendations

### 3.1 Representation arms to prototype

Ordered by expected information gain per CPU-hour, with the prior-art verdict attached.

| Arm | Representation | Prior-art verdict |
|---|---|---|
| **A (negative control)** | Re-Pair / Sequitur on **raw nucleotides** | Expected to lose — Cherniavsky & Ladner 2004. Keep as the honest baseline and a replication. |
| **B (primary bet)** | Grammar induction over **RNAshapes abstract shapes**, levels 1–5, from windowed folds | Shapes collapse MFE degeneracy into a discrete vocabulary (Giegerich 2004). Use **shape probabilities** (Voß 2006), not single MFE shapes. |
| **C** | **Tree grammar** (TreeRePair / DAG) on secondary-structure trees | Zhao et al. 2015 did minimum-grammar extraction over multiple RNA trees — cite it; the contribution is scale, not concept. |
| **D (differentiated)** | **Edit / approximate grammars** (`A → X[editop]`) over sequence *or* shapes | Cherniavsky & Ladner's own recommended fix for exactly the failure mode in arm A. Nobody appears to have tried it on RNA. **Highest novelty-per-risk.** |
| **E** | **Dual coding+structure stream** (synonymous-site variation × local structure) | Complementary to Synplot2 (Firth 2014); the only arm addressing in-ORF elements. |
| **F (reference)** | **NCD** on dot-bracket / shape strings | Cheap, parameter-free, and a fair stand-in for "compression without grammar". Lets you separate *compression* from *hierarchy* — which is the whole scientific question in H1. |

Arms **A vs F vs B** form the critical ablation: raw-vs-structural alphabet, and flat-compression-vs-grammar.
Run it; it answers H3 whether or not H1 succeeds.

### 3.2 Baselines for H1 — the fair set

**Tier 1 — must be in the table or the result is not credible:**
1. **GraphClust2** (Miladi et al. 2019) — the alignment-free sequence+structure clustering state of the art.
   *This is the comparison that decides whether H1 is publishable.*
2. **LocARNA / LocARNA-P** (Will et al. 2007, 2012) — the alignment-based structural clustering gold standard;
   their Rfam-seed benchmark is the protocol to mirror. Bar to beat: AUC 0.71→0.87 improvement scale.
3. **ScanFold 2.0** (Andrews et al. 2022) — the MFE z-score arm, in its fast form. No excuse for not running it.
4. **BLASTn / MMseqs2 / plain k-mer** — the primary-sequence floor. **Also instrument HS-BLASTN bit score** so
   you can report the fraction of true homolog pairs falling below Fremin's bit-score-20 threshold.

**Tier 2 — cheap, informative, and they pre-empt reviewer questions:**
5. **RNAz / RNAz 2.0** — structure conservation + base-composition-normalised z-score on alignments.
6. **Infernal `cmsearch`** with the family's own CM — the *ceiling*: what a curated SCFG achieves when you
   already know the answer. Any method near this ceiling is doing well; the gap at `<55%` identity is the story.
7. **DotcodeR** (Kato et al. 2017) and **super-n-motifs** (Glouzon et al. 2017) — alignment-free structural
   comparators; super-n-motifs' published comparison against tree/arc/string representations should be
   reproduced rather than re-invented.
8. **RNAforester** (Höchsmann et al. 2003) — tree-alignment similarity, the structural-distance reference.

### 3.3 Metrics and statistics

- Report **AUPRC** (not just AUROC — homologous pairs are a small positive class) and **Recall@K**, stratified
  into identity bins: `>80%`, `55–80%`, `35–55%`, `<35%`. **The `<55%` bins are the claim**; the rest is sanity.
- **ARI / AMI** for clustering, but bootstrap **by family, not by sequence pair** — pairs within a family are not
  independent and pair-level bootstrapping will produce fraudulently narrow CIs.
- With only ~144 virus-only families (fewer after the exclusions in §2.1), **95% CIs will be wide**. Say so up
  front and power the comparison accordingly: paired per-family deltas against baselines, with a sign test or
  Wilcoxon signed-rank, will have far more power than comparing two pooled AUPRCs.
- Correct for multiple testing across methods × identity bins (Benjamini–Hochberg), and **pre-register the
  primary endpoint** before touching `held_out`.

### 3.4 Confounds and reviewer pitfalls to pre-empt

Each of these has killed a published RNA-structure claim. Build the control in before, not after.

1. **GC content / base composition → MFE *and* compressibility.** GC-rich sequence folds more stably *and*
   compresses differently. RNAz normalised for base composition in **2005**; an uncorrected compression statistic
   will be rejected. *Control:* report scores against GC-matched and dinucleotide-matched nulls, and show the
   score is not monotone in GC across the genome.
2. **Length → compression ratio.** Compression ratio improves with input length (dictionary amortisation); NCD is
   notoriously length-sensitive. *Control:* fixed-length windows, length-stratified reporting, and explicit
   length-vs-score plots. Never compare raw compressed sizes across unequal lengths.
3. **Dinucleotide bias, especially CpG/UpA in viruses.** Viral genomes have strong, host-driven CpG/UpA
   suppression that mimics structural signal. *Control:* Altschul–Erickson / **uShuffle** dinucleotide-preserving
   shuffles (≥100 per locus) — already in `docs/spec.md` §5.2, and correctly so.
4. **Alignment shuffling ≠ genome shuffling.** Fremin et al. used **SISSIz** (alignment-level, dinucleotide- and
   phylogeny-controlled) and still judged their FDR *"likely substantially underestimated"* because they shuffled
   only the sequences the candidates came from, not the full search space. *Control:* run **both** nulls —
   SISSIz on alignments and uShuffle on whole genomic windows — and report both FDRs.
5. **Protein-coding constraint masquerading as RNA structure.** *Control:* synonymous-codon-preserving shuffles
   preserving amino-acid sequence, codon usage *and* dinucleotide bias; plus **RNAcode** and BLASTx vs nr, as
   Fremin et al. did. Cross-check in-ORF hits against **Synplot2**'s published regions.
6. **Repeats and low complexity.** Grammar compressors are *designed* to find repeats — tandem repeats, poly-A,
   homopolymer tracts and terminal repeats will dominate the top of any MDL ranking. *Control:* mask with
   `dustmasker`/TRF **before** induction, and report what fraction of top-ranked idioms are low-complexity. This
   is virdec's single most likely embarrassing failure mode; test it on day one.
7. **R-scape alignment-power blindspots.** Absence of significant covariation is *not* absence of structure —
   it is routinely absence of power. R-scape reports power explicitly; `docs/spec.md` §2.2 already requires it.
   Two additions: (i) report the **power distribution** for every candidate, not just the E-value, so a
   low-power negative is never reported as a negative; (ii) note Fremin et al.'s own admission of a **high
   false-negative rate** for *"strongly conserved or relatively rare"* structures — a perfectly conserved
   functional element has no covariation to find.
8. **Rfam family-size imbalance and pseudo-replication.** Median seed depth 4; 14 HCV families from one virus;
   10 coronavirus families covering 2 elements; 34 herpesvirus miRNA hairpins. *Control:* collapse to
   independent benchmark units, weight per-family rather than per-sequence, and report per-clade breakdowns.
9. **Structural fold homology vs. sequence homology — define the ground truth.** Gezelle et al. 2025 show
   xrRNAs sharing a core fold *"despite lacking sequence similarity"*. So "same Rfam family" and "same fold" are
   **different labels**, and H1's metric depends on which you use. *Decide and state it before tuning:* if the
   target is fold recovery, Rfam clans (and CL00116/CL00117-style groupings) are the label, not families.
10. **Near-duplicate isolates.** Public viral sequence sets are dominated by near-identical clinical isolates
    (SARS-CoV-2 above all). Both clustering metrics and covariation tests inflate on redundancy.
    *Control:* the `>98%` identity dereplication in `docs/spec.md` §5.4, applied **before** any metric.
11. **Discovery-corpus assembly artifacts.** Metatranscriptome assemblies (LucaProt, Serratus, Logan) carry
    chimeras and mis-assemblies that can generate spurious covariation. *Control:* keep Tier 2 corpora out of
    the primary H2 claim, or require read-level support.
12. **Splitting before tuning.** `docs/spec.md` already locks this. Enforce it mechanically: hash the split file
    and have the Skeptic verify the hash predates every heuristic commit, per `AGENTS.md`.

### 3.5 Two specific amendments to `docs/spec.md` the project lead should action

> *Flagged, not edited — `docs/spec.md` is outside this task's file ownership.*

1. **§5.1 (Known-Family Masking)** currently reads "`cmsearch` against the full Rfam 15 database (`E < 0.01`)".
   **Amend to add:** the 10 006 covariance models of Fremin, Bhatt & Kyrpides (2023), the Fremin & Bhatt (2021)
   human-microbiome set, and coordinate overlap against Firth (2014) Synplot2 regions and RNAStructuromeDB /
   published ScanFold results. Without this, an H2 "discovery" can be a 2023 rediscovery.
2. **§2.1 (Strict split)** currently says partition "by viral family/clan". **Amend:** only 19 of 144 virus-only
   Rfam families are in any clan, so clan-based splitting is mostly undefined. Specify splitting by virus taxon
   **plus** mandatory hand-audit of the known homologous groupings (CL00116, CL00117, CL00017, CL00159, and the
   HCV set), and exclude or quarantine the 34 herpesvirus miRNA precursors.

Also worth a decision record: **Rfam "15" is ambiguous** — `CURRENT` is now **15.2** (4 336 families, 132 clans,
2026-12-21) while `docs/spec.md` says "Rfam 15". Pin an explicit release path in `data/manifests/`.

---

## 4. Open questions this audit could not close

1. **Fremin et al.'s supplementary CM files** were not downloaded or tested in this audit — only the paper text
   and the GitHub pipeline URL were verified. Phase 2 must actually fetch Supplementary Files 2 and 4 (and/or the
   GitHub repo) and confirm the CMs are usable with the local Infernal build. *Until that is done, kill-check #1
   is specified but not implemented.*
2. **Whether the 10 006 csRNAs are searchable as a single `cmsearch` database** (calibration state, file format,
   total size) is unknown. If they ship uncalibrated, `cmcalibrate` on 10 006 models is a real CPU cost that
   needs budgeting on 10 cores.
3. **No peer-reviewed version of Cilibrasi & Vitányi's viral-genome NCD work** was located — three preprint DOIs
   only. If NCD-on-viral-genomes is load-bearing for virdec's framing, this needs one more search pass.
4. **The RSV paper's transition/transversion-ratio method** (Dabiri, Rouse & Moss 2025) was read at abstract level
   only. It looks like a cheap orthogonal evidence channel for stems-vs-loops that virdec could adopt; worth a
   full-text read before Phase 2 freezes its evidence stack.
5. **Logan** (Chikhi et al.) is `[unread]`. If Tier 2 scale-up happens, read it.
6. **Full texts not read** (abstract + verified record only): R-scape, CaCoFold, CaCoFold-R3D, Rfam 15, ScanFold
   1.0/2.0, Synplot2, RNAz, Infernal 1.1, LocARNA/-P, GraphClust/2, RNAshapes, RNACompress, Zhao 2015, and the
   2023–2026 landscape papers. **Do not cite section numbers, figures or internal thresholds from these without
   reading them first.** Priority order for Phase 2 full-text reads: GraphClust2 → LocARNA-P → ScanFold 2.0 →
   Rfam 15 → R-scape.
