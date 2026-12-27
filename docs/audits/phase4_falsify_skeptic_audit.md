# Phase 4 independent falsification audit

**PHASE 4 GATE VERDICT — FAIL (CRITICAL BLOCKERS)**

Reviewed `8ae31b70be15ad1aaaa6290b999ba0b8a23505e5` on 2026-12-26. **Zero of five primary components qualify.** This conclusion survives independent recomputation. The blockers concern the assertion that the locked protocol was completed and A107 cleared the artifact and novelty review. They do not require a positive discovery to close. Preserve the original evidence and resolve the discrepancies before advancing to `paper`.

## Findings requiring resolution

**CRITICAL C1 — The implemented repeat screen changes the gate.** [ADR-0005 §4](../decisions/0005-phase4-operational-clarifications.md) specifies periods 1–30, three copies or a span of at least 18 nt, and at most 10% mismatches, plus a separate six-base homopolymer check. [The scanner](../../src/virdec/falsify/artifacts.py#L118) starts at period 2 and requires `max(2p,12,min(3p,18))` bases. That loses ordinary period-1 triplets and short period-2/3 repeats. The novelty notes describe the implementation and its test deliberately permits AAA. No prospective amendment authorizes this change. The [runner](../../scripts/run_phase4_novelty.py#L1256) also introduces a family cutoff of 25% sequence-flagged loci absent from both ADRs.

I kept the scanner's majority-base mismatch rule and minimum of two complete copies, varying only the two defaults. Counts are loci with at least one tandem flag, before adding adapters.

| Component | NR98 | Run | Remove span floor only | Include period 1 too |
|---|---:|---:|---:|---:|
| A107 | 160 | 22 | 59 | 160 |
| A238 | 339 | 40 | 115 | 336 |
| A424 | 19 | 0 | 3 | 19 |
| A462 | 14 | 2 | 4 | 14 |
| A602 | 11 | 0 | 5 | 11 |
| A118 | 44 | 1 | 5 | 44 |
| A418 | 13 | 0 | 5 | 13 |
| A144 | 204 | 35 | 131 | 204 |
| A152 | 197 | 11 | 66 | 197 |

A107 alone has 159/160 exact homotriplets. The literal screen saturates even the positive controls. That warrants skepticism about its specificity, but does not justify silently replacing it. Even excluding period 1, 59/160 exceeds the runner's cutoff. Under the literal sensitivity all five primaries cross it. This demonstrates classification instability, **not evidence of contamination**. Preserve both definitions in a versioned correction, disclose the extra cutoff, withdraw the unqualified clean label and leave artifact clearance unresolved. A new rule chosen after inspection is exploratory.

**CRITICAL C2 — Known-element review is incomplete and the biological conclusions exceed the records.** [ADR-0001 §2](../decisions/0001-prior-art-and-novelty-bar.md) and [ADR-0004 check 1](../decisions/0004-phase3-killcheck1-and-phase4-prereg.md) require Synplot2 and published structure survey comparisons. I found no per-component coverage, overlap or documented inapplicability for Synplot2 or ScanFold/RNAStructuromeDB in the runners, searches or dossiers. A canonical comparison panel and general literature searches do not establish coverage. The CM summary still says `UNRESOLVED` for all five. The reported A107 absence of seed homology and A238 confirmation across six accessions are stronger than the HSP evidence below. Supply an auditable coverage/adjudication record for each primary, explicitly mark unavailable checks and unresolved identities, and correct the findings and inventory. A negative paper can retain these limitations. It cannot present missing checks as passes.

**WARNING W1 — Partial source provenance.** The evidence-stage configuration pins runner SHA-256 `668b05298e0be8f68010972892cf5e2760ef028e9bd6b92008c5a262e0dda4e6`. The committed runner is `827272fcef55302e9fe68472ee5fcf6b1da577a373dcabd2ca3b82dc8646d1cb`. Neither the archived 73-line score-only runner nor HEAD supplies the evidence-stage file. [Verify](../../scripts/run_phase4_falsification.py#L515) checks inputs, output membership and archived hashes, skipping the config's source map. The two configured module hashes match HEAD. Recover the intermediate runner if available or disclose the gap. Neither mismatch nor timestamps prove score tampering.

**WARNING W2 — Replays can overwrite novelty outputs.** [The novelty runner](../../scripts/run_phase4_novelty.py#L1207) accepts an existing directory and writes with replacement. Its offline branch expects the inner `archive` object, whereas the saved JSON wraps that object. Passing the saved file directly cannot supply `source_provenance`. Its command log omits the offline input and source overlay. The raw GenBank and genome FASTA hashes are outside its six input pins. Both match the RefSeq manifest. Guard against existing destinations, support the archived wrapper and record actual invocation and source versions in future runs. No historical overwrite was observed.

**WARNING W3 — Clarify the conditioning boundary.** The sampler verifies exact counts over the locus, including internal codon junctions and fixed partial bases. It never reads the adjacent genomic bases. If ADR-0005 §1's “5′/3′ boundary junctions” includes the two external dinucleotides, the condition fails. Deterministic replay found at least one draw changing the net external CpG/UpA counts at 79/147 clean A107 loci and 1/294 A238 loci, zero in the other primaries. Limit claims to within-locus counts. Keep the broader interpretation unresolved. The archived scores themselves reproduce.

**WARNING W4 — Selection and reference dependence.** Non-seed means excluded against this component only. Of 121 A107 non-seeds, 54 intersect a member of another cluster in H2 `selected.json` using the same one-base overlap rule across all 1,368 clusters. A238 has 152/283 such intersections. A107 and A238 share 145 clean accessions. Neither internal test is independent validation. Both A107 fresh noLP structures supplied zero pairs. The original projected reference is essential to calling these correlations *supplied* support.

**WARNING W5 — The phylogenetic veto remains unresolved.** Every evaluated synthetic phylogenetic series changed the row gap mask in 100/100 draws. All ten series are inconclusive. No amount of retained expected power remedies that. The archive stores draw hashes and statistics, without the simulated alignments or their complete R-scape files. I verified all draw summaries and regenerated every synonymous input hash, without independently rerunning 2,000 R-scape jobs. Do not infer a phylogenetic-null pass.

**WARNING W6 — Literature counts and scope.** The archived 175 keys represent 149 PubMed and 26 additional Europe PMC entries. Two DOIs each occur under two IDs (`10.64898/2026.10.15.759028`, `10.1101/2025.04.14.648219`). The DOI-or-fallback-ID count is 173, including six without DOIs. This still includes preprints and journal versions. Use “175 keyed records”, not “175 unique studies”. Eight Crossref searches stop at 75 results each. Direct server date queries cover December 25–26, supplemented by topic searches and selected DOI lookups. Selected metadata and response hashes do not constitute verbatim responses or a complete abstract archive. Absence from this search cannot establish novelty.

## INFO I1 — Chronology, integrity and resume

All paths below refer to [falsification](../../experiments/20261226-phase4-falsification/) (F), [novelty](../../experiments/20261226-phase4-novelty/) (N), [H2](../../experiments/20261226-h2-discover-candidates/) and [catalog v2](../../experiments/20261226-h2-catalog-v2/) at the audited commit. Times are EST on December 26.

- Git gives a direct parent chain `4906c39` 15:04:02 → `d00c665` 15:14:15 → `8ae31b7` 16:47:49. Both ADRs are unchanged from their introduction. Recorded score start is 15:17:32.835. N config time is 15:32:14. This establishes order in the available evidence, with no proof about unrecorded executions.
- Zero tracked diff from `4906c39` for all six historical runs, splits and manifests. I compared SHA-256 of all 653 tracked files there to the corresponding Git bytes (645 run files, 2 split files, 6 manifests). I also checked all 3,476 H2 and 9 v2 output hashes, including locally present files. Locked split SHA-256 `de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`. No evidence of new benchmark tuning or split drift.
- Exact file-set and SHA-256 agreement for F's 1,018 outputs (`ccc9261341b61dcfa55a5e18f9ba8d6815729abe2c8b69a92aecdf8d3dacf12b`) and N's 5 (`3a05cf4e2e766e8962e069a2de83f1c46d2a53a46dcd05060adb69505ee277c2`). All 23 F input pins and 6 N input pins match. Manifests exclude root-level metrics, config, commands and notes. F/N metrics hashes begin `b52a9a7e5e88` and `e3b9245a509b`.
- All three ZIP members match `score_start.json`. Archived `nulls.py` is an exact 117-line prefix of HEAD. Only aggregation was appended. The original eligibility functions changed dictionary syntax and regex flag spelling. Alignment code was added. Evaluating both versions returned identical 1,001 records, including sequences, and the selected-record hash matched `55816d44744b0534630721416d64a217967d1cf8648aee1bf5af4a4baaca9e8a`.
- The runner went from 73 to 633 lines, adding evidence, aggregation, verification and archive handling alongside resume. The score call and NPZ payload stayed the same. Resume checks the locus hash and skips existing names, without validating their bytes at that point. New writes use temporary files and rename. Runtime reports 103 resumed, 719 remaining, 4,290.48 s for the resumed invocation. Local modification times show a 362 s gap between files 103 and 104. The 6→8 workers are recorded in commands. No contemporaneous first-103 digest list attests to the interruption boundary. The old runner did not itself create the ZIP.

## INFO I2 — Enrollment, known families and locus nulls

I recovered exactly the first five rows below by filtering the v2 catalog for adjusted/GA negatives with supplied support. I intersected raw Stage-1 `rfam.tbl` and `fremin.tbl` at printed E ≤ 0.01 with half-open coordinates on either strand, matched recruits to the FASTA, joined GFF3 and BED, checked coding eligibility and compared each locus to every seed in its component (including A131 from `h2_evidence.zip`). All 1,001 decisions and nine attrition rows agree. A107 excluded 14 A107 plus 12 A131 seed overlaps. Counts of exclusions can overlap.

| ID | NR98 | Seed union | Stage 1 | Partial CDS | Including partial | Clean | Clean non-seed | Adequate clean | Raw Rfam / Fremin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A107 | 160 | 26 | 0 | 13 | 160 | 147 | 121 | 147 | 7 / 39 |
| A238 | 339 | 14 | 11 | 31 | 325 | 294 | 283 | 293 | 4 / 39 |
| A424 | 19 | 8 | 2 | 0 | 14 | 14 | 9 | 14 | 0 / 2 |
| A462 | 14 | 8 | 0 | 0 | 14 | 14 | 6 | 14 | 0 / 2 |
| A602 | 11 | 10 | 0 | 2 | 11 | 9 | 0 | 9 | 0 / 2 |
| A118 | 44 | 11 | 0 | 0 | 1 | 1 | 0 | 1 | 3 / 16 |
| A418 | 13 | 9 | 0 | 2 | 0 | 0 | 0 | 0 | 0 / 2 |
| A144 | 204 | 18 | 68 | 18 | 134 | 124 | 110 | 124 | 5 / 105 |
| A152 | 197 | 11 | 33 | 17 | 163 | 150 | 143 | 150 | 8 / 127 |

**CM evidence.** I reconciled all 538 v2 batch rows with the original tables, all 361 in-scope rows field for field and 714 separate standalone rows. Model coverage, cluster-scaled E, adjusted flags, summaries and metrics agree. No GA or printed-boundary rows in this panel. **A107 and A238 permanently fail strict raw Rfam.** All five primaries fail the separate strict raw Fremin screen. Only the adjusted/GA screen passes all five.

- A107's seven batch Rfam rows are three accessions, each associated with one model. Two truncated IRES_Bip hits cover 20.15–22.81%, three reverse L31-Firmicutes and two mir-3118 rows cover their models fully. Adjusted E spans 0.044869–4.15856. Standalone searches yielded 31 Rfam and 205 Fremin rows. The batch includes short seed BLASTn matches down to E 0.001. Standalone A107::s14 has a 20-nt RNAVirus_356 match at 5.39e−6 and a reverse-frame 26-aa RNAVirus_913 tBLASTx match at 6.85e−7. This seed is outside the NR98 set. These model-specific searches do not prove known structure, and they preclude saying no seed matches occurred. Use “raw-only, unresolved”.
- A238 has six plus-strand RNAVirus_630 rows across six accessions. The two quoted minima come from the **same** h255 query, 16 aa at 1.7e−6 and 30 nt at 8.34e−5. Four of six have a reported tBLASTx HSP and one of the six overlaps this Stage-1 model. The six CM matches are not six independent confirmations of a functional RNA. The best adjusted RNAVirus_630 E is 0.040953. The stronger reverse DNAVirus_4811 row is a different model.

**Null reconstruction.** I checked every NPZ for finite 2 × 500 × 2 scores and recomputed adequacy from stored distinct counts and MFE variation. Of 822 eligible loci (753 clean plus 69 additional), 821 were adequate. A238 h334 had two distinct synonymous sequences. Equal weights include this locus under the family ≥50% rule. These are eligible loci only. ADR-0004's broader per-NR98 dinucleotide language would include 179 additional loci. Report the restriction.

I independently checked 3,288 diagnostic rows, 72 endpoint rows, 18 conjunctions and all clean metrics using signed population-SD z, plus-one inclusive tails, four marginal adjustments and the maximum p per component. I used ordered reverse minima for BH and the factor 137/60 for BY over five primaries. No discrepancies within floating-point rounding. Controls never enter the lists. A418 has no eligible data and p = 1. A118 has one clean locus. Both positive controls hit the 1/501 floor on all four endpoints.

| A107 clean endpoint | Observed | Null mean ± SD | Signed z |
|---|---:|---:|---:|
| Dinucleotide MFE | −51.0061 | −33.2991 ± 0.30423 | 58.202 |
| Dinucleotide TreeRePair | 1.86761 | 1.13438 ± 0.03355 | 21.856 |
| Synonymous MFE | −51.0061 | −35.6859 ± 0.33248 | 46.078 |
| Synonymous TreeRePair | 1.86761 | 1.23649 ± 0.03102 | 20.346 |

A107, A238, A424 and A462 each have clean p-max 1/501, BH 0.00249501, BY 0.00569694. A602 has three synonymous-tree exceedances, p-max and BH 4/501, BY 0.01823021. With partial annotations A602 reaches 3/501 and BY 0.01367265. Both remain dependence-sensitive. The normal tails are diagnostic only.

I replayed A107 h0 and A238 h0, on opposite sides of the recorded interruption. For each, all 500 streams per null matched independently derived SHA-256 RNG states, all 500 sequences per null were distinct, and every length, dinucleotide histogram or conditional translation, codon multiset, partial flank and within-locus CpG/UpA check passed. I scored all 2,000 draws and both originals using H2's `fold_window`, seed 42, 20 samples, topology-only tree score and direct MFE. Both observations and every stored float32 draw matched exactly. NPZs contain scores and distinct counts, so the two complete replays do not authenticate the sequence of every other draw.

## INFO I3 — Alignment evidence

I parsed all 62 saved Stockholm alignments and 58 covariation/power file pairs across 72 subset rows. I checked membership, ungapped residues, gap fractions, pairwise identity, fixed-column removal, modal projection votes, the 474-row projection ledger and all 95 qualifying rows including frame counts. No pairwise identity exceeded 98% under the shorter-ungapped-length convention. Four empty significance reports explicitly say no significant pairs. The other reports show the one-set format. Installed R-scape 2.6.22 help identifies `-s` as **two-set**. Omitting it implements the stated one-set intent despite ADR-0005's inconsistent parenthesis. All 58 executed subsets flag an RFview warning. The stored numeric reports parse, but the warning text is absent.

Cells show qualifying supplied count / expected count. I required one-set E < 0.05, separation >3, reported WC+GU ≥60%, at least two pairs and expectation ≥2. Below five sequences the test was skipped.

| ID | Full → overlap removed, count | Clean fixed | Clean realigned | Non-seed realigned | Interpretation |
|---|---|---|---|---|---|
| A107 | 4 → 4 | 4 / 6.4 | 4 / 6.5 | 3 / 6.3 | Projected support |
| A238 | 2 → 2 | 2 / 6.0 | 2 / 5.9 | 1 / 5.9 | Powered non-seed failure |
| A424 | 1 → 0 | 1 / 1.6 | 1 / 1.5 | 0 / 0.8 | Underpowered and vetoed |
| A462 | 1 → 1 | 1 / 4.5 | 0 / 4.3 | 1 / 1.2 | Powered clean failure |
| A602 | 1 → 1 | 1 / 0.4 | 1 / 0.4 | Skipped | Inconclusive |
| A118, A418 | 0 → 0 each | Skipped | Skipped | Skipped | No usable calibration |
| A144 | 3 → 3 | 3 / 2.6 | 3 / 2.7 | 3 / 2.6 | Positive control |
| A152 | 3 → 3 | 2 / 6.4 | 1 / 6.6 | 2 / 6.4 | Positive control, alignment-sensitive |

A107 fixed minimum E is 1.79758e−10, non-seed minimum 1.22464e−10. The latter three pairs are 83.7–88.1% reported canonical with 121/121 frame assignments per pair (two 3:1, one 1:3). At 0.05/22 the fixed, realigned and non-seed counts are 3, 3 and 2. In both fresh noLP runs, all corresponding correlations reappear off-structure at identical E values. Zero supplied and zero expected is an inconclusive structure prediction, not a powered loss of correlation. A152's powered realignment failure limits broad sensitivity claims from two selected controls.

I regrouped all 2,000 rows into 20 completed 100-draw series plus four empty series. Replicate IDs, distinct digests, qualifying-pair lists, exceedances, PID, gaps, expected counts and half-power flags agree. All 1,000 regenerated synonymous input hashes match. All synonymous series have zero gap changes and no series crosses the collapse threshold. A424 fixed replicates 37 and 90 reproduce the observed one-pair count, giving 3/101 = 0.029703 and the prespecified veto. This is not a positive significance test.

A107 synonymous fixed/non-seed means are 7.203/6.998 expected, both 0/100 exceedances. Eleven and three draws respectively still yield one qualifying pair. Phylogenetic means are 7.036/6.832 with 0/100 exceedances but 100/100 masks changed in each. A144 and A152 have zero synonymous exceedances in both tested subsets. The empirical zero-exceedance floor is 1/101. [The runner](../../scripts/run_phase4_falsification.py#L597) hard-codes discoveries to zero. I independently recovered all five blocked verdicts from component evidence. The constant is not proof.

## INFO I4 — Artifact sensitivity, canonical mapping and sources

I replayed DUST level 20 and the scanner on all 1,001 loci. Zero masked bases and zero runs ≥6 agree. Replaying the adapter and published panels via BLASTn against the archived references reproduced seven adapter flags and all 107 qualifying panel HSPs. Under the implemented rule the sequence flag counts are A107 24/160 (15.0%), A238 42/339 (12.4%), A424 and A602 zero, A462 2/14, A118 1/44, A418 zero, A144 38/204 (18.6%) and A152 11/197. These rates are descriptive.

**A107 sensitivity.** Of 24 sequence flags (22 tandem, two adapter), two coincide with the 13 partial CDS annotations. The union removes 35, leaving 125 full/clean and 102 non-seed rows. The 13 are partial polymerase annotations, not 13 independent GenBank record warnings. Each full-set pair intersects a flagged interval in at least one row (10, 5, 2, 1 rows). I verified the dossier's full-set counts and separately mapped flags to the Phase 4 alignments. Unweighted canonical / both-present counts in ascending left-column order are as follows.

| A107 subset | Before exclusion | After union exclusion |
|---|---|---|
| Full | 138/158, 139/157, 144/158, 135/158 | 108/123, 110/122, 111/123, 107/123 |
| Clean fixed | 127/145, 129/144, 133/145, 125/145 | 108/123, 110/122, 111/123, 107/123 |
| Clean realigned | 127/147, 126/147, 134/147, 125/147 | 108/125, 107/125, 112/125, 107/125 |
| Non-seed realigned | 100/121, 109/121, 101/121 | 84/102, 90/102, 86/102 |

These proportions remain high. They do not test whether covariation, power or the null veto survives removing those rows. The dossier covers v2 pairs and contains no flag-excluded R-scape test. I made no new alignment run. The 160 A107 records share the same umbrella project and assembly-method label, 148 with soil provenance. Environmental assembly and shared-source artifacts remain possible.

**Mapping.** I rejoined RefSeq translations and motif features and replayed the canonical projections against archived sequences. A107 h18 spans aa 91–135 on one representative. Zero A/B/C overlaps are recorded, with annotations available for 125/124/125 of 160 loci. There were zero qualifying panel hits. Only 37/45 residues mapped to MS2 (18.9% identity) and 32/45 to Qβ (25%). Mapped spans intersect the two [MS2 M2b comparison windows](https://www.sciencedirect.com/science/article/pii/S0042682295800786) by 41 and 43 nt. The [Qβ M-site](https://pubmed.ncbi.nlm.nih.gov/9784368/) intersection is 96 nt but only **one nucleotide** touches the defined core. These are broad coordinate projections from a single alignment. Neither common RNA ancestry nor a new functional element follows.

A238 has 336 polymerase loci, 223 with motif A annotated and all 223 overlapping it. Its 12 HSPs represent **eight queries** against overlapping reference targets (18–33 nt, 87.879–100%, minimum E 2.37e−6). Nine rows concern whole RefSeq genomes, the remaining three a full genomic reference or broad fold. Conserved coding sequence plausibly explains similarity. A distinct novel RNA and equivalence to a particular published element are both unestablished.

**Citation cross-check.** All seven PMID–DOI pairs, titles and years in [the additions](../../literature/README.md#L442) match the archived records and external bibliographic evidence. No invented identifiers detected. Relevance is bounded as follows.

| Record | Appropriate use |
|---|---|
| [Villarreal et al., 2026](https://pubmed.ncbi.nlm.nih.gov/41993428/) | Preprint on contig-scale stability screening. No validation of this locus. |
| [Kim et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42999053/) | Preprint on an MS2 modification in the maturation gene. Indirect context only. |
| [Rastandeh et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40789029/) | Distributed packaging interactions in MS2. |
| [Bukina and Božič, 2024](https://pubmed.ncbi.nlm.nih.gov/39118324/) | Context-dependent folding of selected MS2 hairpins. |
| [Lobodin et al., 2024](https://pubmed.ncbi.nlm.nih.gov/38408766/) | Qβ template initiation and terminal folding. No direct internal motif mapping. |
| [Callanan et al., 2021](https://doi.org/10.1099/mgen.0.000686) | Historical taxonomy comparator. |
| [Callanan et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32083183/) | Historical metatranscriptomic sampling comparator. |

## INFO I5 — Claims reconciliation and manuscript limits

I checked [the two Phase 4 entries](../findings-log.md#L29) and [README](../../README.md) against the tables above. The numerical endpoints, rounding, test counts, eight-run inventory and manifest prefixes reconcile. The 175-record qualification, missing tests, reduced denominators and distinctions between matches, homology, adequacy and selection are material. The read-only swarm status showed `falsify`, both execution tasks done, review running and zero previously open audits. No ledger action was taken.

1. **H1.** Preserve the input-order leakage retraction. The corrected held-out replay is exploratory. [Task 1A](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/outputs/task1a_table.csv) gives pooled AP55 0.2735 for VirDec-Full, 0.3330 flat combined and 0.3135 BLASTn. Separate pooled AP, macro retrieval, clustering and selected subsets. Report trimmed-seed length confounding, family dependence and uncertainty. No confirmatory superiority.
2. **H3.** Describe observational paired-window differences across 250 accessions, five strata and four realms. Of 4,609 primary windows, 186 overlap known annotations and 51 are reverse-only. [Adding grammar to covariates plus MFE](../../experiments/20261226-h3-multirealm-profile/outputs/h3_known_vs_bg.csv) changes AUROC 0.8357 → 0.8327 and AUPRC 0.1466 → 0.1442. Zero of 50 adjusted region contrasts clear BH 0.05. Avoid causal selection, equivalence and pan-viral generalizations.
3. **H2.** Report **zero confirmed discoveries**, below the required three. A107 alone meets the four locus endpoints, projected clean and non-seed support and synonymous veto criterion among primaries. Call it a blocked exploratory observation. Its two encoded blocks omit global selection, missing external replication and unresolved novelty/artifacts. A238 and A462 fail powered requirements, A424 is vetoed and underpowered, A602 is inconclusive. Do not infer absence of structure. Controls cannot replace candidates.
4. **Multiplicity.** H2 examined 179,414 folded windows. All 50,906 z30 survivors passed grammar filtering. Neither screening gain nor genome-wide FDR follows from five conditional comparisons, BY sensitivity, 0.05/22 diagnostics or zero of 100 reproductions. Retain the full selection history, reporting resolution and shared-accession limitations. No functional, novelty or Rfam-ready claim.

## INFO I6 — Reproduction

From the audited checkout with local pinned data and tools, these commands passed. Pytest collected and passed 174 tests including 14 null and five novelty cases. Ruff reported no errors. The embedded read-only check independently covers manifest membership, score aggregation, multiplicity, repeat sensitivity, junction scope, literature counts and broad seed reuse. The source mismatch it prints is W1.

```sh
export PYTHONDONTWRITEBYTECODE=1 UV_NO_SYNC=1 PYTEST_ADDOPTS="-p no:cacheprovider" RUFF_NO_CACHE=true
git log -3 --format='%h %p %cI' 8ae31b7
git diff --exit-code 4906c39 8ae31b7 -- experiments/20261225-* experiments/20261226-h[23]-* data/splits data/manifests
uv run python scripts/run_phase4_falsification.py verify
uv run pytest -q
uv run ruff check src/virdec/falsify scripts/run_phase4_*.py tests/test_falsify_*.py
sed -n '/^```python$/,/^```$/p' docs/audits/phase4_falsify_skeptic_audit.md | sed '1d;$d' | uv run python -
```

<details>
<summary>Read-only numerical replay</summary>

```python
from pathlib import Path as P
import csv, json, hashlib, zipfile, re, math, statistics
from collections import Counter, defaultdict
import numpy as np


def read(p):
    return json.loads(p.read_text())


def t(p):
    return list(csv.DictReader(p.open(), delimiter="\t"))


def sha(p):
    with p.open("rb") as z:
        return hashlib.file_digest(z, "sha256").hexdigest()


F, N, H, V = [
    P("experiments/20261226-" + s)
    for s in ("phase4-falsification", "phase4-novelty", "h2-discover-candidates", "h2-catalog-v2")
]
f, n, h, v = [x / "outputs" for x in (F, N, H, V)]
A = ["A107", "A238", "A424", "A462", "A602", "A118", "A418", "A144", "A152"]
L = t(f / "locus_eligibility.tsv")
cat = {x["id"]: x for x in read(h / "candidate_catalog.json") if x["id"] in A}
Z = zipfile.ZipFile(v / "h2_evidence.zip")
cat["A131"] = json.loads(Z.read("outputs/searches/A131.json"))
seq = {(i, r["key"]): r["seq"] for i, x in cat.items() for r in x["recruits"] if r["key"] in x["nr98"]}


def key(r):
    return r["id"], r["key"]


met = {x["id"]: x for x in read(F / "metrics.json")["families"]}
for folder in (f, n):
    manifest = folder / "checksums.json"
    assert {
        str(p.relative_to(folder)): sha(p) for p in folder.rglob("*") if p.is_file() and p != manifest
    } == read(manifest)
    print(folder, sha(manifest))
for k, d in (read(F / "config.json")["source"] | read(F / "config.json")["inputs"]).items():
    if sha(P(k)) != d:
        print("source/input mismatch", k, sha(P(k)), d)
assert [
    q["id"]
    for q in read(v / "candidate_catalog_v2.json")
    if q["component_passes_elib_and_ga"] and q["rscape_supplied_cov_pairs"]
] == A[:5]
S = {}
D = t(f / "killcheck2_3_locus_diagnostics.tsv")
T = t(f / "killcheck2_3_null_summary.tsv")
C = t(f / "multiplicity_conjunction.tsv")


def check(r, **kw):
    for k, val in kw.items():
        x = r[k]
        assert (
            str(x) == str(val)
            or (val is None and x == "")
            or (type(val) != str and math.isclose(float(x), float(val), rel_tol=2e-12))
        ), (r, k, val)


def ep(r, o, w, b, ok=True):
    mu = statistics.fmean(w)
    sd = statistics.pstdev(w)
    sign = 2 * b - 1
    c = int(sum(q * sign >= o * sign for q in w))
    p = (1 + c) / 501
    z = (o - mu) * sign / sd if sd else None
    check(
        r,
        observed=o,
        mean=mu,
        sd=sd,
        z=z,
        normal_tail=0.5 * math.erfc(z / math.sqrt(2)) if sd else None,
        exceed=c,
        empirical=p,
        p=p if ok and sd else 1,
        status="OK" if ok and sd else "ZERO_SD" if not sd else "INADEQUATE_LOCI",
    )
    return p if ok and sd else 1


labs = [("dinuc", "mfe"), ("dinuc", "tree"), ("syncodon", "mfe"), ("syncodon", "tree")]
di = iter(D)
for r in L:
    if r["clean_with_partial"] == "False":
        continue
    with np.load(f / "scores" / ("%s_%s.npz" % key(r))) as d:
        o, w, q = d["obs"], d["scores"].astype(float), d["distinct"]
        assert w.shape == (2, 500, 2) and np.isfinite(w).all() and np.isfinite(o).all() and (q <= 500).all()
        ok = bool(q[1] >= 10 and w[1, :, 0].var() > 0)
        S[key(r)] = (o, w, ok, q)
        for j, (null, sc) in enumerate(labs):
            a, b = divmod(j, 2)
            u = next(di)
            check(
                u,
                id=r["id"],
                key=r["key"],
                locus=r["locus"],
                clean=r["clean"],
                null=null,
                score=sc,
                distinct=q[a],
                adequate_syncodon=ok,
            )
            ep(u, o[b], w[a, :, b], b)
assert next(di, None) == None and len(S) == len(list((f / "scores").glob("*.npz"))) == 822
print(len(S), len(D), sum(x[2] for x in S.values()), min(x[3][1] for x in S.values()))
for sub in ["clean", "clean_with_partial"]:
    ps = []
    refs = []
    for i in A:
        xs = [S[key(r)] for r in L if r["id"] == i and r[sub] == "True"]
        nr = len(xs)
        ok = sum(x[2] for x in xs)
        rows = [r for r in T if r["id"] == i and r["subset"] == sub]
        (cj,) = [r for r in C if r["id"] == i and r["subset"] == sub]
        assert len(rows) == 4
        p = []
        for j, (null, sc) in enumerate(labs):
            a, b = divmod(j, 2)
            u = rows[j]
            check(u, n=nr, adequate_syncodon=ok, null=null, score=sc)
            if nr:
                p.append(
                    ep(
                        u,
                        statistics.fmean(x[0][b] for x in xs),
                        sum(x[1][a, :, b] for x in xs) / nr,
                        b,
                        not a or 2 * ok >= nr,
                    )
                )
            else:
                check(u, p=1, status="NO_LOCI")
                p.append(1)
            check(cj, **{f"p_{sc}_{null}": p[-1]})
        check(cj, p_conj=max(p), primary=i in A[:5])
        ps.append(p + [max(p)])
        refs.append(rows + [cj])
        if sub == "clean":
            check(cj, **met[i]["conjunction"])
        if i not in A[:5]:
            assert all(u["bh"] == u["by"] == "" for u in rows + [cj])
            check(cj, status="CONTROL")
        print(sub, i, nr, ok, *(round(float(u["z"]), 3) if u["z"] else "-" for u in rows), p[-1])
    for j in range(5):
        order = sorted(range(5), key=lambda k: ps[k][j])
        m = 1
        for rank in range(5, 0, -1):
            k = order[rank - 1]
            m = min(m, ps[k][j] * 5 / rank)
            check(refs[k][j], bh=m, by=min(1, m * 137 / 60))
    for k in range(5):
        rr = refs[k]
        check(
            rr[-1],
            status="FAIL"
            if max(float(u["bh"]) for u in rr) >= 0.01
            else "BH_ONLY_DEPENDENCE_SENSITIVE"
            if max(float(u["by"]) for u in rr) >= 0.01
            else "PASS",
        )
print("all checks passed")
from virdec.falsify.artifacts import tandem_repeat, dust_screen, homopolymers

flags = t(n / "artifact_locus_flags.tsv")
D = read(n / "candidate_novelty_dossiers.json")
dust = dust_screen({i + "::" + k: s for (i, k), s in seq.items() if i in A})
for i in A:
    counts = Counter()
    for r in flags:
        if r["family"] != i:
            continue
        s = seq[i, r["row"]]
        assert dust[r["key"]]["dust_masked_nt"] == int(r["dust_masked_nt"]) == 0 and not homopolymers(s)
        tr = tandem_repeat(s)
        assert bool(tr) == (r["flag_tandem"] == "True")
        if tr:
            assert tr.report(len(s)) == json.loads(r["tandem_worst"])
        ad = r["flag_adapter"] == "True"
        assert (bool(tr) or ad) == (r["flag_sequence"] == "True")
        p1 = bool(re.search(r"(.)\1\1", s))
        p2 = bool(re.search(r"(.{2})\1\1", s))
        p3 = bool(re.search(r"(.{3})\1\1", s))
        lit = bool(tandem_repeat(s, min_span=1, min_period=1))
        counts.update(
            dict(
                n=1,
                triples=p1,
                short2=p2,
                short3=p3,
                tandem=bool(tr),
                adapter=ad,
                flags=bool(tr) or ad,
                literal=lit,
                lit_union=lit or ad,
                lit2=bool(tandem_repeat(s, min_span=1, min_period=2)),
                record=r["flag_record_quality"] == "True",
                both=r["flag_sequence_or_record_quality"] == "True",
            )
        )
    print(i, dict(counts), flush=True)
from Bio.SeqIO.FastaIO import SimpleFastaParser
from virdec.falsify.nulls import Conditional, stream

targets = {r["target"] for r in L}
with P("data/raw/refseq_viral/tier1_genomes.fna").open() as src:
    genome = {k.split()[0]: s for k, s in SimpleFastaParser(src) if k.split()[0] in targets}
for i in A[:5]:
    rows = [r for r in L if r["id"] == i and r["clean"] == "True"]
    affected = 0
    for r in rows:
        a = int(r["start"])
        b = int(r["end"])
        g = genome[r["target"]]
        s = seq[key(r)]
        assert g[a:b] == s and a > 0 and b < len(g)
        sampler = Conditional(s, int(r["offset"]), int(r["table"]))

        def cross(z):
            outside = (g[a - 1] + z[0], z[-1] + g[b])
            return (outside.count("CG"), outside.count("TA"))

        if len(s) > sampler.end and sampler.offset > 0:
            continue
        if any(cross(s) != cross(sampler.draw(stream(i, r["locus"], "syncodon", k))) for k in range(500)):
            affected += 1
    print(i, "loci with any changed external junction count", affected)

ids = read(n / "literature_queries.json")["deduplicated_records"]
print(
    "archive IDs, DOI-or-ID", len({x["id"] for x in ids}), len({(x["doi"] or x["id"]).lower() for x in ids})
)
print("any-cluster overlaps")
ss = defaultdict(list)
for x in read(h / "selected.json"):
    for r in x["members"]:
        ss[r["target"]].append((r["start"], r["end"]))
print(
    Counter(
        r["id"]
        for r in L
        if r["clean_non_seed"] == "True"
        and any(a < int(r["end"]) and b > int(r["start"]) for a, b in ss[r["target"]])
    )
)
```

</details>
