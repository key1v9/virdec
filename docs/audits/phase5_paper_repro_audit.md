# Phase 5 Independent Reproducibility & Scientific-Integrity Audit (`paper-repro-check`)

**Audit Date:** 2026-12-26  
**Reviewed Commit:** `10428d3658155c712ef5fc051c5689586428fc07` (`10428d3`)  
**Reviewer Role:** Independent Cross-Provider Reproducibility & Scientific-Integrity Reviewer (Reviewer 2)  
**Scope:** Read-only verification of `paper/` artifacts, `paper/manuscript.md`, `paper/README.md`, `paper/references.bib`, `paper/exploratory_alignments/`, ADR-0003–0006 compliance, immutability of historical `experiments/*` and `data/*`, and full test/lint suite.

---

## PHASE 5 REPRODUCIBILITY VERDICT: **FAIL (CRITICAL BLOCKERS)**

**Summary:** Deterministic artifact generation, SHA-256 manifest verification, PNG rendering (300 DPI), all five tables, BibTeX provenance, internal Markdown links, ADR-0003–0006 scientific guardrails, historical immutability, and the 186-test suite + ruff lint all **PASS** cleanly. However, visual and code inspection uncovered **1 CRITICAL blocker (`C1`)**: **Figure 1 Panel B plots `held_out` BLASTn `<20`-bit pair fractions (`26.3%`, `8.9%`, `61.4%`, `66.6%`) while Figure 1's own caption and alt text explicitly claim it plots `development` pairs**, creating a direct visible numerical contradiction against the `development` values (`22.54%`, `74.32%`, `88.02%`) reported 20 lines later in Section 3.1. Because this is a factual dataset-split mislabeling in a main figure caption, Phase 5 cannot pass until `C1` is resolved and re-verified.

---

## Findings Register

### CRITICAL Blockers

#### `C1` — Figure 1 Panel B plots `held_out` Fremin BLASTn `<20` fractions while its caption and alt text claim `development` pairs

- **Evidence in code (`paper/scripts/build_paper_artifacts.py`):**
  - Lines 134 & 179: `metrics = src.json(FIX / "metrics.json")` (`experiments/20261225-h1-c1-fixed-exploratory-heldout/metrics.json`, the **`held_out`** split) and `h1_fremin = metrics["fremin_report"]`.
  - Lines 671–685 (`figure1`): Panel B plots `[report[k]["frac_blast_lt20"] for k in strata]` from `n["h1_fremin"]`.
- **Rendered values verified directly in `paper/figures/fig1_h1_twilight_and_c1.png` (Panel B, "Fremin 2023 screen / True pairs below 20 bits"):**
  - `All`: **`26.3%`** (`held_out` raw: `0.263255`, `2,001 / 7,601`)
  - `55–95%`: **`8.9%`** (`held_out` raw: `0.089317`, `454 / 5,083`)
  - `<55%`: **`61.4%`** (`held_out` raw: `0.614376`, `1,547 / 2,518`)
  - `<45%`: **`66.6%`** (`held_out` raw: `0.666090`, `770 / 1,156`)
- **Contradicting prose in `paper/manuscript.md`:**
  - Line 75 (image alt text): `![Retrieval before and after correction, development BLASTn coverage and held-out decoy discrimination](figures/fig1_h1_twilight_and_c1.png)`
  - Line 77 (Figure 1 caption): `**Figure 1.** The grouped-order row records the retracted computation. **The bit-score panel uses known development pairs.** The decoy panel asks whether a sequence resembles a real RNA, a different task from identifying its relatives.`
  - Line 97 (Section 3.1 prose): `On development data, 22.54% of true pairs fell below the 20-bit criterion overall, rising to 74.32% below 55% identity and 88.02% below 45%.` (Verified against `experiments/20261225-h1-dev-full/metrics.json` → `fremin_report`: `0.225397`, `0.094960`, `0.743202`, `0.880174`.)
- **Impact:** A reader comparing Figure 1 Panel B (`26.3% / 61.4% / 66.6%`) against the caption ("uses known development pairs") and the body paragraph immediately below (`22.54% / 74.32% / 88.02%`) encounters an unexplainable factual mismatch between two different splits both labeled as development data.
- **Required Fix (choose one cleanly):**
  1. **Option A (prose-only, consistent with Figure 1's `Exploratory held_out replay · 745 trimmed records in 64 families` subtitle):** Update `paper/manuscript.md` lines 75 and 77 so Figure 1's alt text and caption accurately state that Panel B shows **held-out** pairs (`26.3%` overall, `61.4%` below 55% identity, `66.6%` below 45%), and report those held-out percentages alongside the development percentages in Section 3.1 line 97 (preserving the distinction between splits).
  2. **Option B (builder + figure rebuild):** Keep the caption as development pairs, update `paper/scripts/build_paper_artifacts.py` to read `fremin_report` from `experiments/20261225-h1-dev-full/metrics.json` (recording its SHA-256 in `manifest.json`), label Panel B's subtitle explicitly as `Development split`, regenerate all outputs + `manifest.json`, and update `paper/README.md`'s expected manifest SHA-256.

---

### WARNINGS

None beyond `C1`.

---

### INFO Notes

- **`I1` — Incomplete author initials in `paper/references.bib`:** 15 of 19 BibTeX entries list surnames only (e.g., `Nawrocki and Eddy`, `Rivas and Clements and Eddy`), matching the metadata recorded in `literature/README.md`. This is transparently disclosed in `paper/README.md` (`The bibliography retains surnames alone where the verified records provide no initials.`), and zero citations are fabricated.
- **`I2` — Figure 3 Panel B omits off-structure controls (`A118`, `A418`) and collapses two columns:** Figure 3 Panel B displays the 5 frozen primaries plus the 2 known-Fremin positive controls (`A144`, `A152`) with an explicit footnote (`Below line: known-Fremin controls`), while `A118` and `A418` remain fully tabulated in Table 3. Its `Syn. aln veto` and `Phylo aln null` columns plot `clean_fixed` statuses (which match `clean_non_seed_denovo` for all three tested families `A107`, `A144`, `A152`), and `Repeat / novelty` plots `novelty` (`Open`, consistent with `artifact = UNRESOLVED_REPEAT_DEFINITION_SENSITIVE` for all 5 primaries).
- **`I3` — Working tree status:** `git status --short` showed only `M .swarm/events.jsonl` (expected active swarm ledger state) and zero modifications in `experiments/`, `data/splits/`, `data/manifests/`, `paper/`, `src/`, `scripts/`, or `tests/`.

---

## Detailed Verification Results

### 1. One-Command Byte-for-Byte Deterministic Replay — **PASS**

| Check | Command / Verification | Result |
|---|---|---|
| In-place manifest verification | `uv run python paper/scripts/build_paper_artifacts.py --verify` | Exit 0: `Verified 182 inputs and 22 outputs.` |
| Clean replay to `/tmp/virdec_paper_repro` | `uv run python paper/scripts/build_paper_artifacts.py --output-dir /tmp/virdec_paper_repro` | Exit 0: `Built 22 outputs from 182 inputs in /private/tmp/virdec_paper_repro` |
| Byte-for-byte comparison (`diff -rq`) | Compared `figures/` (8), `tables/` (11), `exploratory_alignments/` (3), and `manifest.json` | **0 byte differences across all 22 outputs + `manifest.json`** |
| `paper/manifest.json` SHA-256 | `shasum -a 256 paper/manifest.json` | `aa2bff63c5fd651646c822328ce044b7273df572b33b5373a26207c5248e9c88` (exact match to `paper/README.md`) |
| Independent SHA-256 audit of manifest | Rehashed all 182 `inputs`, 22 `outputs`, and `builder_sha256` (`49cb9781…`) | **0 SHA-256 mismatches** |
| Exploratory `.sto` byte identity | Compared `paper/exploratory_alignments/A107_*.sto` vs `experiments/20261226-phase4-falsification/outputs/alignments/` | Exact byte identity (`24,935` bytes, `16,910` bytes) |
| PNG validity & 300-DPI check | Pillow `Image.open` + `.load()` on all 4 `paper/figures/*.png` | All 4 valid RGBA `4200×2280` @ `300 DPI` (`497,055`, `389,740`, `483,088`, `376,345` bytes) |
| Temp directory cleanup | `rm -rf /tmp/virdec_paper_repro` | Removed cleanly |

---

### 2. Exhaustive Numerical Reconciliation vs Raw `experiments/*` — **FAIL on `C1` only (all other figures/tables/prose verified exact)**

#### H1 (Phases 1–2)
Verified directly against `data/splits/rfam_viral_split.json` (SHA-256 `de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`), `experiments/20261225-h1-dev-full/metrics.json`, `experiments/20261225-h1-held-out-final/{metrics.json,outputs/*}`, and `experiments/20261225-h1-c1-fixed-exploratory-heldout/{metrics.json,outputs/*}`:

- **Split & leakage:** `150` families in `32` components; `dev` `1,337` records / `86` families; `held_out` `745` records / `64` families; `0` shared clans/viral families/cross-split BLASTn/CM hits. **MATCH.**
- **Fremin BLASTn `<20` blind spot:**
  - `dev` raw (`20261225-h1-dev-full/metrics.json`): `22.54%` (`0.225397`), `74.32%` (`0.743202`), `88.02%` (`0.880174`). Matches prose line 97.
  - `held_out` raw (`20261225-h1-c1-fixed-exploratory-heldout/metrics.json`): `26.33%` (`0.263255`), `8.93%` (`0.089317`), `61.44%` (`0.614376`), `66.61%` (`0.666090`). Plotted in **Figure 1 Panel B** while mislabeled as `development` in Figure 1 caption & alt text (**`C1`**).
- **Retracted `VirDec-Full`:** `AP55=0.333639`, `AP45=0.347454`, `BLAST<20=0.147562`, `MAP55=0.499963`, `ARI=0.458585`; original Wilcoxon vs BLASTn `p=0.756166`. **MATCH.**
- **Post-C1 exploratory `held_out` (Table 1 & prose):**
  - `VirDec-Full`: `0.273521 / 0.268655 / 0.110574 / 0.385922` (`ARI=0.306331`, 95% CI `[0.127270, 0.492150]`; wins `10/20` vs Flat-Full `p=0.474905`, `7/20` vs BLASTn `p=0.227330`).
  - `VirDec-Struct`: `0.310643 / 0.233843 / 0.247232 / 0.373745` (`ARI=0.538748`).
  - `G3_tree_edit_ens`: `0.278530 / 0.148683 / 0.290173 / 0.367152` (`ARI=0.655234`).
  - `Flat-Full-Combined`: `0.332997 / 0.310532 / 0.117582 / 0.398961` (`ARI=0.322857`).
  - `Flat-Struct-Combined`: `0.233084 / 0.105542 / 0.320060 / 0.439616` (`ARI=0.620444`).
  - `BLASTn`: `0.313508 / 0.214833 / 0.007487 / 0.459967` (`ARI=0.707922`).
  - `length_only`: `MAP55=0.419024`; `length_plus_gc`: `0.151993 / 0.083367 / 0.115564 / 0.446056`.
  - `BLASTn+VirDec-Struct` (`0.384019 / 0.282356 / 0.043571 / 0.570767 / 0.782953`) & `BLASTn+Flat-Struct` (`0.492308 / 0.285783 / 0.194765 / 0.645812 / 0.830390`). **ALL MATCH.**
- **Dependence, strata, permutation, Task 1C & dev compression:**
  - `263,799` negatives; `1,547 / 2,001` BLAST<20 positives also `<55%` id; `ROOL` (`411`) + `GOLLD` (`366`) = `777 / 2,518` twilight positives (`63.64%` AP55 / `76.19%` AP45 share in retracted run per `phase2_benchmark_skeptic_audit.md`); `CC23` = `1,594 / 2,518`.
  - 6 components across 20 twilight families, 11 contrasts, min BH `q = 0.171875` (`0.1719`).
  - Permutation invariance: `max_abs_diff = 0.0` for seeds `101`, `202` (and `99999` in independent recheck).
  - Task 1C AUROCs: `mfe_zscore = 0.877769`, `ncd_zstd_covar_resid = 0.746638`, `str_covar_compression_gain = 0.683573`, `tree_repair_bits_per_node = 0.670292`, `mfe_zscore+0.25*tree_repair_bpn_gc_resid = 0.861822`.
  - `paper/README.md` dev compression check snippet executed verbatim: `G1_raw_sequitur = 2.531 bits/nt`, `G1_raw_repair = 2.010 bits/nt` (`1 rule`), gains `32.6%` / `32.7%` / `42.6%`, SHA-256 `df940293…` verified. **ALL MATCH.**

#### H3 (Phase 3)
Verified directly against `experiments/20261226-h3-multirealm-profile/{config.json,metrics.json,outputs/*.csv}`:

- `250` accessions, `5` strata, `4` realms (`200` *Riboviria*, `35` *Floreoviria*, `12` *Varidnaviria*, `3` *Duplodnaviria*); `4,609` primary 120-nt windows from `9,149` real–shuffle pairs; `4,444` retained non-LC pairs across all `250` accessions.
- *Leviviricetes*: `991` retained, `ΔMFE z = −2.348201` (`q = 2.36848e-14`), `ΔTree = +0.317056` (`q = 1.65793e-13`), partial `ρ = −0.625809`. All other 4 strata in Table 2 and Figure 2 match to every displayed digit.
- `40` paired Wilcoxon tests in `h3_realm_summary.csv`; `6/50` unadjusted and `0/50` composition-adjusted UTR/intergenic-vs-ORF contrasts (`100`-test BH family, min adjusted `q = 0.074557`).
- Coupling: `34/35` BH significant; TreeRePair partial `ρ` range `−0.6258` to `−0.5455`.
- Annotations (`281` Rfam + `1,511` Fremin RNA models): `51` Rfam + `137` Fremin (`2` shared) = `186` union positives, `51` reverse-only (`43` in *Leviviricetes*).
- Family-held-out classification: AUROC `0.835711 → 0.832653` (`q = 0.089910`), AUPRC `0.146567 → 0.144212` (`q = 0.266733`), `0/6` BH tests pass. **ALL MATCH.**

#### H2 & Phase 4 Falsification / Novelty v2
Verified directly against `experiments/20261226-h2-discover-candidates/`, `20261226-h2-catalog-v2/`, `20261226-phase4-falsification/`, `20261226-phase4-novelty/`, and `20261226-phase4-novelty-v2/`:

- **Funnel:** `1,745` genomes (`941` *Leviviricetes*, `196` small DNA phage, `608` Rfam-sparse +ssRNA), `8,380,374 bp` (`8.38 Mb`); Stage-1 `151` Rfam + `2,418` Fremin hits; `179,414` folded windows → `50,906` `z30` pass → `50,906` grammar pass (`0` rejected) → `16,303` loci → `1,368` clusters → `22` recruited → `21` components (`A107+A131` merged) → `12` adjusted negatives (`8` strict raw Rfam negative) → `5` primaries → **`0` confirmed H2 discoveries (`0/5` cleared all gates)**.
- **Batch & locus nulls:** Batch = `1,813` sequences, `231,408 nt` across `4,336` Rfam and `10,006` Fremin CMs; `822 / 1,001` NR98 rows scored (`753` clean + `69` partial-only, `179` unscored). `A107`, `A238`, `A424`, `A462` conjunction `p = 1/501 = 0.001996`, BH `q = 0.002495`, BY `q = 0.005697`.
- **A107:** `160` NR98, `147` clean, `121` clean non-seed; dinuc MFE `−51.01` vs `−33.30 ± 0.30` (`z = +58.20`), dinuc tree `1.868` vs `1.134 ± 0.034` (`z = +21.86`), syncodon MFE `−51.01` vs `−35.69 ± 0.33` (`z = +46.08`), syncodon tree `1.868` vs `1.236 ± 0.031` (`z = +20.35`). R-scape: `4` clean fixed (`min E = 1.80e-10`, exp `6.4`, sens `3`), `4` clean de novo (`min E = 1.25e-8`, exp `6.5`), `3` clean non-seed de novo (`min E = 1.22e-10`, exp `6.3`, sens `2`), `0` pairs / `0.0` expected in both `noLP` subsets. `syncodon_aln`: `0/100` exceedances in both subsets (`89×0, 11×1` fixed; `97×0, 3×1` non-seed). All `10` evaluated `rscape_phylo_null` series changed gap masks in `100/100` draws (`MASK_MISMATCH_INCONCLUSIVE`).
- **A107 prior matches, repeats, exclusions & sample reuse:** `7` batch / `31` standalone Rfam; `39` batch / `205` standalone Fremin; batch seed BLASTn `0.003` Rfam / `0.001` Fremin; `A107::s14` (non-NR98) `RNAVirus_356` BLASTn `5.39e-6` and `RNAVirus_913` reverse-frame tBLASTx `6.85e-7`. Repeat sensitivity: `0` DUST / `0` homopolymer `≥6 nt`; `160 / 59 / 22` (`159` exact homotriplets). Union-flag-excluded sensitivity: `4 / 2 / 2` pairs (`n=125, 125, 102`). Independently recomputed other-cluster `selected.json` seed overlaps: **`54/121` A107** and **`152/283` A238**; shared clean accessions **`145`**; external boundary CpG/UpA changes `79/147` A107 and `1/294` A238. `h18` protein projection: `41` & `43 nt` (MS2 M2b), `96 nt` (Qβ M-site, `1 nt` core).
- **Other primaries & controls:**
  - `A238`: `339` NR98, `294` clean, `283` non-seed; `2 / 6.0` fixed, `1 / 5.9` non-seed (`FAIL`); off-structure `225–226` `E=7.89e-28`, `0.6%` canonical, `336/338` at codon pos `1:2`; supplied min `5.72e-6`; `4` batch Rfam, `11` Stage-1 Fremin recruits, `6` plus-strand `RNAVirus_630` (only `h221` Stage-1 overlap, `4/6` tBLASTx HSPs, `h255` tBLASTx `1.7e-6` & BLASTn `8.34e-5`, best `E_lib = 0.040953`; `DNAVirus_4811` reverse `0.014743`); `223/223` Motif A; `12` canonical HSPs from `8` queries.
  - `A424`: `19 / 14 / 9`; `2/100` `syncodon_aln` veto (`p = 0.0297`), `0 / 0.8` non-seed.
  - `A462`: `14 / 14 / 6`; `1 / 4.5` fixed (`FAIL`), `0 / 4.3` clean de novo (`FAIL`), `1 / 1.2` non-seed.
  - `A602`: `11 / 9 / 0`; `1 / 0.4` fixed, BH `q = 0.007984`, BY `q = 0.018230`.
  - Controls: `A118` (`44/1/0`), `A418` (`13/0/0`), `A144` (`204/124/110`, `3/2.6` fixed & non-seed, `0/100` syncodon), `A152` (`197/150/143`, `2/6.4` fixed & non-seed, `1/6.6` clean de novo `FAIL`, `0/100` syncodon).
- **Literature & provenance:** `175` keyed / `173` distinct DOI-or-ID records; `8` Crossref queries capped at `75` rows; direct bioRxiv/medRxiv requests cover `2026-12-25`–`2026-12-26`; W1 missing runner `668b0529…`, audited hash `827272fc…`, `103` resumed scores. **ALL MATCH.**

---

### 3. ADR-0003 / ADR-0004 / ADR-0005 / ADR-0006 Guardrail Compliance — **PASS**

Sentence-by-sentence review of `paper/manuscript.md` (lines 1–225) and `paper/exploratory_alignments/README.md` (lines 1–5):

- **ADR-0003 (H1):** Original VirDec-Full superiority explicitly retracted; corrected held-out comparisons explicitly declared strictly exploratory; trimmed-length confounding, ROOL/GOLLD & 6-component dependence, transductive scoring, NSPDK proxy scope, nucleotide retention in structural channels, and fixed-fold permutation invariance scope all faithfully reported. No prohibited confirmatory H1 claim found.
- **ADR-0004 & ADR-0006 (H3):** Strictly framed as observational paired-window associations across 250 accessions / 5 strata / 4 realms; explicitly disclaims causal selection, pan-viral extrapolation, and classification equivalence; discloses `51` reverse-only overlaps, `0/50` adjusted UTR-vs-ORF contrasts, and `125` shared H2/H3 accessions.
- **ADR-0004 / ADR-0005 / ADR-0006 (H2 & Phase 4):** Explicitly states `0/3` confirmed discoveries and `0/5` primaries clearing all gates; explicitly reports `0` grammar rejections among `50,906` `z30` survivors; classifies `A107` throughout (including `exploratory_alignments/README.md`, Table 4, and Figure 4) as a **blocked exploratory observation** (not confirmed, not novel, no functional assignment, not Rfam-ready); classifies all `10` `rscape_phylo_null` series as `inconclusive` due to `100/100` changed gap masks; withdraws the 25% repeat cutoff and reports `UNRESOLVED_REPEAT_DEFINITION_SENSITIVE`; discloses `RAW_ONLY_UNRESOLVED`, missing local Synplot2 (PMID 25326325) and RNAStructuromeDB/ScanFold coordinate intersections, bounded literature coverage, genome-wide multiplicity ceiling, lack of external replication, and both Phase 3 W4 and Phase 4 W1 provenance gaps.

---

### 4. Citations, Links, Immutability & Test Suite — **PASS**

- **BibTeX (`paper/references.bib`):** `19/19` entries match `paper/manuscript.md` citation keys 1:1 (`0` missing, `0` uncited, `0` duplicates). Every DOI, PMID, URL, title, venue, and year was verified directly against `literature/README.md`, `experiments/20261226-phase4-novelty/outputs/literature_queries.json`, and `experiments/20261226-phase4-novelty-v2/outputs/comparator_coverage_audit.json`. **Zero fabricated citations.**
- **Internal Markdown links:** All `40/40` links in `paper/manuscript.md` (including `#development-compression-check` anchor) and `15/15` links in `paper/README.md` resolve to existing local targets.
- **Historical immutability:** `git diff HEAD -- experiments/ data/splits/ data/manifests/` returned `0` bytes; `git status --porcelain experiments/ data/splits/ data/manifests/` returned empty (zero diff on all 9 historical `experiments/` runs, `data/splits/`, and `data/manifests/`).
- **Test suite & linter:**
  - `uv run pytest -q` → **186/186 passed** (exit 0, 2m11s).
  - `uv run ruff check paper/scripts/build_paper_artifacts.py tests/test_paper_artifacts.py` → **`All checks passed!`** (exit 0).
