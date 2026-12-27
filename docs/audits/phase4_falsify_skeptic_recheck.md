# Phase 4 independent falsification recheck

**PHASE 4 GATE VERDICT — PASS WITH WARNINGS**

Reviewed `0976bbe073b10af17d9f30d348605d1289ffa946` against the [initial audit](phase4_falsify_skeptic_audit.md) of `8ae31b7` on 2026-12-26. **C1 and C2 are closed for the negative-result manuscript defined in [ADR-0006](../decisions/0006-phase4-remediation-and-paper-scope.md). Zero of five primaries qualify for H2.** Three were required. All five retain unresolved artifact, novelty and homology assessments. A107 remains a blocked exploratory observation.

The two critical reporting defects have evidence for resolution. This review did not change the ledger. At event 141 the two critical entries and grouped warning were still open. Record their disposition before changing phase under [the exit rule](../spec.md). Two additional reproducibility warnings below concern an untracked but recoverable input and repository-wide lint.

## C1 — Closed by correction and withdrawal

I matched the nine frozen Stockholm alignments to the eligibility rows and RefSeq FASTA slices, then independently computed tandem presence for each locus without calling the project scanner. For every period and start I counted differences from the most frequent base in each phase of the window. I required at least two complete copies, three copies or 18 bases, and at most 10% mismatches. This retains the initial audit's two-copy convention. The three columns vary minimum period and span only.

| Component | NR98 | Literal 1–30 | 2–30, no span floor | Historical 2–30, ≥12 nt |
|---|---:|---:|---:|---:|
| A107 | 160 | 160 | 59 | 22 |
| A238 | 339 | 336 | 115 | 40 |
| A424 | 19 | 19 | 3 | 0 |
| A462 | 14 | 14 | 4 | 2 |
| A602 | 11 | 11 | 5 | 0 |
| A118 | 44 | 44 | 5 | 1 |
| A418 | 13 | 13 | 5 | 0 |
| A144 | 204 | 204 | 131 | 35 |
| A152 | 197 | 197 | 66 | 11 |

All 3,003 tandem decisions matched [the locus table](../../experiments/20261226-phase4-novelty-v2/outputs/repeat_loci_v2.tsv). Aggregates and flag unions matched [the summary](../../experiments/20261226-phase4-novelty-v2/outputs/repeat_screen_v2.tsv). A107 has 159 exact homotriplets. Both positive controls saturate under the literal rule. This sensitivity cannot establish contamination or clearance. The summary, ADR and [appended correction](../findings-log.md#L31) withdraw the unpreregistered 25% cutoff and unqualified clean labels. The revised novelty runner returns `UNRESOLVED_REPEAT_DEFINITION_SENSITIVE` for all five. The subset name `clean` denotes coding eligibility only.

**A107 sensitivity.** The 24 historical sequence flags and 13 partial CDS rows overlap twice. Their union excludes 35. I checked row identities and ungapped sequences, fixed-column removal, modal projection of the eight supplied pairs, and the [seven numeric reports, structures and JSON files](../../experiments/20261226-phase4-novelty-v2/outputs/rscape/) against [the sensitivity table](../../experiments/20261226-phase4-novelty-v2/outputs/a107_flag_excluded_rscape.tsv). The counts below use supplied pairs with E < 0.05, separation >3 and reported canonical fraction ≥60%.

| Exclusion | Subset | Rows | Qualifying | E < 0.05/22 | Expected |
|---|---|---:|---:|---:|---:|
| Union | Fixed | 125 | 4 | 3 | 6.1 |
| Union | Realigned | 125 | 2 | 2 | 6.4 |
| Union | Non-seed realigned | 102 | 2 | 2 | 6.1 |
| Adapters | Full fixed | 158 | 4 | 4 | 6.6 |
| Adapters | Eligible fixed | 145 | 4 | 4 | 6.4 |
| Adapters | Eligible realigned | 145 | 4 | 3 | 6.6 |
| Adapters | Non-seed realigned | 119 | 3 | 2 | 6.4 |

Every row is descriptive and exploratory. All seven stderr records show RFview rendering errors. The numeric reports reproduced. All seven analyses reuse the reference structure and none repeats the alignment vetoes.

## C2 — Closed as a coverage record and correction of claims

Filtering the [frozen catalog](../../experiments/20261226-h2-catalog-v2/outputs/candidate_catalog_v2.json) for adjusted/GA negatives with supplied support recovers exactly the first five rows above. The [coverage matrix](../../experiments/20261226-phase4-novelty-v2/outputs/prior_art_coverage_v2.tsv) contains 30 unique component–comparator pairs. Each status and evidence string matches the appropriate section of the [adjudication](../../experiments/20261226-phase4-novelty-v2/outputs/prior_art_adjudication_v2.md). All 30 novelty decisions remain unresolved. The six comparators are Rfam 15.2, Fremin 2023, Firth 2014 Synplot2, RNAStructuromeDB/ScanFold, the canonical Leviviricetes panel and the bounded 2023–2026 literature search.

- **Missing comparisons.** All ten Synplot2 and ScanFold rows explicitly say untested and unavailable. I found no corresponding local files under data or literature. The [coverage archive](../../experiments/20261226-phase4-novelty-v2/outputs/comparator_coverage_audit.json) records Firth PMID 25326325, DOI 10.1093/nar/gku981, a failed full-text request, a ScanFold query with zero results and a download timeout. No coordinate intersections were performed. Across 361 distinct accessions, only A238 includes creation dates by 2014, for GA NC_001426.1 (1986), PRR1 NC_008294.1 (2006) and Hgal1 NC_019922.1 (2012). Read the other rows' `POST_2014_TAXA` shorthand as accession dates only. Earlier coverage under another name remains possible. This checks archived metadata, without a new external search.
- **Model evidence.** I reconciled all 361 in-scope batch rows with [catalog v2](../../experiments/20261226-h2-catalog-v2/outputs/batched_cmsearch_hits.tsv) and 714 standalone identities, coordinates, strands and E-values with its evidence ZIP. I checked the stored best-HSP JSON against the [adjudication columns](../../experiments/20261226-phase4-falsification/outputs/killcheck1_cm_adjudication.tsv). In frozen order, raw batch Rfam counts are 7, 4, 0, 0, 0 and Fremin counts are 39, 39, 2, 2, 2. No primary has a GA or adjusted hit. The three strict Rfam batch passes apply only to that screen.
- **A107+A131.** Batch seed BLASTn minima are 0.003 in Rfam and 0.001 in Fremin (A131::s2). Standalone counts are 31 and 205. Non-NR98 A107::s14 gives RNAVirus_356 BLASTn 5.39e-6 over 20 nt and RNAVirus_913 tBLASTx 6.85e-7 over 26 aa on the reverse subject frame. The [canonical dossier](../../experiments/20261226-phase4-novelty/outputs/candidate_novelty_dossiers.json) has zero qualifying nucleotide panel hits. Only the h18 projection supports the reported positional comparison, with 96 nt of Qβ M-site overlap and 1 nt of core overlap.
- **A238.** Six plus-strand RNAVirus_630 rows cover six accessions. Only h255 supplies both model-specific minima, 1.7e-6 over 16 aa and 8.34e-5 over 30 nt. Four rows have tBLASTx HSPs. Only h221 intersects that [Stage-1 model](../../experiments/20261226-h2-catalog-v2/outputs/stage1_recruit_overlaps.tsv). The minimum adjusted E for RNAVirus_630 is 0.040953. Reverse DNAVirus_4811 reaches 0.014743. Twelve canonical HSPs come from eight queries, nine against genomes. The 223 annotated Motif A overlaps make coding conservation plausible. These records cannot establish six independent confirmations of RNA homology.

[README](../../README.md), ADR-0006 and the final findings entry agree at their respective levels of detail. The two earlier log entries retain superseded claims by design. Cite the correction with them.

## W1–W6 and independent decision checks

| Item | Disposition and evidence |
|---|---|
| W1 | **Disclosed, provenance gap persists.** The three score-start ZIP members match their pins, including runner `fe9a372c…`. The evidence config expects `668b0529…`. The runner at `8ae31b7` hashes to `827272fc…` and at review to `27d879b5…`. Both evidence modules match. Ordinary verify exits 0 with a warning. Strict verify exits 1 on the runner alone. The 103 resumed scores lack contemporaneous interruption digests. |
| W2 | **Resolved prospectively.** An independent wrapped offline replay matched both historical artifact TSVs byte for byte. I verified actual argv, both source hashes, all 18 input pins including nine alignments, the archive, GenBank and FASTA, and all five unresolved labels. A second invocation refused the nonempty directory without changing any bytes. Tests also exercise bare archives. |
| W3 | **Scoped to within-locus counts.** The score file set matches 822 eligible rows, 753 clean plus 69 partial, leaving 179 unscored. Replaying deterministic streams until the first changed external count or exhaustion reproduced 79/147 A107 and 1/294 A238, zero for the other primaries. Internal CpG/UpA preservation does not extend to the adjacent genome bases. |
| W4 | **Dependence disclosed.** Intersecting against all 1,368 selected clusters reproduced other-cluster seed overlaps in 54/121 A107 and 152/283 A238 non-seeds, with 145 shared clean accessions. Both fresh A107 noLP structures supplied zero pairs. Four and three projected correlations reappear off-structure with identical E-values. External validation is absent. |
| W5 | **Inconclusive.** I regrouped [2,000 draw records](../../experiments/20261226-phase4-falsification/outputs/killcheck3b_alignment_draws.tsv), checked replicate IDs, distinct digests and exceedances. All ten evaluated phylogenetic series changed masks in 100/100 draws each. The ten synonymous series had zero changes. This checks stored diagnostics. The synthetic alignments are unavailable for independent mask comparison. |
| W6 | **Count corrected, search bounded.** The [query archive](../../experiments/20261226-phase4-novelty/outputs/literature_queries.json) has 149 PubMed and 26 additional Europe PMC keys, six without DOIs. Two duplicated DOIs reduce 175 IDs to 173 lowercase DOI-or-ID keys. These include preprints and journal versions. Eight Crossref returns have 75 rows each. Direct server requests span December 25–26 only. |

I recomputed clean primary endpoint tails from the score arrays and adjusted the five maxima independently. The first four conjunctions give BH 0.002495 and BY 0.005697. A602 gives BH 0.007984 and BY 0.018230. These are conditional comparisons after 179,414 windows. They establish no genome-wide FDR. The historical runner's constant zero was unnecessary for the verdict. [Subset evidence](../../experiments/20261226-phase4-falsification/outputs/killcheck4_rscape_subsets.tsv) and [vetoes](../../experiments/20261226-phase4-falsification/outputs/killcheck3b_alignment_nulls.tsv) independently block promotion. A107 fails strict Rfam, A238 also fails powered non-seed support, A424 is underpowered with two synonymous exceedances, A462 fails powered fixed support and A602 has no eligible non-seeds. No structural absence or functional identity follows.

## Integrity and reproducibility

The eight historical runs, splits and manifests have zero diff from `8ae31b7` to `0976bbe` and from the latter to disk. All 1,686 protected tracked files matched their Git blobs. The locked split SHA-256 remains `de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`. I checked exact output membership and SHA-256 for H2 discovery (3,476), catalog v2 (9), falsification (1,018), novelty (5) and novelty v2 (34). All 27 v2 input pins and 39 root-manifest entries matched. The [v2 output manifest](../../experiments/20261226-phase4-novelty-v2/outputs/checksums.json) hashes to `01cdd925f2afd61b713a0c6522dbfc58772f4ff219c4ea4492058989a43f8532`.

The fresh destination reproduced all 35 files under outputs including the manifest. I removed it after verification. **181/181 tests passed.** The following commands use the local pinned data and installed tools. The two expected nonzero checks are listed last.

```sh
export PYTHONDONTWRITEBYTECODE=1 UV_NO_SYNC=1 PYTEST_ADDOPTS="-p no:cacheprovider" RUFF_NO_CACHE=true
git diff --exit-code 8ae31b7 0976bbe -- experiments/20261225-* experiments/20261226-h[23]-* experiments/20261226-phase4-{falsification,novelty} data/splits data/manifests
uv run python scripts/run_phase4_falsification.py verify
uv run python scripts/build_phase4_remediation.py --verify
dest=/tmp/virdec_phase4_v2_recheck
test ! -e "$dest" && uv run python scripts/build_phase4_remediation.py --output-dir "$dest" &&
  diff -rq experiments/20261226-phase4-novelty-v2/outputs "$dest/outputs" &&
  uv run python scripts/build_phase4_remediation.py --output-dir "$dest" --verify
uv run pytest -q
uv run ruff check src/virdec/falsify scripts/run_phase4_*.py scripts/build_phase4_remediation.py tests/test_falsify_*.py tests/test_phase4_remediation.py
uv run python scripts/run_phase4_falsification.py verify --check-sources
uv run ruff check
```

**Additional warning — Missing checkout input.** [The builder](../../scripts/build_phase4_remediation.py#L25) requires `literature/notes/phase4_comparator_metadata.json`. It was untracked at review and absent from `0976bbe`. Local verification and pytest used the matching file. Restoring the ordinary datasets alone will leave that path missing. Include the pinned extract before distributing the replay. I recovered every byte from the committed archive in memory, so this is a packaging defect with no loss of the recorded metadata. This read-only check verifies recovery independently of the local file.

```python
import hashlib, json, subprocess
from urllib.parse import parse_qs, urlsplit

root = "0976bbe:experiments/20261226-phase4-novelty-v2/"
def committed(name):
    return json.loads(subprocess.check_output(["git", "show", root + name]))

audit = committed("outputs/comparator_coverage_audit.json")
extract = {k: audit[k] for k in ("method", "nuccore", "scanfold", "synplot2")}
for page in extract["nuccore"]:
    ids = parse_qs(urlsplit(page["url"]).query)["id"][0].split(",")
    page["createdate"] = {k: audit["accessions"][k]["nuccore_created"] for k in ids}
payload = (json.dumps(extract, sort_keys=True, indent=2) + "\n").encode()
pin = committed("config.json")["inputs"]["literature/notes/phase4_comparator_metadata.json"]
assert len(payload) == 21648 and hashlib.sha256(payload).hexdigest() == pin
print(pin)
```

**Additional warning — Repository lint.** Ruff 0.17.8 exited 1 with 21 diagnostics across five files unchanged since the initial audit. Counts were five in the split builder, eleven in the Rfam census, one in the tool verifier, three in the tools module and one in split tests. The scoped Phase 4 command above passed. A repository-wide clean-lint claim would be inaccurate.
