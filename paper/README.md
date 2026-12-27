# VirDec preprint and reproducibility guide

Read the [manuscript](manuscript.md) with its [BibTeX bibliography](references.bib). The corrected benchmark is exploratory. No H2 family was confirmed.

## Reproduce the paper artifacts

Run from the repository root with the pinned inputs in [the manifest](manifest.json). Use the locked Python environment (`uv sync --extra dev --locked` for setup). The full test suite also uses the project's local data and [verified tools](../scripts/verify_tools.py).

```sh
uv run python paper/scripts/build_paper_artifacts.py
uv run python paper/scripts/build_paper_artifacts.py --verify
shasum -a 256 paper/manifest.json
uv run pytest
```

Expected manifest SHA-256 is `aa2bff63c5fd651646c822328ce044b7273df572b33b5373a26207c5248e9c88`.

The first command regenerates the managed outputs and manifest from frozen results. To check a checkout before replacing anything, run `--verify` first. It checks the builder, 182 inputs and 22 outputs against the local manifest. Compare its digest with the value above. The [paper tests](../tests/test_paper_artifacts.py) also rebuild into a temporary directory and compare bytes. The manifest excludes the prose and bibliography. Regeneration does not repeat discovery or recover the missing historical runner and recruitment matrices.

## Inventory

- [Builder](scripts/build_paper_artifacts.py) and [numeric record](tables/paper_numbers.json)
- [H1](tables/table1_h1_heldout_exploratory.md), [H3](tables/table2_h3_multirealm.md), [H2](tables/table3_h2_phase4_gauntlet.md), [A107 and controls](tables/table4_a107_exploratory_and_controls.md) and [prior art and repeats](tables/table5_prior_art_and_repeat_sensitivity.md), each with a CSV companion
- [Figures](figures/) in PNG and SVG, plus [two exploratory A107 alignments](exploratory_alignments/README.md) in Stockholm format. Both are blocked from Rfam submission.

For a formatted bibliography, run `(cd paper && pandoc manuscript.md --citeproc --bibliography=references.bib -s -M pagetitle="VirDec" -o manuscript.html)`. The bibliography retains surnames alone where the verified records provide no initials.

## Development compression check

The historical [development metrics](../experiments/20261225-h1-dev-full/metrics.json) are separate from the generated tables. Raw Sequitur cost **2.531 bits/nt**. Exact KT-MDL Re-Pair retained **1 rule** and cost **2.010 bits/nt**. Neither beat 2 bits/nt. Selected context and structural encodings saved **32.6%–42.6%** relative to the cost of coding each token stream without a grammar. This range describes the selected encoders in the original order-sensitive study. Lossless nucleotide storage is a separate question.

```sh
uv run python - <<'PY'
from hashlib import sha256
from pathlib import Path
import json
raw = Path("experiments/20261225-h1-dev-full/metrics.json").read_bytes()
assert sha256(raw).hexdigest() == "df9402933bc4006d782e60c4cdeed5cdc7a1f66cc1d8241b9df10f1ddf32512d"
g = json.loads(raw)["grammar_metadata"]
for k in ("G1_raw_sequitur", "G1_raw_repair"):
    print(k, "%.3f bits/nt" % g[k]["bits_per_symbol"], g[k]["n_rules"], "rules")
for k in ("G1b_seq_ctx_boltz5", "G2_struct_repair_boltz", "G5_covar_repair_boltz"):
    print(k, format(g[k]["compression_gain"], ".1%"))
PY
```
