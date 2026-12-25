# Phase 2 benchmark remediation recheck

Independent review of `03625e5c7eb1ae9839f055800e1461ffff1e23e3` on 2026-12-25, against the [original audit](phase2_benchmark_skeptic_audit.md). Both critical defects are closed. **H1 remains unsupported.** The corrected comparison is exploratory. The original holdout has been seen and the frozen weights were selected on the affected dev run. Any new confirmatory claim needs an independent unseen sample and a prospective lock.

## C1 — CLOSED

I re-induced all six inputs to the locked composites twice on the same 745 cached records. The second input used three independent permutations from NumPy seed `99999` for row order, anonymous lookup IDs and reassignment of the existing family labels. All IDs changed, 725 labels changed, and the remaining family metadata was removed. I restored both axes by row position and compared every entry to the reference. No outcome was scored or used to choose a seed.

| Similarity matrix | Maximum absolute difference | Unequal entries |
|---|---:|---:|
| `G1_raw_sequitur` | 0.0 | 0 |
| `G1b_seq_paired_boltz3` | 0.0 | 0 |
| `G1b_seq_ctx_boltz5` | 0.0 | 0 |
| `G3_tree_edit_ens` | 0.0 | 0 |
| `G4_edit_both_boltz` | 0.0 | 0 |
| `G5_covar_repair_boltz` | 0.0 | 0 |
| `VirDec-Struct` | 0.0 | 0 |
| `VirDec-Full` | 0.0 | 0 |

All eight comparisons met the requested absolute tolerance of `1e-6`. The [canonical key](../../src/virdec/grammars/_canonical.py) uses the digest and exact serialized content. Sequitur and Re-Pair assign symbols after sorting. Sequitur gives identical streams a common scoring parse even when online parses differ. Edit candidates break ties by phrase. The tree code orders folds and labeled trees by content, then maps activations back to their input rows. Composite normalization sorts off-diagonal values before reduction. I found no use of family or record identity to rank these inputs. IDs associate records with cached folds. [Fold sampling](../../src/virdec/representations/folding.py) still incorporates IDs in its seeds, so this result concerns fixed folds and similarity matrices only.

[ADR-0003](../decisions/0003-h1-c1-retraction-and-remediation.md) and the [appended correction](../findings-log.md#log) explicitly retract the original Full superiority claim and identify the replay as exploratory. The [run notes](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/notes.md) and config agree. Full MAP55 falls from 0.499963 to 0.385922, below Flat-Full at 0.398961 and BLASTn at 0.459967. Corrected Full AP55 is 0.273521 with a 95% family bootstrap interval of 0.127270–0.492150. These are artifact checks, with no new evaluation of the holdout.

## C2 — CLOSED

**102 passed in 53.98 s, exit 0**, with all five authorized held-out files present. [Harness tests](../../tests/test_benchmark_harness.py) retain the permission guard and check an empty temporary cache on a cold dev load. The [baseline test](../../tests/test_baselines.py) checks existing held-out files before and after dev operations. My independent before/after snapshots matched on relative path, size, nanosecond mtime and SHA-256 for all 40 files across the ten cache files and three H1 runs. Both historical directories also passed the Git comparison below. This establishes preservation during the check. It cannot certify the historical number of executions.

## Remaining findings

**W1 — RESOLVED** for the replay. The emitted lock matches the dev lock byte for byte and retains `source_split=dev`. The historical final lock still differs as recorded in the prior audit. All six composite specs match, all tuning traces are empty and all 132 thresholds match across 33 frozen methods. Removing each of six composites, 33 method blocks and 132 individual thresholds in turn caused 171/171 hard failures before dataset loading. The [driver](../../scripts/run_h1_benchmark.py) only sweeps in the unlocked branch. The diagnostic pins the exact digest. Ordinary locked runs check schema, split, settings and completeness but can accept different valid numeric values. The [config](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/config.json) records a dirty base at `7f5d1ba`. All 26 listed source digests and five cache digests match.

**W2 — ACKNOWLEDGED WITH CAVEAT.** ADR-0003 and the correction use “structure-enriched.” Sequence features remain, the ensembles differ, and fitting on the evaluated cohort is transductive. A grammar-specific effect, unseen-query performance and evolutionary covariation are unproven.

**W3 — ACKNOWLEDGED WITH CAVEAT.** ADR-0003 identifies NSPDK as a proxy and cites the prior 260-record, 22-family merge. The saved MFE proxy ARIs are 0.218263 for average linkage and 0.636796 for connected components. The correction makes no full GraphClust claim. The merge size comes from the prior audit.

**W4 — ACKNOWLEDGED WITH CAVEAT.** I counted 777/2,518 and 506/1,156 positives for ROOL plus GOLLD below 55% and 45% identity, respectively. CC23 contributes 1,594 and 835. These counts do not measure shares of AP. The 20 families occupy six components of sizes 9, 5, 3, 1, 1, 1. Enumerating all 64 sign patterns reproduced all 11 component MAP55 signed-rank p-values and minimum BH q = 0.171875. No contrast survives 0.05. Dependence, low power and multiplicity across endpoints remain.

**W5 — ACKNOWLEDGED WITH CAVEAT.** Length alone scores 0.419024 MAP55 and length plus GC scores 0.446056. BLAST<20 selects 2,001 positives while retaining 263,799 negatives. Only 1,547 selected positives also meet the twilight cutoff. ADR-0003 states the conditioning. The correction omits the historical 19.7× ratio. The observed length association cannot establish a causal explanation.

**W6 — ACKNOWLEDGED WITH CAVEAT.** The [repeat report](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/outputs/low_complexity_audit.json) records 0/100 whole-rule flags by weight for raw Sequitur, 21/100 by count and 53/100 weighted prefixes with a run of at least four bases in the first 48 characters. ADR-0003 discloses this distinction and excludes the two joint channels from coverage. The log relies on the ADR for this qualification.

**W7 — ACKNOWLEDGED WITH CAVEAT.** The correction reports the losses against flat methods. Its final sentence compresses separate comparisons. Flat-Struct beats Struct on BLAST<20 (0.320060 vs 0.247232) and MAP55 (0.439616 vs 0.373745). Among rescues, BLASTn+Flat-Struct beats BLASTn+VirDec-Struct on all six ADR measures, but its BLAST<20 score of 0.194765 trails standalone Flat-Struct. Full also exceeds BLASTn on AP45 and conditional BLAST<20 despite trailing on AP55 and MAP55. ADR-0003 is precise on these points. Read the historical log entries with the appended retraction. The correction alone does not restate every limitation.

## Evidence and reproduction

From the repository root, the split manifest passed. The dev and held-out sets had zero shared accessions, nonempty clans, component IDs, viral family labels, capped record names or literal cached sequences. I did not rerun external homology searches. The [artifact verifier](../../scripts/verify_h1_remediation.py) passed and reproduced the table and component adjustment from the [saved metrics](../../experiments/20261225-h1-c1-fixed-exploratory-heldout/metrics.json).

| Input or output | SHA-256 |
|---|---|
| Frozen split | `de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04` |
| Rfam viral seed | `2f161c05f83efe2aaaf00bca07ea35faf27f6fe70c5c41f2c1eb1ee992704782` |
| Held-out folds | `336ae30e249bb5e3d86b4405ef51f1cfa673618620f67c491af3e82aa118664f` |
| Dev and exploratory locks | `bfb2afd0b1b1647b7076c709a6e6eb8b7baca0eb5205ab970e5c31ce3a44054d` |
| Exploratory metrics | `d27950d436782c36059db8fbe43d3a5b53f06936ca68644b876a579274dee765` |

```bash
snapshot_h1_files() {
.venv/bin/python -B - <<'PY'
from pathlib import Path
from hashlib import sha256
import json
paths=sorted([*Path("data/cache").glob("*"),*Path("experiments").glob("20261225-h1-*/**/*")])
v={str(p):[p.stat().st_size,p.stat().st_mtime_ns,sha256(p.read_bytes()).hexdigest()] for p in paths if p.is_file()}
print(json.dumps(v,sort_keys=True))
PY
}
before=$(snapshot_h1_files)
shasum -a 256 -c data/manifests/splits_sha256.txt
git diff --exit-code 7f5d1ba -- experiments/20261225-h1-dev-full experiments/20261225-h1-held-out-final
cmp experiments/20261225-h1-{dev-full,c1-fixed-exploratory-heldout}/outputs/locked_prereg_config.json
PYTHONDONTWRITEBYTECODE=1 uv run --no-sync pytest -v -p no:cacheprovider
.venv/bin/python -B scripts/verify_h1_remediation.py
test "$before" = "$(snapshot_h1_files)"
```

<details>
<summary>Independent read-only probes for C1, W1 and W4</summary>

```sh
.venv/bin/python -Bu - <<'PY'
from dataclasses import replace
from pathlib import Path
import json, numpy as np
from scripts import run_h1_benchmark as h
from virdec.representations.folding import load_fold_cache

d = h.load_split("held_out", allow_held_out=True, compute_pairs=False)
f = load_fold_cache(Path("data/cache/held_out_capped_nr95_folds.json.gz"))
r = d.sequences
assert len(r) == len(f) == 745
assert all(f[x.seq_id].sequence == x.sequence for x in r)
lock = json.loads(Path("experiments/20261225-h1-dev-full/outputs/locked_prereg_config.json").read_bytes())
def matrices(ds, folds):
    pool, _ = h._grammar_matrices(ds, folds, full_only=True)
    for k in ("VirDec-Struct", "VirDec-Full"):
        pool[k] = h.build_composite_from_locked_spec(k, lock["composites"][k], pool).similarity_matrix
    return pool

rng = np.random.default_rng(99999)
p, ids, labels = [rng.permutation(len(r)) for _ in range(3)]
rows, keyed = [], {}
for j, i in enumerate(p):
    x = r[i]
    sid = f"anon-{ids[j]:04d}"
    rows.append(replace(x, index=j, seq_id=sid, seq_name=sid, rfam_acc=r[labels[j]].rfam_acc,
                        clan_acc="", viral_family="", structural_class="", is_mirna=False, is_hcv_triebel=False))
    keyed[sid] = replace(f[x.seq_id], seq_id=sid)
print("changed labels", sum(x.rfam_acc != r[i].rfam_acc for i,x in zip(p, rows)))
a = matrices(d, f)
print("reference ready")
b = matrices(replace(d, sequences=rows, families={}, decoys=[]), keyed)
u = np.argsort(p)
for k in a:
    t = b[k][np.ix_(u, u)]
    assert t.shape == a[k].shape == (745,745)
    diff = np.abs(t.astype(float)-a[k]).max()
    print(k, diff, np.count_nonzero(t != a[k]))
    assert diff <= 1e-6
PY

.venv/bin/python -B - <<'PY'
from scripts import run_h1_benchmark as h
from pathlib import Path
from copy import deepcopy
from unittest.mock import patch
import json
dev = Path("experiments/20261225-h1-dev-full/outputs/locked_prereg_config.json")
lock=json.loads(dev.read_bytes())
h._validate_lock(lock)
paths = [(s,k) for s in ("composites","clustering_thresholds") for k in lock[s]]
paths += [("clustering_thresholds",k,t) for k,v in lock["clustering_thresholds"].items() for t in v]
with patch.object(h,"load_split",side_effect=AssertionError("read split")):
    for path in paths:
        bad=deepcopy(lock)
        sub=bad
        for k in path[:-1]: sub=sub[k]
        del sub[path[-1]]
        with patch.object(Path,"read_bytes",return_value=json.dumps(bad).encode()):
            try: h.run_benchmark(split="held_out",allow_held_out=True,locked_config_path=dev)
            except ValueError as e: assert "locked config" in str(e), str(e)
            else: raise AssertionError(path)
print(len(paths),"rejections")
PY

.venv/bin/python -B - <<'PY'
from pathlib import Path
from collections import Counter
import json, gzip, itertools
s=json.loads(Path("data/splits/rfam_viral_split.json").read_bytes())["splits"]
a,b=s["dev"],s["held_out"]
for k in ("rfam_acc","clan_acc","component_id","viral_family","capped_nr95_seq_names"):
    def ids(t):
        return {x for r in t for x in (r[k] if isinstance(r[k],list) else [r[k]]) if x}
    assert not ids(a)&ids(b)
def literal_sequences(part):
    with gzip.open(f"data/cache/{part}_capped_nr95_folds.json.gz") as g:
        return {x["sequence"] for x in json.load(g)["folds"].values()}
assert not literal_sequences("dev") & literal_sequences("held_out")
rows=[f for f in sorted(b,key=lambda x:x["rfam_acc"]) for _ in f["capped_nr95_seq_names"]]
with gzip.open("data/cache/held_out_capped_nr95_ground_truth.json.gz") as g:
    pairs=json.load(g)["within_family_pid"]
for cutoff in (55,45):
    v=[rows[i] for i,j,pid in pairs if pid<cutoff]
    print(cutoff,len(v),sum(x["rfam_id"] in ("ROOL","GOLLD") for x in v),sum(x["component_id"]=="CC23" for x in v))
m=json.loads(next(Path("experiments").glob("*explor*/metrics.json")).read_bytes())
component={x["rfam_acc"]:x["component_id"] for x in b}
pvals=[]
for test in m["component_map_lt55_sensitivity"]:
    x,y=[m["task1a"][test[z]]["per_family_metrics"] for z in ("method_a","method_b")]
    groups={}
    for f in x:
        if "map_lt55" in x[f]:
            groups.setdefault(component[f],[]).append(x[f]["map_lt55"]-y[f]["map_lt55"])
    d=[sum(g)/len(g) for g in groups.values()]
    assert len(set(map(abs,d)))==len(d)==6 and all(d)
    ranks=[sorted(map(abs,d)).index(abs(v))+1 for v in d]
    obs=abs(sum(r if v>0 else -r for v,r in zip(d,ranks)))
    p=sum(abs(sum(i*j for i,j in zip(signs,ranks)))>=obs for signs in itertools.product([-1,1],repeat=6))/64
    assert p==test["p"]
    pvals.append(p)
print(sorted(map(len,groups.values())),min(p*len(pvals)/i for i,p in enumerate(sorted(pvals),1)))
PY
```

</details>

**PHASE 2 GATE VERDICT: PASS WITH WARNINGS**
