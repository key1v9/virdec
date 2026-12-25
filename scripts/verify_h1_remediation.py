"""Check the ADR-0003 artifact and reproduce its table without running any model."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.stats import false_discovery_control, wilcoxon

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "experiments/20261225-h1-c1-fixed-exploratory-heldout"
LOCK = Path("outputs/locked_prereg_config.json")


def main() -> None:
    cfg = json.loads((RUN / "config.json").read_bytes())["config"]
    metrics = json.loads((RUN / "metrics.json").read_bytes())
    original = (ROOT / "experiments/20261225-h1-dev-full" / LOCK).read_bytes()
    assert (RUN / LOCK).read_bytes() == original
    assert (
        sha256(original).hexdigest()
        == cfg["input_locked_config_sha256"]
        == ("bfb2afd0b1b1647b7076c709a6e6eb8b7baca0eb5205ab970e5c31ce3a44054d")
    )
    lock = json.loads(original)
    split = (ROOT / "data/splits/rfam_viral_split.json").read_bytes()
    assert sha256(split).hexdigest() == metrics["split_sha256"] == lock["source_split_sha256"]
    assert (
        lock["source_split"] == "dev" and cfg["evaluated_split"] == metrics["split"] == "held_out"
    )
    assert cfg["exploratory_post_audit"] and cfg["n_bootstrap"] == metrics["n_bootstrap"] == 1000
    assert (
        "EXPLORATORY POST-AUDIT DIAGNOSTIC (NOT A NEW BLIND CONFIRMATORY RUN)"
        in (RUN / "notes.md").read_text()
    )
    for path, digest in cfg["source_sha256"].items():
        assert sha256((ROOT / path).read_bytes()).hexdigest() == digest, path
    assert len(cfg["cache_sha256"]) == 5
    for path, digest in cfg["cache_sha256"].items():
        assert sha256((ROOT / "data/cache" / path).read_bytes()).hexdigest() == digest, path

    a, b = metrics["task1a"], metrics["task1b"]
    assert set(a) == set(b) | {"length_only", "length_plus_gc"}
    assert len(a) == 35 and len(b) == 33
    assert b.keys() == lock["clustering_thresholds"].keys()
    for name, cuts in lock["clustering_thresholds"].items():
        assert len(cuts) == 4 and b[name]["mode"] == "frozen_thresholds"
        assert all(b[name][k]["threshold"] == t for k, t in cuts.items()), name
    assert metrics["composites"].keys() == lock["composites"].keys()
    for name, spec in lock["composites"].items():
        result = metrics["composites"][name]
        assert result["tuning_trace"] == []
        assert all(result[k] == spec[k] for k in ("mode", "weights", "components")), name
    diffs = metrics["virdec_full_permutation_max_abs_diff"]
    assert set(diffs) == {"101", "202"} and all(0 <= x < 1e-5 for x in diffs.values())
    print("VirDec-Full max_abs_diff", diffs)

    # Recompute the sensitivity from family-level results and the frozen assignment.
    components = {r["rfam_acc"]: r["component_id"] for r in json.loads(split)["splits"]["held_out"]}
    tests = metrics["component_map_lt55_sensitivity"]
    assert len(tests) == 11
    for test in tests:
        x, y = (a[test[k]]["per_family_metrics"] for k in ("method_a", "method_b"))
        delta = {f: v["map_lt55"] - y[f]["map_lt55"] for f, v in x.items() if "map_lt55" in v}
        assert len(delta) == 20
        means = {
            k: np.mean([v for f, v in delta.items() if components[f] == k])
            for k in sorted({components[f] for f in delta})
        }
        assert len(means) == 6 and means == test["mean_diffs"]
        assert np.isclose(wilcoxon(list(means.values())).pvalue, test["p"])
    np.testing.assert_allclose(
        false_discovery_control([t["p"] for t in tests]), [t["bh_fdr"] for t in tests]
    )
    print("Minimum component q", min(t["bh_fdr"] for t in tests))
    print("Method | AP55 | AP45 | AP BLAST<20 | MAP55 | R@5 | Agglomerative ARI")
    for name, row in a.items():
        st = row["strata"]
        scores = [
            st[k]["auprc"] for k in ("twilight_lt55", "deep_twilight_lt45", "blast_invisible_lt20")
        ]
        scores += [row["macro_map_lt55"], row["macro_recall_at_5_lt55"]]
        assert np.isfinite(scores).all() and np.isfinite(st["twilight_lt55"]["auprc_ci95"]).all()
        ari = f"{b[name]['agglomerative_overall']['ari']:.6f}" if name in b else "—"
        print("|", name, "|", " | ".join(f"{v:.6f}" for v in scores), "|", ari, "|")


if __name__ == "__main__":
    main()
