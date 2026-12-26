#!/usr/bin/env python3
"""Run the immutable, fixed-length H3 experiment on the local pinned snapshots."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import shlex
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
from scipy import optimize, stats
from scipy.special import expit

from virdec.benchmark.metrics import auprc, auroc
from virdec.discover.window_scanner import (
    CM_EVALUE,
    FREMIN_MODELS,
    GROUPS,
    MAX_PRIMARY,
    N_MFE_NULL,
    N_SAMPLES,
    RFAM_MODELS,
    SEED,
    STEP,
    TEMPERATURE_C,
    WINDOW,
    ZSTD_LEVEL,
    extract_rfam_cms,
    grid_windows,
    iter_window_scores,
    parse_cmsearch,
    read_cds_bed,
    read_panel_fasta,
    sample_panel,
    sample_windows,
)
from virdec.grammars.virdec_decompiler import benjamini_hochberg_fdr
from virdec.tools import find_tool, tool_version

ROOT = Path(__file__).resolve().parents[1]
RUN_DIR = ROOT / "experiments/20261226-h3-multirealm-profile"
INPUTS = {
    "index": "data/manifests/refseq_tier1_index.tsv.gz",
    "fasta": "data/raw/refseq_viral/tier1_genomes.fna",
    "cds": "data/raw/refseq_viral/tier1_cds.bed",
    "rfam_cm": "data/raw/rfam/Rfam.cm.gz",
    "rfam_families": "data/manifests/rfam_viral_families.tsv",
    "fremin_cm": "data/raw/fremin2023/RNAVirus.cm",
}
COVARIATES = [
    "gc_content", "cpg_oe", "upa_oe", "is_low_complexity",
    "trinuc_entropy", "max_homopolymer_run",
]
GRAMMAR = [
    "tree_repair_bits_per_node", "tree_repair_mdl_ratio", "str_covar_compression_gain",
    "boltzmann_shape_entropy", "zstd_covar_ratio",
]
PROFILE = ["mfe_zscore", *GRAMMAR, "ensemble_diversity", "mfe_per_nt"]
REGION_METRICS = [*PROFILE, "delta_tree_bpn", "delta_str_gain"]
CLASSIFIER_METRICS = {
    "mfe_zscore": -1,
    "tree_repair_bits_per_node": 1,
    "tree_repair_mdl_ratio": 1,
    "str_covar_compression_gain": 1,
    "boltzmann_shape_entropy": -1,
    "zstd_covar_ratio": -1,
}
CV_FOLDS = 5
BOOTSTRAPS = 1000


def sha256(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_json(path: Path, data) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def label_windows(panel, sequences, windows, inputs, n_workers, temp):
    fasta = temp / "panel.fna"
    with fasta.open("w") as handle:
        for genome in panel:
            handle.write(f">{genome.accession}\n{sequences[genome.accession].replace('U', 'T')}\n")
    rfam_cm = temp / "rfam_viral.cm"
    extract_rfam_cms(inputs["rfam_cm"], inputs["rfam_families"], rfam_cm)
    with inputs["fremin_cm"].open("rb") as handle:
        model_count = sum(line.startswith(b"INFERNAL") for line in handle)
    if model_count != FREMIN_MODELS:
        raise ValueError(f"Expected {FREMIN_MODELS} Fremin RNA CMs, found {model_count}")

    raw = {}
    seconds = {}
    commands = {}
    indexed_hits = {}
    for source, cm in (("rfam", rfam_cm), ("fremin", inputs["fremin_cm"])):
        tbl = temp / f"{source}.tbl"
        args = [
            str(find_tool("cmsearch")), "--cpu", str(n_workers), "-E", str(CM_EVALUE),
            "--fmt", "1", "--noali", "-o", str(temp / f"{source}.log"),
            "--tblout", str(tbl), str(cm), str(fasta),
        ]
        print(f"Searching {source} CMs against {len(panel)} RefSeq records", flush=True)
        stage_started = time.monotonic()
        subprocess.run(
            args, check=True, stdout=subprocess.DEVNULL,
            env={**os.environ, "INFERNAL_NCPU": str(n_workers)},
        )
        seconds[source] = round(time.monotonic() - stage_started, 3)
        raw[source] = tbl.read_text()
        commands[source] = shlex.join(args)
        by_accession = defaultdict(list)
        for hit in parse_cmsearch(raw[source].splitlines()):
            if not (0 <= hit.start < hit.end <= len(sequences[hit.accession])):
                raise ValueError(f"Out-of-range CM hit: {hit}")
            by_accession[hit.accession].append(hit)
        indexed_hits[source] = by_accession
        print(f"  {source}: {sum(map(len, by_accession.values()))} reported hits", flush=True)

    window_labels = []
    for window in windows:
        labels = {}
        for source, by_accession in indexed_hits.items():
            hits = [
                hit for hit in by_accession[window.accession]
                if hit.start < window.end and hit.end > window.start
            ]
            labels[f"is_known_{source}"] = bool(hits)
            labels[f"is_known_{source}_forward"] = any(hit.strand == "+" for hit in hits)
        window_labels.append(labels)

    return window_labels, {
        "cmsearch_commands": commands,
        "cmsearch_seconds": seconds,
        "cm_tblout": raw,
        "cm_panel_fasta_sha256": sha256(fasta),
        "rfam_viral_cm_sha256": sha256(rfam_cm),
        "hit_counts": {
            name: sum(map(len, by_accession.values())) for name, by_accession in indexed_hits.items()
        },
    }


def paired_test(differences: np.ndarray) -> dict:
    diffs = np.round(differences, 12)
    nonzero = diffs[diffs != 0]
    if len(diffs) < 2:
        return {"p_value": math.nan, "cohen_dz": math.nan, "rank_biserial_r": math.nan}
    if len(nonzero) == 0:
        return {"p_value": 1.0, "cohen_dz": 0.0, "rank_biserial_r": 0.0}
    ranks = stats.rankdata(abs(nonzero))
    sd = np.std(diffs, ddof=1)
    return {
        "p_value": float(stats.wilcoxon(diffs, method="auto").pvalue),
        "cohen_dz": float(np.mean(diffs) / sd) if sd else math.nan,
        "rank_biserial_r": float(ranks @ np.sign(nonzero) / ranks.sum()),
    }


def with_fdr(rows: list[dict]) -> pd.DataFrame:
    pvalues = [row["p_value"] for row in rows]
    # Count planned comparisons even if there is no estimable p-value.
    adjusted = benjamini_hochberg_fdr([p if math.isfinite(p) else 1.0 for p in pvalues])
    for row, q in zip(rows, adjusted, strict=True):
        row["q_bh"] = q if math.isfinite(row["p_value"]) else math.nan
    return pd.DataFrame(rows)


def realm_summary(primary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group in GROUPS:
        cohort = primary.loc[
            (primary["group"] == group) & ~primary["is_low_complexity"]
            & ~primary["shuf_is_low_complexity"]
        ]
        for metric in PROFILE:
            shuffled = f"shuf_{metric}"
            pairs = cohort[["accession", metric, shuffled]].dropna()
            means = pairs.groupby("accession")[[metric, shuffled]].mean()
            genome_deltas = (means[metric] - means[shuffled]).to_numpy()
            rows.append({
                "group": group,
                "metric": metric,
                "n_windows": len(pairs),
                "n_accessions": len(genome_deltas),
                "real_mean": means[metric].mean(),
                "real_median": means[metric].median(),
                "shuffle_mean": means[shuffled].mean(),
                "shuffle_median": means[shuffled].median(),
                "window_mean_real_minus_shuffle": (pairs[metric] - pairs[shuffled]).mean(),
                "accession_mean_real_minus_shuffle": (
                    float(genome_deltas.mean()) if len(genome_deltas) else math.nan
                ),
                **paired_test(genome_deltas),
            })
    return with_fdr(rows)


def residualize(values: np.ndarray, design: np.ndarray) -> np.ndarray:
    return values - design @ np.linalg.lstsq(design, values, rcond=None)[0]


def projected_ols(x, y, model_rank: int) -> tuple[float, float]:
    """OLS coefficient and HC1 t-test after projecting off the other regressors."""
    n = len(x)
    xx = float(x @ x)
    if xx < 1e-12:
        return math.nan, math.nan
    slope = float(x @ y / xx)
    if n <= model_rank:
        return slope, math.nan
    scores = x * (y - slope * x)
    se = math.sqrt(n / (n - model_rank) * float(scores @ scores)) / xx
    p = float(2 * stats.t.sf(abs(slope / se), df=n - model_rank)) if se > 0 else math.nan
    return slope, p


def region_summary(primary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group in GROUPS:
        cohort = primary.loc[
            (primary["group"] == group) & primary["region_type"].isin(["utr_intergenic", "in_orf"])
        ]
        for metric in REGION_METRICS:
            columns = [metric, *COVARIATES]
            available = cohort.dropna(subset=columns)
            utr = available.loc[available["region_type"] == "utr_intergenic"]
            orf = available.loc[available["region_type"] == "in_orf"]
            utr_means = utr.groupby("accession")[columns].mean()
            orf_means = orf.groupby("accession")[columns].mean()
            both = utr_means.index.intersection(orf_means.index)
            paired_utr, paired_orf = utr_means.loc[both], orf_means.loc[both]
            differences = paired_utr - paired_orf
            slope, p = math.nan, math.nan
            if len(both):
                design = differences[COVARIATES].to_numpy()
                target = np.column_stack((np.ones(len(both)), differences[metric]))
                x_adj, y_adj = residualize(target, design).T
                slope, p = projected_ols(x_adj, y_adj, np.linalg.matrix_rank(design) + 1)
            paired = paired_test(differences[metric].to_numpy())
            rows.append({
                "group": group, "metric": metric,
                "n_utr_available": len(utr), "n_orf_available": len(orf),
                "n_paired_accessions": len(both),
                "n_utr_matched": int(utr["accession"].isin(both).sum()),
                "n_orf_matched": int(orf["accession"].isin(both).sum()),
                "utr_matched_mean": paired_utr[metric].mean(),
                "orf_matched_mean": paired_orf[metric].mean(),
                "within_accession_utr_minus_orf": differences[metric].mean(),
                "paired_wilcoxon_p": paired.pop("p_value"),
                **paired,
                "adjusted_utr_minus_orf": slope,
                "p_value": p,
            })
    adjusted = with_fdr(
        [{"p_value": row["p_value"]} for row in rows]
        + [{"p_value": row["paired_wilcoxon_p"]} for row in rows],
    )
    table = pd.DataFrame(rows)
    table["q_bh"] = adjusted["q_bh"].iloc[:len(rows)].to_numpy()
    table["paired_wilcoxon_q_bh"] = adjusted["q_bh"].iloc[len(rows):].to_numpy()
    return table


def coupling_summary(primary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group in GROUPS:
        for metric in [*GRAMMAR, "delta_tree_bpn", "delta_str_gain"]:
            columns = ["mfe_zscore", metric, *COVARIATES]
            cohort = primary.loc[primary["group"] == group].dropna(subset=columns)
            ranked = cohort.groupby("accession")[columns].mean().rank().to_numpy()
            rho, raw_rho, p = math.nan, math.nan, math.nan
            if len(ranked) >= 2 and np.all(np.ptp(ranked[:, :2], axis=0) > 0):
                raw_rho = float(np.corrcoef(ranked[:, :2], rowvar=False)[0, 1])
                design = np.column_stack((np.ones(len(ranked)), ranked[:, 2:]))
                x, y = residualize(ranked[:, :2], design).T
                if min(np.linalg.norm(x), np.linalg.norm(y)) > 1e-10:
                    rho = float(np.corrcoef(x, y)[0, 1])
                    _, p = projected_ols(x, y, np.linalg.matrix_rank(design) + 1)
            rows.append({
                "group": group, "metric": metric, "n_windows": len(cohort),
                "n_accessions": len(ranked),
                "spearman_rho": raw_rho, "partial_spearman_rho": rho,
                "p_value": p if math.isfinite(rho) else math.nan,
            })
    return with_fdr(rows)


def predict_oof(
    design: np.ndarray, labels: np.ndarray, folds: np.ndarray, weights: np.ndarray,
) -> np.ndarray:
    """Fixed ridge logistic regression. All scaling and fitting are training-fold only."""
    scores = np.full(len(labels), np.nan)
    for fold in np.unique(folds):
        test = folds == fold
        x_train, y = design[~test], labels[~test].astype(float)
        weight = weights[~test]
        if len(np.unique(y)) != 2:
            continue
        mean = np.average(x_train, weights=weight, axis=0)
        sd = np.sqrt(np.average((x_train - mean) ** 2, weights=weight, axis=0))
        sd[sd < 1e-12] = 1.0
        train = np.column_stack((np.ones(len(y)), (x_train - mean) / sd))
        heldout = np.column_stack((np.ones(test.sum()), (design[test] - mean) / sd))

        def objective(beta, x, y, weight):
            linear = x @ beta
            loss = weight @ (np.logaddexp(0, linear) - y * linear)
            loss += 0.5 * (beta[1:] @ beta[1:])
            gradient = x.T @ (weight * (expit(linear) - y))
            gradient[1:] += beta[1:]
            return loss, gradient

        fitted = optimize.minimize(
            objective, np.zeros(train.shape[1]), args=(train, y, weight), jac=True, method="L-BFGS-B",
        )
        if not fitted.success:
            raise RuntimeError(f"Fixed ridge logistic fit failed: {fitted.message}")
        scores[test] = expit(heldout @ fitted.x)
    return scores


def combined_bootstrap(labels, families, weights, baseline, combined):
    """Paired family bootstrap of fixed out-of-fold predictions."""
    if len(np.unique(labels)) < 2 or not np.isfinite(np.column_stack((baseline, combined))).all():
        return {"delta_ci_bootstrap_valid": 0}
    unique_families, family_ids = np.unique(families, return_inverse=True)
    family_indices = [np.flatnonzero(family_ids == i) for i in range(len(unique_families))]
    rng = np.random.default_rng(SEED)
    differences = []
    for draw in rng.integers(len(unique_families), size=(BOOTSTRAPS, len(unique_families))):
        ids = np.concatenate([family_indices[i] for i in draw])
        if len(np.unique(labels[ids])) < 2:
            continue
        differences.append([
            score(labels[ids], combined[ids], weights[ids])
            - score(labels[ids], baseline[ids], weights[ids])
            for score in (auroc, auprc)
        ])
    outcome = {"delta_ci_bootstrap_valid": len(differences)}
    for i, (name, score) in enumerate(zip(("auroc", "auprc"), (auroc, auprc), strict=True)):
        delta = score(labels, combined, weights) - score(labels, baseline, weights)
        outcome[f"delta_{name}"] = delta
        if differences:
            samples = np.asarray(differences)[:, i]
            interval = np.quantile(samples, [0.025, 0.975])
            outcome[f"delta_{name}_ci_low"], outcome[f"delta_{name}_ci_high"] = interval
            outcome[f"delta_{name}_p_value"] = (
                (1 + np.count_nonzero(abs(samples - delta) >= abs(delta))) / (1 + len(samples))
            )
    return outcome


def known_summary(primary: pd.DataFrame, fold_map: dict[str, int]) -> pd.DataFrame:
    rows = []
    table = primary.dropna(subset=list(CLASSIFIER_METRICS))
    rfam, fremin = table["is_known_rfam"], table["is_known_fremin"]
    annotation = rfam | fremin
    for label_set, mask in (("any", annotation), ("rfam", rfam), ("fremin", fremin)):
        cohort = table[mask | ~annotation]
        y = mask.loc[cohort.index].to_numpy()
        families = cohort["viral_family"].to_numpy()
        folds = cohort["viral_family"].map(fold_map).to_numpy()
        weights = 1.0 / cohort.groupby("accession")["accession"].transform("size").to_numpy()
        categories = pd.get_dummies(cohort[["group", "region_type"]], dtype=float).to_numpy()
        baseline = np.column_stack([cohort[COVARIATES].to_numpy(dtype=float), categories])
        oriented = {
            metric: sign * cohort[metric].to_numpy() for metric, sign in CLASSIFIER_METRICS.items()
        }
        designs = {
            "covariates_cv": baseline,
            "covariates_mfe_cv": np.column_stack((baseline, oriented["mfe_zscore"])),
            "covariates_grammar_cv": np.column_stack(
                [baseline, *(oriented[metric] for metric in oriented if metric != "mfe_zscore")]
            ),
            "covariates_mfe_grammar_cv": np.column_stack([baseline, *oriented.values()]),
        }
        scores = {**oriented, **{k: predict_oof(x, y, folds, weights) for k, x in designs.items()}}
        comparison = combined_bootstrap(
            y, families, weights, scores["covariates_mfe_cv"], scores["covariates_mfe_grammar_cv"],
        )
        for method, predicted in scores.items():
            complete = np.isfinite(predicted).all() and y.any() and not y.all()
            rows.append({
                "label_set": label_set, "method": method, "n_windows": len(y),
                "n_positive": int(y.sum()), "positive_prevalence": y.mean() if len(y) else math.nan,
                "accession_weighted_prevalence": np.average(y, weights=weights) if len(y) else math.nan,
                "n_accessions": cohort["accession"].nunique(),
                "n_positive_accessions": cohort.loc[y, "accession"].nunique(),
                "n_positive_families": len(set(families[y])),
                "n_scored": int(np.isfinite(predicted).sum()),
                "auroc": auroc(y, predicted, weights) if complete else math.nan,
                "auprc": auprc(y, predicted, weights) if complete else math.nan,
                **(comparison if method == "covariates_mfe_grammar_cv" else {}),
            })
    table = pd.DataFrame(rows)
    combined = table["method"] == "covariates_mfe_grammar_cv"
    p_columns = ["delta_auroc_p_value", "delta_auprc_p_value"]
    planned = table.reindex(columns=p_columns).loc[combined].to_numpy()
    corrected = with_fdr([{"p_value": p} for p in planned.ravel()])
    table.loc[combined, ["delta_auroc_q_bh", "delta_auprc_q_bh"]] = (
        corrected["q_bh"].to_numpy().reshape(planned.shape)
    )
    return table


NOTES = """# H3 fixed-length comparative profile

The unit of sampling is one CDS-annotated RefSeq accession per taxon. A segmented
taxon contributes one segment. Group labels identify five strata. The RNA strata
share Riboviria. The small DNA phage stratum includes DNA records from multiple
realms. Coordinates are zero-based and half-open on the stored RefSeq strand.

Primary windows are even positions on the 60 nt grid. The primary cap is 20 per
accession. Eligible UTR/intergenic windows take priority, followed by a uniform
sample of eligible ORF windows without replacement. If more than 20 UTR windows
are eligible, the same cap applies by seeded random sampling. Each retained even
window contributes the next odd grid position when complete and unambiguous.
Odd positions provide overlapping descriptive records. Primary tests use even
positions only. CDS overlap is computed against the union of BED intervals.

Rfam 15.2 viral CMs and Fremin RNA CMs were searched against identical sampled
FASTA records, independently, with Infernal default filters and per-model
reporting E <= 0.01. Any same-accession overlap of at least 1 nt on either strand
labels a window, with forward overlap recorded for audit. Folding uses the
stored strand of each accession. Opposite-strand hits and motifs extending
beyond the local window can weaken association with local predictions. DNA-model
Fremin coverage is absent from this RNA-model overlay. Background labels mean
no overlap with the two search sets. Raw tabular search outputs are in metrics.json.

The true window and one exact dinucleotide shuffle each receive 20 Boltzmann
samples at 37 C. They share 20 additional independent shuffle draws for MFE
calibration. Z-scores use population SD and are missing at zero null variance.
Repeated draws are retained. Shape entropy is the mean of L5 and L3 Shannon
entropies in bits. Tree bits per node measure MDL savings per node. The zstd
ratio is compressed bytes divided by encoded bytes for MFE covariation tokens.
Lower MFE z and lower zstd ratios favor the positive scoring direction.
CpG/UpA O/E uses mononucleotide frequencies, with zero when a base is absent.
Low complexity means trinucleotide entropy below 4 bits or a homopolymer of
at least 8 nt.

Table 1 excludes pairs flagged as low complexity in either member and uses
accession means for summaries, Wilcoxon tests and paired effects. Table 2
uses one UTR/intergenic minus in-ORF mean difference per matched accession.
The OLS intercept estimates the region contrast at zero difference in GC,
CpG, UpA, low complexity, trinucleotide entropy and homopolymer length.
Table 4 ranks accession means within each stratum and correlates ranks after
projecting off the same covariates' ranks. Tables 2 and 4 use HC1 t tests for
the adjusted coefficient. BH adjusts across all planned tests within each
table, including unavailable estimates in the correction denominator.
Ancestry may still induce dependence across accessions. Region contrasts in
strata with few matched accessions warrant particular caution.

Table 3 compares any-hit, Rfam-hit, and Fremin-hit windows with double-negative
windows on the same complete-feature cohort. AUROC and average precision are
tie-aware. Each accession has unit total weight in scoring and model fitting.
Fixed feature directions apply to single-score rows. Ridge models
use five preassigned, viral-family-disjoint folds, train-only scaling, and an
intercept with L2 penalty on slopes only (lambda 1). The covariate baseline also
includes group and region. Comparisons of fixed cross-validated predictions
use a paired family bootstrap (1,000 draws), with the two combined models
differing only by the inclusion of grammar scores. Percentile intervals and
two-sided centered-bootstrap p-values condition on fitted predictions. BH
adjusts the six AUROC and AUPRC delta tests. Sparse positives limit family-held-out
classification and make AUPRC sensitive to accession-weighted prevalence.

This observational benchmark measures associations with predicted folds and
CM overlap. Claims about selection and evolutionary covariation require
independent evidence. ORF contrasts may reflect amino-acid or codon constraints.
The dinucleotide null permits changes to codons and higher-order repeats.
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n-workers", type=int, default=4)
    parser.add_argument("--run-dir", type=Path, default=RUN_DIR)
    args = parser.parse_args()
    if args.n_workers < 1:
        parser.error("--n-workers must be positive")
    import RNA

    if RNA.__version__ != "2.8.0":
        parser.error(f"expected ViennaRNA 2.8.0, got {RNA.__version__}")
    output = args.run_dir.resolve()
    if output.exists():
        raise FileExistsError(f"Experiment directory already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{output.name}-", dir=output.parent) as work:
        staged = Path(work) / "run"
        run_profile(staged, args.n_workers)
        output.mkdir(exist_ok=False)
        staged.rename(output)
    print(f"Saved all four tables in {output}", flush=True)


def run_profile(output: Path, n_workers: int) -> None:
    import RNA
    import scipy
    import zstandard

    start_time = time.monotonic()
    inputs = {name: ROOT / relative for name, relative in INPUTS.items()}
    panel = sample_panel(inputs["index"])
    sequences = read_panel_fasta(inputs["fasta"], panel)
    cds = read_cds_bed(inputs["cds"], sequences)
    genomes = {genome.accession: genome for genome in panel}
    windows = []
    dropped_utr = 0
    capped_utr_accessions = 0
    for genome in panel:
        accession = genome.accession
        grid = grid_windows(accession, sequences[accession], cds[accession])
        selected = sample_windows(grid)
        windows.extend(selected)
        n_utr = sum(w.idx % 2 == 0 and w.region_type == "utr_intergenic" for w in grid)
        dropped_utr += max(0, n_utr - MAX_PRIMARY)
        capped_utr_accessions += n_utr > MAX_PRIMARY

    families = sorted({genome.viral_family for genome in panel})
    random.Random(f"{SEED}:cv_families").shuffle(families)
    fold_map = {family: i % CV_FOLDS for i, family in enumerate(families)}
    output.mkdir(exist_ok=False)
    (output / "outputs").mkdir()
    (output / "command.txt").write_text(
        shlex.join(["uv", "run", "python", str(Path(sys.argv[0])), *sys.argv[1:]]) + "\n",
    )
    source_paths = [
        "scripts/run_h3_profile.py", "src/virdec/discover/window_scanner.py",
    ]
    config = {
        "seed": SEED, "window_nt": WINDOW, "step_nt": STEP, "primary_grid_parity": 0,
        "primary_cap_per_accession": MAX_PRIMARY, "n_workers": n_workers,
        "n_boltzmann_samples": N_SAMPLES, "n_mfe_null_shuffles": N_MFE_NULL,
        "n_matched_grammar_shuffles": 1, "temperature_c": TEMPERATURE_C,
        "zstd_level": ZSTD_LEVEL, "cm_evalue": CM_EVALUE, "cm_overlap_min_nt": 1,
        "rfam_model_count": RFAM_MODELS, "fremin_rna_model_count": FREMIN_MODELS,
        "git_commit": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True,
        ).strip(),
        "git_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT)),
        "source_sha256": {path: sha256(ROOT / path) for path in source_paths},
        "software": {
            "python": sys.version.split()[0], "viennarna": RNA.__version__,
            "infernal": tool_version("cmsearch"), "zstandard": zstandard.__version__,
            "numpy": np.__version__, "scipy": scipy.__version__,
            "pandas": pd.__version__, "polars": pl.__version__,
        },
        "inputs": {
            name: {"path": INPUTS[name], "sha256": sha256(path)}
            for name, path in inputs.items()
        },
        "panel": [asdict(genome) for genome in panel],
        "bootstrap_draws": BOOTSTRAPS,
        "cv_family_folds": fold_map,
    }
    write_json(output / "config.json", config)
    (output / "notes.md").write_text(NOTES)
    with tempfile.TemporaryDirectory(prefix="virdec-h3-") as directory:
        results, overlay = label_windows(
            panel, sequences, windows, inputs, n_workers, Path(directory),
        )
    score_started = time.monotonic()
    print(f"Folding and scoring {len(windows)} real/shuffled pairs", flush=True)
    rows = []
    for i, (window, label, features) in enumerate(
        zip(windows, results, iter_window_scores(windows, n_workers), strict=True), start=1,
    ):
        record = asdict(window)
        del record["sequence"]
        rows.append({
            **asdict(genomes[window.accession]), **record, **label, **features,
            "is_primary": window.idx % 2 == 0,
        })
        if i % 500 == 0:
            print(f"  Scored {i}/{len(windows)} window pairs", flush=True)

    tables_started = time.monotonic()
    parquet = output / "outputs/h3_window_features.parquet"
    pl.DataFrame(rows).with_columns(pl.col(pl.Float64).fill_nan(None)).write_parquet(parquet)
    frame = pd.DataFrame(rows)
    primary = frame.loc[frame["is_primary"]]
    t1, t2, t3, t4 = (
        realm_summary(primary), region_summary(primary),
        known_summary(primary, fold_map), coupling_summary(primary),
    )
    for name, table in (
        ("realm_summary", t1), ("utr_vs_orf", t2), ("known_vs_bg", t3), ("coupling", t4),
    ):
        table.to_csv(output / f"outputs/h3_{name}.csv", index=False)
    primary_counts = []
    for group, subset in primary.groupby("group"):
        primary_counts.append({
            "group": group, "n_windows": len(subset),
            "n_accessions": subset["accession"].nunique(),
            "regions": dict(Counter(subset["region_type"])),
            "n_low_complexity": int(subset["is_low_complexity"].sum()),
            "n_known_any": int((subset["is_known_rfam"] | subset["is_known_fremin"]).sum()),
            "n_known_rfam": int(subset["is_known_rfam"].sum()),
            "n_known_fremin": int(subset["is_known_fremin"].sum()),
            "n_known_reverse_only": int((
                (subset["is_known_rfam"] | subset["is_known_fremin"])
                & ~(subset["is_known_rfam_forward"] | subset["is_known_fremin_forward"])
            ).sum()),
            "n_undefined_mfe_zscore": int(subset["mfe_zscore"].isna().sum()),
        })
    write_json(output / "metrics.json", {
        "n_accessions": len(panel), "n_windows": len(frame), "n_primary": len(primary),
        "n_capped_utr_accessions": capped_utr_accessions, "n_eligible_utr_capped": dropped_utr,
        "primary_counts_by_group": primary_counts,
        "annotation": overlay,
        "table_4_coupling": json.loads(t4.to_json(orient="records", double_precision=15)),
        "output_sha256": {p.name: sha256(p) for p in sorted((output / "outputs").iterdir())},
        "scoring_seconds": round(tables_started - score_started, 3),
        "tables_seconds": round(time.monotonic() - tables_started, 3),
        "elapsed_seconds": round(time.monotonic() - start_time, 3),
    })


if __name__ == "__main__":
    main()
