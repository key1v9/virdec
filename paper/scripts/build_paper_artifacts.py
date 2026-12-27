"""Render the frozen paper evidence with uv run python paper/scripts/build_paper_artifacts.py.

Use --verify for a read-only integrity check or --output-dir for isolated replay.
Only recorded outputs are summarized. No fitting, scanning or null simulation occurs.
"""

import argparse
import csv
import hashlib
import io
import json
import shutil
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
RUN = ROOT / "experiments"
DATA = ROOT / "data"
OLD = RUN / "20261225-h1-held-out-final"
FIX = RUN / "20261225-h1-c1-fixed-exploratory-heldout"
PROFILE = RUN / "20261226-h3-multirealm-profile"
SCAN = RUN / "20261226-h2-discover-candidates"
CAT = RUN / "20261226-h2-catalog-v2"
PHASE = RUN / "20261226-phase4-falsification"
V2 = RUN / "20261226-phase4-novelty-v2"
DIRS = ("figures", "tables", "exploratory_alignments")
FIXED, NONSEED = "clean_fixed", "clean_non_seed_denovo"
WARNING = "BLOCKED EXPLORATORY OBSERVATION — NOT CONFIRMED H2 DISCOVERY, NOT RFAM-READY"
MFE, TREE = "mfe_zscore", "tree_repair_bits_per_node"
GROUPS = {
    "leviviricetes_ssrna_phage": "Leviviricetes",
    "euk_pos_ssrna": "Euk +ssRNA",
    "small_dna_phage": "Small DNA phage",
    "dsrna": "dsRNA",
    "neg_ssrna": "−ssRNA",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def dump(path, obj):
    path.write_text(
        json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    )


def scalar(value):
    if value == "":
        return None
    try:
        return int(value)
    except ValueError:
        try:
            return float(value)
        except ValueError:
            return {"True": True, "False": False}.get(value, value)


class Sources:
    """Hash the bytes actually parsed, including each score archive and alignment."""

    def __init__(self):
        self.hashes = {}

    def read(self, path):
        data = path.read_bytes()
        self.hashes[path.relative_to(ROOT).as_posix()] = digest(data)
        return data

    def json(self, path):
        return json.loads(self.read(path), parse_constant=lambda _: None)

    def rows(self, run, name):
        content = io.StringIO(self.read(run / "outputs" / name).decode())
        rows = csv.DictReader(content, delimiter="\t" if name.endswith(".tsv") else ",")
        return [{k: scalar(v) for k, v in row.items()} for row in rows]


def indexed(rows, *keys):
    result = {}
    for row in rows:
        key = tuple(row[k] for k in keys) if len(keys) > 1 else row[keys[0]]
        if key in result:
            raise ValueError(f"Duplicate row {key}")
        result[key] = row
    return result


def pick(row, *keys):
    return {k: row[k] for k in keys}


def display(x):
    if x is None or x == "":
        return "—"
    return f"{x:.6g}" if isinstance(x, float) else str(x).replace("|", r"\|")


def table(out, stem, title, note, sections, *, views=None):
    """A tidy union CSV and compact, separately headed GFM views of the same rows."""
    base = out / "tables" / stem
    fields = list(dict.fromkeys(k for rows in sections.values() for r in rows for k in r))
    md = [f"# {title}", "", note, ""]
    with base.with_suffix(".csv").open("w", newline="") as fp:
        writer = csv.DictWriter(fp, ["section", *fields], lineterminator="\n")
        writer.writeheader()
        for name, rows in sections.items():
            writer.writerows({"section": name, **r} for r in rows)
    for name, rows in (views or sections).items():
        keys = list(dict.fromkeys(k for r in rows for k in r))
        md.extend(
            [
                f"## {name}",
                "",
                "| " + " | ".join(k.replace("_", " ") for k in keys) + " |",
                "| " + " | ".join("---" for _ in keys) + " |",
            ]
        )
        for r in rows:
            md.append("| " + " | ".join(display(r.get(k)) for k in keys) + " |")
        md.append("")
    base.with_suffix(".md").write_text("\n".join(md))


def h1(src, out, numbers):
    split_file = DATA / "splits/rfam_viral_split.json"
    split = src.json(split_file)
    metrics = src.json(FIX / "metrics.json")
    split_hash = src.read(DATA / "manifests/splits_sha256.txt").decode().split()[0]
    if (
        not split_hash
        == metrics["split_sha256"]
        == src.hashes[split_file.relative_to(ROOT).as_posix()]
    ):
        raise ValueError("Held-out split digest mismatch")
    rf = src.json(DATA / "manifests/rfam_manifest.json")
    fm = src.json(DATA / "manifests/fremin2023_manifest.json")
    rs = src.json(DATA / "manifests/refseq_viral_manifest.json")
    numbers.update(
        rfam_release=rf["release_version"],
        rfam_models=rf["total_rfam_families"],
        fremin_models=fm["cm_summary"]["total_cms"],
        refseq_release=rs["release_number"],
        split=split["summary"],
        split_audit=split["leakage_audit"],
    )
    rows = []
    for run, status in [(OLD, "RETRACTED (order leakage)"), (FIX, "Exploratory post-C1 held_out")]:
        cluster = indexed(src.rows(run, "task1b_table.csv"), "method")
        for r in src.rows(run, "task1a_table.csv"):
            method = r["method"]
            if run == OLD and method != "VirDec-Full":
                continue
            rows.append(
                dict(
                    method=method,
                    status=status,
                    AP55=r["twilight_lt55_auprc"],
                    AP45=r["deep_twilight_lt45_auprc"],
                    **{"BLAST<20 AP": r["blast_invisible_lt20_auprc"]},
                    MAP55=r["macro_map_lt55"],
                    ARI=cluster.get(method, {}).get("agg_all_ari"),
                    R5=r["macro_recall_at_5_lt55"],
                    AP55_low=r["twilight_lt55_ci_lo"],
                    AP55_high=r["twilight_lt55_ci_hi"],
                )
            )
    methods = indexed(rows[1:], "method")
    decoy = {r["method"]: r["auroc"] for r in src.rows(FIX, "task1c_table.csv")}
    comp = metrics["component_map_lt55_sensitivity"]
    numbers.update(
        h1_held_out=methods,
        h1_retracted=rows[0],
        h1_vird_full_exploratory_ap55=methods["VirDec-Full"]["AP55"],
        h1_vird_full_exploratory_map55=methods["VirDec-Full"]["MAP55"],
        h1_vird_full_retracted_map55=rows[0]["MAP55"],
        h1_decoy_auroc=decoy,
        h1_held_out_n=metrics["n_sequences"],
        h1_families=metrics["n_families"],
        h1_bootstrap=metrics["n_bootstrap"],
        h1_fremin=metrics["fremin_report"],
        h1_permutation_max_diff=metrics["virdec_full_permutation_max_abs_diff"],
        h1_component_tests=comp,
        h1_component_min_q=min(r["bh_fdr"] for r in comp),
        h1_components=len(comp[0]["mean_diffs"]),
        h1_family_tests=metrics["wilcoxon_tests"]["map_lt55"],
        h1_full_strata=metrics["task1a"]["VirDec-Full"]["strata"],
    )
    table(
        out,
        "table1_h1_heldout_exploratory",
        "H1 · Exploratory held_out after the C1 correction",
        "The grouped-order result is retracted. Reusing this split removes blind confirmation. "
        "AP is pooled. MAP55 and R5 average over twilight families. ARI uses all records and "
        "the frozen agglomerative cut (— if absent). AP55 bounds use the family bootstrap. "
        "Trimmed lengths and dependent families limit interpretation.",
        {
            "Retracted historical result": rows[:1],
            "Exploratory post-fix retrieval and clustering": rows[1:],
        },
    )


def h3(src, out, numbers):
    m = src.json(PROFILE / "metrics.json")
    cfg = src.json(PROFILE / "config.json")
    count = indexed(m["primary_counts_by_group"], "group")
    realms = Counter(r["realm"] for r in cfg["panel"])
    summary = indexed(src.rows(PROFILE, "h3_realm_summary.csv"), "group", "metric")
    coupling = src.rows(PROFILE, "h3_coupling.csv")
    correlations = indexed(coupling, "group", "metric")
    regions = src.rows(PROFILE, "h3_utr_vs_orf.csv")
    region = indexed(regions, "group", "metric")
    labels = src.rows(PROFILE, "h3_known_vs_bg.csv")
    known = indexed(labels, "label_set", "method")
    strata = []
    for key, name in GROUPS.items():
        a, b = summary[key, MFE], summary[key, TREE]
        strata.append(
            {
                "stratum": name,
                "accessions": count[key]["n_accessions"],
                "primary": count[key]["n_windows"],
                "retained": a["n_windows"],
                "delta_mfe_z": a["accession_mean_real_minus_shuffle"],
                "mfe_q": a["q_bh"],
                "delta_bits_node": b["accession_mean_real_minus_shuffle"],
                "tree_q": b["q_bh"],
                "partial_rho": correlations[key, TREE]["partial_spearman_rho"],
                "matched_accessions": region[key, MFE]["n_paired_accessions"],
                "known_union": count[key]["n_known_any"],
                "reverse_only": count[key]["n_known_reverse_only"],
            }
        )
    base, added = (known["any", k] for k in ("covariates_mfe_cv", "covariates_mfe_grammar_cv"))
    rhos = [r["partial_rho"] for r in strata]
    qvals = [v for r in labels for k, v in r.items() if k.endswith("_q_bh") and v is not None]
    numbers.update(
        h3_strata=strata,
        h3_n_strata=len(strata),
        h3_n_realms=len(realms),
        h3_family_folds=cfg["cv_family_folds"],
        h3_bootstrap=cfg["bootstrap_draws"],
        h3_rfam=sum(r["n_known_rfam"] for r in count.values()),
        h3_fremin=sum(r["n_known_fremin"] for r in count.values()),
        h3_realms=realms,
        h3_window_nt=cfg["window_nt"],
        h3_accessions=m["n_accessions"],
        h3_primary=m["n_primary"],
        h3_windows=m["n_windows"],
        h3_retained=sum(r["retained"] for r in strata),
        h3_known_union=base["n_positive"],
        h3_reverse_only=sum(r["reverse_only"] for r in strata),
        h3_known_by_group=list(count.values()),
        h3_known_models=labels,
        h3_auroc_base=base["auroc"],
        h3_auroc_grammar=added["auroc"],
        h3_auprc_base=base["auprc"],
        h3_auprc_grammar=added["auprc"],
        h3_partial_rho_min=min(rhos),
        h3_partial_rho_max=max(rhos),
        h3_coupling=coupling,
        h3_coupling_significant=sum(r["q_bh"] < 0.05 for r in coupling),
        h3_region_tests=len(regions),
        h3_region_min_q=min(r["q_bh"] for r in regions),
        h3_region_adjusted_significant=sum(r["q_bh"] < 0.05 for r in regions),
        h3_region_unadjusted_significant=sum(r["paired_wilcoxon_q_bh"] < 0.05 for r in regions),
        h3_known_tests=len(qvals),
        h3_known_significant=sum(q < 0.05 for q in qvals),
    )
    table(
        out,
        "table2_h3_multirealm",
        "H3 · Observational paired-window profile",
        f"{m['n_accessions']} accessions across {len(realms)} realms. Differences average real minus "
        f"dinucleotide shuffle within accession for retained {cfg['window_nt']}-nt windows. "
        "BH q values accompany each contrast. Partial Spearman ρ uses ranked accession means on primary windows. "
        "Matched accessions compare UTR/intergenic with ORF. Classification is pooled across strata "
        "with viral families held out. Annotations include reverse-only overlaps.",
        {
            "Accession means and composition-adjusted coupling": strata,
            "Known-window classification across all strata": [
                pick(
                    r,
                    "method",
                    "n_windows",
                    "n_positive",
                    "auroc",
                    "auprc",
                    "delta_auroc_q_bh",
                    "delta_auprc_q_bh",
                )
                for r in (base, added)
            ],
        },
    )


def matrix_views(matrix):
    """Split the wide CSV into linked Markdown tables, preserving missing cells."""
    groups = {
        "Eligibility and outcome": [
            "role",
            "nr98",
            "clean",
            "clean_non_seed",
            "stage1",
            "verdict",
            "blocks",
        ],
        "Known-family screens": [
            "strict_raw_rfam_pass",
            "rfam_batch",
            "strict_raw_fremin_pass",
            "fremin_batch",
            "adjusted_ga_pass",
            "ga",
        ],
        "Dinucleotide and synonymous conjunction": ["p_conj", "bh", "by", "conjunction"],
        "Adjudication": ["artifact", "novelty"],
    }
    views = {title: [pick(r, "id", *keys) for r in matrix] for title, keys in groups.items()}
    for label, title in [("clean", "Clean fixed"), ("non_seed", "Non-seed de novo")]:
        for name, fields in [
            ("R-scape", ["qualifying", "expected_cov", "min_E", "status"]),
            (
                "Alignment nulls",
                [
                    "syncodon_aln",
                    "syncodon_aln_exceed",
                    "rscape_phylo_null",
                    "rscape_phylo_null_exceed",
                ],
            ),
        ]:
            views[f"{title} · {name}"] = [
                {"id": r["id"], **{k: r[f"{label}_{k}"] for k in fields}} for r in matrix
            ]
    return views


def h2(src, out, numbers):
    scan, catalog, phase, corrected = (
        src.json(run / "metrics.json") for run in (SCAN, CAT, PHASE, V2)
    )
    cfg = src.json(PHASE / "config.json")
    counts = scan["scan"]["counts"].values()
    totals = {k: sum(r[k] for r in counts) for k in next(iter(counts))}
    primary = cfg["primary"]
    if (
        primary != catalog["with_supplied_support"]
        or corrected["discoveries"] != phase["discoveries"]
        or scan["recruited"] != catalog["clusters"]
    ):
        raise ValueError("Frozen phase summaries disagree")
    numbers.update(
        discoveries=corrected["discoveries"],
        h2_folded_windows=totals["folded"],
        h2_scan=totals,
        h2_z30_pass=totals["z30_pass"],
        h2_loci=totals["loci"],
        h2_primaries=len(primary),
        h2_grammar_pass=totals["grammar_pass"],
        h2_stage1_hits={lib: r["hits"] for lib, r in scan["mask"]["searches"].items()},
        h2_batch=pick(scan["screen"]["batched_library_screen"], "batch_bp", "batch_sequences"),
        h2_genome_bp=sum(r["bp"] for r in scan["mask"]["cohorts"].values()),
        h2_cohorts=scan["mask"]["cohorts"],
        h2_genomes=sum(r["records"] for r in scan["mask"]["cohorts"].values()),
        h2_grammar_rejected=totals["z30_pass"] - totals["grammar_pass"],
        h2_clusters=scan["clusters"],
        h2_recruited=scan["recruited"],
        h2_components=catalog["families"],
        h2_adjusted_negative=len(catalog["passes_elib_and_ga"]),
        h2_strict_negative=len(catalog["also_strict_raw_rfam_negative"]),
        h2_primary=primary,
        h2_controls=cfg["controls"],
        h2_catalog=catalog,
        h2_score_loci=phase["score_loci"],
        h2_nr98=corrected["nr98"],
        h2_alignment_draws=cfg["per_alignment"],
        h2_locus_draws=cfg["per_locus"],
        h2_locus_floor=1 / (1 + cfg["per_locus"]),
        h2_alignment_floor=1 / (1 + cfg["per_alignment"]),
        h2_sensitivity_E=cfg["rscape_E"] / scan["recruited"],
        h2_literature=src.json(V2 / "outputs/comparator_coverage_audit.json")["literature"],
    )
    attr = indexed(src.rows(PHASE, "subset_attrition.tsv"), "id")
    subsets = src.rows(PHASE, "killcheck4_rscape_subsets.tsv")
    support = indexed(subsets, "id", "subset")
    nulls = src.rows(PHASE, "killcheck3b_alignment_nulls.tsv")
    veto = indexed(nulls, "id", "subset", "null")
    families = indexed(phase["families"], "id")
    matrix = []
    for key in primary + cfg["controls"]:
        r = families[key]
        conj = r["conjunction"]
        role = (
            "Primary"
            if key in primary
            else ("Known Fremin" if "KNOWN_SCREEN" in r["blocks"] else "Off-structure")
        )
        row = dict(
            id=key,
            role=role,
            **pick(attr[key], "nr98", "clean", "clean_non_seed", "stage1"),
            **pick(
                r,
                "strict_raw_rfam_pass",
                "rfam_batch",
                "strict_raw_fremin_pass",
                "fremin_batch",
                "adjusted_ga_pass",
                "ga",
            ),
            conjunction=conj["status"],
            **pick(conj, "p_conj", "bh", "by"),
        )
        for label, subset in [("clean", FIXED), ("non_seed", NONSEED)]:
            sub = support[key, subset]
            for field in ["qualifying", "expected_cov", "status", "min_E"]:
                row[f"{label}_{field}"] = sub[field]
            for test in ["syncodon_aln", "rscape_phylo_null"]:
                check = veto.get((key, subset, test))
                row[f"{label}_{test}"] = check["status"] if check else "NOT_RUN"
                row[f"{label}_{test}_exceed"] = (
                    f"{check['exceed']}/{check['n']}" if check and check["n"] else None
                )
        row.update(
            artifact=corrected["artifact_clearance_status"] if key in primary else "CONTROL",
            novelty=corrected["novelty_status"] if key in primary else "CONTROL",
            verdict=r["verdict"],
            blocks=", ".join(r["blocks"]),
        )
        if key in primary and row["verdict"] != corrected["frozen_verdicts"][key]:
            raise ValueError(f"Verdict mismatch for {key}")
        matrix.append(row)
    numbers.update(
        h2_matrix=matrix,
        h2_attrition=attr,
        h2_unscored_nr98=corrected["nr98"] - phase["score_loci"],
        h2_subsets=subsets,
        h2_alignment_nulls=nulls,
        h2_conjunctions=[r["conjunction"] for r in phase["families"]],
        h2_phylo_series=sum(r["null"] == "rscape_phylo_null" and r["n"] > 0 for r in nulls),
    )
    table(
        out,
        "table3_h2_phase4_gauntlet",
        f"H2 · {numbers['discoveries']} confirmed discoveries",
        "Clean denotes coding eligibility only. Non-seed excludes seeds within the component. "
        "The conjunction uses the maximum endpoint p with BH and BY across primaries only. "
        "All evaluated phylogenetic nulls changed gap masks. Exceedance counts do not resolve "
        "that mismatch. Blocks are historical. Artifact clearance, novelty and homology remain "
        "unresolved for every primary. A107 is a BLOCKED exploratory observation.",
        {"Frozen primaries and calibration controls": matrix},
        views=matrix_views(matrix),
    )
    repeats = src.rows(V2, "repeat_screen_v2.tsv")
    prior = src.rows(V2, "prior_art_coverage_v2.tsv")
    numbers.update(h2_repeat_screen=repeats, h2_prior_art=prior)
    table(
        out,
        "table5_prior_art_and_repeat_sensitivity",
        "H2 · Repeat sensitivity and unresolved prior art",
        "Counts are flagged NR98 loci. The historical span floor is exploratory and the family "
        "cutoff was withdrawn. Coverage and identity are distinct. No primary has artifact or novelty clearance.",
        {
            "C1 · Repeat definitions": [
                {
                    "family": r["family"],
                    "role": r["role"],
                    "NR98": r["nr98"],
                    "Literal 1–30": r["literal_adr0005"],
                    "2–30 no span floor": r["period_ge2_no_span_floor"],
                    "2–30 ≥12 nt": r["exploratory_trf_style"],
                    "status": r["artifact_clearance_status"],
                }
                for r in repeats
            ],
            "C2 · Comparator coverage": [
                pick(
                    r,
                    "family",
                    "comparator",
                    "coverage_status",
                    "check_status",
                    "identity_adjudication",
                    "novelty_status",
                )
                for r in prior
            ],
        },
    )


def dossier(src, out, numbers):
    loci = src.rows(PHASE, "locus_eligibility.tsv")
    eligible = [r for r in loci if r["id"] == "A107" and r["clean"]]
    accessions = {r["target"] for r in eligible}
    numbers["a107_a238_shared_clean_accessions"] = len(
        accessions.intersection(r["target"] for r in loci if r["id"] == "A238" and r["clean"])
    )
    observations, scores = [], []
    for r in eligible:
        path = PHASE / "outputs/scores" / f"A107_{r['key']}.npz"
        with np.load(io.BytesIO(src.read(path)), allow_pickle=False) as archive:
            observations.append(archive["obs"])
            scores.append(archive["scores"])
    # Each draw is a mean across the same eligible loci. Preserve replicate order.
    obs = np.mean(observations, axis=0, dtype=np.float64)
    draws = np.mean(scores, axis=0, dtype=np.float64)
    summary = [
        r
        for r in src.rows(PHASE, "killcheck2_3_null_summary.tsv")
        if r["id"] == "A107" and r["subset"] == "clean"
    ]
    for r in summary:
        i = ["dinuc", "syncodon"].index(r["null"])
        j = ["mfe", "tree"].index(r["score"])
        actual = [obs[j], draws[i, :, j].mean(), draws[i, :, j].std(ddof=0)]
        np.testing.assert_allclose(actual, [r["observed"], r["mean"], r["sd"]], rtol=1e-12)
        if len(eligible) != r["n"] or draws.shape[1] != numbers["h2_locus_draws"]:
            raise ValueError("A107 null denominator mismatch")
        r.update(zip(["observed", "mean", "sd"], map(float, actual), strict=True))
    a = indexed([r for r in numbers["h2_subsets"] if r["id"] == "A107"], "subset")
    sensitivity = src.rows(V2, "a107_flag_excluded_rscape.tsv")
    for r in sensitivity:
        r["pairs"] = json.loads(r["pairs"])
    pairs = [
        r
        for r in src.rows(PHASE, "killcheck4_qualifying_pairs.tsv")
        if r["id"] in ("A107", "A144", "A152") and r["subset"] in (FIXED, NONSEED)
    ]
    samples = src.rows(PHASE, "killcheck3b_alignment_draws.tsv")
    hist = {}
    for key in (FIXED, NONSEED):
        counts = [
            r["qualifying"]
            for r in samples
            if r["id"] == "A107" and r["null"] == "syncodon_aln" and r["subset"] == key
        ]
        hist[key] = np.bincount(counts).tolist()
        null = next(
            r
            for r in numbers["h2_alignment_nulls"]
            if r["id"] == "A107" and r["null"] == "syncodon_aln" and r["subset"] == key
        )
        if (
            len(counts) != null["n"]
            or sum(x >= a[key]["qualifying"] for x in counts) != null["exceed"]
        ):
            raise ValueError("A107 alignment counts disagree")
    numbers.update(
        a107_clean=len(eligible),
        a107_clean_non_seed=a[NONSEED]["n"],
        a107_clean_pairs=a[FIXED]["qualifying"],
        a107_clean_non_seed_pairs=a[NONSEED]["qualifying"],
        a107_nulls=summary,
        a107_mfe_observed=float(obs[0]),
        a107_tree_observed=float(obs[1]),
        a107_qualifying_by_subset={k: r["qualifying"] for k, r in a.items()},
        a107_subsets=a,
        a107_sensitivity=sensitivity,
        a107_syncodon_histogram=hist,
        a107_and_control_pairs=pairs,
    )
    table(
        out,
        "table4_a107_exploratory_and_controls",
        "A107 · BLOCKED exploratory observation and calibration controls",
        f"**{WARNING}**\n\nCoordinates refer to each alignment separately. Support depends on "
        "the supplied reference. The fresh noLP structures supplied no pairs. Flag exclusions "
        "are descriptive only. Alignment vetoes were not rerun. Controls provide limited calibration.",
        {
            "A107 · Supplied pairs": [r for r in pairs if r["id"] == "A107"],
            "A107 · Exploratory exclusions": [
                {
                    **pick(r, "exclusion", "subset", "n", "expected_cov", "qualifying", "min_E"),
                    "pairs (left, right, E)": json.dumps(r["pairs"]),
                }
                for r in sensitivity
            ],
            "Known-Fremin positive controls": [r for r in pairs if r["id"] != "A107"],
        },
    )
    folder = out / "exploratory_alignments"
    for subset in (FIXED, NONSEED):
        name = f"A107_{subset}.sto"
        (folder / name).write_bytes(src.read(PHASE / "outputs/alignments" / name))
    (folder / "README.md").write_text(
        f"# {WARNING}\n\n"
        "These are unchanged A107 alignments from Phase 4. Clean denotes coding eligibility. "
        "Non-seed exclusion is component-local. Both use the original supplied structure or its "
        "projection. Neither provides independent replication.\n\n"
        "A107 fails strict raw Rfam. Artifact clearance, novelty and homology remain unresolved. "
        "Changed row gap masks make the phylogenetic null inconclusive. See ADR-0006.\n"
    )
    return obs, draws


# Layout is fixed in figure coordinates. Data labels remain editable in the source
# and are embedded as paths in SVG to avoid viewer-dependent font substitution.
INK, MUTED, RULE = "#142f45", "#465f72", "#d8e3e9"
BLUE, TEAL, RED, GOLD = "#32659e", "#00766e", "#a33e2e", "#a5610f"


def page(title, subtitle, left, right, split, notes):
    fig = plt.figure(figsize=(14, 7.6))
    fig.text(0.032, 0.93, title, weight="bold", size=20)
    fig.text(0.033, 0.885, subtitle, size=11, color=MUTED)
    for x, letter, heading in [(0.033, "A", left), (split + 0.022, "B", right)]:
        fig.text(x, 0.808, letter, color=TEAL, weight="bold", size=14)
        fig.text(x + 0.024, 0.81, heading, weight="bold", size=12)
    for x, y, w, h in [
        (0.033, 0.852, 0.934, 0.002),
        (split, 0.14, 0.001, 0.645),
        (0.033, 0.122, 0.934, 0.002),
    ]:
        fig.add_artist(Rectangle((x, y), w, h, transform=fig.transFigure, color=RULE, lw=0))
    fig.text(0.033, 0.074, notes[0], color=INK, size=10, weight="bold")
    fig.text(0.033, 0.034, notes[1], color=MUTED, size=9.5)
    return fig


def save(fig, out, name):
    path = out / "figures" / name
    # SVG uses dc:date (CreationDate is PDF-only).
    fig.savefig(path.with_suffix(".svg"), metadata={"Date": None})
    fig.savefig(
        path.with_suffix(".png"),
        dpi=300,
        metadata={"Software": None},
        pil_kwargs={"compress_level": 6},
    )
    plt.close(fig)


def bars(ax, labels, values, colors, fmt, limit=1, height=0.55):
    y = np.arange(len(values))
    ax.barh(y, values, color=colors, height=height)
    ax.set(yticks=y, yticklabels=labels, ylim=(len(values) - 0.5, -0.5), xlim=(0, limit))
    ax.grid(axis="x", color=RULE, lw=0.7)
    ax.tick_params(axis="x", colors=MUTED, labelsize=8)
    for i, value in enumerate(values):
        ax.annotate(
            fmt(value),
            (value, i),
            xytext=(5, 0),
            textcoords="offset points",
            va="center",
            weight="bold",
            size=9,
        )


def figure1(out, n):
    full = n["h1_held_out"]
    hist = n["h1_retracted"]
    keys = [
        "VirDec-Full",
        "VirDec-Struct",
        "G3_tree_edit_ens",
        "Flat-Full-Combined",
        "Flat-Struct-Combined",
        "blastn_bitscore",
        "nspdk_mfe_seq_struct",
        "length_plus_gc",
    ]
    fig = page(
        "H1   /   The corrected comparison does not support superiority",
        f"Exploratory held_out replay   ·   {n['h1_held_out_n']:,} trimmed records in {n['h1_families']} families   ·   "
        "C1 correction removes input-order leakage from grammar induction",
        "Task 1A   /   Retrieval before and after C1",
        "BLASTn coverage and decoy separation",
        0.56,
        (
            "The original VirDec-Full result is retracted. The corrected run reused an observed split and the frozen development settings.",
            "AP pools pairs. MAP55 averages over twilight families. Trimmed length and shared ancestry limit inference. The bit-score screen approximates one Fremin criterion.",
        ),
    )
    ax = fig.add_axes([0.21, 0.18, 0.335, 0.55])
    cols = ["AP55", "AP45", "BLAST<20 AP", "MAP55"]
    data = np.array([[r[k] for k in cols] for r in [hist, *[full[k] for k in keys]]])
    ax.set(
        xlim=(-0.5, len(cols) - 0.5),
        ylim=(len(data) - 0.5, -0.5),
        xticks=range(len(cols)),
        xticklabels=cols,
        yticks=range(len(data)),
        yticklabels=[
            "VirDec-Full\nRETRACTED (order leakage)",
            "VirDec-Full · corrected",
            *keys[1:5],
            "BLASTn",
            "NSPDK proxy",
            keys[-1],
        ],
    )
    ax.xaxis.tick_top()
    ax.tick_params(pad=7, labelsize=9.5)
    ax.get_yticklabels()[0].set_color(RED)
    ax.get_yticklabels()[1].set_weight("bold")
    for (i, j), v in np.ndenumerate(data):
        color = RED if i == 0 else TEAL
        ax.add_patch(
            Rectangle(
                (j - 0.485, i - 0.47),
                0.97,
                0.94,
                fc=color,
                alpha=0.07 + 0.34 * v / data.max(),
                lw=0,
            )
        )
        ax.text(
            j,
            i,
            f"{v:.4f}",
            va="center",
            ha="center",
            color=RED if not i else INK,
            weight="bold" if i in (0, 1) else "normal",
        )
    report = n["h1_fremin"]
    strata = ["all_true_pairs", "id_55_95_pairs", "twilight_lt55_pairs", "deep_twilight_lt45_pairs"]
    fig.text(
        0.583,
        0.735,
        f"Fremin 2023 screen   /   True pairs below {report['bitscore_threshold']:g} bits",
        weight="bold",
    )
    bars(
        fig.add_axes([0.68, 0.52, 0.26, 0.187]),
        ["All", "55–95%", "<55%", "<45%"],
        [report[k]["frac_blast_lt20"] for k in strata],
        BLUE,
        "{:.1%}".format,
    )
    fig.text(0.583, 0.42, "Task 1C   /   Real versus shuffled RNA · AUROC", weight="bold")
    methods = [MFE, "ncd_zstd_covar_resid", "str_covar_compression_gain", TREE]
    ax = fig.add_axes([0.748, 0.19, 0.197, 0.195])
    bars(
        ax,
        methods,
        [n["h1_decoy_auroc"][k] for k in methods],
        [TEAL, BLUE, BLUE, BLUE],
        "{:.4f}".format,
    )
    ax.tick_params(axis="y", labelsize=8)
    ax.axvline(0.5, ls="--", lw=0.8, color=MUTED)
    save(fig, out, "fig1_h1_twilight_and_c1")


def figure2(out, n):
    rows = n["h3_strata"]
    fig = page(
        "H3   /   Paired RNA window differences vary across strata",
        f"Observational profile   ·   {n['h3_accessions']} accessions   ·   {len(rows)} strata across {len(n['h3_realms'])} realms   ·   "
        f"{n['h3_retained']:,} retained pairs from {n['h3_primary']:,} primary {n['h3_window_nt']}-nt windows",
        "Real minus dinucleotide shuffle",
        "Adjusted coupling and classification",
        0.55,
        (
            f"* BH q < 0.05 for accession-averaged differences. Adjusted UTR/intergenic versus ORF contrasts below this threshold: {n['h3_region_adjusted_significant']}/{n['h3_region_tests']}.",
            f"Partial ρ adjusts for composition. The annotation union includes {n['h3_reverse_only']} reverse-only overlaps. Adding grammar did not improve pooled family-held-out scores.",
        ),
    )
    labels = [r["stratum"] for r in rows]
    y = np.arange(len(rows))
    for i, (key, q, x, limits, color, title) in enumerate(
        [
            ("delta_mfe_z", "mfe_q", 0.155, (-3.65, 0), BLUE, "Δ MFE z-score"),
            ("delta_bits_node", "tree_q", 0.354, (0, 0.54), TEAL, "Δ TreeRePair bits/node"),
        ]
    ):
        ax = fig.add_axes([x, 0.207, 0.173, 0.492])
        ax.set_title(title, size=10, pad=16, weight="bold")
        ax.set(
            xlim=limits, ylim=(len(rows) - 0.5, -0.5), yticks=y, yticklabels=labels if not i else []
        )
        ax.grid(axis="x", color=RULE)
        ax.axvline(0, color=MUTED, lw=0.9)
        ax.tick_params(axis="x", labelsize=8, colors=MUTED)
        for k, r in enumerate(rows):
            v = r[key]
            star = "*" if r[q] < 0.05 else ""
            ax.hlines(k, 0, v, color=color, lw=3)
            ax.plot(v, k, "o", color=color, mfc=color if star else "white", ms=7, clip_on=False)
            ax.annotate(
                f"{v:+.4f}{star}",
                (v, k),
                xytext=(7 if i else -7, 0),
                textcoords="offset points",
                ha="left" if i else "right",
                va="center",
                size=9,
            )
    fig.text(0.574, 0.735, "Partial Spearman ρ   /   MFE z and TreeRePair bits/node", weight="bold")
    ax = fig.add_axes([0.69, 0.495, 0.245, 0.205])
    ax.set(yticks=y, yticklabels=labels, xlim=(-0.7, 0), ylim=(len(rows) - 0.5, -0.5))
    ax.grid(axis="x", color=RULE)
    ax.tick_params(axis="x", labelsize=8, colors=MUTED)
    for i, r in enumerate(rows):
        v = r["partial_rho"]
        ax.hlines(i, v, 0, lw=2, color=RULE)
        ax.plot(v, i, "o", color=TEAL)
        ax.text(
            v + 0.022, i, f"{v:.3f}", va="center", size=9, weight="bold", backgroundcolor="white"
        )
    fig.text(
        0.574, 0.401, f"Known-window union   /   {n['h3_known_union']} positives", weight="bold"
    )
    bars(
        fig.add_axes([0.704, 0.18, 0.23, 0.188]),
        ["AUROC · Covariates + MFE", "+ Grammar", "AUPRC · Covariates + MFE", "+ Grammar"],
        [
            n[f"h3_{metric}_{model}"]
            for metric in ("auroc", "auprc")
            for model in ("base", "grammar")
        ],
        [BLUE, TEAL] * 2,
        "{:.4f}".format,
    )
    save(fig, out, "fig2_h3_multirealm_profile")


def figure3(out, n):
    scan = n["h2_scan"]
    fig = page(
        f"H2   /   {n['discoveries']} confirmed discoveries across {scan['folded']:,} folded windows",
        f"Exploratory screen   ·   {len(n['h2_primary'])} frozen primaries   ·   Known-Fremin controls excluded from the discovery count",
        "Screening and falsification",
        "Phase 4   /   Prespecified checks",
        0.375,
        (
            f"A107 remains BLOCKED. Artifact clearance, novelty and homology are unresolved. All {n['h2_phylo_series']} evaluated phylogenetic series changed gap masks.",
            "Low power and changed masks are inconclusive. No veto means no synonymous reproduction. BH only fails BY sensitivity. Adjustment covers primaries only.",
        ),
    )
    stages = {
        "Folded windows": scan["folded"],
        "z30 + grammar": scan["grammar_pass"],
        "Merged loci": scan["loci"],
        "Clusters": n["h2_clusters"],
        "Recruited": n["h2_recruited"],
        "Components": n["h2_components"],
        "Adjusted negatives": n["h2_adjusted_negative"],
        "Phase 4 primaries": len(n["h2_primary"]),
        "Confirmed H2": n["discoveries"],
    }
    ax = fig.add_axes([0.153, 0.239, 0.195, 0.5])
    ax.set_xscale("log")
    ax.minorticks_off()
    ax.set(
        xlim=(1, 10 ** (np.ceil(np.log10(max(stages.values()))) + 1)),
        ylim=(len(stages) - 0.5, -0.5),
        yticks=range(len(stages)),
        yticklabels=list(stages),
    )
    ax.grid(axis="x", color=RULE)
    ax.tick_params(axis="x", labelsize=8, colors=MUTED)
    for i, v in enumerate(stages.values()):
        if v:
            ax.barh(i, v - 1, left=1, height=0.56, color=BLUE if i < 4 else TEAL)
        ax.annotate(
            f"{v:,}",
            (max(v, 1), i),
            xytext=(4, 0),
            textcoords="offset points",
            va="center",
            color=INK if v else RED,
            weight="bold",
            size=9,
        )
    fig.text(
        0.035,
        0.157,
        f"Log count   ·   Grammar rejected {n['h2_grammar_rejected']:,} z30 survivors.",
        size=9,
        color=MUTED,
    )
    rows = [r for r in n["h2_matrix"] if r["role"] != "Off-structure"]
    heads = [
        "Strict raw\nRfam",
        "Adjusted\n+ GA",
        "Dinuc +\nsyn. codon",
        "Clean\nR-scape",
        "Non-seed\nde novo",
        "Syn. aln\nveto",
        "Phylo\naln null",
        "Repeat /\nnovelty",
        "Final\nverdict",
    ]
    ax = fig.add_axes([0.44, 0.226, 0.528, 0.477])
    ax.set(
        xlim=(0, len(heads)),
        ylim=(len(rows), 0),
        xticks=np.arange(len(heads)) + 0.5,
        xticklabels=heads,
        yticks=np.arange(len(rows)) + 0.5,
        yticklabels=[r["id"] for r in rows],
    )
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", labelsize=8.3, pad=7)
    ax.tick_params(axis="y", labelsize=9, pad=7)
    status = {
        True: "Pass",
        False: "Fail",
        "PASS": "Pass",
        "FAIL": "Fail",
        "CONTROL": "Control",
        "BLOCKED": "Blocked",
        "NO_REPRODUCTION": "No veto",
        "UNDERPOWERED_INCONCLUSIVE": "Low power",
        "MASK_MISMATCH_INCONCLUSIVE": "Mask Δ",
        "BH_ONLY_DEPENDENCE_SENSITIVE": "BH only",
        "VETO": "Veto",
        "UNRESOLVED": "Open",
    }
    for i, r in enumerate(rows):
        for j, key in enumerate(
            [
                "strict_raw_rfam_pass",
                "adjusted_ga_pass",
                "conjunction",
                "clean_status",
                "non_seed_status",
                "clean_syncodon_aln",
                "clean_rscape_phylo_null",
                "novelty",
                "verdict",
            ]
        ):
            word = status[r[key]]
            color = (
                TEAL
                if word in ("Pass", "No veto")
                else RED
                if word in ("Fail", "Veto", "Blocked")
                else MUTED
                if word == "Control"
                else GOLD
            )
            ax.add_patch(Rectangle((j + 0.015, i + 0.025), 0.97, 0.95, fc=color, lw=0, alpha=0.16))
            ax.text(
                j + 0.5, i + 0.5, word, ha="center", va="center", color=color, size=8, weight="bold"
            )
    ax.axhline(len(n["h2_primary"]), lw=1, color=MUTED)
    fig.text(
        0.4,
        0.163,
        "Below line: known-Fremin controls. Open: unresolved. Mask Δ: changed gaps.",
        size=9,
        color=MUTED,
    )
    save(fig, out, "fig3_h2_funnel_and_phase4_gauntlet")


def figure4(out, n, obs, draws):
    fig = page(
        "A107   /   BLOCKED exploratory observation",
        f"No confirmed discovery   ·   {n['a107_clean']} eligible RdRp loci   ·   {n['h2_locus_draws']} draws per locus and null   ·   Not Rfam-ready",
        "Family means under two locus nulls",
        "Qualifying supplied pairs",
        0.49,
        (
            "A107 fails strict raw Rfam. Artifact clearance, novelty and homology remain unresolved. Changed gap masks invalidate the fixed-gap phylogenetic test.",
            "The synonymous null conditions on within-locus counts. Projected pairs depend on the reference. Fresh noLP structures supply no pairs. Exclusions are descriptive.",
        ),
    )
    for j, title in enumerate(["MFE (kcal/mol)", "TreeRePair savings/node"]):
        y = 0.545 - 0.307 * j
        fig.text(0.035, y + 0.193, title, weight="bold", size=11)
        ax = fig.add_axes([0.079, y, 0.383, 0.151])
        # Shared edges within a panel keep counts comparable between nulls.
        width = min(np.ptp(v) for v in draws[:, :, j]) / 25
        bins = np.arange(draws[:, :, j].min(), draws[:, :, j].max() + width, width)
        for i, color in enumerate((BLUE, TEAL)):
            vals = draws[i, :, j]
            ax.hist(vals, bins=bins, color=color, alpha=0.77)
            label = ["Dinucleotide", "Conditional synonymous"][i]
            fig.text(
                0.05 + 0.19 * i,
                y - 0.073,
                f"{label}   {vals.mean():.{2 + j}f}",
                color=color,
                size=9,
                weight="bold",
            )
        ax.axvline(obs[j], color=RED, lw=2)
        ax.margins(x=0.055)
        ax.set_ylabel("Draws", size=9)
        ax.tick_params(labelsize=8, colors=MUTED)
        ax.grid(axis="y", color=RULE)
        direction = 1 if obs[j] < draws[:, :, j].min() else -1
        ax.annotate(
            f"Observed   {obs[j]:.{2 + j}f}",
            (obs[j], ax.get_ylim()[1] * 0.82),
            xytext=(7 * direction, 0),
            textcoords="offset points",
            ha="left" if direction > 0 else "right",
            color=RED,
            size=10,
            weight="bold",
        )
    series = n["a107_subsets"]
    keys = ["full_fixed", FIXED, "clean_denovo", NONSEED]
    labels = ["Full · fixed", "Clean · fixed", "Clean · de novo", "Non-seed · de novo"]
    y = np.arange(len(keys))
    ax = fig.add_axes([0.65, 0.418, 0.29, 0.271])
    ax.set(
        ylim=(len(y) - 0.5, -0.5),
        yticks=y,
        yticklabels=labels,
        xlim=(-0.25, max(series[k]["qualifying"] for k in keys) + 0.5),
    )
    ax.set_xticks(range(max(series[k]["qualifying"] for k in keys) + 1))
    ax.grid(axis="x", color=RULE)
    ax.tick_params(axis="x", colors=MUTED, labelsize=9)
    for i, (name, exclusion, color, marker) in enumerate(
        [
            ("Original", None, INK, "o"),
            ("Adapters excluded", "adapters_only", BLUE, "s"),
            ("Flag union excluded", "union", TEAL, "^"),
        ]
    ):
        fig.text(
            [0.515, 0.633, 0.805][i],
            0.736,
            ["●  ", "■  ", "▲  "][i] + name,
            color=color,
            weight="bold",
            size=9,
        )
        data = (
            series
            if exclusion is None
            else indexed(
                [r for r in n["a107_sensitivity"] if r["exclusion"] == exclusion], "subset"
            )
        )
        for k, key in enumerate(keys):
            if key in data:
                ax.plot(data[key]["qualifying"], k + (i - 1) * 0.245, marker, color=color, ms=7)
    fig.text(
        0.514, 0.331, "Synonymous alignment draws   /   Qualifying pairs per draw", weight="bold"
    )
    for i, key in enumerate((FIXED, NONSEED)):
        counts = n["a107_syncodon_histogram"][key]
        observed = series[key]["qualifying"]
        exceed = sum(counts[observed:])
        label = ["Clean · fixed", "Non-seed · de novo"][i]
        fig.text(0.515, 0.276 - i * 0.083, label, size=9.5, weight="bold")
        fig.text(
            0.515,
            0.243 - i * 0.083,
            "   ·   ".join(f"{c} with {k}" for k, c in enumerate(counts)),
            color=MUTED,
            size=9,
        )
        fig.text(
            0.739,
            0.257 - i * 0.083,
            f"{exceed}/{sum(counts)} reached ≥{observed} pairs",
            color=TEAL,
            weight="bold",
        )
    save(fig, out, "fig4_a107_exploratory_dossier")


def files(folder):
    return {
        p.relative_to(folder).as_posix(): digest(p.read_bytes())
        for sub in DIRS
        for p in (folder / sub).rglob("*")
        if p.is_file()
    }


def build(out):
    for name in DIRS:
        (out / name).mkdir(parents=True)
    src = Sources()
    n = {}
    h1(src, out, n)
    h3(src, out, n)
    h2(src, out, n)
    obs, draws = dossier(src, out, n)
    dump(out / "tables/paper_numbers.json", n)
    mpl.rcdefaults()
    mpl.rcParams.update(
        {
            "svg.hashsalt": "virdec-paper-v1",
            "font.family": "DejaVu Sans",
            "svg.fonttype": "path",
            "axes.spines.top": False,
            "axes.spines.bottom": False,
            "axes.spines.left": False,
            "axes.spines.right": False,
            "axes.axisbelow": True,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.titlecolor": INK,
        }
    )
    figure1(out, n)
    figure2(out, n)
    figure3(out, n)
    figure4(out, n, obs, draws)
    manifest = {
        "inputs": src.hashes,
        "outputs": files(out),
        "builder_sha256": digest(Path(__file__).read_bytes()),
    }
    dump(out / "manifest.json", manifest)
    return manifest


def verify(out):
    reference = (PAPER / "manifest.json").read_bytes()
    if (out / "manifest.json").read_bytes() != reference:
        raise SystemExit("Manifest differs from paper/manifest.json")
    manifest = json.loads(reference)
    if manifest["builder_sha256"] != digest(Path(__file__).read_bytes()):
        raise SystemExit("Builder SHA-256 mismatch")
    changed = [
        name
        for name, h in manifest["inputs"].items()
        if not (ROOT / name).is_file() or digest((ROOT / name).read_bytes()) != h
    ]
    actual, expected = files(out), manifest["outputs"]
    changed.extend(
        name
        for name in sorted(actual.keys() | expected.keys())
        if actual.get(name) != expected.get(name)
    )
    if changed:
        raise SystemExit("SHA-256 or inventory mismatch:\n" + "\n".join(changed))
    print(f"Verified {len(manifest['inputs'])} inputs and {len(expected)} outputs.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=PAPER)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    out = args.output_dir.resolve()
    if args.verify:
        verify(out)
        return
    protected = [RUN, DATA, ROOT / "docs", ROOT / ".swarm"]
    if any(out.is_relative_to(p) for p in protected):
        parser.error("Cannot write into a protected source directory")
    # Finish computation in isolation before replacing any paper file. Other
    # manuscript files are never copied into the manifest or rewritten.
    with TemporaryDirectory() as tmp:
        stage = Path(tmp)
        manifest = build(stage)
        extra = files(out).keys() - manifest["outputs"].keys()
        if extra:
            parser.error(f"Unmanaged files in artifact directories: {sorted(extra)}")
        for name in [*manifest["outputs"], "manifest.json"]:
            dest = out / name
            if dest.resolve() != dest:
                parser.error(f"Refusing symlink destination {dest}")
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(stage / name, dest)
    print(
        f"Built {len(manifest['outputs'])} outputs from {len(manifest['inputs'])} inputs in {out}"
    )


if __name__ == "__main__":
    main()
