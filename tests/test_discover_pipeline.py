"""Regression and tool integration checks for comparative annotation."""

import json
import math
import random
from collections import Counter, defaultdict
from types import SimpleNamespace

import numpy as np
import pytest
from Bio.Seq import reverse_complement

from virdec.discover import decompiler_pipeline as p
from virdec.discover import masking as m
from virdec.tools import tools_dir

CFG = {
    "seed": 42,
    "cpu": 1,
    "entropy_width": 24,
    "entropy_bits": 1.2,
    "width": 120,
    "step": 40,
    "min_cluster": 8,
    "distance_quantile": 0.1,
    "min_consensus_pairs": 4,
    "calibration_mb": 0.05,
    "max_gap_fraction": 0.7,
    "min_nr98": 10,
    "min_strict": 3,
    "recruit_E": 1e-4,
    "strict_E": 1e-6,
    "cm_E": 0.01,
    "rscape_E": 0.05,
    "family_overlap": 0.5,
    "nr98_inclusive": 0.98,
    "shuffles": [10, 30],
    "z": -2,
    "paired_fraction": 0.45,
    "mfe_per_nt": -0.25,
    "boltzmann": 20,
}


def test_cohorts():
    assert m.cohort({"tier1_category": "ssrna_phage", "tax_class": "Leviviricetes"}) == m.COHORTS[0]
    for cat in ("small_ssdna_phage", "small_dna_phage_other"):
        assert m.cohort({"tier1_category": cat}) == m.COHORTS[1]
    for family in m.FAMILIES:
        row = {"tier1_category": "riboviria_rna", "genome_type": "+ssRNA", "family": family}
        assert m.cohort(row) == m.COHORTS[2]
        assert m.cohort({**row, "genome_type": "-ssRNA"}) is None
    assert m.cohort({"tier1_category": "other"}) is None


def hit_line(start=2, end=5, strand="+", evalue="0.001"):
    return f"acc - model RF0 cm 1 4 {start} {end} {strand} no 1 0.5 0.0 22.1 {evalue} ! name"


def test_coordinates_and_strict_cutoff():
    lines = ["# comment", "", hit_line(), hit_line(5, 2, "-"), hit_line(evalue="0.01")]
    a, b = list(m.hits(lines, 0.01))
    assert (a["start"], a["end"]) == (b["start"], b["end"]) == (1, 5)
    assert p.oriented_sequence("CAAAGC", a) == "AAAG"
    assert p.oriented_sequence("CAAAGC", b) == "CTTT"
    assert p.oriented_sequence("A", next(m.hits([hit_line(1, 1, "-")], 0.01))) == "T"
    with pytest.raises(ValueError):
        list(m.hits([hit_line(5, 2, "+")], 0.01))
    with pytest.raises(ValueError):
        p.oriented_sequence("AC", b)


@pytest.mark.parametrize("data", ["Query: one\n[ok]", "Query: one\nQuery: two\n"])
def test_search_never_infers_zero_hits_from_incomplete_run(monkeypatch, tmp_path, data):
    monkeypatch.setattr(m, "run_tool", lambda *_: SimpleNamespace(stdout=data))
    with pytest.raises(ValueError, match="Incomplete search"):
        m.search("db", "target", tmp_path / "t", 1, 0.01, 2)


@pytest.mark.parametrize(
    "motif,count", [("A", 6), ("AT", 6), ("GTA", 4), ("AACG", 4), ("GCAATGT", 3), ("N", 1)]
)
def test_repeats(motif, count):
    seq = motif * count
    assert (0, len(seq)) in list(m.low_complexity(seq))


def test_entropy_matches_direct_evaluation():
    seq = "TAAGCCAGTCGAATCCGAGTCCAGTTCTGTTGCATGATGACAGCGCTGCAG"
    width = 12
    cutoff = 3.1
    expect = []
    for i in range(len(seq) - width + 1):
        counts = Counter(seq[j : j + 3] for j in range(i, i + width - 2))
        freq = [n / (width - 2) for n in counts.values()]
        if -sum(x * math.log2(x) for x in freq) < cutoff:
            expect.append((i, i + width))
    assert expect and len(expect) < len(seq) - width + 1
    assert list(m.low_complexity(seq, width, cutoff)) == expect


def test_grid_half_open_cds_and_union_mask():
    seq = "".join(random.Random(17).choices("ACGT", k=240))
    stats = Counter()
    rows = list(m.windows(seq, [(0, 120)], [(0, 10), (5, 40)], CFG, stats))
    assert [(i, region) for i, region, _ in rows] == [
        (40, "in_orf"),
        (80, "in_orf"),
        (120, "utr_intergenic"),
    ]
    assert stats["known_bp"] == stats["masked_bp"] == 40
    assert stats["grid"] == 4
    assert not list(m.windows(seq[:100] + "N" + seq[101:120], [], [], CFG, Counter()))


def test_triage_boltzmann_and_nested_shuffle_replay():
    cfg = {**CFG, "mfe_per_nt": 0, "paired_fraction": 0, "z": 100}
    seq = "".join(random.Random(1).choices("ACGT", k=120))
    a = p.triage((seq, cfg))
    assert a == p.triage((seq, cfg))
    assert a["z10"] != a["z30"]
    assert a["tree_repair_bits_per_node"] > 0 and a["str_covar_compression_gain"] > 0
    assert "z10" not in p.triage(("A" * 120, CFG))


def test_connected_overlap_and_abutment():
    rows = [
        {"target": "a", "start": i, "end": i + 120, "z30": z}
        for i, z in [(0, -3), (80, -2), (160, -4), (280, -2)]
    ]
    rows.append({**rows[0], "target": "b"})
    assert list(p.merge_windows(reversed(rows))) == rows[2:]


def test_blast_symmetric_full_length_and_inclusive_duplicate_cut():
    bits, edges = p.blast_matrix(["A" * 120] * 3, ["0 1 20 12 12", "1 0 15 7 7", "2 1 200 114 120"])
    assert bits[0, 1] == bits[1, 0] == 20
    assert edges == [(2, 1)]
    assert bits[0, 2] == 0


def test_global_nr95_threshold_reverse_complement_and_indels():
    seq = "".join(random.Random(5).choices("ACGT", k=120))
    flip = seq.translate(str.maketrans("ACGT", "CGTA"))
    seqs = [seq, reverse_complement(seq), seq[2:] + "AA", flip[:6] + seq[6:], "C" * 120]
    edges = set(p.identity_edges(seqs, 0.95))
    assert {(1, 0), (2, 0), (3, 0)} <= edges
    assert all(4 not in e for e in edges)
    assert not list(p.identity_edges(["A" * 120, "C" * 7 + "A" * 113], 0.95))


def test_transitive_dereplication_breaks_ties_by_content():
    rows = [
        {"seq": s, "target": "a", "start": 0, "z30": z}
        for s, z in [("C", -4), ("A", -4), ("G", -2), ("T", -3)]
    ]
    assert p.dereplicate(rows, [(0, 2), (2, 1)]) == [1, 3]


def test_rank_invariant_to_permutation_and_duplicate_genome():
    rows = [
        {"seq": str(i), "target": str(i % 8), "start": i, "z30": -i - 2, "region": "in_orf"}
        for i in range(9)
    ]
    mat = np.ones((9, 9))

    def rank(order):
        s = mat[np.ix_(order, order)]
        return p.rank_clusters([rows[i] for i in order], s * 0, s, s, CFG)

    ranked, stats = rank(range(9))
    assert (ranked, stats) == rank([2, 3, 1, 7, 6, 5, 4, 0, 8])
    assert stats["assisted"]["clusters"] == stats["structure"]["clusters"] == 1
    assert ranked[0]["method"] == "both" and ranked[0]["n_seed"] == 8
    assert rows[0] not in ranked[0]["members"]
    assert ranked[0]["seed_blastn_lt20_pair_fraction"] == 1.0
    assert not p.clades(mat, rows, 9, 0.1)[1]


def test_real_structure_matrices_have_no_blast_dependency():
    rng = random.Random(31)
    rows = [{"seq": "".join(rng.choices("ACGT", k=64))} for _ in range(6)]
    cfg = {**CFG, "boltzmann": 3}
    bits = np.zeros((6, 6))
    pure, assisted, raw = p.matrices(rows, bits, cfg)
    perm = [1, 3, 5, 4, 2, 0]
    bits[0, 1] = bits[1, 0] = 100
    permuted, second, _ = p.matrices([rows[i] for i in perm], bits, cfg)
    np.testing.assert_allclose(pure[np.ix_(perm, perm)], permuted, atol=1e-6)
    assert not np.allclose(assisted[np.ix_(perm, perm)], second)
    assert {"G3_tree_edit_ens", "VirDec_Struct", "ncd_zstd_covar_tokens"} <= raw.keys()


def test_alignment_nr98_and_gap_boundaries():
    assert p.trim_alignment({"a": "A-C-", "b": "AGC-"}, 0.5) == {"a": "A-C", "b": "AGC"}
    kept, mean = p.nr98(["a", "b", "c"], "a b 98.0 98 100\na c 98.0 981 1000\nb c 40 4 10")
    assert kept == ["a", "b"] and mean == 0.98


def test_recruitment_depth_strict_genomes_and_refinement(tmp_path, monkeypatch):
    rng = random.Random(0)
    seqs = {str(i): "".join(rng.choices("ACGT", k=80)) for i in range(10)}
    monkeypatch.setattr(m, "GENOMES", tmp_path / "tier1.fa")
    monkeypatch.setattr(p, "consensus", lambda *_: 4)
    monkeypatch.setattr(p, "blast", lambda seqs, cpu: (np.zeros((len(seqs), len(seqs))), []))
    for sub in ("alignments", "cms", "searches"):
        (tmp_path / sub).mkdir()

    def fake_search(cm, fa, tbl, cpu, cutoff, models):
        assert fa == m.GENOMES and models == 1 and cutoff == 1e-4
        hits = [
            {
                "target": str(i),
                "start": 0,
                "end": 80,
                "strand": "-",
                "bits": 30,
                "evalue": 1e-9 if i < 3 else 1e-6,
            }
            for i in range(10)
        ]
        return hits + [hits[0].copy()], {}

    monkeypatch.setattr(m, "search", fake_search)
    calls = []

    def tool(name, *args):
        calls.append((name, args))
        if name == "cmalign":
            with args[-1].open() as f:
                aligned = dict(p.SimpleFastaParser(f))
            p.stockholm(args[args.index("-o") + 1], aligned, "." * 80)
        text = ""
        if name == "esl-alipid":
            text = "\n".join(
                f"{a} {b} 50 40 80" for a, b in p.combinations(aligned_keys(args[-1]), 2)
            )
        return SimpleNamespace(stdout=text, stderr="")

    def aligned_keys(path):
        return [line.split()[0] for line in path.read_text().splitlines() if line.startswith("h")]

    monkeypatch.setattr(p, "run_tool", tool)
    for name, opts, expected in [
        ("OK", {}, "RECRUITED"),
        ("DEPTH", {"min_nr98": 11}, "LOW_DEPTH"),
        ("STRICT", {"min_strict": 4}, "LOW_STRICT"),
    ]:
        item = {"id": name, "members": []}
        assert p.recruit(item, tmp_path, {**CFG, **opts}, seqs, defaultdict(list)) == expected
        assert item["n_strict"] == 3 and item["n_seqs_nr98"] == 10
        assert len(item["recruits"]) == 11
        assert item["recruits"][0]["seq"] == reverse_complement(seqs["0"])
    assert "--refine" in calls[0][1]
    assert calls[1][1][:-1] == ("--cpu", 1, "-L", 0.05, "--seed", 42)


def test_full_validation_and_both_native_rscape_modes(tmp_path, monkeypatch):
    (tmp_path / "alignments").mkdir()
    tutorial = tools_dir() / "rscape/share/tutorial/RF00050.sto"
    (tmp_path / "alignments/X.sto").write_bytes(tutorial.read_bytes())
    item = {
        "id": "X",
        "members": [{"seq": "ACC"}],
        "recruits": [{"key": "h0", "seq": "GGG"}, {"key": "h1", "seq": "GGG"}],
        "nr98": ["h0"],
    }
    calls = []

    def search(db, fa, tbl, cpu, cutoff, models, *, extra_args=()):
        calls.append((db, models, cutoff, extra_args))
        assert fa.read_text() == ">s0\nACC\n>h0\nGGG\n>h1\nGGG\n"
        hit = [{"target": "h0", "model": "RF00050", "evalue": 1e-8}] if db == "rfam" else []
        return hit, {"hits": len(hit), "seconds": 0.01}

    monkeypatch.setattr(m, "search", search)
    p.validate(item, tmp_path, "rfam", CFG)
    assert calls == [
        ("rfam", 4336, 0.01, ()),
        (m.FREMIN, 10006, 0.01, ()),
        ("rfam", 4336, None, ("--cut_ga",)),
    ]
    assert item["classification"] == "KNOWN_RFAM"
    assert item["rscape_cacofold_cov_pairs"] > 0 and item["rscape_twoset_cov_pairs"] > 0
    assert 0 <= item["rscape_oneset_min_evalue"] < 0.05
    assert item["rscape_expected_cov"] > 0 and item["rscape_expected_sd"] > 0
    assert p.classify(0, 1) == "KNOWN_FREMIN2023"
    assert p.classify(0, 0) == "NOVEL_CANDIDATE"
    # Verify library-Bonferroni correction filters out single-model Poisson noise
    noise = p.summarize_library_hits(
        [{"target": "h0", "model": "mir-8", "evalue": 0.004}], 4336, 0.01
    )
    assert noise["hits"] == 0 and noise["raw_e001_hits"] == 1
    real = p.summarize_library_hits(
        [{"target": "h0", "model": "RNAVirus_1514", "evalue": 5e-8}], 10006, 0.01
    )
    assert real["hits"] == 1 and real["top_model"] == "RNAVirus_1514"


def test_family_components_prefer_known_and_keep_nonoverlapping_loci():
    def family(name, start, known=False):
        return {
            "id": name,
            "score": 1,
            "nr98": ["h"],
            "n_seqs_nr98": 1,
            "classification": p.classify(0, int(known)),
            "recruits": [{"target": "a", "key": "h", "start": start, "end": start + 100}],
        }

    items = [family("a", 0), family("b", 50, True), family("c", 100), family("d", 151)]
    catalog = p.family_catalog(items, 0.5)
    assert catalog == p.family_catalog(items[::-1], 0.5)
    assert [r["id"] for r in catalog] == ["b", "d"]
    assert catalog[0]["cluster_ids"] == ["a", "b", "c"]


def test_empty_report_is_a_valid_immutable_result(tmp_path):
    out = tmp_path / "outputs"
    out.mkdir()
    counts = {g: {"records": 1, "bp": 120, "built": 0, "loci": 0} for g in m.COHORTS}
    for stage in ("scan", "cluster", "screen", "mask"):
        m.write_json(
            out / (stage + ".json"),
            {"counts": counts if stage != "screen" else {}, "cohorts": counts},
        )
    m.write_json(out / "selected.json", [])
    p.report(out, CFG)
    assert json.loads((tmp_path / "metrics.json").read_text())["families"] == 0
    assert json.loads((out / "candidate_catalog.json").read_text()) == []
    assert (out / "candidate_catalog.tsv").read_text().split() == p.CATALOG_FIELDS
    with pytest.raises(FileExistsError):
        p.report(out, CFG)


def test_stale_cache_is_rejected(tmp_path, monkeypatch):
    monkeypatch.setattr(m, "DATA", tmp_path)

    def extracted(dst, viral_only):
        assert not viral_only
        dst.write_bytes(b"model")

    monkeypatch.setattr(m, "extract_rfam", extracted)
    cache = m.full_rfam()
    assert m.full_rfam() == cache
    cache.write_bytes(b"other")
    with pytest.raises(ValueError, match="differs"):
        m.full_rfam()


def test_resume_locks_scientific_inputs_and_parameters():
    import runpy
    from pathlib import Path

    check = runpy.run_path(str(Path(__file__).parents[1] / "scripts/run_h2_discovery.py"))[
        "check_config"
    ]
    original = {"commit": "before", "cpu": 6, "seed": 42, "inputs": {"data": "sha"}}
    current = dict(original, commit="after", cpu=8)
    with pytest.raises(ValueError):
        check(original, current)
    check(original, current, continuation=True)
    for modified in [dict(current, seed=43), dict(current, inputs={}), dict(current, extra=None)]:
        with pytest.raises(ValueError):
            check(original, modified, continuation=True)


def test_scan_checkpoint_rejects_missing_windows_and_loci(tmp_path, monkeypatch):
    import gzip

    group = m.COHORTS[0]
    seq = "".join(random.Random(13).choices("ACGT", k=120))
    monkeypatch.setattr(m, "inputs", lambda: ({"a": group}, {"a": seq}, {"a": []}))
    for source in ("rfam", "fremin"):
        (tmp_path / f"{source}.tbl").write_text("# [ok]\n")
    (tmp_path / "positive_controls_recovered.tsv").write_text("target\tstart\tend\n")
    m.write_json(
        tmp_path / "mask.json",
        {"searches": {"rfam": {"models": 281, "hits": 0}, "fremin": {"models": 1511, "hits": 0}}},
    )
    cfg = dict(
        CFG,
        min_tree_savings_exclusive=0,
        min_string_gain_exclusive=0,
        mfe_per_nt=0,
        paired_fraction=0,
        z=100,
    )
    p.scan(tmp_path, cfg)
    assert p.verify_scan(tmp_path, cfg) == {"a": seq}
    loci = tmp_path / "loci.json"
    assert json.loads(loci.read_text())
    loci.write_text("[]")
    with pytest.raises(ValueError, match="loci"):
        p.verify_scan(tmp_path, cfg)
    with gzip.open(tmp_path / "triage.tsv.gz", "wt") as f:
        f.write("cohort\ttarget\tstart\tend\tregion\n")
    with pytest.raises(ValueError):
        p.verify_scan(tmp_path, cfg)


def test_pair_archive_uses_cluster_seed_order(tmp_path):
    import gzip
    import hashlib

    rows = [{"seq": s, "target": "g", "start": i} for i, s in enumerate("ACG")]
    ranked = [{"id": "A001", "members": [rows[2], rows[0]]}]
    mat = np.arange(9, dtype=np.float32).reshape(3, 3)
    digests = p.record_pairs(tmp_path, "A", rows, ranked, {"example": mat})
    assert digests["example"] == hashlib.sha256(mat.tobytes()).hexdigest()
    with gzip.open(tmp_path / "A_pairs.tsv.gz", "rt") as f:
        assert f.read().splitlines() == ["cluster\tseed_a\tseed_b\texample", "A001\ts0\ts1\t6.0"]


@pytest.mark.parametrize("n", [1, 2, 12, 257])
def test_condensed_blend_exactly_reproduces_h1(n):
    rng = np.random.default_rng(123)
    mats = [rng.random((n, n), dtype=np.float32), rng.random((n, n)), np.ones((n, n))]
    weights = [0.5, 0.25, 0.25]
    np.testing.assert_array_equal(
        p.blend(mats, weights), p.combine_similarity_matrices(mats, weights)
    )


def test_resume_preserves_complete_clusters_only(tmp_path, monkeypatch):
    calls = []

    def fake_recruit(item, work, *args):
        calls.append(item["id"])
        (work / "alignments" / f"{item['id']}.seed.sto").write_text("fixture")
        if calls == ["A", "B"]:
            raise RuntimeError("interruption")
        return "LOW_CONSENSUS"

    m.write_json(tmp_path / "selected.json", [{"id": "A"}, {"id": "B"}])
    monkeypatch.setattr(m, "inputs", lambda: ({}, {"x": "AC"}, {}))
    monkeypatch.setattr(m, "full_rfam", lambda: tmp_path / "selected.json")
    monkeypatch.setattr(p, "recruit", fake_recruit)
    with pytest.raises(RuntimeError, match="interruption"):
        p.screen(tmp_path, CFG)
    assert (tmp_path / "alignments/A.seed.sto").exists()
    assert not (tmp_path / "alignments/B.seed.sto").exists()
    p.screen(tmp_path, CFG, resume=True)
    assert calls == ["A", "B", "B"]
    assert json.loads((tmp_path / "screen.json").read_text())["counts"] == {"LOW_CONSENSUS": 2}
    with pytest.raises(FileExistsError):
        p.screen(tmp_path, CFG, resume=True)
