"""Unit tests for Phase 4 Kill-Check #5 artifact screening."""

from pathlib import Path

from virdec.falsify.artifacts import (
    ADAPTER_PANEL,
    blast_short,
    dust_screen,
    homopolymers,
    pair_in_row,
    tandem_repeat,
)


def test_dust_screen_positive_and_negative():
    seqs = {
        "clean": (
            "ATGCCGTTAGACCTGGCATCGAAGTCCAGTTTACGGGCTAACTAGGTCAC"
            "CTGGAATCACGTTAGGCCATTCGAGTCAAACTGCTAGCGTTACCGGATTA"
        ),
        "lowcomp": "ATGCCGTTAG" + ("AT" * 30) + "GTCACCTGGAATC",
    }
    res = dust_screen(seqs)
    assert res["clean"]["flag_dust"] is False
    assert res["clean"]["dust_masked_nt"] == 0
    assert res["lowcomp"]["flag_dust"] is True
    assert res["lowcomp"]["dust_masked_nt"] >= 30


def test_tandem_repeat_positive_and_negative():
    # Clean random-like sequence with normal AAA triplet must NOT trigger tandem repeat
    clean = (
        "ATGAAACGTTAGCGATCCGTCGTAGCTCAGTCATGCGAGTCGATGCTAC"
        "CGTACGTAGCATCGATGCTAGCCTAGTCGATCCGATCGTA"
    )
    assert tandem_repeat(clean) is None

    # 3 copies of a 6-nt motif (18 nt exact) MUST trigger
    pos_exact = "ATGCCGTTAGACC" + ("CGTACG" * 3) + "TTGGCATCGAAGT"
    hit = tandem_repeat(pos_exact)
    assert hit is not None
    assert hit.period == 6
    assert hit.end - hit.start >= 18
    assert hit.mismatches / (hit.end - hit.start) <= 0.10

    # 4 copies of a 4-nt motif (16 nt) with 1 substitution (<=10% mismatch) MUST trigger
    pos_approx = "GCTAGC" + "ACGTTCGTTCGTTCGT" + "ATCGTA"
    hit2 = tandem_repeat(pos_approx)
    assert hit2 is not None
    assert hit2.end - hit2.start >= 12
    assert hit2.mismatches / (hit2.end - hit2.start) <= 0.10


def test_homopolymers():
    assert homopolymers("ATGAAACGTTTTTGC") == []
    runs = homopolymers("ATGAAAAAACGTTTTTTGC")
    assert len(runs) == 2
    assert runs[0] == {"base": "A", "start": 3, "end": 9, "span": 6}
    assert runs[1] == {"base": "T", "start": 11, "end": 17, "span": 6}


def test_adapter_blast_short_positive_and_negative(tmp_path: Path):
    adapter = ADAPTER_PANEL["Illumina_TruSeq_R1"]
    seqs = {
        "has_adapter": "GCTAGCATGC" + adapter + "TTAGCGATCG",
        "clean": "GCTAGCATGCTTAGCGATCGATGCTAGCTAGTCGATCGATCGAT",
    }
    hits = blast_short(seqs, ADAPTER_PANEL, tmp_path)
    assert any(h["flag"] and h["sseqid"] == "Illumina_TruSeq_R1" for h in hits.get("has_adapter", []))
    assert not any(h["flag"] for h in hits.get("clean", []))


def test_pair_in_row():
    aligned = "A-G--C-U"
    res = pair_in_row(aligned, 3, 6)
    assert res == {"offsets": [1, 2], "bases": "GC", "canonical": True}
    assert pair_in_row(aligned, 2, 6) is None
