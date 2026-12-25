#!/usr/bin/env python3
"""End-to-end verification of the local virdec bioinformatics toolchain.

Runs functional smoke tests on every external binary and Python binding:
- ViennaRNA (CLI: RNAfold, RNAplfold, RNAalifold; Python: viennarna)
- Infernal + Easel (cmbuild, cmsearch, cmpress, esl-shuffle, esl-alipid)
- R-scape + CaCoFold (on bundled R-scape tutorial Stockholm alignment RF00050.sto)
- MAFFT (multiple sequence alignment)
- BLAST+ (makeblastdb + blastn)
- Altschul-Erickson dinucleotide shuffle (Python + Easel)
"""

from __future__ import annotations

import json
import random
import sys
import tempfile
from pathlib import Path

from virdec.tools import (
    dinucleotide_counts,
    dinucleotide_shuffle,
    esl_dinucleotide_shuffle,
    fold,
    inspect_tools,
    run_rscape,
    run_tool,
    tools_dir,
)

# Canonical coronavirus 3' UTR s2m stem-loop (43 nt)
TEST_RNA = "CGAGGCCACGCGGAGUACGAUCGAGGGUACAGUGAAUAAUGCU"

TEST_STO = """# STOCKHOLM 1.0
seq1  CGAGGCCACGCGGAGUACGAUCGAGGGUACAGUGAAUAAUGCU
seq2  CGAGGCCACGCAGAGUACGAUCUGGGGUACAGUGAAUAAUGCU
seq3  CGAGGCCACGUGGAGUACGAUCAGGGGUACAGUGAAUAAUGCU
seq4  CGAGGCCACGCAGCGUACGAUCUGGGGUACAGUGAAUAAUGCU
seq5  CGAGGCCACGCGGCGUACGAUCGAGGGUACAGUGAAUAAUGCU
#=GC SS_cons  ..(((((((..((((....))))..)))))))...........
//
"""


def verify_viennarna() -> dict[str, object]:
    import RNA

    res = fold(TEST_RNA)
    assert len(res.structure) == len(res.sequence)
    assert res.mfe < -5.0, f"expected stable fold, got {res.mfe}"
    assert res.ensemble_energy <= res.mfe + 1e-6
    assert 0.0 < res.mfe_probability <= 1.0

    # CLI RNAfold check
    cli = run_tool("RNAfold", "--noPS", stdin=f">test\n{TEST_RNA}\n")
    assert "(" in cli.stdout and ")" in cli.stdout

    # CLI RNAplfold check
    with tempfile.TemporaryDirectory() as tmp:
        run_tool("RNAplfold", "-W", 40, "-L", 40, stdin=f">test\n{TEST_RNA}\n", cwd=tmp)
        assert (Path(tmp) / "test_dp.ps").exists()

    # CLI RNAalifold check
    with tempfile.TemporaryDirectory() as tmp:
        aln = Path(tmp) / "test.aln"
        aln.write_text(
            "CLUSTAL W\n\n"
            "seq1  CGAGGCCACGCGGAGUACGAUCGAGGGUACAGUGAAUAAUGCU\n"
            "seq2  CGAGGCCACGCAGAGUACGAUCUGGGGUACAGUGAAUAAUGCU\n"
            "seq3  CGAGGCCACGUGGAGUACGAUCAGGGGUACAGUGAAUAAUGCU\n"
        )
        ali = run_tool("RNAalifold", "--noPS", aln, cwd=tmp)
        assert "(" in ali.stdout

    return {
        "python_version": RNA.__version__,
        "test_mfe": round(res.mfe, 3),
        "test_ensemble_energy": round(res.ensemble_energy, 3),
        "test_mfe_prob": round(res.mfe_probability, 4),
    }


def verify_infernal_and_easel() -> dict[str, object]:
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        sto = tmp_path / "mini.sto"
        cm = tmp_path / "mini.cm"
        db = tmp_path / "db.fa"
        sto.write_text(TEST_STO)
        db.write_text(
            f">hit\nAAAAA{TEST_RNA}UUUUU\n>decoy\n{'ACGU' * 20}\n"
        )

        run_tool("cmbuild", "--noss", str(cm), str(sto))
        cm.unlink()
        run_tool("cmbuild", str(cm), str(sto))
        run_tool("cmcalibrate", "--cpu", "4", "-L", "0.01", "--seed", "42", str(cm))
        run_tool("cmpress", str(cm))
        search = run_tool(
            "cmsearch", "-E", "0.01", "--noali", "--tblout", str(tmp_path / "hits.tbl"), str(cm), str(db)
        )
        assert "hit" in search.stdout
        scan = run_tool("cmscan", "-E", "0.01", "--noali", str(cm), str(db))
        assert "mini" in scan.stdout

        alipid = run_tool("esl-alipid", str(sto))
        assert "seq1" in alipid.stdout

        # Dinucleotide shuffle verification (both Python and Easel)
        orig_di = dinucleotide_counts(TEST_RNA)
        py_shuf = dinucleotide_shuffle(TEST_RNA, random.Random(42))
        assert dinucleotide_counts(py_shuf) == orig_di
        assert py_shuf != TEST_RNA

        esl_shufs = esl_dinucleotide_shuffle(TEST_RNA, n=5, seed=42)
        assert len(esl_shufs) == 5
        for s in esl_shufs:
            assert dinucleotide_counts(s) == orig_di

    return {"cmsearch_hit_found": True, "dinuc_shuffle_exact": True}


def verify_rscape() -> dict[str, object]:
    tut = tools_dir() / "rscape" / "share" / "tutorial" / "RF00050.sto"
    if not tut.exists():
        raise FileNotFoundError(f"Bundled R-scape tutorial alignment missing: {tut}")
    with tempfile.TemporaryDirectory() as tmp:
        res = run_rscape(tut, tmp, cacofold=True, two_set=True, evalue=0.05, seed=42, timeout=120)
        assert res.given.basepairs > 0
        assert res.given.observed_covarying > 0, "expected covarying pairs in RF00050 (FMN riboswitch)"
        assert res.cacofold is not None
        assert res.cacofold.observed_covarying > 0
        assert res.cacofold_stockholm and "#=GC SS_cons" in res.cacofold_stockholm
        return {
            "tutorial_msa": tut.name,
            "given_bpairs": res.given.basepairs,
            "given_observed_cov": res.given.observed_covarying,
            "given_expected_cov": res.given.expected_covarying,
            "cacofold_bpairs": res.cacofold.basepairs,
            "cacofold_observed_cov": res.cacofold.observed_covarying,
        }


def verify_mafft() -> dict[str, object]:
    seqs = (
        ">s1\nCGAGGCCACGCGGAGUACGAUCGAGGGUACAGUGAAUAAUGCU\n"
        ">s2\nCGAGGCCACGCAGAGUACGAUCUGGGGUACAGUGAAUAAUGCU\n"
        ">s3\nCGAGGCCACGGAGUACGAUCGAGGGUACAGUGAAUAAUGCU\n"
        ">s4\nCGAGGCCACGCAGCGUACGAUCUGGGGUACAGUGAAUAAUGCU\n"
        ">s5\nCGAGGCCACGCGGCGUACGAUCGAGGGUACAGUGAAUAAUGCU\n"
    )
    with tempfile.TemporaryDirectory() as tmp:
        fa = Path(tmp) / "in.fa"
        fa.write_text(seqs)
        out = run_tool("mafft", "--quiet", str(fa)).stdout
        aligned = [r for r in out.split(">") if r.strip()]
        assert len(aligned) == 5
        lengths = {len("".join(r.splitlines()[1:])) for r in aligned}
        assert len(lengths) == 1
        return {"aligned_seqs": 5, "aln_length": next(iter(lengths))}


def verify_blast() -> dict[str, object]:
    dna = TEST_RNA.replace("U", "T")
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        db = tmp_path / "db.fa"
        query = tmp_path / "q.fa"
        db.write_text(f">target\nAAAA{dna}TTTT\n")
        query.write_text(f">q\n{dna}\n")
        run_tool("makeblastdb", "-in", str(db), "-dbtype", "nucl", "-out", str(tmp_path / "db"))
        res = run_tool(
            "blastn",
            "-query",
            str(query),
            "-db",
            str(tmp_path / "db"),
            "-task",
            "blastn-short",
            "-outfmt",
            "6 qseqid sseqid pident length evalue",
        )
        lines = [ln for ln in res.stdout.splitlines() if ln.strip()]
        assert lines and "target" in lines[0]
        return {"blast_hit": lines[0]}


def main() -> int:
    report: dict[str, object] = {}
    report["tools"] = inspect_tools()
    report["viennarna"] = verify_viennarna()
    report["infernal_easel"] = verify_infernal_and_easel()
    report["rscape"] = verify_rscape()
    report["mafft"] = verify_mafft()
    report["blast"] = verify_blast()
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
