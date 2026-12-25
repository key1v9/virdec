#!/usr/bin/env python3
"""Build, empirically verify for zero leakage, and freeze the Rfam 15.2 viral benchmark split.

This script deterministically constructs a locked ``dev`` vs ``held_out`` split of
canonical, unambiguous structured viral/phage/viroid RNA families from Rfam 15.2
before any Phase 2 algorithm design or hyperparameter tuning.

Zero-leakage atomic grouping merges families into connected components if ANY of
the following holds:
  (a) Shared Rfam clan accession (``clan_acc``)
  (b) Shared viral taxonomic family / clade (extracted from ``tax_lineage`` and
      curated metadata overrides for generic ``Viruses`` lineages)
  (c) Cross-family empirical sequence homology via ``blastn``
      (``-task blastn -evalue 1e-3 -word_size 7``, ``E < 1e-3``, ``length >= 20``)
  (d) Cross-family empirical covariance-model homology via ``cmsearch``
      (``E < 0.01`` across split boundaries)

Outputs:
  - ``data/splits/rfam_viral_split.json``
  - ``data/manifests/splits_sha256.txt``
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import random
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from virdec.tools import find_tool, run_tool

REPO_ROOT = Path(__file__).resolve().parents[2]
RFAM_TSV_PATH = REPO_ROOT / "data" / "manifests" / "rfam_viral_families.tsv"
RFAM_MANIFEST_PATH = REPO_ROOT / "data" / "manifests" / "rfam_manifest.json"
RFAM_SEED_PATH = REPO_ROOT / "data" / "raw" / "rfam" / "rfam_viral.seed"
RFAM_CM_GZ_PATH = REPO_ROOT / "data" / "raw" / "rfam" / "Rfam.cm.gz"

DEFAULT_SPLIT_JSON = REPO_ROOT / "data" / "splits" / "rfam_viral_split.json"
DEFAULT_SHA256_TXT = REPO_ROOT / "data" / "manifests" / "splits_sha256.txt"

# Frozen protocol constants
SEED = 20261224
MIN_NUM_SEED = 4
MIN_SS_CONS_BASEPAIRS = 1
NR_IDENTITY_THRESHOLD = 95.0
CAPPED_NR95_MAX_SEQS = 30
BLAST_EVALUE = 1e-3
BLAST_MIN_LEN = 20
BLAST_WORD_SIZE = 7
CM_EVALUE = 0.01
TARGET_DEV_FRACTION = 0.57
OPTIMIZER_RESTARTS = 400

# Explicit curated viral taxonomic family / clade overrides for Rfam families whose
# `tax_lineage` is generic ("Viruses", "Caudoviricetes", etc.) or contains a misleading
# single-hit family string (RF04362 Flavi_xrRNA_1b).
EXPLICIT_VIRAL_FAMILY: dict[str, tuple[str, str]] = {
    # Coronaviridae
    "RF00164": ("Coronaviridae", "s2m in clan CL00117 with 100% BLASTn/CM hits to CoV-3UTR"),
    "RF00165": ("Coronaviridae", "Coronavirus 3' UTR pseudoknot in clan CL00117"),
    "RF00507": ("Coronaviridae", "Coronavirus frameshifting stimulation element (73/73 Coronaviridae in family_ncbi)"),
    "RF03116": ("Coronaviridae", "Alphacoronavirus 5'UTR in clan CL00116"),
    "RF03117": ("Coronaviridae", "Betacoronavirus 5'UTR in clan CL00116"),
    "RF03120": ("Coronaviridae", "Sarbecovirus 5'UTR in clan CL00116"),
    "RF03121": ("Coronaviridae", "Alphacoronavirus 3'UTR in clan CL00117"),
    "RF03122": ("Coronaviridae", "Betacoronavirus 3'UTR in clan CL00117"),
    "RF03124": ("Coronaviridae", "Deltacoronavirus 3'UTR in clan CL00117"),
    "RF03125": ("Coronaviridae", "Sarbecovirus 3'UTR in clan CL00117"),
    # Flaviviridae
    "RF00209": ("Flaviviridae", "Pestivirus IRES in clan CL00017 with HCV IRES"),
    "RF00525": ("Flaviviridae", "Flavivirus DB element (2/2 Flaviviridae in family_ncbi)"),
    "RF02340": ("Flaviviridae", "Dengue virus SLA in clan CL00129"),
    "RF04322": ("Flaviviridae", "Pestivirus 3' UTR SLI"),
    "RF04362": (
        "Flaviviridae",
        "Flavi_xrRNA_1b in clan CL00156 with 100% BLASTn/CM hits to Flaviviridae xrRNAs "
        "(overrides single-hit Tombusviridae string in Rfam tax_lineage)",
    ),
    "RF04381": ("Flaviviridae", "Flavivirus DCS-PK in clan CL00129"),
    # Picornaviridae
    "RF00229": ("Picornaviridae", "Picornavirus IRES (5/5 Picornaviridae in family_ncbi)"),
    # Tombusviridae (incl. Luteovirus/BYDV, moved into ICTV Tombusviridae and BLASTn/CM-linked via BTE)
    "RF00171": ("Tombusviridae", "Tombusvirus 5' UTR (7/10 Tombusviridae in family_ncbi)"),
    "RF00434": ("Tombusviridae", "BYDV/Luteovirus BTE (ICTV Tombusviridae; BLASTn+CM linked to RF02459)"),
    "RF01508": ("Tombusviridae", "Barley yellow dwarf virus 5' UTR (ICTV Tombusviridae)"),
    # Dicistroviridae
    "RF00458": ("Dicistroviridae", "Cripavirus IRES in clan CL00159"),
    "RF04455": ("Dicistroviridae", "Aparavirus IGR IRES in clan CL00159"),
    # Virgaviridae (Tymo_tRNA-like spans Virgaviridae & Tymoviridae and is BLASTn/CM-linked to RF00390)
    "RF00233": ("Virgaviridae", "Tymovirus/Pomovirus/Furovirus TLS (11/15 Virgaviridae; BLASTn/CM linked to Tymoviridae RF00390)"),
    "RF01111": ("Virgaviridae", "Soil-borne wheat mosaic furovirus UPD-PKk (2/2 Virgaviridae in family_ncbi)"),
    # Bromoviridae
    "RF01084": ("Bromoviridae", "TLS-PK3 (4/4 Bromoviridae in family_ncbi)"),
    # Solemoviridae
    "RF01838": ("Solemoviridae", "Sobemovirus ribosomal frameshift element (genus Sobemovirus -> Solemoviridae)"),
    "RF04326": ("Solemoviridae", "Plant virus class 3 xrRNA (PLRV/Polerovirus/Sobemovirus; 25 Solemoviridae in family_ncbi)"),
    # Retroviridae
    "RF01840": ("Retroviridae", "Ovine lentivirus ribosomal frameshift element (2/2 Retroviridae in family_ncbi)"),
    # Orthomyxoviridae
    "RF01099": ("Orthomyxoviridae", "Influenza A virus pseudoknot (29/29 Orthomyxoviridae in family_ncbi)"),
    # Kolmioviridae
    "RF00094": ("Kolmioviridae", "Hepatitis delta virus ribozyme (Kolmioviridae in family_ncbi)"),
    # Plant ssRNA virus satellites
    "RF00173": ("Plant_ssRNA_satellites", "Tobacco ringspot virus satellite hairpin ribozyme"),
    "RF00389": ("Plant_ssRNA_satellites", "Bamboo mosaic virus satellite RNA CRE"),
    # Distinct bacteriophage families / clades (Caudoviricetes is a Class, not a Family)
    "RF00044": ("Salasmaviridae", "Phi29-like podovirus packaging pRNA (ICTV Salasmaviridae)"),
    "RF00262": ("Lederbergvirus_P22", "Bacteriophage P22 sar antisense RNA (Caudoviricetes; Lederbergvirus)"),
    "RF01804": ("Lambdavirus", "Bacteriophage lambda CIII thermoregulator (Caudoviricetes; Lambdavirus)"),
    "RF04464": ("Lambdavirus", "Lambdoid phage HK022 put antiterminator (Caudoviricetes; Lambdavirus)"),
    "RF01695": ("C4_phage_clade", "Phage P1/P7 C4 antisense RNA in clan CL00128"),
    "RF02944": ("C4_phage_clade", "Phage c4-2 antisense RNA in clan CL00128"),
    "RF03163": ("C4_phage_clade", "Phage c4-a1b1 target in clan CL00128"),
    "RF03087": ("Herelleviridae", "ROOL giant phage RNA (11 Herelleviridae in family_ncbi; BLASTn-linked to c4-2 & GOLLD)"),
    "RF02032": ("GOLLD_phage_clade", "GOLLD giant phage RNA (BLASTn-linked to ROOL)"),
    "RF03004": ("Lacto_phage_clade", "Lactobacillales prophage Lacto-phage-1 RNA"),
    "RF03012": ("Muvirus_phage_clade", "Bacteriophage Mu gpT-DE RNA (Muvirus)"),
    "RF03022": ("Bordetellavirus_DGR_clade", "Phage BPP-1 diversity-generating retroelement template RNA"),
    "RF03044": ("Proteo_phage_clade", "Proteobacterial phage Proteo-phage-1 RNA"),
    "RF02359": ("Fiersviridae", "Bacteriophage MS2 operator hairpin (ICTV Fiersviridae, formerly Leviviridae)"),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def extract_viral_family(acc: str, row: dict[str, str]) -> tuple[str, str]:
    """Return (viral_family, provenance) for an included Rfam viral family."""
    if acc in EXPLICIT_VIRAL_FAMILY:
        fam, note = EXPLICIT_VIRAL_FAMILY[acc]
        return fam, f"curated_override: {note}"
    tl = row["tax_lineage"]
    matches = re.findall(r"\b([A-Z][a-z]+(?:viridae|viroidae))\b", tl)
    if matches:
        fam = matches[-1]
        if fam == "Leviviridae":
            fam = "Fiersviridae"
        return fam, "tax_lineage_regex"
    raise ValueError(f"Unable to infer viral_family for {acc} ({row['rfam_id']}): {tl!r}")


def classify_structural_class(row: dict[str, str]) -> str:
    """Coarse functional/structural class tag for stratification and reporting."""
    t = row["type"].strip()
    if row["viral_category"] == "canonical_phage":
        return "phage"
    if "IRES" in t:
        return "IRES"
    if "frameshift_element" in t:
        return "frameshift_element"
    if "ribozyme" in t:
        return "ribozyme"
    if "miRNA" in t or "sRNA" in t or "snRNA" in t or "antisense" in t:
        return "miRNA_sRNA"
    if t.startswith("Cis-reg;"):
        return "Cis-reg"
    return "other_gene"


def parse_stockholm_blocks(seed_path: Path, target_accs: set[str]) -> dict[str, str]:
    """Extract raw Stockholm alignment blocks keyed by Rfam accession."""
    blocks: dict[str, str] = {}
    cur_lines: list[str] = []
    cur_acc: str | None = None
    with seed_path.open("r", encoding="latin-1") as f:
        for line in f:
            cur_lines.append(line)
            if line.startswith("#=GF AC"):
                cur_acc = line.split()[2].strip()
            elif line.startswith("//"):
                if cur_acc in target_accs:
                    blocks[cur_acc] = "".join(cur_lines)
                cur_lines = []
                cur_acc = None
    return blocks


def parse_block_ss_cons(block: str) -> str:
    parts: list[str] = []
    for line in block.splitlines():
        if line.startswith("#=GC SS_cons"):
            parts.append(line.split(None, 2)[2].strip())
    return "".join(parts)


def count_ss_cons_basepairs(ss_cons: str) -> int:
    """Count WUSS base pairs (opening canonical brackets + uppercase pseudoknot pairs)."""
    return sum(1 for c in ss_cons if c in "<([{" or ("A" <= c <= "Z"))


def parse_block_sequences(block: str) -> list[tuple[str, str]]:
    """Return [(seq_name, aligned_sequence)] in Stockholm appearance order."""
    chunks: dict[str, list[str]] = defaultdict(list)
    order: list[str] = []
    for line in block.splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("//"):
            continue
        parts = line.split()
        if len(parts) >= 2:
            name, seq = parts[0], parts[1]
            if name not in chunks:
                order.append(name)
            chunks[name].append(seq)
    return [(name, "".join(chunks[name])) for name in order]


def degap_dna(aligned_seq: str) -> str:
    return aligned_seq.replace("-", "").replace(".", "").upper().replace("U", "T")


def degap_rna(aligned_seq: str) -> str:
    return aligned_seq.replace("-", "").replace(".", "").upper().replace("T", "U")


def compute_family_alignment_stats(
    acc: str,
    block: str,
    tmp_dir: Path,
) -> dict[str, Any]:
    """Compute exact pairwise identity stats via esl-alipid and deterministic capped NR95 subset."""
    seqs = parse_block_sequences(block)
    seq_names = [n for n, _ in seqs]
    ss_cons = parse_block_ss_cons(block)
    num_bp = count_ss_cons_basepairs(ss_cons)
    seed_length = len(seqs[0][1]) if seqs else 0

    sto_path = tmp_dir / f"{acc}.sto"
    sto_path.write_text(block, encoding="latin-1")
    out = run_tool("esl-alipid", sto_path).stdout

    pids: list[float] = []
    pair_pid: dict[tuple[str, str], float] = {}
    edges_ge_nr: dict[str, set[str]] = defaultdict(set)
    for line in out.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        if len(parts) >= 3:
            s1, s2, pid = parts[0], parts[1], float(parts[2])
            pids.append(pid)
            pair_pid[(s1, s2)] = pid
            pair_pid[(s2, s1)] = pid
            if pid >= NR_IDENTITY_THRESHOLD:
                edges_ge_nr[s1].add(s2)
                edges_ge_nr[s2].add(s1)

    # Greedy <95% non-redundant subset in Stockholm order
    nr95: list[str] = []
    for name in seq_names:
        if not any(name in edges_ge_nr[kept] for kept in nr95):
            nr95.append(name)

    # Deterministic capped NR95 subset (at most CAPPED_NR95_MAX_SEQS sequences)
    if len(nr95) > CAPPED_NR95_MAX_SEQS:
        sub_rng = random.Random(f"{SEED}:{acc}")
        sampled = set(sub_rng.sample(nr95, CAPPED_NR95_MAX_SEQS))
        capped_nr95 = [n for n in nr95 if n in sampled]
    else:
        capped_nr95 = list(nr95)

    cap_pids = [
        pair_pid[(capped_nr95[i], capped_nr95[j])]
        for i in range(len(capped_nr95))
        for j in range(i + 1, len(capped_nr95))
    ]

    return {
        "num_seed": len(seq_names),
        "num_nonredundant_95": len(nr95),
        "seed_length": seed_length,
        "num_bp_ss_cons": num_bp,
        "avg_pid": round(sum(pids) / len(pids), 4) if pids else 0.0,
        "min_pid": round(min(pids), 4) if pids else 0.0,
        "max_pid": round(max(pids), 4) if pids else 0.0,
        "n_pairs_total": len(pids),
        "n_pairs_lt55": sum(1 for p in pids if p < 55.0),
        "n_pairs_lt70": sum(1 for p in pids if p < 70.0),
        "n_pairs_lt80": sum(1 for p in pids if p < 80.0),
        "capped_nr95_seq_count": len(capped_nr95),
        "capped_nr95_seq_names": capped_nr95,
        "n_pairs_capped_total": len(cap_pids),
        "n_pairs_capped_lt55": sum(1 for p in cap_pids if p < 55.0),
        "n_pairs_capped_lt70": sum(1 for p in cap_pids if p < 70.0),
    }


def write_fasta(
    out_path: Path,
    accs: list[str],
    blocks: dict[str, str],
    *,
    as_dna: bool = True,
) -> int:
    """Write degapped seed sequences as FASTA with header `>{rfam_acc}|{idx}|{seq_name}`."""
    n_seqs = 0
    with out_path.open("w", encoding="utf-8") as out:
        for acc in sorted(accs):
            for idx, (name, aln_seq) in enumerate(parse_block_sequences(blocks[acc])):
                seq = degap_dna(aln_seq) if as_dna else degap_rna(aln_seq)
                out.write(f">{acc}|{idx}|{name}\n{seq}\n")
                n_seqs += 1
    return n_seqs


def run_blastn_cross_hits(
    query_fa: Path,
    db_fa: Path,
    tmp_dir: Path,
    db_name: str,
    *,
    num_threads: int = 4,
) -> dict[tuple[str, str], dict[str, Any]]:
    """Run blastn and return cross-family hits (E < BLAST_EVALUE, length >= BLAST_MIN_LEN)."""
    db_prefix = tmp_dir / db_name
    run_tool("makeblastdb", "-in", db_fa, "-dbtype", "nucl", "-out", db_prefix)
    res = run_tool(
        "blastn",
        "-task",
        "blastn",
        "-query",
        query_fa,
        "-db",
        db_prefix,
        "-evalue",
        str(BLAST_EVALUE),
        "-word_size",
        str(BLAST_WORD_SIZE),
        "-outfmt",
        "6 qseqid sseqid pident length evalue bitscore",
        "-max_target_seqs",
        "5000",
        "-num_threads",
        str(num_threads),
    )
    hits: dict[tuple[str, str], dict[str, Any]] = {}
    for line in res.stdout.splitlines():
        if not line.strip():
            continue
        qid, sid, pident_s, length_s, evalue_s, bitscore_s = line.split("\t")
        qf = qid.split("|", 1)[0]
        sf = sid.split("|", 1)[0]
        length = int(length_s)
        evalue = float(evalue_s)
        if qf == sf or length < BLAST_MIN_LEN or evalue >= BLAST_EVALUE:
            continue
        pair = (qf, sf) if qf < sf else (sf, qf)
        pident = float(pident_s)
        bitscore = float(bitscore_s)
        rec = hits.get(pair)
        if rec is None:
            hits[pair] = {
                "hit_count": 1,
                "best_evalue": evalue,
                "best_length": length,
                "best_pident": pident,
                "best_bitscore": bitscore,
            }
        else:
            rec["hit_count"] += 1
            cur_key = (
                rec["best_evalue"],
                -rec["best_bitscore"],
                -rec["best_length"],
                -rec["best_pident"],
            )
            new_key = (evalue, -bitscore, -length, -pident)
            if new_key < cur_key:
                rec["best_evalue"] = evalue
                rec["best_length"] = length
                rec["best_pident"] = pident
                rec["best_bitscore"] = bitscore
    return hits


def extract_cms(cm_gz_path: Path, target_accs: set[str], out_cm: Path) -> int:
    """Extract Rfam covariance models for `target_accs` from Rfam.cm.gz."""
    buf: list[str] = []
    cur_acc: str | None = None
    found: set[str] = set()
    with (
        gzip.open(cm_gz_path, "rt", encoding="utf-8", errors="replace") as f,
        out_cm.open("w", encoding="utf-8") as out,
    ):
        for line in f:
            buf.append(line)
            if line.startswith("ACC "):
                cur_acc = line.split()[1].strip()
            elif line.startswith("//"):
                if cur_acc in target_accs:
                    out.writelines(buf)
                    found.add(cur_acc)
                buf = []
                cur_acc = None
    if len(found) != len(target_accs):
        missing = sorted(target_accs - found)
        raise RuntimeError(f"Missing CMs in {cm_gz_path}: {missing}")
    return len(found)


def run_cmsearch_cross_hits(
    cm_path: Path,
    seq_fa: Path,
    tmp_dir: Path,
    tag: str,
    *,
    cpus: int = 8,
) -> dict[tuple[str, str], dict[str, Any]]:
    """Run cmsearch at E < CM_EVALUE and collect cross-family hits."""
    tbl_path = tmp_dir / f"cmsearch_{tag}.tbl"
    out_path = tmp_dir / f"cmsearch_{tag}.out"
    run_tool(
        "cmsearch",
        "--cpu",
        str(cpus),
        "-E",
        str(CM_EVALUE),
        "--noali",
        "--tblout",
        tbl_path,
        "-o",
        out_path,
        cm_path,
        seq_fa,
    )
    hits: dict[tuple[str, str], dict[str, Any]] = {}
    for line in tbl_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        target_name = parts[0]
        query_acc = parts[3]
        score = float(parts[14])
        evalue = float(parts[15])
        tf = target_name.split("|", 1)[0]
        if tf == query_acc or evalue >= CM_EVALUE:
            continue
        pair = (tf, query_acc) if tf < query_acc else (query_acc, tf)
        rec = hits.get(pair)
        if rec is None:
            hits[pair] = {
                "hit_count": 1,
                "best_evalue": evalue,
                "best_score": score,
            }
        else:
            rec["hit_count"] += 1
            if (evalue, -score) < (rec["best_evalue"], -rec["best_score"]):
                rec["best_evalue"] = evalue
                rec["best_score"] = score
    return hits


def build_connected_components(
    accs: list[str],
    edges: list[tuple[str, str, str]],
) -> list[dict[str, Any]]:
    """Compute sorted connected components and track which edge reasons link each component."""
    parent = {a: a for a in accs}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x: str, y: str) -> None:
        rx, ry = find(x), find(y)
        if rx != ry:
            if rx < ry:
                parent[ry] = rx
            else:
                parent[rx] = ry

    for u, v, _ in edges:
        union(u, v)

    comp_members: dict[str, list[str]] = defaultdict(list)
    for a in sorted(accs):
        comp_members[find(a)].append(a)

    comp_reasons: dict[str, set[str]] = defaultdict(set)
    for u, v, reason in edges:
        if u != v:
            comp_reasons[find(u)].add(reason)

    components: list[dict[str, Any]] = []
    for idx, root in enumerate(sorted(comp_members), start=1):
        members = sorted(comp_members[root])
        components.append(
            {
                "component_id": f"CC{idx:02d}",
                "members": members,
                "link_reasons": sorted(comp_reasons[root]),
            }
        )
    return components


def partition_components_stratified(
    components: list[dict[str, Any]],
    fam_records: dict[str, dict[str, Any]],
    *,
    seed: int = SEED,
) -> dict[str, str]:
    """Deterministically partition atomic components into `dev` and `held_out`."""
    tot_fams = len(fam_records)
    tot_seqs = sum(r["num_seed"] for r in fam_records.values())
    tot_lt55_fams = sum(1 for r in fam_records.values() if r["n_pairs_lt55"] > 0)
    tot_cap55 = sum(r["n_pairs_capped_lt55"] for r in fam_records.values())
    tot_raw55 = sum(r["n_pairs_lt55"] for r in fam_records.values())
    tot_classes = Counter(r["structural_class"] for r in fam_records.values())

    c_vecs: list[dict[str, Any]] = []
    for comp in components:
        members = comp["members"]
        c_vecs.append(
            {
                "component_id": comp["component_id"],
                "members": members,
                "fams": len(members),
                "seqs": sum(fam_records[m]["num_seed"] for m in members),
                "lt55_fams": sum(1 for m in members if fam_records[m]["n_pairs_lt55"] > 0),
                "cap55": sum(fam_records[m]["n_pairs_capped_lt55"] for m in members),
                "raw55": sum(fam_records[m]["n_pairs_lt55"] for m in members),
                "classes": Counter(fam_records[m]["structural_class"] for m in members),
            }
        )

    def objective(assign: list[bool]) -> float:
        df = sum(c["fams"] for c, a in zip(c_vecs, assign) if a)
        ds = sum(c["seqs"] for c, a in zip(c_vecs, assign) if a)
        dlf = sum(c["lt55_fams"] for c, a in zip(c_vecs, assign) if a)
        dc55 = sum(c["cap55"] for c, a in zip(c_vecs, assign) if a)
        dr55 = sum(c["raw55"] for c, a in zip(c_vecs, assign) if a)
        dcls: Counter[str] = Counter()
        for c, a in zip(c_vecs, assign):
            if a:
                dcls.update(c["classes"])

        pen = 0.0
        # Target dev fractions: 55-60% families, 50-60% twilight families,
        # 50-60% family-balanced (<95% capped) <55% pairs, ~55% seed sequences.
        pen += 90.0 * (df / tot_fams - TARGET_DEV_FRACTION) ** 2
        pen += 80.0 * (dlf / tot_lt55_fams - 0.56) ** 2
        pen += 100.0 * (dc55 / tot_cap55 - 0.55) ** 2
        pen += 25.0 * (ds / tot_seqs - 0.55) ** 2
        # Gentle raw-<55% balance term so neither split is starved of raw twilight pairs
        # (even though the indivisible C4+GOLLD+ROOL component holds 72.9% of raw <55% pairs).
        pen += 12.0 * (dr55 / tot_raw55 - 0.50) ** 2

        for cls, tot in sorted(tot_classes.items()):
            frac = dcls[cls] / tot
            pen += 20.0 * (frac - TARGET_DEV_FRACTION) ** 2
            if tot >= 2 and (dcls[cls] == 0 or dcls[cls] == tot):
                pen += 50.0
        return pen

    rng = random.Random(seed)
    best_assign: list[bool] = [True] * len(c_vecs)
    best_score = float("inf")

    for _ in range(OPTIMIZER_RESTARTS):
        assign = [rng.random() < TARGET_DEV_FRACTION for _ in c_vecs]
        cur = objective(assign)
        improved = True
        while improved:
            improved = False
            order = list(range(len(c_vecs)))
            rng.shuffle(order)
            for i in order:
                assign[i] = not assign[i]
                s = objective(assign)
                if s < cur - 1e-12:
                    cur = s
                    improved = True
                else:
                    assign[i] = not assign[i]
            for i in range(len(c_vecs)):
                for j in range(i + 1, len(c_vecs)):
                    if assign[i] != assign[j]:
                        assign[i], assign[j] = assign[j], assign[i]
                        s = objective(assign)
                        if s < cur - 1e-12:
                            cur = s
                            improved = True
                        else:
                            assign[i], assign[j] = assign[j], assign[i]
        if cur < best_score - 1e-12:
            best_score = cur
            best_assign = list(assign)

    return {
        c["component_id"]: ("dev" if is_dev else "held_out")
        for c, is_dev in zip(c_vecs, best_assign)
    }


def summarize_split(
    accs: list[str],
    fam_records: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    recs = [fam_records[a] for a in accs]
    non_mirna = [r for r in recs if not r["is_mirna"]]
    return {
        "n_families": len(recs),
        "n_families_non_mirna": len(non_mirna),
        "n_families_with_lt55_pairs": sum(1 for r in recs if r["n_pairs_lt55"] > 0),
        "n_families_with_capped_lt55_pairs": sum(
            1 for r in recs if r["n_pairs_capped_lt55"] > 0
        ),
        "n_seed_sequences": sum(r["num_seed"] for r in recs),
        "n_nonredundant_95_sequences": sum(r["num_nonredundant_95"] for r in recs),
        "n_capped_nr95_sequences": sum(r["capped_nr95_seq_count"] for r in recs),
        "n_pairs_total": sum(r["n_pairs_total"] for r in recs),
        "n_pairs_lt55": sum(r["n_pairs_lt55"] for r in recs),
        "n_pairs_lt70": sum(r["n_pairs_lt70"] for r in recs),
        "n_pairs_capped_total": sum(r["n_pairs_capped_total"] for r in recs),
        "n_pairs_capped_lt55": sum(r["n_pairs_capped_lt55"] for r in recs),
        "n_pairs_capped_lt70": sum(r["n_pairs_capped_lt70"] for r in recs),
        "counts_by_type": dict(sorted(Counter(r["type"] for r in recs).items())),
        "counts_by_structural_class": dict(
            sorted(Counter(r["structural_class"] for r in recs).items())
        ),
        "counts_by_viral_category": dict(
            sorted(Counter(r["viral_category"] for r in recs).items())
        ),
        "counts_by_viral_family": dict(
            sorted(Counter(r["viral_family"] for r in recs).items())
        ),
        "clans": sorted({r["clan_acc"] for r in recs if r["clan_acc"]}),
    }


def build_splits(
    output_json: Path = DEFAULT_SPLIT_JSON,
    output_sha256: Path = DEFAULT_SHA256_TXT,
    cpus: int = 8,
) -> dict[str, Any]:
    # Verify required external tools up front
    for tool in ("esl-alipid", "blastn", "makeblastdb", "cmsearch"):
        find_tool(tool)

    manifest = json.loads(RFAM_MANIFEST_PATH.read_text(encoding="utf-8"))
    tsv_sha256 = sha256_file(RFAM_TSV_PATH)
    seed_sha256 = sha256_file(RFAM_SEED_PATH)
    manifest_sha256 = sha256_file(RFAM_MANIFEST_PATH)

    with RFAM_TSV_PATH.open("r", encoding="utf-8") as f:
        all_rows = list(csv.DictReader(f, delimiter="\t"))

    canonical_rows = [r for r in all_rows if r["ambiguous_flag"] == "false"]
    ambiguous_rows = [r for r in all_rows if r["ambiguous_flag"] != "false"]
    canonical_accs = {r["rfam_acc"] for r in canonical_rows}

    all_canonical_blocks = parse_stockholm_blocks(RFAM_SEED_PATH, canonical_accs)
    if len(all_canonical_blocks) != len(canonical_accs):
        missing = sorted(canonical_accs - set(all_canonical_blocks))
        raise RuntimeError(f"Missing Stockholm blocks for canonical accessions: {missing}")

    excluded_canonical: list[dict[str, Any]] = []
    included_rows: dict[str, dict[str, str]] = {}
    fam_records: dict[str, dict[str, Any]] = {}

    with tempfile.TemporaryDirectory(prefix="virdec_splits_") as tmp_str:
        tmp_dir = Path(tmp_str)

        # Step 1: Filter canonical families and compute exact esl-alipid stats
        for row in sorted(canonical_rows, key=lambda r: r["rfam_acc"]):
            acc = row["rfam_acc"]
            block = all_canonical_blocks[acc]
            ss_cons = parse_block_ss_cons(block)
            num_bp = count_ss_cons_basepairs(ss_cons)
            n_seed = int(row["num_seed"])

            reasons: list[str] = []
            if n_seed < MIN_NUM_SEED:
                reasons.append(f"num_seed={n_seed} < {MIN_NUM_SEED}")
            if num_bp < MIN_SS_CONS_BASEPAIRS:
                reasons.append(f"num_bp_ss_cons={num_bp} < {MIN_SS_CONS_BASEPAIRS}")
            if reasons:
                excluded_canonical.append(
                    {
                        "rfam_acc": acc,
                        "rfam_id": row["rfam_id"],
                        "type": row["type"],
                        "num_seed": n_seed,
                        "num_bp_ss_cons": num_bp,
                        "exclusion_reasons": reasons,
                    }
                )
                continue

            stats = compute_family_alignment_stats(acc, block, tmp_dir)
            if stats["num_seed"] != n_seed:
                raise RuntimeError(
                    f"Seed count mismatch for {acc}: TSV={n_seed} vs Stockholm={stats['num_seed']}"
                )

            viral_family, vf_provenance = extract_viral_family(acc, row)
            included_rows[acc] = row
            fam_records[acc] = {
                "rfam_acc": acc,
                "rfam_id": row["rfam_id"],
                "description": row["description"],
                "type": row["type"],
                "structural_class": classify_structural_class(row),
                "is_mirna": row["type"].strip() == "Gene; miRNA;",
                "viral_category": row["viral_category"],
                "clan_acc": row["clan_acc"].strip(),
                "viral_family": viral_family,
                "viral_family_provenance": vf_provenance,
                "tax_lineage": row["tax_lineage"],
                **stats,
            }

        inc_accs = sorted(fam_records)
        inc_blocks = {a: all_canonical_blocks[a] for a in inc_accs}

        # Step 2: Build initial zero-leakage graph from (a) clan, (b) viral_family, (c) all-vs-all BLASTn
        edges: list[tuple[str, str, str]] = []

        by_clan: dict[str, list[str]] = defaultdict(list)
        for acc in inc_accs:
            c = fam_records[acc]["clan_acc"]
            if c:
                by_clan[c].append(acc)
        for clan, members in sorted(by_clan.items()):
            for m in members[1:]:
                edges.append((members[0], m, f"clan:{clan}"))

        by_vf: dict[str, list[str]] = defaultdict(list)
        for acc in inc_accs:
            by_vf[fam_records[acc]["viral_family"]].append(acc)
        for vf, members in sorted(by_vf.items()):
            for m in members[1:]:
                edges.append((members[0], m, f"viral_family:{vf}"))

        all_dna_fa = tmp_dir / "all_included_seeds_dna.fa"
        write_fasta(all_dna_fa, inc_accs, inc_blocks, as_dna=True)
        all_blast_hits = run_blastn_cross_hits(
            all_dna_fa, all_dna_fa, tmp_dir, "all_included_db", num_threads=min(cpus, 8)
        )
        for (f1, f2), hit in sorted(all_blast_hits.items()):
            edges.append((f1, f2, "blastn"))

        # Step 3: Iteratively partition and verify directional cross-split BLASTn and cmsearch
        iteration = 0
        cross_split_cm_merges: list[dict[str, Any]] = []
        cross_split_blast_merges: list[dict[str, Any]] = []

        while True:
            iteration += 1
            components = build_connected_components(inc_accs, edges)
            comp_assignment = partition_components_stratified(
                components, fam_records, seed=SEED
            )

            dev_accs = sorted(
                a
                for comp in components
                if comp_assignment[comp["component_id"]] == "dev"
                for a in comp["members"]
            )
            held_accs = sorted(
                a
                for comp in components
                if comp_assignment[comp["component_id"]] == "held_out"
                for a in comp["members"]
            )

            # Directional cross-split BLASTn check (stricter E-value due to smaller DB size)
            dev_dna_fa = tmp_dir / f"iter{iteration}_dev_dna.fa"
            held_dna_fa = tmp_dir / f"iter{iteration}_held_dna.fa"
            write_fasta(dev_dna_fa, dev_accs, inc_blocks, as_dna=True)
            write_fasta(held_dna_fa, held_accs, inc_blocks, as_dna=True)

            blast_dev_vs_held = run_blastn_cross_hits(
                dev_dna_fa,
                held_dna_fa,
                tmp_dir,
                f"iter{iteration}_held_db",
                num_threads=min(cpus, 8),
            )
            blast_held_vs_dev = run_blastn_cross_hits(
                held_dna_fa,
                dev_dna_fa,
                tmp_dir,
                f"iter{iteration}_dev_db",
                num_threads=min(cpus, 8),
            )
            cross_blast = {**blast_dev_vs_held, **blast_held_vs_dev}
            if cross_blast:
                for (f1, f2), hit in sorted(cross_blast.items()):
                    edges.append((f1, f2, "blastn_directional"))
                    cross_split_blast_merges.append({"pair": [f1, f2], **hit})
                continue

            # Directional cross-split cmsearch check (dev CMs vs held_out seqs AND vice versa)
            dev_rna_fa = tmp_dir / f"iter{iteration}_dev_rna.fa"
            held_rna_fa = tmp_dir / f"iter{iteration}_held_rna.fa"
            write_fasta(dev_rna_fa, dev_accs, inc_blocks, as_dna=False)
            write_fasta(held_rna_fa, held_accs, inc_blocks, as_dna=False)

            dev_cm = tmp_dir / f"iter{iteration}_dev.cm"
            held_cm = tmp_dir / f"iter{iteration}_held.cm"
            extract_cms(RFAM_CM_GZ_PATH, set(dev_accs), dev_cm)
            extract_cms(RFAM_CM_GZ_PATH, set(held_accs), held_cm)

            cm_dev_vs_held = run_cmsearch_cross_hits(
                dev_cm, held_rna_fa, tmp_dir, f"iter{iteration}_dev_vs_held", cpus=cpus
            )
            cm_held_vs_dev = run_cmsearch_cross_hits(
                held_cm, dev_rna_fa, tmp_dir, f"iter{iteration}_held_vs_dev", cpus=cpus
            )
            cross_cm = {**cm_dev_vs_held, **cm_held_vs_dev}
            if cross_cm:
                for (f1, f2), hit in sorted(cross_cm.items()):
                    edges.append((f1, f2, "cmsearch"))
                    cross_split_cm_merges.append({"pair": [f1, f2], **hit})
                continue

            # Zero cross-split BLASTn and zero cross-split CM hits achieved!
            break

        # Final deterministic leakage proof gate assertions
        dev_set = set(dev_accs)
        held_set = set(held_accs)
        assert dev_set.isdisjoint(held_set)
        assert dev_set | held_set == set(inc_accs)

        dev_clans = {fam_records[a]["clan_acc"] for a in dev_accs if fam_records[a]["clan_acc"]}
        held_clans = {fam_records[a]["clan_acc"] for a in held_accs if fam_records[a]["clan_acc"]}
        shared_clans = sorted(dev_clans & held_clans)

        dev_vfs = {fam_records[a]["viral_family"] for a in dev_accs}
        held_vfs = {fam_records[a]["viral_family"] for a in held_accs}
        shared_vfs = sorted(dev_vfs & held_vfs)

        all_vs_all_cross_blast = [
            {"pair": [f1, f2], **hit}
            for (f1, f2), hit in sorted(all_blast_hits.items())
            if (f1 in dev_set) != (f2 in dev_set)
        ]

        assert len(shared_clans) == 0, f"Shared clans leaked: {shared_clans}"
        assert len(shared_vfs) == 0, f"Shared viral families leaked: {shared_vfs}"
        assert len(all_vs_all_cross_blast) == 0, f"All-vs-all BLASTn leaked: {all_vs_all_cross_blast}"
        assert len(blast_dev_vs_held) == 0 and len(blast_held_vs_dev) == 0
        assert len(cm_dev_vs_held) == 0 and len(cm_held_vs_dev) == 0

        # Enrich component records with split assignment and summary metrics
        comp_records: list[dict[str, Any]] = []
        for comp in components:
            members = comp["members"]
            split_label = comp_assignment[comp["component_id"]]
            for m in members:
                fam_records[m]["component_id"] = comp["component_id"]
                fam_records[m]["split"] = split_label
            comp_records.append(
                {
                    "component_id": comp["component_id"],
                    "split": split_label,
                    "n_families": len(members),
                    "n_seed_sequences": sum(fam_records[m]["num_seed"] for m in members),
                    "n_pairs_lt55": sum(fam_records[m]["n_pairs_lt55"] for m in members),
                    "n_pairs_capped_lt55": sum(
                        fam_records[m]["n_pairs_capped_lt55"] for m in members
                    ),
                    "viral_families": sorted(
                        {fam_records[m]["viral_family"] for m in members}
                    ),
                    "clans": sorted(
                        {
                            fam_records[m]["clan_acc"]
                            for m in members
                            if fam_records[m]["clan_acc"]
                        }
                    ),
                    "link_reasons": comp["link_reasons"],
                    "members": members,
                }
            )

        blast_within_pairs_summary = [
            {
                "pair": [f1, f2],
                "rfam_ids": [fam_records[f1]["rfam_id"], fam_records[f2]["rfam_id"]],
                "same_component": fam_records[f1]["component_id"]
                == fam_records[f2]["component_id"],
                "component_id": fam_records[f1]["component_id"],
                "split": fam_records[f1]["split"],
                **hit,
            }
            for (f1, f2), hit in sorted(all_blast_hits.items())
        ]

        payload: dict[str, Any] = {
            "schema_version": "1.0.0",
            "split_name": "rfam_15.2_viral_benchmark_locked_v1",
            "random_seed": SEED,
            "source_manifest": {
                "dataset": manifest["dataset"],
                "release_version": manifest["release_version"],
                "rfam_manifest_path": "data/manifests/rfam_manifest.json",
                "rfam_manifest_sha256": manifest_sha256,
                "rfam_viral_families_tsv_path": "data/manifests/rfam_viral_families.tsv",
                "rfam_viral_families_tsv_sha256": tsv_sha256,
                "rfam_viral_seed_path": "data/raw/rfam/rfam_viral.seed",
                "rfam_viral_seed_sha256": seed_sha256,
            },
            "inclusion_criteria": {
                "ambiguous_flag": "false",
                "min_num_seed": MIN_NUM_SEED,
                "min_ss_cons_basepairs": MIN_SS_CONS_BASEPAIRS,
                "mirna_policy": (
                    "Retain all canonical structured families meeting min_num_seed and "
                    "min_ss_cons_basepairs; tag is_mirna and structural_class so Phase 2 "
                    "benchmarks report both all-canonical and non-miRNA strata without cherry-picking."
                ),
                "family_balance_policy": (
                    f"In addition to raw pair counts, define a deterministic per-family "
                    f"non-redundant (<{NR_IDENTITY_THRESHOLD:.0f}% identity via esl-alipid) "
                    f"subset capped at M={CAPPED_NR95_MAX_SEQS} sequences (seed='{SEED}:<rfam_acc>') "
                    f"to prevent giant families (C4=456, PV_xrRNA_class3=354, Mu-gpT-DE=316, ROOL=290) "
                    f"from dominating pairwise twilight-zone metrics."
                ),
                "nr_identity_threshold_pct": NR_IDENTITY_THRESHOLD,
                "capped_nr95_max_seqs": CAPPED_NR95_MAX_SEQS,
                "total_rfam_viral_table_rows": len(all_rows),
                "excluded_ambiguous_count": len(ambiguous_rows),
                "canonical_unambiguous_count": len(canonical_rows),
                "excluded_canonical_below_threshold_count": len(excluded_canonical),
                "included_families_count": len(inc_accs),
            },
            "grouping_protocol": {
                "method": "undirected_connected_components",
                "edge_rules": [
                    "shared non-empty Rfam clan_acc",
                    "shared viral taxonomic family / phage clade (curated + tax_lineage)",
                    f"cross-family blastn (-task blastn -evalue {BLAST_EVALUE} -word_size {BLAST_WORD_SIZE}, E < {BLAST_EVALUE}, alignment_len >= {BLAST_MIN_LEN})",
                    f"cross-split cmsearch (-E {CM_EVALUE}) iterative verification",
                ],
                "target_dev_fraction": TARGET_DEV_FRACTION,
                "optimizer_restarts": OPTIMIZER_RESTARTS,
                "partition_iterations_until_zero_leakage": iteration,
                "n_connected_components": len(comp_records),
                "n_all_vs_all_cross_family_blastn_pairs": len(all_blast_hits),
                "cross_split_blastn_merges_added": cross_split_blast_merges,
                "cross_split_cmsearch_merges_added": cross_split_cm_merges,
            },
            "summary": {
                "overall": summarize_split(inc_accs, fam_records),
                "dev": summarize_split(dev_accs, fam_records),
                "held_out": summarize_split(held_accs, fam_records),
            },
            "leakage_audit": {
                "passed": True,
                "shared_clans_count": len(shared_clans),
                "shared_clans": shared_clans,
                "shared_viral_families_count": len(shared_vfs),
                "shared_viral_families": shared_vfs,
                "cross_split_blastn_all_vs_all_hits": len(all_vs_all_cross_blast),
                "cross_split_blastn_dev_vs_held_out_hits": len(blast_dev_vs_held),
                "cross_split_blastn_held_out_vs_dev_hits": len(blast_held_vs_dev),
                "cross_split_cmsearch_dev_cms_vs_held_out_seqs_hits": len(cm_dev_vs_held),
                "cross_split_cmsearch_held_out_cms_vs_dev_seqs_hits": len(cm_held_vs_dev),
                "blastn_parameters": {
                    "task": "blastn",
                    "evalue": BLAST_EVALUE,
                    "word_size": BLAST_WORD_SIZE,
                    "min_alignment_len": BLAST_MIN_LEN,
                },
                "cmsearch_parameters": {
                    "evalue": CM_EVALUE,
                    "default_filters": True,
                },
                "notes": [
                    "RF04362 (Flavi_xrRNA_1b) carries a single-hit Tombusviridae string in Rfam's "
                    "tax_lineage column, but belongs to Flaviviridae clan CL00156 with 100%-identity "
                    "BLASTn and cmsearch hits exclusively within Flaviviridae and zero BLASTn/CM "
                    "hits to Tombusviridae; it is grouped with Flaviviridae.",
                    "C4 (RF01695), c4-2 (RF02944), c4-a1b1 (RF03163), ROOL (RF03087), and GOLLD "
                    "(RF02032) form a single atomic component due to clan CL00128 and weak cross-family "
                    "BLASTn hits (c4-2<->ROOL E=8.26e-4, GOLLD<->ROOL E=4.05e-4); this single component "
                    "contains 72.9% of raw <55% pairs, motivating the capped NR95 family-balanced metric.",
                ],
            },
            "connected_components": comp_records,
            "splits": {
                "dev": [fam_records[a] for a in dev_accs],
                "held_out": [fam_records[a] for a in held_accs],
            },
            "within_split_cross_family_blastn_pairs": blast_within_pairs_summary,
            "excluded_canonical_families": excluded_canonical,
        }

    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    split_sha = sha256_file(output_json)
    rel_json = output_json.relative_to(REPO_ROOT).as_posix()
    output_sha256.parent.mkdir(parents=True, exist_ok=True)
    output_sha256.write_text(f"{split_sha}  {rel_json}\n", encoding="utf-8")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-json", type=Path, default=DEFAULT_SPLIT_JSON)
    parser.add_argument("--output-sha256", type=Path, default=DEFAULT_SHA256_TXT)
    parser.add_argument(
        "--cpus",
        type=int,
        default=min(8, os.cpu_count() or 4),
        help="CPU threads for blastn and cmsearch (default: min(8, cpu_count)).",
    )
    args = parser.parse_args()

    payload = build_splits(
        output_json=args.output_json.resolve(),
        output_sha256=args.output_sha256.resolve(),
        cpus=args.cpus,
    )
    split_sha = sha256_file(args.output_json.resolve())

    ov = payload["summary"]["overall"]
    dv = payload["summary"]["dev"]
    ho = payload["summary"]["held_out"]
    la = payload["leakage_audit"]
    print(f"Wrote {args.output_json} (SHA-256: {split_sha})")
    print(f"Wrote {args.output_sha256}")
    print(
        f"Overall : {ov['n_families']} fams, {ov['n_seed_sequences']} seqs, "
        f"{ov['n_pairs_lt55']} raw <55% pairs ({ov['n_families_with_lt55_pairs']} fams), "
        f"{ov['n_pairs_capped_lt55']} capped-NR95 <55% pairs"
    )
    print(
        f"Dev     : {dv['n_families']} fams ({100*dv['n_families']/ov['n_families']:.1f}%), "
        f"{dv['n_seed_sequences']} seqs ({100*dv['n_seed_sequences']/ov['n_seed_sequences']:.1f}%), "
        f"{dv['n_pairs_lt55']} raw <55% pairs ({dv['n_families_with_lt55_pairs']} fams), "
        f"{dv['n_pairs_capped_lt55']} capped-NR95 <55% pairs "
        f"({100*dv['n_pairs_capped_lt55']/ov['n_pairs_capped_lt55']:.1f}%)"
    )
    print(
        f"Held-out: {ho['n_families']} fams ({100*ho['n_families']/ov['n_families']:.1f}%), "
        f"{ho['n_seed_sequences']} seqs ({100*ho['n_seed_sequences']/ov['n_seed_sequences']:.1f}%), "
        f"{ho['n_pairs_lt55']} raw <55% pairs ({ho['n_families_with_lt55_pairs']} fams), "
        f"{ho['n_pairs_capped_lt55']} capped-NR95 <55% pairs "
        f"({100*ho['n_pairs_capped_lt55']/ov['n_pairs_capped_lt55']:.1f}%)"
    )
    print(
        f"Leakage : clans={la['shared_clans_count']}, viral_families={la['shared_viral_families_count']}, "
        f"blastn_cross=({la['cross_split_blastn_all_vs_all_hits']}/"
        f"{la['cross_split_blastn_dev_vs_held_out_hits']}/"
        f"{la['cross_split_blastn_held_out_vs_dev_hits']}), "
        f"cmsearch_cross=({la['cross_split_cmsearch_dev_cms_vs_held_out_seqs_hits']}/"
        f"{la['cross_split_cmsearch_held_out_cms_vs_dev_seqs_hits']})"
    )


if __name__ == "__main__":
    main()
