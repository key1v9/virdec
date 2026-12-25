#!/usr/bin/env python3
"""Deterministic, idempotent fetcher and Tier 1 indexer for NCBI RefSeq Viral.

Downloads the NCBI RefSeq Viral genomic FASTA, GenBank flatfile (for ICTV/NCBI
taxonomic lineages and exact CDS/ORF coordinates), release notes, and assembly
summary into ``data/raw/refseq_viral/`` (gitignored), extracts the Tier 1
discovery corpus (all *Riboviria* RNA/RT viruses including *Leviviricetes* ssRNA
phages + all small DNA phages <15 kb including *Microviricetes*/*Microviridae* and
*Faserviricetes*/*Inoviridae*), writes ``tier1_genomes.fna``, ``tier1_cds.bed``,
and ``tier1_cds.gff3``, and records reproducible manifests & SHA-256 checksums in
``data/manifests/``.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import re
import shutil
import sys
import urllib.parse
import urllib.request
import warnings
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from Bio import BiopythonParserWarning, SeqIO
from Bio.SeqFeature import AfterPosition, BeforePosition

warnings.filterwarnings("ignore", category=BiopythonParserWarning)

REFSEQ_RELEASE_ROOT = "https://ftp.ncbi.nlm.nih.gov/refseq/release"
REFSEQ_VIRAL_DIR_URL = f"{REFSEQ_RELEASE_ROOT}/viral"
REFSEQ_RELEASE_NUM_URL = f"{REFSEQ_RELEASE_ROOT}/RELEASE_NUMBER"
REFSEQ_RELEASE_NOTES_DIR = f"{REFSEQ_RELEASE_ROOT}/release-notes"
REFSEQ_ASSEMBLY_SUMMARY_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/viral/assembly_summary.txt"
)
SMALL_DNA_PHAGE_MAX_BP = 15_000

# Known dsRNA families inside Orthornavirae / Pisuviricota / incertae sedis
DSRNA_FAMILIES: frozenset[str] = frozenset(
    {
        "Amalgaviridae",
        "Alternaviridae",
        "Birnaviridae",
        "Botybirnaviridae",
        "Chrysoviridae",
        "Curvulaviridae",
        "Cystoviridae",
        "Endornaviridae",
        "Hypoviridae",
        "Megabirnaviridae",
        "Partitiviridae",
        "Picobirnaviridae",
        "Polymycoviridae",
        "Quadriviridae",
        "Sedoreoviridae",
        "Spinareoviridae",
        "Totiviridae",
    }
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dest: Path, force: bool = False) -> bool:
    """Download ``url`` to ``dest`` atomically if missing or ``force=True``."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return False
    part = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "virdec-fetch-refseq-viral/0.1"})
    with urllib.request.urlopen(req, timeout=300) as resp, part.open("wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    if part.stat().st_size == 0:
        part.unlink(missing_ok=True)
        raise RuntimeError(f"Downloaded empty file from {url}")
    part.replace(dest)
    return True


def discover_viral_shards(raw_dir: Path, force: bool = False) -> tuple[list[str], list[str]]:
    """Return sorted lists of ``viral.*.genomic.fna.gz`` and ``viral.*.genomic.gbff.gz`` filenames.

    Reuses existing local shards idempotently if present and ``force=False``; otherwise queries
    the NCBI FTP directory listing.
    """
    local_fna = sorted(
        p.name for p in raw_dir.glob("viral.*.genomic.fna.gz") if p.stat().st_size > 0
    )
    local_gbff = sorted(
        p.name for p in raw_dir.glob("viral.*.genomic.gbff.gz") if p.stat().st_size > 0
    )
    if local_fna and local_gbff and not force:
        return local_fna, local_gbff

    req = urllib.request.Request(
        f"{REFSEQ_VIRAL_DIR_URL}/", headers={"User-Agent": "virdec-fetch-refseq-viral/0.1"}
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        html = resp.read().decode("utf-8", errors="replace")
    fna_shards = sorted(set(re.findall(r"viral\.[0-9.]+\.genomic\.fna\.gz", html)))
    gbff_shards = sorted(set(re.findall(r"viral\.[0-9.]+\.genomic\.gbff\.gz", html)))
    if not fna_shards or not gbff_shards:
        raise RuntimeError(f"Failed to discover genomic shards at {REFSEQ_VIRAL_DIR_URL}/")
    return fna_shards, gbff_shards


def parse_release_notes_date(notes_path: Path) -> str:
    text = notes_path.read_text(encoding="utf-8", errors="replace")
    lines = [ln.strip() for ln in text.splitlines()[:25] if ln.strip()]
    for i, ln in enumerate(lines):
        if ln.startswith("Release ") and i + 1 < len(lines):
            candidate = lines[i + 1]
            if re.search(r"\b20[0-9]{2}\b", candidate):
                return candidate
    return "unknown"


def load_assembly_summary(path: Path) -> tuple[int, dict[str, tuple[str, str]]]:
    """Return ``(total_assemblies, taxid_to_(species_taxid, exemplar_or_first_gcf))``."""
    total = 0
    taxid_map: dict[str, tuple[str, str, bool]] = {}
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 22:
                continue
            total += 1
            gcf, taxid, sp_taxid = parts[0], parts[5], parts[6]
            is_exemplar = "exemplar" in parts[21].lower()
            prev = taxid_map.get(taxid)
            if prev is None or (is_exemplar and not prev[2]):
                taxid_map[taxid] = (sp_taxid, gcf, is_exemplar)
    return total, {k: (v[0], v[1]) for k, v in taxid_map.items()}


def parse_taxonomy_ranks(lineage_tokens: list[str]) -> dict[str, str]:
    """Extract ICTV hierarchical ranks from NCBI lineage tokens."""
    realm = "unclassified"
    kingdom = "unclassified"
    phylum = "unclassified"
    tax_class = "unclassified"
    order = "unclassified"
    family = "unclassified"
    genus = "unclassified"

    for idx, tok in enumerate(lineage_tokens):
        if tok.endswith("viria"):
            realm = tok
        elif tok.endswith("virae"):
            kingdom = tok
        elif tok.endswith("viricota"):
            phylum = tok
        elif tok.endswith("viricetes"):
            tax_class = tok
        elif tok.endswith("virales"):
            order = tok
        elif tok.endswith(("viridae", "viroidae", "viriformidae")):
            family = tok
            # Genus is typically the next non-subfamily token if it doesn't end in virinae
            if idx + 1 < len(lineage_tokens):
                nxt = lineage_tokens[idx + 1]
                if nxt.endswith("virinae") and idx + 2 < len(lineage_tokens):
                    cand = lineage_tokens[idx + 2]
                else:
                    cand = nxt
                if not cand.lower().startswith("unclassified"):
                    genus = cand

    if realm == "unclassified":
        for tok in lineage_tokens:
            if "Riboviria" in tok:
                realm = "Riboviria"
                break
            if "Duplodnaviria" in tok:
                realm = "Duplodnaviria"
                break
            if "Floreoviria" in tok:
                realm = "Floreoviria"
                break
            if "Monodnaviria" in tok:
                realm = "Monodnaviria"
                break
            if "Varidnaviria" in tok:
                realm = "Varidnaviria"
                break
            if "Ribozyviria" in tok:
                realm = "Ribozyviria"
                break
            if "Adnaviria" in tok:
                realm = "Adnaviria"
                break
            if "Singelaviria" in tok:
                realm = "Singelaviria"
                break

    return {
        "realm": realm,
        "kingdom": kingdom,
        "phylum": phylum,
        "tax_class": tax_class,
        "order": order,
        "family": family,
        "genus": genus,
    }


def classify_tier1_and_baltimore(
    ranks: dict[str, str],
    lineage_str: str,
    locus_mol: str,
    division: str,
    length_bp: int,
) -> tuple[bool, str, str, str]:
    """Determine Tier 1 membership, ``tier1_category``, ``baltimore_group``, and ``genome_type``."""
    realm = ranks["realm"]
    kingdom = ranks["kingdom"]
    phylum = ranks["phylum"]
    tcls = ranks["tax_class"]
    order = ranks["order"]
    family = ranks["family"]

    if realm == "Riboviria":
        if tcls == "Leviviricetes":
            return True, "ssrna_phage", "IV (+ssRNA)", "+ssRNA"
        if tcls == "Vidaverviricetes" or family == "Cystoviridae":
            return True, "dsrna_phage", "III (dsRNA)", "dsRNA"
        if kingdom == "Pararnavirae" or tcls == "Revtraviricetes":
            if family in {"Caulimoviridae", "Hepadnaviridae"} or order == "Blubervirales":
                return True, "riboviria_rt", "VII (dsDNA-RT)", "dsDNA-RT"
            return True, "riboviria_rt", "VI (ssRNA-RT)", "ssRNA-RT"

        # Orthornavirae and unclassified Riboviria
        if phylum == "Negarnaviricota":
            return True, "riboviria_rna", "V (-ssRNA)", "-ssRNA"
        if (
            phylum == "Duplornaviricota"
            or tcls == "Duplopiviricetes"
            or family in DSRNA_FAMILIES
            or "dsRNA viruses" in lineage_str
            or locus_mol == "ds-RNA"
        ):
            return True, "riboviria_rna", "III (dsRNA)", "dsRNA"
        if phylum == "Ambiviricota":
            return True, "riboviria_rna", "RNA (ambisense circular)", "ambisense-ssRNA"
        if (
            phylum in {"Pisuviricota", "Kitrinoviricota", "Lenarviricota"}
            or order in {"Tombendovirales", "Tymovirales"}
            or family in {"Permutotetraviridae", "Tonesaviridae"}
            or "Negevirus" in lineage_str
            or "positive-strand" in lineage_str
        ):
            return True, "riboviria_rna", "IV (+ssRNA)", "+ssRNA"

        return True, "riboviria_rna", "RNA (unclassified Riboviria)", "RNA"

    # Non-Riboviria small DNA phages (<15 kb)
    if length_bp < SMALL_DNA_PHAGE_MAX_BP:
        if tcls in {"Microviricetes", "Faserviricetes", "Malgrandaviricetes"} or family in {
            "Microviridae",
            "Inoviridae",
            "Plectroviridae",
            "Paulinoviridae",
        }:
            return True, "small_ssdna_phage", "II (ssDNA)", "ssDNA"

        if division == "PHG" and "RNA" not in locus_mol:
            if realm in {"Duplodnaviria", "Varidnaviria"} or locus_mol == "ds-DNA":
                return True, "small_dna_phage_other", "I (dsDNA)", "dsDNA"
            if locus_mol == "ss-DNA" or realm in {"Floreoviria", "Monodnaviria"}:
                return True, "small_dna_phage_other", "II (ssDNA)", "ssDNA"
            return True, "small_dna_phage_other", "DNA (unclassified small phage)", "DNA"

    return False, "", "", ""


def gff_escape(val: str) -> str:
    return urllib.parse.quote(val, safe="._-:|/(), ")


def parse_gbff_header_fast(raw_record: str) -> tuple[int, str, str, str, str]:
    """Quickly inspect LOCUS and ORGANISM block before full Biopython GenBank parse.

    Returns ``(length_bp, locus_mol, topology, division, lineage_str)``.
    """
    feat_pos = raw_record.find("\nFEATURES ")
    header = raw_record[:feat_pos] if feat_pos != -1 else raw_record[:4000]
    lines = header.splitlines()
    locus_parts = lines[0].split()
    length_bp = int(locus_parts[2])
    locus_mol = locus_parts[4]
    topology = locus_parts[5] if locus_parts[5] in {"linear", "circular"} else "linear"
    division = locus_parts[-2]

    in_org = False
    tax_lines: list[str] = []
    for ln in lines[1:]:
        if ln.startswith("  ORGANISM  "):
            in_org = True
        elif in_org:
            if ln.startswith("            "):
                tax_lines.append(ln.strip())
            else:
                break
    lineage_str = " ".join(tax_lines).rstrip(".")
    return length_bp, locus_mol, topology, division, lineage_str


def load_fna_records(fna_paths: list[Path]) -> dict[str, tuple[str, str]]:
    """Load ``accession -> (header_line, uppercase_seq)`` from RefSeq genomic FASTA shards."""
    records: dict[str, tuple[str, str]] = {}
    for path in fna_paths:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
            acc = ""
            hdr = ""
            chunks: list[str] = []
            for line in f:
                if line.startswith(">"):
                    if acc:
                        records[acc] = (hdr, "".join(chunks))
                    hdr = line.rstrip("\n")
                    acc = hdr[1:].split()[0]
                    chunks = []
                else:
                    chunks.append(line.strip().upper())
            if acc:
                records[acc] = (hdr, "".join(chunks))
    return records


def write_deterministic_gzip(path: Path, text: str) -> None:
    part = path.with_suffix(path.suffix + ".part")
    with (
        part.open("wb") as raw_out,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw_out, compresslevel=9, mtime=0) as gz,
    ):
        gz.write(text.encode("utf-8"))
    part.replace(path)


def run_fetch_refseq_viral(
    raw_dir: Path,
    manifest_dir: Path,
    force: bool = False,
) -> dict[str, Any]:
    raw_dir.mkdir(parents=True, exist_ok=True)
    manifest_dir.mkdir(parents=True, exist_ok=True)

    downloaded: list[dict[str, Any]] = []

    rel_num_path = raw_dir / "RELEASE_NUMBER"
    fetched = download_file(REFSEQ_RELEASE_NUM_URL, rel_num_path, force=force)
    release_number = rel_num_path.read_text(encoding="utf-8").strip()
    downloaded.append(
        {
            "relative_path": "data/raw/refseq_viral/RELEASE_NUMBER",
            "url": REFSEQ_RELEASE_NUM_URL,
            "size_bytes": rel_num_path.stat().st_size,
            "sha256": sha256_file(rel_num_path),
            "downloaded_in_run": fetched,
        }
    )

    notes_fname = f"RefSeq-release{release_number}.txt"
    notes_url = f"{REFSEQ_RELEASE_NOTES_DIR}/{notes_fname}"
    notes_path = raw_dir / notes_fname
    fetched = download_file(notes_url, notes_path, force=force)
    release_date = parse_release_notes_date(notes_path)
    downloaded.append(
        {
            "relative_path": f"data/raw/refseq_viral/{notes_fname}",
            "url": notes_url,
            "size_bytes": notes_path.stat().st_size,
            "sha256": sha256_file(notes_path),
            "downloaded_in_run": fetched,
        }
    )

    asm_path = raw_dir / "assembly_summary.txt"
    fetched = download_file(REFSEQ_ASSEMBLY_SUMMARY_URL, asm_path, force=force)
    total_assemblies, taxid_to_asm = load_assembly_summary(asm_path)
    downloaded.append(
        {
            "relative_path": "data/raw/refseq_viral/assembly_summary.txt",
            "url": REFSEQ_ASSEMBLY_SUMMARY_URL,
            "size_bytes": asm_path.stat().st_size,
            "sha256": sha256_file(asm_path),
            "downloaded_in_run": fetched,
        }
    )

    fna_shards, gbff_shards = discover_viral_shards(raw_dir, force=force)
    fna_paths: list[Path] = []
    gbff_paths: list[Path] = []

    for fname in fna_shards:
        url = f"{REFSEQ_VIRAL_DIR_URL}/{fname}"
        dest = raw_dir / fname
        fetched = download_file(url, dest, force=force)
        fna_paths.append(dest)
        downloaded.append(
            {
                "relative_path": f"data/raw/refseq_viral/{fname}",
                "url": url,
                "size_bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
                "downloaded_in_run": fetched,
            }
        )

    for fname in gbff_shards:
        url = f"{REFSEQ_VIRAL_DIR_URL}/{fname}"
        dest = raw_dir / fname
        fetched = download_file(url, dest, force=force)
        gbff_paths.append(dest)
        downloaded.append(
            {
                "relative_path": f"data/raw/refseq_viral/{fname}",
                "url": url,
                "size_bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
                "downloaded_in_run": fetched,
            }
        )

    fna_records = load_fna_records(fna_paths)

    all_refseq_realms: Counter[str] = Counter()
    total_gbff_records = 0

    index_rows: list[dict[str, Any]] = []
    cds_bed_rows: list[tuple[str, int, int, str, int, str, int, int, str, str, str, str]] = []
    cds_gff_rows: list[tuple[str, int, int, str, int, str]] = []

    total_cds_features = 0
    multipart_cds_features = 0
    frameshift_annotated_cds = 0

    for gbff_path in gbff_paths:
        with gzip.open(gbff_path, "rt", encoding="utf-8", errors="replace") as gf:
            buf: list[str] = []
            for line in gf:
                buf.append(line)
                if not line.startswith("//"):
                    continue

                raw_rec = "".join(buf)
                buf.clear()
                total_gbff_records += 1

                length_bp, locus_mol, topology, division, lineage_str = parse_gbff_header_fast(
                    raw_rec
                )
                lineage_tokens = [t.strip() for t in lineage_str.split(";") if t.strip()]
                ranks = parse_taxonomy_ranks(lineage_tokens)
                all_refseq_realms[ranks["realm"]] += 1

                is_tier1, t1_cat, baltimore, genome_type = classify_tier1_and_baltimore(
                    ranks=ranks,
                    lineage_str=lineage_str,
                    locus_mol=locus_mol,
                    division=division,
                    length_bp=length_bp,
                )
                if not is_tier1:
                    continue

                rec = SeqIO.read(io.StringIO(raw_rec), "genbank")
                acc = rec.id
                if acc not in fna_records:
                    raise RuntimeError(f"GBFF record {acc} missing from genomic.fna.gz")
                _fna_hdr, fna_seq = fna_records[acc]
                if len(fna_seq) != length_bp or len(rec.seq) != length_bp:
                    raise RuntimeError(
                        f"Length mismatch for {acc}: LOCUS={length_bp}, FNA={len(fna_seq)}, GBFF={len(rec.seq)}"
                    )

                gc_count = fna_seq.count("G") + fna_seq.count("C")
                atgc_count = gc_count + fna_seq.count("A") + fna_seq.count("T") + fna_seq.count("U")
                gc_frac = (gc_count / atgc_count) if atgc_count > 0 else 0.0

                taxid = ""
                host = ""
                segment = ""
                organism = str(rec.annotations.get("organism", ""))

                coding_mask = np.zeros(length_bp, dtype=bool)
                rec_cds_count = 0

                for feat in rec.features:
                    if feat.type == "source":
                        for dbx in feat.qualifiers.get("db_xref", []):
                            if dbx.startswith("taxon:"):
                                taxid = dbx.split(":", 1)[1]
                        if "host" in feat.qualifiers:
                            host = feat.qualifiers["host"][0]
                        if "segment" in feat.qualifiers:
                            segment = feat.qualifiers["segment"][0]
                        if not organism and "organism" in feat.qualifiers:
                            organism = feat.qualifiers["organism"][0]
                    elif feat.type == "CDS":
                        rec_cds_count += 1
                        total_cds_features += 1
                        cds_uid = f"{acc}_cds{rec_cds_count}"

                        codon_start = int(feat.qualifiers.get("codon_start", ["1"])[0])
                        transl_table = int(feat.qualifiers.get("transl_table", ["1"])[0])
                        gene = feat.qualifiers.get("gene", feat.qualifiers.get("locus_tag", [""]))[
                            0
                        ]
                        protein_id = feat.qualifiers.get("protein_id", [""])[0]
                        product = feat.qualifiers.get("product", [""])[0]
                        has_slippage = "ribosomal_slippage" in feat.qualifiers
                        if has_slippage:
                            frameshift_annotated_cds += 1

                        parts = list(feat.location.parts)
                        is_multipart = len(parts) > 1
                        if is_multipart:
                            multipart_cds_features += 1

                        is_partial = any(
                            isinstance(p.start, (BeforePosition, AfterPosition))
                            or isinstance(p.end, (BeforePosition, AfterPosition))
                            for p in parts
                        )

                        phase = (codon_start - 1) % 3
                        for seg_idx, part in enumerate(parts, start=1):
                            start0 = int(part.start)
                            end0 = int(part.end)
                            if end0 <= start0:
                                continue
                            coding_mask[start0:end0] = True
                            strand_char = "-" if part.strand == -1 else "+"
                            seg_len = end0 - start0

                            bed_name = f"{cds_uid}.p{seg_idx}" if is_multipart else cds_uid
                            cds_bed_rows.append(
                                (
                                    acc,
                                    start0,
                                    end0,
                                    bed_name,
                                    0,
                                    strand_char,
                                    codon_start,
                                    transl_table,
                                    "true" if (is_multipart or has_slippage) else "false",
                                    "true" if is_partial else "false",
                                    gene or protein_id,
                                    product,
                                )
                            )

                            attrs = [
                                f"ID={gff_escape(bed_name)}",
                                f"Parent={gff_escape(cds_uid)}",
                                f"transl_table={transl_table}",
                                f"codon_start={codon_start}",
                            ]
                            if protein_id:
                                attrs.append(f"protein_id={gff_escape(protein_id)}")
                            if gene:
                                attrs.append(f"gene={gff_escape(gene)}")
                            if product:
                                attrs.append(f"product={gff_escape(product)}")
                            if has_slippage:
                                attrs.append("ribosomal_slippage=true")
                            if is_partial:
                                attrs.append("partial=true")

                            cds_gff_rows.append(
                                (
                                    acc,
                                    start0 + 1,
                                    end0,
                                    strand_char,
                                    phase,
                                    ";".join(attrs),
                                )
                            )
                            rem = (seg_len - phase) % 3
                            phase = (3 - rem) % 3

                _sp_taxid, asm_acc = taxid_to_asm.get(taxid, ("", ""))
                coding_bp = int(coding_mask.sum())

                index_rows.append(
                    {
                        "accession": acc,
                        "taxid": taxid,
                        "assembly_accession": asm_acc,
                        "organism": organism,
                        "tier1_category": t1_cat,
                        "baltimore_group": baltimore,
                        "genome_type": genome_type,
                        "locus_mol_type": locus_mol,
                        "topology": topology,
                        "division": division,
                        "realm": ranks["realm"],
                        "kingdom": ranks["kingdom"],
                        "phylum": ranks["phylum"],
                        "tax_class": ranks["tax_class"],
                        "order": ranks["order"],
                        "family": ranks["family"],
                        "genus": ranks["genus"],
                        "length_bp": length_bp,
                        "gc_fraction": f"{gc_frac:.4f}",
                        "cds_count": rec_cds_count,
                        "coding_bp": coding_bp,
                        "segment": segment,
                        "host": host,
                        "tax_lineage": lineage_str,
                    }
                )

    if total_gbff_records != len(fna_records):
        raise RuntimeError(
            f"Total GBFF records ({total_gbff_records}) != total FNA records ({len(fna_records)})"
        )

    # Sort all outputs deterministically by accession (and genomic coordinates for BED/GFF3)
    index_rows.sort(key=lambda r: r["accession"])
    cds_bed_rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    cds_gff_rows.sort(key=lambda r: (r[0], r[1], r[2]))

    # 1. Write extracted Tier 1 FASTA (data/raw/refseq_viral/tier1_genomes.fna)
    tier1_fna_path = raw_dir / "tier1_genomes.fna"
    tier1_fna_part = tier1_fna_path.with_suffix(".fna.part")
    with tier1_fna_part.open("w", encoding="utf-8", newline="\n") as out_fna:
        for row in index_rows:
            hdr, seq = fna_records[row["accession"]]
            out_fna.write(f"{hdr}\n")
            for i in range(0, len(seq), 80):
                out_fna.write(f"{seq[i : i + 80]}\n")
    tier1_fna_part.replace(tier1_fna_path)

    # 2. Write extracted Tier 1 CDS BED table (data/raw/refseq_viral/tier1_cds.bed)
    tier1_bed_path = raw_dir / "tier1_cds.bed"
    tier1_bed_part = tier1_bed_path.with_suffix(".bed.part")
    with tier1_bed_part.open("w", encoding="utf-8", newline="\n") as out_bed:
        out_bed.write(
            "#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tcodon_start\ttransl_table\t"
            "is_multipart_or_frameshift\tis_partial\tgene_or_protein\tproduct\n"
        )
        for brow in cds_bed_rows:
            out_bed.write("\t".join(str(x) for x in brow) + "\n")
    tier1_bed_part.replace(tier1_bed_path)

    # 3. Write extracted Tier 1 CDS GFF3 table (data/raw/refseq_viral/tier1_cds.gff3)
    tier1_gff_path = raw_dir / "tier1_cds.gff3"
    tier1_gff_part = tier1_gff_path.with_suffix(".gff3.part")
    with tier1_gff_part.open("w", encoding="utf-8", newline="\n") as out_gff:
        out_gff.write("##gff-version 3\n")
        for acc, start1, end1, strand_char, phase, attr_str in cds_gff_rows:
            out_gff.write(
                f"{acc}\tRefSeq\tCDS\t{start1}\t{end1}\t.\t{strand_char}\t{phase}\t{attr_str}\n"
            )
    tier1_gff_part.replace(tier1_gff_path)

    # 4. Write committed Tier 1 index (data/manifests/refseq_tier1_index.tsv.gz)
    index_gz_path = manifest_dir / "refseq_tier1_index.tsv.gz"
    fieldnames = [
        "accession",
        "taxid",
        "assembly_accession",
        "organism",
        "tier1_category",
        "baltimore_group",
        "genome_type",
        "locus_mol_type",
        "topology",
        "division",
        "realm",
        "kingdom",
        "phylum",
        "tax_class",
        "order",
        "family",
        "genus",
        "length_bp",
        "gc_fraction",
        "cds_count",
        "coding_bp",
        "segment",
        "host",
        "tax_lineage",
    ]
    tsv_buf = io.StringIO()
    writer = csv.DictWriter(tsv_buf, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(index_rows)
    write_deterministic_gzip(index_gz_path, tsv_buf.getvalue())

    # Aggregate summary statistics
    total_tier1_bp = sum(int(r["length_bp"]) for r in index_rows)
    total_coding_bp = sum(int(r["coding_bp"]) for r in index_rows)

    def summarize_group(key_name: str) -> dict[str, dict[str, int]]:
        grp: dict[str, dict[str, int]] = {}
        for r in index_rows:
            k = str(r[key_name])
            entry = grp.setdefault(k, {"genomes": 0, "total_bp": 0, "cds_count": 0})
            entry["genomes"] += 1
            entry["total_bp"] += int(r["length_bp"])
            entry["cds_count"] += int(r["cds_count"])
        return dict(sorted(grp.items(), key=lambda kv: (-kv[1]["genomes"], kv[0])))

    by_category = summarize_group("tier1_category")
    by_realm = summarize_group("realm")
    by_baltimore = summarize_group("baltimore_group")
    by_class = summarize_group("tax_class")
    by_family = summarize_group("family")

    manifest: dict[str, Any] = {
        "dataset": "NCBI RefSeq Viral",
        "release_number": int(release_number) if release_number.isdigit() else release_number,
        "release_date": release_date,
        "source_urls": {
            "release_number": REFSEQ_RELEASE_NUM_URL,
            "release_notes": notes_url,
            "viral_release_dir": f"{REFSEQ_VIRAL_DIR_URL}/",
            "assembly_summary": REFSEQ_ASSEMBLY_SUMMARY_URL,
        },
        "generated_at_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "full_refseq_viral_summary": {
            "total_genomic_records": total_gbff_records,
            "total_assemblies_in_assembly_summary": total_assemblies,
            "records_by_realm": dict(
                sorted(all_refseq_realms.items(), key=lambda kv: (-kv[1], kv[0]))
            ),
        },
        "tier1_selection_criteria": {
            "included_groups": [
                "All RefSeq Riboviria records (Orthornavirae +ssRNA, -ssRNA, dsRNA, ambisense RNA; Pararnavirae retro-transcribing viruses; unclassified Riboviria; including all Leviviricetes ssRNA phages and Cystoviridae dsRNA phages)",
                f"All RefSeq small ssDNA phages (<{SMALL_DNA_PHAGE_MAX_BP} bp) in classes Microviricetes (former Microviridae: Eubullaviridae, Betagokushoviridae, Pichoviridae, Alphagokushoviridae, Pieniviridae, Groupodiviridae, unclassified Microviricetes) and Faserviricetes (Inoviridae, Plectroviridae, Paulinoviridae)",
                f"All other RefSeq PHG-division small DNA phages (<{SMALL_DNA_PHAGE_MAX_BP} bp)",
            ],
            "ictv_taxonomy_note": (
                "In RefSeq Release 238 (ICTV 2025/2026), ssDNA viruses are placed in realm "
                "Floreoviria (formerly Monodnaviria), and former family Microviridae is elevated "
                "to class Microviricetes."
            ),
        },
        "tier1_summary": {
            "total_genomes": len(index_rows),
            "total_bp": total_tier1_bp,
            "total_coding_bp": total_coding_bp,
            "total_noncoding_bp": total_tier1_bp - total_coding_bp,
            "coding_fraction": round(total_coding_bp / total_tier1_bp, 4)
            if total_tier1_bp > 0
            else 0.0,
            "total_cds_features": total_cds_features,
            "total_cds_intervals": len(cds_bed_rows),
            "multipart_or_spliced_cds_features": multipart_cds_features,
            "ribosomal_slippage_annotated_cds_features": frameshift_annotated_cds,
            "genomes_with_zero_cds": sum(1 for r in index_rows if int(r["cds_count"]) == 0),
            "counts_by_tier1_category": by_category,
            "counts_by_realm": by_realm,
            "counts_by_baltimore_group": by_baltimore,
            "counts_by_class": by_class,
            "distinct_families_count": len(by_family),
            "counts_by_family": by_family,
        },
        "raw_downloads": downloaded,
        "derived_files": [
            {
                "relative_path": "data/raw/refseq_viral/tier1_genomes.fna",
                "size_bytes": tier1_fna_path.stat().st_size,
                "sha256": sha256_file(tier1_fna_path),
                "records": len(index_rows),
            },
            {
                "relative_path": "data/raw/refseq_viral/tier1_cds.bed",
                "size_bytes": tier1_bed_path.stat().st_size,
                "sha256": sha256_file(tier1_bed_path),
                "intervals": len(cds_bed_rows),
            },
            {
                "relative_path": "data/raw/refseq_viral/tier1_cds.gff3",
                "size_bytes": tier1_gff_path.stat().st_size,
                "sha256": sha256_file(tier1_gff_path),
                "intervals": len(cds_gff_rows),
            },
            {
                "relative_path": "data/manifests/refseq_tier1_index.tsv.gz",
                "size_bytes": index_gz_path.stat().st_size,
                "sha256": sha256_file(index_gz_path),
                "rows": len(index_rows),
            },
        ],
    }

    manifest_path = manifest_dir / "refseq_viral_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=False) + "\n", encoding="utf-8"
    )
    return manifest


def main(argv: list[str] | None = None) -> int:
    repo_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=repo_root / "data" / "raw" / "refseq_viral",
        help="Target directory for raw RefSeq Viral downloads and extracted Tier 1 files",
    )
    parser.add_argument(
        "--manifest-dir",
        type=Path,
        default=repo_root / "data" / "manifests",
        help="Target directory for committed manifests",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-download raw archives even if already present locally",
    )
    args = parser.parse_args(argv)

    manifest = run_fetch_refseq_viral(
        raw_dir=args.raw_dir,
        manifest_dir=args.manifest_dir,
        force=args.force,
    )
    t1 = manifest["tier1_summary"]
    print(
        f"NCBI RefSeq Viral Release {manifest['release_number']} ({manifest['release_date']}): "
        f"{manifest['full_refseq_viral_summary']['total_genomic_records']} total records -> "
        f"{t1['total_genomes']} Tier 1 genomes ({t1['total_bp']:,} bp, "
        f"{t1['total_cds_features']:,} CDS features across {t1['total_cds_intervals']:,} intervals)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
