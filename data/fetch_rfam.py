#!/usr/bin/env python3
"""Deterministic, idempotent fetcher and viral-family parser for Rfam 15.x.

Downloads the pinned Rfam 15.2 release archives into ``data/raw/rfam/`` (gitignored),
identifies all viral, bacteriophage, viroid, and phage/prophage-enriched RNA families
by cross-checking Rfam NCBI taxonomy mappings, clan memberships, family descriptions,
Wikipedia links, and Stockholm metadata, extracts ``data/raw/rfam/rfam_viral.seed``,
and writes committed provenance manifests to ``data/manifests/``.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import json
import re
import shutil
import sys
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np

DEFAULT_RFAM_VERSION = "15.2"
DEFAULT_BASE_URL_TEMPLATE = "https://ftp.ebi.ac.uk/pub/databases/Rfam/{version}"

REQUIRED_FILES: tuple[str, ...] = (
    "README",
    "release_stats.tsv",
    "Rfam.clanin",
    "Rfam.cm.gz",
    "Rfam.seed.gz",
    "database_files/family.txt.gz",
    "database_files/clan.txt.gz",
    "database_files/clan_membership.txt.gz",
    "database_files/family_ncbi.txt.gz",
    "database_files/taxonomy.txt.gz",
)

# Known viral Rfam clans (all members are viral elements: HCV/Pestivirus IRES, EBV BART miRNAs,
# Coronavirus 5'/3' UTRs, Flavivirus 5'/3' UTRs/xrRNAs/repeats, Herpesvirus miRNAs,
# Dicistrovirus IRES).
KNOWN_VIRAL_CLANS: frozenset[str] = frozenset(
    {
        "CL00017",
        "CL00097",
        "CL00116",
        "CL00117",
        "CL00129",
        "CL00131",
        "CL00141",
        "CL00151",
        "CL00156",
        "CL00159",
    }
)

# Explicit exclusions for host/cellular families that mention viral terms casually in names/comments
# or represent bacterial anti-phage defense systems / universal cellular RNAs.
EXPLICIT_NON_VIRAL_EXCLUSIONS: dict[str, str] = {
    "RF00170": "Bacterial retron msr RNA (anti-phage defense, not a viral RNA)",
    "RF00622": "Mammalian CPEB3 intronic HDV-like ribozyme (100% Eukaryota)",
    "RF01087": "Bacterial plasmid repZ regulatory pseudoknot (100% Bacteria)",
    "RF01089": "Bacterial plasmid repBA regulatory pseudoknot (Bacteria/plasmid)",
    "RF01090": "Mammalian domesticated Edr/PEG10 gene frameshift signal (100% Eukaryota)",
    "RF01093": "Mammalian Ma3/PNMA3 gene frameshift signal (Eukaryota)",
    "RF01992": "Mammalian host lncRNA VIS1 ('Viral integration site 1', 100% Eukaryota)",
    "RF02682": "Bacterial gut-commensal HDV-like ribozyme from Faecalibacterium prausnitzii",
    "RF04366": "Bacterial DRT3 reverse-transcriptase anti-phage defense ncRNA (100% Bacteria)",
    "RF04459": "Bombyx mori R2 non-LTR insect retrotransposon 3' UTR (100% Eukaryota)",
    "RF04462": "Bacterial Retron-Eco1 (Ec86) anti-phage defense msr RNA (Bacteria)",
    "RF04467": "Neurospora mitochondrial Varkud plasmid VS ribozyme (fungal plasmid)",
}

# Canonical bacteriophage / phage-encoded RNA families curated from Rfam descriptions,
# literature titles (#=GF RT), comments (#=GF CC), and Wikipedia tags (#=GF WK).
CANONICAL_PHAGE_FAMILIES: dict[str, str] = {
    "RF00044": "Phi29 bacteriophage packaging pRNA 3WJ core",
    "RF00262": "Bacteriophage P22 sar antirepressor antisense RNA",
    "RF01695": "Bacteriophage P1/P7 heteroimmunity C4 antisense RNA",
    "RF01804": "Bacteriophage lambda CIII thermoregulator element",
    "RF02032": "GOLLD giant bacteriophage/prophage tRNA-associated structured RNA",
    "RF02359": "Bacteriophage MS2 coat-protein operator hairpin",
    "RF02702": "Bacteriophage-encoded AgvB anti-GcvB sRNA (enterohemorrhagic E. coli phages)",
    "RF02703": "Stx2-bacteriophage-encoded AsxR anti-sRNA",
    "RF02944": "Bacteriophage C4-like antisense RNA (c4-2)",
    "RF03004": "Lactobacillales bacteriophage/prophage structured RNA motif (Lacto-phage-1)",
    "RF03012": "Bacteriophage Mu gpT-associated structured RNA motif (Mu-gpT-DE)",
    "RF03022": "Bacteriophage diversity-generating retroelement template RNA (Phage_DGR)",
    "RF03044": "Proteobacterial bacteriophage/prophage structured RNA motif (Proteo-phage-1)",
    "RF03087": "ROOL giant bacteriophage/prophage structured RNA",
    "RF03163": "Bacteriophage C4 antisense RNA a1/b1 target element",
    "RF04464": "Bacteriophage HK022 put antiterminator RNA",
    "RF04466": "Pseudomonas phage PP7 3'-terminal RNA structure",
}

# Canonical viroid RNA families.
CANONICAL_VIROID_FAMILIES: dict[str, str] = {
    "RF00362": "Pospiviroid RY motif 3'-terminal stem-loop",
}

# Regex matching unambiguous eukaryotic viral taxa or viral RNA elements in (rfam_id, description, WK).
VIRAL_TAXON_OR_ELEMENT_RE = re.compile(
    r"(?:"
    r"\b(?:virus|viruses|viral|viridae|virinae|virales|oviria)\b|"
    r"flavivir|pestivir|hepacivir|coronavir|sarbecovir|arterivir|picornavir|enterovir|rhinovir|"
    r"aphthovir|cardiovir|parechovir|hepatitis\s+[a-eg]|hepevir|\bhcv\b|\bhbv\b|\bhdv\b|\bhav\b|"
    r"calicivir|norovir|astrovir|togavir|alphavir|rubella|equine\s+encephalitis|"
    r"equine\s+infectious\s+anemia|\bretrovir|lentivir|gammaretrovir|\bhiv\b|\bhiv-[12]\b|"
    r"\bsiv\b|\bhtlv\b|\bblv\b|bovine\s+leuk[ae]mia|rous\s+sarcoma|murine\s+leukemia|"
    r"mason-pfizer|feline\s+immunodeficiency|visna_virus|"
    r"influenza|rotavir|reovir|bunyavir|arenavir|filovir|rhabdovir|paramyxovir|"
    r"herpesvir|epstein[-–—\s]*barr|\bebv\b|\beber[12]\b|\bkshv\b|kaposi|marek|cytomegalovir|"
    r"adenovir|\bva_rna\b|poxvir|baculovir|parvovir|circovir|geminivir|"
    r"tombusvir|luteovir|dianthovir|aureusvir|necrovir|panicum\s+mosaic|saguaro\s+cactus|"
    r"barley\s+yellow\s+dwarf|turnip\s+crinkle|turnip\s+yellow\s+mosaic|tobacco\s+etch|"
    r"tobacco\s+mosaic|tobamovir|alfalfa\s+mosaic|potato\s+virus|potato\s+yellow\s+vein|"
    r"bamboo\s+mosaic|citrus\s+tristeza|cucumber\s+yellows|beet\s+yellows|sweet\s+potato|"
    r"blackcurrant\s+reversion|pea\s+enation\s+mosaic|sobemovir|tymovir|pomovir|furovir|"
    r"cripavir|aparavir|dicistrovir|cricket\s+paralysis|rhopalosiphum\s+padi|"
    r"infectious\s+bronchitis|equine\s+arteritis|dengue|west_nile|avian\s+encephalitis|"
    r"chicory\s+yellow\s+mottle|"
    r"\bs2m\b|xrrna|\bupsk_rna\b|upd-pk|tls-pk|transfer_rna-like_structures|"
    r"gag/pol_translational_readthrough|gag/pro_ribosomal_frameshift|"
    r"\bmir-bart\d+\b|\bmir-bhrf1|\bmir-k12|\bhvt-mir-|\bbpcv-mir-|\bmir-rl1-|\bmir-ro6-"
    r")",
    re.IGNORECASE,
)

# Fallback inferred taxonomic lineages when Rfam's family_ncbi table lacks a Viruses/Viroids hit
# (e.g., short viral elements without full-genome rfamseq mappings or hits only to host EVEs).
FALLBACK_LINEAGE_RULES: tuple[tuple[re.Pattern[str], str], ...] = (
    (
        re.compile(r"pospiviroid|pospi_", re.IGNORECASE),
        "Viroids; Pospiviroidae (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"flavivir|flavi_|dengue|denv|west_nile|\bchp\b", re.IGNORECASE),
        "Viruses; Riboviria; Orthornavirae; Kitrinoviricota; Flasuviricetes; Amarillovirales; Flaviviridae; Orthoflavivirus (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"pestivir", re.IGNORECASE),
        "Viruses; Riboviria; Orthornavirae; Kitrinoviricota; Flasuviricetes; Amarillovirales; Flaviviridae; Pestivirus (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"enterovir|entero_|rhinovir|rhino_", re.IGNORECASE),
        "Viruses; Riboviria; Orthornavirae; Pisuviricota; Pisoniviricetes; Picornavirales; Picornaviridae; Enterovirus (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"norovir|noro_|\bmnv_", re.IGNORECASE),
        "Viruses; Riboviria; Orthornavirae; Pisuviricota; Pisoniviricetes; Picornavirales; Caliciviridae; Norovirus (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"rhopalosiphum\s+padi|rhpv|cripavir|aparavir|crpv", re.IGNORECASE),
        "Viruses; Riboviria; Orthornavirae; Pisuviricota; Pisoniviricetes; Picornavirales; Dicistroviridae (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"blackcurrant\s+reversion", re.IGNORECASE),
        "Viruses; Riboviria; Orthornavirae; Pisuviricota; Pisoniviricetes; Picornavirales; Secoviridae (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"tobacco\s+etch|\btev\b", re.IGNORECASE),
        "Viruses; Riboviria; Orthornavirae; Pisuviricota; Stelpaviricetes; Patatavirales; Potyviridae (inferred from Rfam metadata)",
    ),
    (
        re.compile(
            r"togavir|alphavir|equine\s+encephalitis|\beeev\b|\bveev\b|\bweev\b", re.IGNORECASE
        ),
        "Viruses; Riboviria; Orthornavirae; Kitrinoviricota; Alsuviricetes; Martellivirales; Togaviridae; Alphavirus (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"equine_infectious_anemia|\beiav\b", re.IGNORECASE),
        "Viruses; Riboviria; Pararnavirae; Artverviricota; Revtraviricetes; Ortervirales; Retroviridae; Lentivirus (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"gag/pol|gag/pro|gp_knot", re.IGNORECASE),
        "Viruses; Riboviria; Pararnavirae; Artverviricota; Revtraviricetes; Ortervirales; Retroviridae (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"upsk_rna|upd-pk|tls-pk|transfer_rna-like", re.IGNORECASE),
        "Viruses; Riboviria; Orthornavirae; Kitrinoviricota (plant +ssRNA virus 3' UTR element; inferred from Rfam metadata)",
    ),
    (
        re.compile(r"lacto-phage|phage|bacteriophage", re.IGNORECASE),
        "Viruses; Duplodnaviria; Heunggongvirae; Uroviricota; Caudoviricetes (inferred from Rfam metadata)",
    ),
    (
        re.compile(r"hairpin-meta", re.IGNORECASE),
        "Viruses; Riboviria (virus-like metatranscriptome satellite/ribozyme RNA; inferred from Rfam metadata)",
    ),
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dest: Path, force: bool = False) -> bool:
    """Download ``url`` to ``dest`` atomically if missing or ``force=True``.

    Returns True if downloaded in this invocation, False if reused existing file.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return False
    part = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "virdec-fetch-rfam/0.1"})
    with urllib.request.urlopen(req, timeout=120) as resp, part.open("wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    if part.stat().st_size == 0:
        part.unlink(missing_ok=True)
        raise RuntimeError(f"Downloaded empty file from {url}")
    part.replace(dest)
    return True


def parse_readme_release(readme_path: Path, stats_path: Path) -> dict[str, Any]:
    text = readme_path.read_text(encoding="utf-8", errors="replace")
    m_rel = re.search(r"^Release\s+([0-9]+\.[0-9]+(?:\.[0-9]+)?)", text, re.MULTILINE)
    version = m_rel.group(1) if m_rel else "unknown"
    m_cnt = re.search(r"Rfam\s+[0-9.]+\s+contains\s+([0-9]+)\s+families", text)
    expected_families = int(m_cnt.group(1)) if m_cnt else None

    release_date_mmyy = ""
    if stats_path.exists():
        for line in stats_path.read_text(encoding="utf-8", errors="replace").splitlines():
            parts = line.split("\t")
            if len(parts) >= 3 and parts[0].strip() == version:
                release_date_mmyy = parts[1].strip()
                if expected_families is None and parts[2].strip().isdigit():
                    expected_families = int(parts[2].strip())

    return {
        "version": version,
        "release_date_mmyy": release_date_mmyy,
        "expected_total_families": expected_families,
    }


def compute_seed_avg_pid(aligned_seqs: list[str]) -> float:
    """Compute exact mean pairwise % identity (Easel/Infernal ``esl-alistat`` definition).

    For each pair (A, B): uppercase, T->U, denominator = min(ungapped_len(A), ungapped_len(B)),
    numerator = identical non-gap columns across A and B. Single-sequence alignments return 100.0.
    """
    n = len(aligned_seqs)
    if n <= 1:
        return 100.0
    width = len(aligned_seqs[0])
    # Convert to uint8 matrix for fast vectorized pairwise comparison
    arr = np.empty((n, width), dtype=np.uint8)
    for i, s in enumerate(aligned_seqs):
        norm = s.upper().replace("T", "U")
        if len(norm) != width:
            raise ValueError(f"Inconsistent Stockholm alignment length: {len(norm)} != {width}")
        arr[i] = np.frombuffer(norm.encode("latin-1"), dtype=np.uint8)

    is_res = (arr != ord("-")) & (arr != ord(".")) & (arr != ord("_")) & (arr != ord("~"))
    lengths = is_res.sum(axis=1).astype(np.float64)

    total_pid = 0.0
    pair_count = 0
    for i in range(n - 1):
        both_res = is_res[i] & is_res[i + 1 :]
        matches = ((arr[i] == arr[i + 1 :]) & both_res).sum(axis=1).astype(np.float64)
        denom = np.minimum(lengths[i], lengths[i + 1 :])
        valid = denom > 0
        pids = np.where(valid, (matches / np.where(valid, denom, 1.0)) * 100.0, 0.0)
        total_pid += float(pids.sum())
        pair_count += n - 1 - i

    return round(total_pid / pair_count, 2) if pair_count > 0 else 100.0


def iter_stockholm_blocks(seed_gz_path: Path):
    """Yield (rfam_acc, raw_block_bytes, metadata_dict, aligned_seqs) from ``Rfam.seed.gz``."""
    with gzip.open(seed_gz_path, "rb") as f:
        block_lines: list[bytes] = []
        for raw_line in f:
            if not block_lines and not raw_line.strip():
                continue
            block_lines.append(raw_line)
            if raw_line.strip() == b"//":
                raw_block = b"".join(block_lines)
                block_lines = []
                acc = ""
                wk_list: list[str] = []
                rt_list: list[str] = []
                pi_val = ""
                seq_chunks: dict[str, list[str]] = {}
                for bl in raw_block.splitlines():
                    line = bl.decode("latin-1")
                    if not line or line == "//":
                        continue
                    if line.startswith("#=GF "):
                        tag = line[5:7]
                        val = line[8:].strip()
                        if tag == "AC":
                            acc = val
                        elif tag == "WK":
                            wk_list.append(val)
                        elif tag == "RT":
                            rt_list.append(val)
                        elif tag == "PI":
                            pi_val = val
                    elif line.startswith("#"):
                        continue
                    else:
                        parts = line.split(None, 1)
                        if len(parts) == 2:
                            seq_name, seq_str = parts[0], parts[1].strip()
                            seq_chunks.setdefault(seq_name, []).append(seq_str)
                aligned_seqs = ["".join(chunks) for chunks in seq_chunks.values()]
                meta = {
                    "wk": " ".join(wk_list),
                    "rt": " ".join(rt_list),
                    "pi": pi_val,
                }
                yield acc, raw_block, meta, aligned_seqs


def dominant_viral_lineage(lineages: list[str]) -> str:
    """Compute the deepest shared or majority taxonomic prefix among viral NCBI lineages."""
    if not lineages:
        return ""
    split_lins = [
        [tok.strip().rstrip(".") for tok in lin.split(";") if tok.strip()] for lin in lineages
    ]
    # Majority prefix up to depth 7 (e.g., Viruses; Realm; Kingdom; Phylum; Class; Order; Family)
    prefix: list[str] = []
    for depth in range(7):
        candidates = [sl[depth] for sl in split_lins if len(sl) > depth]
        if not candidates:
            break
        top_taxon, top_count = Counter(candidates).most_common(1)[0]
        if top_count / len(split_lins) >= 0.60:
            prefix.append(top_taxon)
        else:
            break
    return "; ".join(prefix) if prefix else "; ".join(split_lins[0][:4])


def classify_family(
    acc: str,
    rfam_id: str,
    desc: str,
    comment: str,
    ftype: str,
    clan_acc: str,
    wk: str,
    dom_counts: Counter[str],
) -> tuple[bool, str, bool, str]:
    """Classify an Rfam family into viral/non-viral with category, ambiguity flag, and note.

    Returns ``(is_viral, viral_category, ambiguous_flag, classification_evidence)``.
    """
    if acc in EXPLICIT_NON_VIRAL_EXCLUSIONS:
        return False, "", False, EXPLICIT_NON_VIRAL_EXCLUSIONS[acc]

    total_ncbi = sum(dom_counts.values())
    viral_ncbi = dom_counts["Viruses"] + dom_counts["Viroids"]
    viral_frac = (viral_ncbi / total_ncbi) if total_ncbi > 0 else 0.0

    if acc in CANONICAL_VIROID_FAMILIES:
        return True, "canonical_viroid", False, CANONICAL_VIROID_FAMILIES[acc]

    if acc in CANONICAL_PHAGE_FAMILIES:
        return (
            True,
            "canonical_phage",
            False,
            f"{CANONICAL_PHAGE_FAMILIES[acc]} (NCBI Viruses={viral_ncbi}/{total_ncbi})",
        )

    text_blob = f"{rfam_id} | {desc} | {wk}"
    has_viral_name = bool(VIRAL_TAXON_OR_ELEMENT_RE.search(text_blob))
    in_viral_clan = clan_acc in KNOWN_VIRAL_CLANS

    # Metatranscriptomic virus-like hairpin ribozymes (RF04190, RF04191): genuinely viral-associated
    # in Rfam 15, flagged ambiguous because host/virus assignment comes from metatranscriptomes.
    if acc in {"RF04190", "RF04191"}:
        return (
            True,
            "canonical_viral",
            True,
            "Hairpin ribozyme from virus-like metatranscriptomes (0 NCBI full_region taxids)",
        )

    # Plant satellite virus hairpin ribozyme (RF00173): 100% Viruses in family_ncbi
    if acc == "RF00173":
        return (
            True,
            "canonical_viral",
            False,
            "Plant satellite virus hairpin ribozyme (100% Viruses in family_ncbi)",
        )

    if in_viral_clan or has_viral_name:
        ev_parts: list[str] = []
        if in_viral_clan:
            ev_parts.append(f"viral clan {clan_acc}")
        if has_viral_name:
            ev_parts.append("curated viral taxon/element in ID/DE/WK")
        ev_parts.append(f"NCBI Viruses={viral_ncbi}/{total_ncbi}")
        return True, "canonical_viral", False, "; ".join(ev_parts)

    # Remaining families without explicit virus/phage name in ID/DE/WK, but >=50% Viruses in
    # Rfam's family_ncbi table (e.g., cyanophage PhotoRC-II/manA/wcaG, crAssphage Hatchet/RAGATH,
    # and prophage-borne bacterial sRNAs). Included and explicitly flagged ambiguous=True so
    # downstream splits can include or filter prophage/metagenomic families deterministically.
    if total_ncbi > 0 and viral_frac >= 0.50:
        return (
            True,
            "phage_or_prophage_enriched",
            True,
            f">=50% phage/viral NCBI species ({viral_ncbi}/{total_ncbi} = {viral_frac:.1%}) without explicit virus name in ID/DE",
        )

    return False, "", False, ""


def infer_fallback_lineage(rfam_id: str, desc: str, wk: str, comment: str) -> str:
    blob = f"{rfam_id} {desc} {wk} {comment}"
    for pattern, lineage in FALLBACK_LINEAGE_RULES:
        if pattern.search(blob):
            return lineage
    return "Viruses (inferred from Rfam metadata)"


def run_fetch_rfam(
    raw_dir: Path,
    manifest_dir: Path,
    version: str = DEFAULT_RFAM_VERSION,
    base_url: str | None = None,
    force: bool = False,
) -> dict[str, Any]:
    resolved_base = (base_url or DEFAULT_BASE_URL_TEMPLATE.format(version=version)).rstrip("/")
    raw_dir.mkdir(parents=True, exist_ok=True)
    manifest_dir.mkdir(parents=True, exist_ok=True)

    downloaded_files: list[dict[str, Any]] = []
    for rel in REQUIRED_FILES:
        url = f"{resolved_base}/{rel}"
        dest = raw_dir / rel
        fetched_now = download_file(url, dest, force=force)
        downloaded_files.append(
            {
                "relative_path": f"data/raw/rfam/{rel}",
                "url": url,
                "size_bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
                "downloaded_in_run": fetched_now,
            }
        )

    release_info = parse_readme_release(raw_dir / "README", raw_dir / "release_stats.tsv")
    if release_info["version"] != version:
        raise RuntimeError(
            f"Rfam README version {release_info['version']!r} does not match requested {version!r}"
        )

    # Load taxonomy: ncbi_id -> (species, tax_string)
    taxonomy: dict[str, tuple[str, str]] = {}
    with gzip.open(raw_dir / "database_files/taxonomy.txt.gz", "rt", encoding="latin-1") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                taxonomy[parts[0]] = (parts[1], parts[2])

    # Load family_ncbi: rfam_acc -> list[ncbi_id]
    family_ncbi: dict[str, list[str]] = defaultdict(list)
    with gzip.open(raw_dir / "database_files/family_ncbi.txt.gz", "rt", encoding="latin-1") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                family_ncbi[parts[2]].append(parts[0])

    # Load clans: clan_acc -> (clan_id, clan_desc) and rfam_acc -> clan_acc
    clan_info: dict[str, tuple[str, str]] = {}
    with gzip.open(raw_dir / "database_files/clan.txt.gz", "rt", encoding="latin-1") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 4:
                clan_info[parts[0]] = (parts[1], parts[3])

    clan_membership: dict[str, str] = {}
    with gzip.open(
        raw_dir / "database_files/clan_membership.txt.gz", "rt", encoding="latin-1"
    ) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                clan_membership[parts[1]] = parts[0]

    # Load family.txt.gz
    families: dict[str, dict[str, Any]] = {}
    with gzip.open(
        raw_dir / "database_files/family.txt.gz", "rt", encoding="utf-8", errors="replace"
    ) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 30:
                continue
            acc = parts[0]
            families[acc] = {
                "rfam_acc": acc,
                "rfam_id": parts[1],
                "description": parts[3],
                "comment": "" if parts[9] == "NULL" else parts[9],
                "num_seed": int(parts[14]),
                "num_full": int(parts[15]),
                "type": parts[18],
                "clen": int(parts[29]),
            }

    if (
        release_info["expected_total_families"] is not None
        and len(families) != release_info["expected_total_families"]
    ):
        raise RuntimeError(
            f"Parsed {len(families)} families from family.txt.gz, expected {release_info['expected_total_families']}"
        )

    # Stream Rfam.seed.gz once: compute alignment stats, classify families, and write rfam_viral.seed
    viral_seed_path = raw_dir / "rfam_viral.seed"
    viral_seed_part = viral_seed_path.with_suffix(".seed.part")
    viral_rows: list[dict[str, Any]] = []
    total_seed_blocks = 0
    written_viral_blocks = 0

    with viral_seed_part.open("wb") as seed_out:
        for acc, raw_block, seed_meta, aligned_seqs in iter_stockholm_blocks(
            raw_dir / "Rfam.seed.gz"
        ):
            total_seed_blocks += 1
            if acc not in families:
                raise RuntimeError(f"Seed alignment {acc} missing from family.txt.gz")
            fam = families[acc]
            if len(aligned_seqs) != fam["num_seed"]:
                raise RuntimeError(
                    f"{acc}: seed sequence count {len(aligned_seqs)} != family.txt num_seed {fam['num_seed']}"
                )

            clan_acc = clan_membership.get(acc, "")
            nids = family_ncbi.get(acc, [])
            dom_counts: Counter[str] = Counter()
            viral_lineages: list[str] = []
            for nid in nids:
                _sp, tstr = taxonomy.get(nid, ("", "UNKNOWN"))
                top_dom = tstr.split(";")[0].strip().rstrip(".")
                dom_counts[top_dom] += 1
                if top_dom in {"Viruses", "Viroids"}:
                    viral_lineages.append(tstr)

            is_viral, category, is_ambiguous, evidence = classify_family(
                acc=acc,
                rfam_id=fam["rfam_id"],
                desc=fam["description"],
                comment=fam["comment"],
                ftype=fam["type"],
                clan_acc=clan_acc,
                wk=seed_meta["wk"],
                dom_counts=dom_counts,
            )
            if not is_viral:
                continue

            seed_out.write(raw_block)
            written_viral_blocks += 1

            seed_length = len(aligned_seqs[0]) if aligned_seqs else 0
            avg_pid = compute_seed_avg_pid(aligned_seqs)
            lineage = dominant_viral_lineage(viral_lineages)
            if not lineage:
                lineage = infer_fallback_lineage(
                    fam["rfam_id"], fam["description"], seed_meta["wk"], fam["comment"]
                )

            viral_rows.append(
                {
                    "rfam_acc": acc,
                    "rfam_id": fam["rfam_id"],
                    "description": fam["description"],
                    "type": fam["type"],
                    "clan_acc": clan_acc,
                    "num_seed": fam["num_seed"],
                    "seed_length": seed_length,
                    "cm_clen": fam["clen"],
                    "avg_pid": f"{avg_pid:.2f}",
                    "tax_lineage": lineage,
                    "viral_ncbi_taxa": dom_counts["Viruses"] + dom_counts["Viroids"],
                    "total_ncbi_taxa": sum(dom_counts.values()),
                    "viral_category": category,
                    "ambiguous_flag": "true" if is_ambiguous else "false",
                    "classification_evidence": evidence,
                }
            )

    if total_seed_blocks != len(families):
        viral_seed_part.unlink(missing_ok=True)
        raise RuntimeError(
            f"Rfam.seed.gz block count {total_seed_blocks} != family.txt count {len(families)}"
        )
    viral_seed_part.replace(viral_seed_path)

    # Sort deterministically by rfam_acc
    viral_rows.sort(key=lambda r: r["rfam_acc"])

    # Verify extracted rfam_viral.seed block count matches viral_rows
    verify_blocks = 0
    with viral_seed_path.open("rb") as vf:
        for bl in vf:
            if bl.startswith(b"#=GF AC"):
                verify_blocks += 1
    if verify_blocks != len(viral_rows) or verify_blocks != written_viral_blocks:
        raise RuntimeError(
            f"Verification failed on rfam_viral.seed: {verify_blocks} blocks != {len(viral_rows)} rows"
        )

    tsv_path = manifest_dir / "rfam_viral_families.tsv"
    fieldnames = [
        "rfam_acc",
        "rfam_id",
        "description",
        "type",
        "clan_acc",
        "num_seed",
        "seed_length",
        "cm_clen",
        "avg_pid",
        "tax_lineage",
        "viral_ncbi_taxa",
        "total_ncbi_taxa",
        "viral_category",
        "ambiguous_flag",
        "classification_evidence",
    ]
    with tsv_path.open("w", encoding="utf-8", newline="\n") as out_tsv:
        writer = csv.DictWriter(out_tsv, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(viral_rows)

    by_category = Counter(r["viral_category"] for r in viral_rows)
    by_type = Counter(r["type"] for r in viral_rows)
    by_clan = Counter(r["clan_acc"] for r in viral_rows if r["clan_acc"])
    unambiguous_rows = [r for r in viral_rows if r["ambiguous_flag"] == "false"]
    twilight_all = sum(1 for r in viral_rows if float(r["avg_pid"]) < 55.0)
    twilight_canonical = sum(1 for r in unambiguous_rows if float(r["avg_pid"]) < 55.0)

    manifest: dict[str, Any] = {
        "dataset": "Rfam",
        "release_version": release_info["version"],
        "release_date_mmyy": release_info["release_date_mmyy"],
        "source_base_url": resolved_base,
        "generated_at_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "total_rfam_families": len(families),
        "viral_families_summary": {
            "total_included": len(viral_rows),
            "canonical_unambiguous_count": len(unambiguous_rows),
            "ambiguous_flagged_count": len(viral_rows) - len(unambiguous_rows),
            "total_seed_sequences": sum(int(r["num_seed"]) for r in viral_rows),
            "canonical_seed_sequences": sum(int(r["num_seed"]) for r in unambiguous_rows),
            "twilight_zone_lt55_pid_all": twilight_all,
            "twilight_zone_lt55_pid_canonical": twilight_canonical,
            "counts_by_category": dict(sorted(by_category.items())),
            "counts_by_type": dict(sorted(by_type.items(), key=lambda kv: (-kv[1], kv[0]))),
            "counts_by_clan": {
                cl: {
                    "count": cnt,
                    "clan_id": clan_info.get(cl, ("", ""))[0],
                    "clan_description": clan_info.get(cl, ("", ""))[1],
                }
                for cl, cnt in sorted(by_clan.items())
            },
            "families_without_clan": sum(1 for r in viral_rows if not r["clan_acc"]),
            "avg_pid_definition": (
                "Mean pairwise % identity on Rfam.seed.gz Stockholm alignment "
                "(matches / min(ungapped_len_A, ungapped_len_B) * 100, T->U normalized)"
            ),
        },
        "explicit_non_viral_exclusions": EXPLICIT_NON_VIRAL_EXCLUSIONS,
        "raw_downloads": downloaded_files,
        "derived_files": [
            {
                "relative_path": "data/raw/rfam/rfam_viral.seed",
                "size_bytes": viral_seed_path.stat().st_size,
                "sha256": sha256_file(viral_seed_path),
                "stockholm_alignments": verify_blocks,
            },
            {
                "relative_path": "data/manifests/rfam_viral_families.tsv",
                "size_bytes": tsv_path.stat().st_size,
                "sha256": sha256_file(tsv_path),
                "rows": len(viral_rows),
            },
        ],
    }

    manifest_path = manifest_dir / "rfam_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=False) + "\n", encoding="utf-8"
    )
    return manifest


def main(argv: list[str] | None = None) -> int:
    repo_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--version",
        default=DEFAULT_RFAM_VERSION,
        help=f"Pinned Rfam release version (default: {DEFAULT_RFAM_VERSION})",
    )
    parser.add_argument(
        "--base-url",
        default=None,
        help="Override Rfam FTP base URL (defaults to EBI versioned release directory)",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=repo_root / "data" / "raw" / "rfam",
        help="Target directory for raw Rfam downloads",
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

    manifest = run_fetch_rfam(
        raw_dir=args.raw_dir,
        manifest_dir=args.manifest_dir,
        version=args.version,
        base_url=args.base_url,
        force=args.force,
    )
    summary = manifest["viral_families_summary"]
    print(
        f"Rfam {manifest['release_version']} ({manifest['release_date_mmyy']}): "
        f"{manifest['total_rfam_families']} total families -> "
        f"{summary['total_included']} viral/phage/viroid families "
        f"({summary['canonical_unambiguous_count']} canonical, "
        f"{summary['ambiguous_flagged_count']} flagged ambiguous/prophage-enriched)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
