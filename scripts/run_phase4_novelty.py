#!/usr/bin/env python3
"""Run and replay the frozen Phase 4 artifact and literature screens."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import shlex
import subprocess
import sys
import time
from collections import Counter, defaultdict
from datetime import UTC, datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from Bio import AlignIO, SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Seq import Seq

from virdec.falsify.artifacts import (
    ADAPTER_PANEL,
    BLAST_ARGS,
    DUST_ARGS,
    blast_short,
    dna,
    dust_screen,
    fasta,
    homopolymers,
    pair_in_row,
    tandem_repeat,
)

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RUN = Path("experiments/20261226-phase4-novelty")
DISCOVER = ROOT / "experiments/20261226-h2-discover-candidates/outputs"
CATALOG = ROOT / "experiments/20261226-h2-catalog-v2/outputs"
REFSEQ = ROOT / "data/raw/refseq_viral"
INDEX = ROOT / "data/manifests/refseq_tier1_index.tsv.gz"
PRIMARY = {"A107": 160, "A238": 339, "A424": 19, "A462": 14, "A602": 11}
CONTROLS = {"A118": 44, "A418": 13, "A144": 204, "A152": 197}
FAMILIES = PRIMARY | CONTROLS
END = "2026-12-26"
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EUROPE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
CROSSREF = "https://api.crossref.org/works"
TOPICS = {
    "internal_rdrp": (
        ('Leviviricetes|Leviviridae|Fiersviridae|Steitzviridae|Norzivirales|Timlovirales|'
        'ssRNA phage|RNA bacteriophage|RNA phage'),
        ('RNA structure|secondary structure|structured RNA|stem loop|stem-loop|hairpin|'
        'replicase binding|packaging signal|RNA fold|cis-acting'),
        'replicase|polymerase|RdRp|genomic RNA|genome',
    ),
    "model_phage": (
        'bacteriophage|phage|coliphage', 'MS2|Qbeta|Qβ|PP7|AP205|Fiersviridae',
        ('RNA structure|secondary structure|RNA fold|packaging signal|min jou|operator|'
        'stem-loop|genomic RNA|M-site|S-site|pseudouridine'),
    ),
    "prior_catalogs": (
        'Leviviricetes|RNA virome|RNA bacteriophage|ssRNA phage|viruses and phages',
        'metatranscriptomic|Callanan|Neri|Fremin|candidate structured RNAs|RNAVirus',
    ),
    "author_groups": (
        'Leviviricetes|Leviviridae|Fiersviridae|RNA bacteriophage|MS2|Qbeta|PP7|AP205',
        'RNA structure|structured RNA|RNA fold|packaging signal|replicase|stem-loop|hairpin',
        'Weinberg|Breaker|Rivas|Turner|Stockley',
    ),
    "older_comparators": (
        'MS2|Qbeta|Qβ|PP7|AP205', ('M-site|S-site|Min Jou|packaging signal|'
        'replicase binding|RNA operator|genomic RNA'),
    ),
}
CROSSREF_TOPICS = {
    "internal_rdrp": "Leviviricetes ssRNA bacteriophage replicase genomic RNA secondary structure",
    "model_phage": "bacteriophage MS2 Qbeta PP7 AP205 RNA hairpin packaging translation operator",
    "prior_catalogs": "Callanan Neri Fremin RNA bacteriophage metatranscriptome structured RNAs",
    "author_groups": "Leviviridae RNA structure Weinberg Breaker Rivas Turner Stockley",
    "older_comparators": "Qbeta M-site S-site MS2 Min Jou PP7 AP205 RNA replicase binding",
}
CANONICAL_ACCESSIONS = {
    "MS2": "NC_001417.2", "Qbeta": "NC_001890.1", "PP7": "NC_001628.1",
    "AP205": "NC_002700.2",
}
# Published coordinates are one-based inclusive, in the source reference variant.
NUCLEOTIDE_REFERENCES = {
    "MS2_publication": "V00642.1", "PP7_publication": "X80191.1", "Cute": "OP321095.1",
}


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, ensure_ascii=False) + "\n")


def tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                key: json.dumps(value, sort_keys=True) if isinstance(value, (dict, list)) else value
                for key, value in row.items()
            })


def get(url, params=None, *, json_response=True):
    full_url = url if params is None else f"{url}?{urlencode(params)}"
    request = Request(full_url, headers={"User-Agent": "virdec-phase4-literature-audit/1.0"})
    log = {"url": full_url, "params": params, "requested_at_utc": datetime.now(UTC).isoformat()}
    try:
        with urlopen(request, timeout=18) as response:
            log["http_status"] = response.status
            body = response.read()
            log["body_sha256"] = hashlib.sha256(body).hexdigest()
            data = json.loads(body) if json_response else body.decode()
    except HTTPError as error:
        log.update(http_status=error.code, error=f"{type(error).__name__}: {error}")
        return log, None
    except (URLError, TimeoutError, OSError, ValueError) as error:
        log.update(error=f"{type(error).__name__}: {error}")
        log.setdefault("http_status", None)
        return log, None
    return log, data


def boolean_query(groups, field):
    return " AND ".join(
        "(" + " OR ".join(f'"{term}"{field}' for term in group.split("|")) + ")"
        for group in groups
    )


def search_ncbi(topic, db, groups, first):
    query = f'{boolean_query(groups, "[All Fields]")} AND ("{first}"[PDAT] : "{END}"[PDAT])'
    pages = []
    ids = []
    total = None
    for offset in range(0, 10000, 500):
        log, data = get(NCBI + "esearch.fcgi", {
            "db": db, "term": query, "retmode": "json", "retstart": offset, "retmax": 500,
        })
        pages.append(log)
        if data is None or "esearchresult" not in data:
            if data is not None:
                log["api_error"] = data
            break
        result = data["esearchresult"]
        page_ids = result.get("idlist", [])
        total = int(result["count"])
        log.update(returned_ids=page_ids, query_translation=result.get("querytranslation"),
                   warnings=result.get("warninglist"), api_errors=result.get("errorlist"))
        ids.extend(page_ids)
        if len(ids) >= total or not page_ids:
            break
        time.sleep(0.35)
    return {
        "topic": topic, "provider": db, "query": query, "hit_count": total, "pages": pages,
        "all_returned_ids": ids, "complete": total is not None and len(set(ids)) == total,
    }


def search_europe(topic, groups, first, preprints=False):
    # Restrict by title/abstract to keep full-text incidental mentions out of this sweep.
    query = f'TITLE_ABS:({boolean_query(groups, "")}) AND FIRST_PDATE:[{first} TO {END}]'
    if preprints:
        query += " AND SRC:PPR"
    pages = []
    cursor = "*"
    total = None
    records = []
    for _ in range(20):
        log, data = get(EUROPE + "search", {
            "query": query, "format": "json", "pageSize": 100, "cursorMark": cursor,
        })
        pages.append(log)
        if data is None:
            break
        page = data["resultList"]["result"]
        total = data["hitCount"]
        log["returned_ids"] = [row["id"] for row in page]
        records.extend(page)
        next_cursor = data.get("nextCursorMark")
        if len(records) >= total or not next_cursor or next_cursor == cursor:
            break
        cursor = next_cursor
    return {
        "topic": topic, "provider": "europe_pmc_preprints" if preprints else "europe_pmc",
        "query": query, "hit_count": total, "pages": pages, "all_returned_records": records,
        "complete": total is not None and len(records) == total,
    }


def search_crossref(topic, first, preprints=False):
    query = CROSSREF_TOPICS[topic]
    filters = f"from-pub-date:{first},until-pub-date:{END}"
    if preprints:
        filters += ",type:posted-content"
    log, data = get(CROSSREF, {"query.bibliographic": query, "filter": filters, "rows": 75})
    records = []
    total = None
    if data is not None:
        total = data["message"]["total-results"]
        for row in data["message"]["items"]:
            records.append({
                "doi": row.get("DOI"), "title": row.get("title"), "score": row.get("score"),
                "published": row.get("published"), "type": row.get("type"),
            })
    return {
        "topic": topic, "provider": "crossref_preprints" if preprints else "crossref",
        "query": query, "hit_count": total, "pages": [log], "all_returned_records": records,
        "complete": total is not None and total == len(records), "relevance_page_limit": 75,
    }


def ncbi_summaries(searches, db):
    ids = sorted({uid for s in searches if s["provider"] == db for uid in s["all_returned_ids"]})
    pages = []
    for start in range(0, len(ids), 100):
        time.sleep(0.35)
        log, data = get(NCBI + "esummary.fcgi", {
            "db": db, "retmode": "json", "id": ",".join(ids[start:start + 100]),
        })
        if data is not None:
            result = data.get("result", {})
            log["api_error"] = data.get("error")
            log["records"] = [
                {k: result[uid].get(k) for k in (
                    "uid", "title", "articleids", "pubdate", "source", "fulljournalname", "error"
                )}
                for uid in result.get("uids", [])
            ]
        pages.append(log)
    return pages


def literature_archive():
    searches = []
    for topic, groups in TOPICS.items():
        first = {
            "older_comparators": "1975-01-01", "prior_catalogs": "2020-01-01",
        }.get(topic, "2023-01-01")
        searches.append(search_ncbi(topic, "pubmed", groups, first))
        time.sleep(0.35)
        searches.append(search_ncbi(topic, "pmc", groups, first))
        time.sleep(0.35)
        searches.append(search_europe(topic, groups, first))
        searches.append(search_crossref(topic, first))
        if topic in {"internal_rdrp", "model_phage", "author_groups"}:
            searches.append(search_europe(topic, groups, first, preprints=True))
            searches.append(search_crossref(topic, first, preprints=True))
    # The server API supports dates and DOI lookups, without a topic search field.
    server_requests = []
    for server in ("biorxiv", "medrxiv"):
        log, data = get(f"https://api.biorxiv.org/details/{server}/2026-12-25/{END}/0")
        if data is not None:
            log["messages"] = data.get("messages")
            log["returned_records"] = [
                {key: record.get(key) for key in ("doi", "title", "date", "version")}
                for record in data.get("collection", [])
            ]
        server_requests.append(log)
    accessions = {}
    for name, accession in NUCLEOTIDE_REFERENCES.items():
        log, data = get(NCBI + "efetch.fcgi", {
            "db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text",
        }, json_response=False)
        if data and data.startswith(">"):
            log["fasta"] = data
        elif data is not None:
            log["api_error"] = data[:500]
        accessions[name] = log
        time.sleep(0.35)
    log, data = get("https://www.rcsb.org/fasta/entry/8TOC/display", json_response=False)
    if data and data.startswith(">"):
        log["fasta"] = data
    accessions["AP205_PDB_8TOC"] = log
    return {
        "searches": searches, "pubmed_summaries": ncbi_summaries(searches, "pubmed"),
        "pmc_summaries": ncbi_summaries(searches, "pmc"), "preprint_server_requests": server_requests,
        "sequence_sources": accessions,
    }


def load_frozen():
    grammar = json.loads((CATALOG / "grammar_rules_catalog.json").read_text())["families"]
    catalog = {row["id"]: row for row in tsv(CATALOG / "candidate_catalog_v2.tsv")}
    families = {}
    for family, size in FAMILIES.items():
        alignment = AlignIO.read(DISCOVER / "alignments" / f"{family}.sto", "stockholm")
        loci = grammar[family]["loci"]
        keys = {f"{family}::{seq.id}" for seq in alignment}
        if keys != loci.keys() or len(alignment) != size or int(catalog[family]["n_seqs_nr98"]) != size:
            raise ValueError(f"Frozen membership mismatch: {family}")
        families[family] = []
        for seq in alignment:
            aligned = str(seq.seq)
            ungapped = dna(re.sub(r"[.\-~]", "", aligned))
            key = f"{family}::{seq.id}"
            metadata = loci[key]
            if len(ungapped) != metadata["end"] - metadata["start"]:
                raise ValueError(f"Frozen locus length mismatch: {key}")
            families[family].append({
                "family": family, "row": seq.id, "key": key, "aligned": aligned, "sequence": ungapped,
                "target": metadata["target"], "start": metadata["start"], "end": metadata["end"],
                "strand": metadata["strand"],
            })
    return families, catalog


def read_refseq(accessions):
    with gzip.open(INDEX, "rt") as handle:
        index = {
            row["accession"]: row for row in csv.DictReader(handle, delimiter="\t")
            if row["accession"] in accessions
        }
    genomes = {
        seq.id: str(seq.seq) for seq in SeqIO.parse(REFSEQ / "tier1_genomes.fna", "fasta")
        if seq.id in accessions
    }
    cds = defaultdict(list)
    with (REFSEQ / "tier1_cds.gff3").open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            accession, _, kind, start, end, _, strand, phase, attributes = line.rstrip().split("\t")
            if accession in accessions and kind == "CDS":
                cds[accession].append({
                    "start": int(start) - 1, "end": int(end), "strand": strand, "phase": phase,
                    **dict(field.split("=", 1) for field in attributes.split(";")),
                })
    records = {}
    # Filter GenBank flat-file blocks by their VERSION before parsing features.
    with gzip.open(REFSEQ / "viral.1.genomic.gbff.gz", "rt", encoding="utf-8") as handle:
        accession = None
        block = []
        for line in handle:
            if line.startswith("VERSION "):
                accession = line.split()[1]
            if accession is None or accession in accessions:
                block.append(line)
            if line.startswith("//"):
                if accession in accessions:
                    records[accession] = SeqIO.read(io.StringIO("".join(block)), "genbank")
                if accessions == records.keys():
                    break
                accession = None
                block = []
    if index.keys() != accessions or genomes.keys() != accessions or records.keys() != accessions:
        raise ValueError("One or more frozen accessions are absent from the RefSeq 238 inputs")
    return index, genomes, cds, records


def overlap(start, end, other_start, other_end):
    return max(0, min(end, other_end) - max(start, other_start))


def protein_feature(features, product_id):
    matches = [f for f in features if f.type == "CDS" and product_id in f.qualifiers.get(
        "protein_id", []
    )]
    if len(matches) != 1:
        raise ValueError(f"GenBank CDS does not uniquely match GFF3 protein {product_id}")
    return matches[0]


def protein_span(parts, origin):
    return [[(start - origin) // 3 + 1, (end - origin - 1) // 3 + 1] for start, end in parts]


def map_cds(locus, features, record, genome, stage1):
    start, end = locus["start"], locus["end"]
    overlapping = [c for c in features if overlap(start, end, c["start"], c["end"])]
    rdrps = [
        c for c in overlapping if re.search(r"polymerase|replicase", c["product"], re.IGNORECASE)
        and not re.search(r"hypothetical|maturation|coat|lysis", c["product"], re.IGNORECASE)
    ]
    reasons = []
    if stage1:
        reasons.append("stage1_overlap")
    if len(overlapping) != 1:
        reasons.append("cds_overlap_count_not_one")
    if len(rdrps) != 1:
        return {"overlapping_cds": overlapping, "clean_exclusions": reasons + ["no_unique_rdrp"]}
    cds = rdrps[0]
    if cds["strand"] != "+" or locus["strand"] != "+":
        return {"overlapping_cds": overlapping, "clean_exclusions": reasons + ["non_plus_strand"]}
    p = protein_feature(record.features, cds["protein_id"])
    partial = cds.get("partial") == "true"
    if len(p.location.parts) != 1:
        return {"overlapping_cds": overlapping, "clean_exclusions": reasons + ["multipart_rdrp"]}
    if cds["phase"] != "0" or cds["codon_start"] != "1":
        reasons.append("uncertain_frame")
    if partial:
        reasons.append("partial_rdrp")
    if start < cds["start"] or end > cds["end"]:
        reasons.append("noncoding_overhang")
    origin = cds["start"] + int(cds["codon_start"]) - 1
    nt = genome[origin:cds["end"]]
    protein = str(Seq(nt[:len(nt) // 3 * 3]).translate(table=int(cds["transl_table"])))
    # GenBank records may annotate an alternative start as initiator methionine.
    annotated = p.qualifiers["translation"][0]
    translated = protein.removesuffix("*")
    if translated != annotated and translated[1:] != annotated[1:]:
        reasons.append("translation_annotation_disagreement")
    coding_start = max(start, origin)
    coding_end = min(end, origin + 3 * len(annotated))
    motifs = {}
    for feature in record.features:
        note = " ".join(feature.qualifiers.get("note", []))
        label = re.search(r"conserved polymerase motif ([ABC])\b", note)
        if not label or not feature.location:
            continue
        parts = [[int(part.start), int(part.end)] for part in feature.location.parts]
        if not all(cds["start"] <= left < right <= cds["end"] for left, right in parts):
            continue
        aa = protein_span(parts, origin)
        motifs[label[1]] = {
            "genome_intervals_0based": parts, "aa_intervals_1based": aa,
            "peptides": [annotated[a - 1:b] for a, b in aa],
            "overlap_nt": sum(overlap(start, end, a, b) for a, b in parts),
            "nearest_nt_distance": min(max(0, a - end, start - b) for a, b in parts),
            "db_xrefs": feature.qualifiers.get("db_xref", []),
        }
    complete_start = (coding_start - origin + 2) // 3
    complete_end = (coding_end - origin) // 3
    return {
        "overlapping_cds": overlapping, "clean_exclusions": reasons,
        "rdrp_protein_id": cds["protein_id"], "rdrp_start": cds["start"], "rdrp_end": cds["end"],
        "rdrp_aa_length": len(annotated), "rdrp_partial": partial,
        "start_from_rdrp_5p_nt": start - cds["start"], "end_to_rdrp_3p_nt": cds["end"] - end,
        "rdrp_locus_aa": protein_span([(coding_start, coding_end)], origin)[0]
        if coding_end > coding_start else None,
        "covered_complete_codons_translation": annotated[complete_start:complete_end],
        "cdd_motifs": motifs, "gdd_aa": [m.start() + 1 for m in re.finditer("GDD", annotated)],
        "dxxxxd_aa": [m.start() + 1 for m in re.finditer(r"(?=D....D)", annotated)],
        "sgxxxt_aa": [m.start() + 1 for m in re.finditer(r"(?=SG...T)", annotated)],
    }


def provenance(record, index, features):
    annotation = record.annotations
    source = next(f.qualifiers for f in record.features if f.type == "source")
    comment = annotation.get("comment", "")
    references = [
        {"title": r.title, "pmid": r.pubmed_id, "journal": r.journal, "authors": r.authors}
        for r in annotation.get("references", [])
    ]
    extraction_text = " ".join((
        record.description, index["organism"], annotation["source"], comment,
        " ".join(v for values in source.values() for v in values),
    ))
    quality = []
    for flag, pattern in {
        "unverified": r"\bunverified\b", "synthetic": r"\bsynthetic\b",
        "chimeric": r"\bchimer(?:a|ic|ism)\b", "partial_record": r"\bpartial\b",
    }.items():
        if re.search(pattern, extraction_text, re.IGNORECASE):
            quality.append(flag)
    context = []
    for flag, pattern in {
        "metagenome_assembled": r"\bmetagenom(?:e|ic)[ -]assembled\b|\bMAG\b",
        "environmental": r"\benvironmental(?:[ _-]sample)?\b",
        "metatranscriptome": r"\bmetatranscriptom\w*\b",
        "provisional_refseq": r"\bPROVISIONAL REFSEQ\b",
    }.items():
        if re.search(pattern, extraction_text, re.IGNORECASE) or flag in source:
            context.append(flag)
    projects = db_links(record, "BioProject")
    if "PRJNA485481" in projects:
        context.append("refseq_umbrella_project_PRJNA485481")
    if any(r["pmid"] == "36174579" or "expansion of the global rna virome" in r["title"].lower()
           for r in references):
        context.append("Neri_2022_reference")
    assembly = annotation.get("structured_comment", {}).get("Assembly-Data", {})
    copied = re.search(r"reference sequence is identical to ([A-Z0-9_.]+)", comment, re.IGNORECASE)
    return {
        "refseq_title": record.description, "refseq_source": annotation["source"],
        "organism": index["organism"], "tax_class": index["tax_class"], "tax_family": index["family"],
        "assembly_accession": index["assembly_accession"], "bioprojects": projects,
        "genbank_source_accession": copied[1].rstrip(".") if copied else None,
        "source_qualifiers": source, "refseq_references": references, "assembly_data": dict(assembly),
        "record_flags": quality, "provenance_flags": context,
        "other_or_rdrp_partial_cds_count": sum(c.get("partial") == "true" for c in features),
    }


def stage1_overlaps():
    by_key = defaultdict(list)
    for row in tsv(CATALOG / "stage1_recruit_overlaps.tsv"):
        if row["nr98"] == "True" and float(row["evalue"]) <= 0.01:
            by_key[f'{row["cluster_id"]}::{row["key"]}'].append(row)
    return by_key


def supported_pairs(family):
    pairs = []
    for row in tsv(CATALOG / "rscape_significant_pairs.tsv"):
        if row["id"] != family or row["in_supplied"] != "True" or float(row["E-value"]) >= 0.05:
            continue
        pairs.append({
            "left": int(row["left"]), "right": int(row["right"]), "evalue": float(row["E-value"]),
            "canonical_pct": float(row["canonical_pct"]),
            "passes_adr_pair_filters": int(row["d"]) > 3 and float(row["canonical_pct"]) >= 60,
        })
    return pairs


def flags_for_locus(locus, dust, hits, metadata, coding):
    length = len(locus["sequence"])
    tandem = tandem_repeat(locus["sequence"])
    homopolymer = homopolymers(locus["sequence"])
    flagged_hits = [hit for hit in hits if hit["flag"]]
    sequence_flags = bool(dust["flag_dust"] or tandem or homopolymer or flagged_hits)
    quality_flags = bool(metadata["record_flags"] or coding.get("rdrp_partial"))
    context_flags = bool(metadata["provenance_flags"] or metadata["other_or_rdrp_partial_cds_count"])
    intervals = {
        "dust": dust["dust_intervals"] if dust["flag_dust"] else [],
        "tandem": [[tandem.start, tandem.end]] if tandem else [],
        "homopolymer": [(run["start"], run["end"]) for run in homopolymer],
        "adapter": [(h["qstart"] - 1, h["qend"]) for h in flagged_hits],
    }
    return {
        **dust, "flag_tandem": tandem is not None,
        "tandem_worst": tandem.report(length) if tandem else None,
        "flag_homopolymer": bool(homopolymer), "homopolymer_runs": homopolymer,
        "flag_adapter": bool(flagged_hits), "adapter_hsps": hits,
        "flag_record_quality": quality_flags, "flag_provenance_context": context_flags,
        "flag_sequence": sequence_flags, "flag_sequence_or_record_quality": sequence_flags
        or quality_flags, "flag_any_screen_or_context": sequence_flags or quality_flags or context_flags,
        "sequence_flag_intervals": intervals,
    }


def map_pairs(locus, flags, pairs):
    result = []
    for pair in pairs:
        state = pair_in_row(locus["aligned"], pair["left"], pair["right"])
        if state is None:
            continue
        offsets = state["offsets"]
        gpos1 = [
            locus["start"] + offset + 1 if locus["strand"] == "+" else locus["end"] - offset
            for offset in offsets
        ]
        result.append({
            **pair, **state, "genome_positions_1based": gpos1,
            "intersecting_flag_types": [
                flag for flag, spans in flags["sequence_flag_intervals"].items()
                if any(start <= offset < end for start, end in spans for offset in offsets)
            ],
        })
    return result


def screen_frozen(families, index, genomes, cds, records, adapters, dust, stage1):
    results = {}
    for family, loci in families.items():
        pairs = supported_pairs(family)
        result = []
        for locus in loci:
            key, accession = locus["key"], locus["target"]
            sequence = genomes[accession][locus["start"]:locus["end"]]
            if locus["strand"] == "-":
                sequence = str(Seq(sequence).reverse_complement())
            if dna(sequence) != locus["sequence"]:
                raise ValueError(f"RefSeq sequence or coordinates disagree: {key}")
            metadata = provenance(records[accession], index[accession], cds[accession])
            coding = map_cds(locus, cds[accession], records[accession], genomes[accession], stage1[key])
            flags = flags_for_locus(locus, dust[key], adapters.get(key, []), metadata, coding)
            result.append({
                "family": family, "role": "primary" if family in PRIMARY else "calibration",
                "row": locus["row"], "key": key, "accession": accession,
                "start_0based": locus["start"], "end_0based_exclusive": locus["end"],
                "strand": locus["strand"], "locus_length": len(sequence),
                **flags, "source_metadata": metadata, "cds_context": coding,
                "stage1_intersections": stage1[key], "supplied_pair_states": map_pairs(locus, flags, pairs),
            })
        results[family] = result
    return results


def summarize_loci(family, rows):
    denominator = len(rows)
    counts = {
        f"{flag}_loci": sum(row[flag] for row in rows)
        for flag in (
            "flag_dust", "flag_tandem", "flag_homopolymer", "flag_adapter", "flag_record_quality",
            "flag_provenance_context", "flag_sequence", "flag_sequence_or_record_quality",
            "flag_any_screen_or_context",
        )
    }
    pair_stats = []
    for pair in supported_pairs(family):
        states = [
            (row, state) for row in rows for state in row["supplied_pair_states"]
            if (state["left"], state["right"]) == (pair["left"], pair["right"])
        ]
        unflagged = [(row, state) for row, state in states if not row["flag_sequence_or_record_quality"]]
        canonical = sum(state["canonical"] for _, state in states)
        canonical_unflagged = sum(state["canonical"] for _, state in unflagged)
        pair_stats.append({
            **pair, "both_bases_present": len(states), "canonical_rows": canonical,
            "sequence_or_record_flagged_rows": [row["key"] for row, _ in states
                                               if row["flag_sequence_or_record_quality"]],
            "sequence_or_record_flagged_canonical_rows": [
                row["key"] for row, state in states
                if row["flag_sequence_or_record_quality"] and state["canonical"]
            ],
            "provenance_context_flagged_rows": [row["key"] for row, _ in states
                                                if row["flag_provenance_context"]],
            "flag_interval_intersections": [
                {"key": row["key"], "types": state["intersecting_flag_types"],
                 "canonical": state["canonical"]}
                for row, state in states if state["intersecting_flag_types"]
            ],
            "unflagged_both_bases_present": len(unflagged),
            "canonical_rows_after_exclusion": canonical_unflagged,
            "canonical_fraction_before_exclusion": canonical / len(states) if states else None,
            "canonical_fraction_after_exclusion": canonical_unflagged / len(unflagged)
            if unflagged else None,
        })
    return {
        "family": family, "role": rows[0]["role"], "n_nr98": denominator, **counts,
        "sequence_flagged_fraction": counts["flag_sequence_loci"] / denominator,
        "sequence_or_record_quality_flagged_fraction": counts[
            "flag_sequence_or_record_quality_loci"
        ] / denominator,
        "any_screen_or_context_flagged_fraction": counts["flag_any_screen_or_context_loci"] / denominator,
        "max_dust_masked_fraction": max(row["dust_fraction"] for row in rows),
        "dust_masked_total_nt": sum(row["dust_masked_nt"] for row in rows),
        "loci_total_nt": sum(row["locus_length"] for row in rows),
        "refseq_bioproject_locus_counts": dict(Counter(
            project for row in rows for project in row["source_metadata"]["bioprojects"] or ["missing"]
        )),
        "refseq_isolation_source_locus_counts": dict(Counter(
            source for row in rows for source in
            row["source_metadata"]["source_qualifiers"].get("isolation_source", ["missing"])
        )),
        "refseq_provenance_flag_locus_counts": dict(Counter(
            flag for row in rows for flag in row["source_metadata"]["provenance_flags"]
        )),
        "refseq_record_flag_locus_counts": dict(Counter(
            flag for row in rows for flag in row["source_metadata"]["record_flags"]
        )),
        "refseq_assembly_method_locus_counts": dict(Counter(
            row["source_metadata"]["assembly_data"].get("Assembly Method", "missing") for row in rows
        )),
        "rdrp_loci": sum("rdrp_locus_aa" in row["cds_context"] for row in rows),
        "rdrp_cdd_motif_overlap_counts": {
            label: sum(bool(row["cds_context"].get("cdd_motifs", {}).get(label, {}).get("overlap_nt"))
                       for row in rows)
            for label in "ABC"
        },
        "rdrp_cdd_motif_annotated_counts": {
            label: sum(label in row["cds_context"].get("cdd_motifs", {}) for row in rows)
            for label in "ABC"
        },
        "adr_eligible_cds_loci": sum(not row["cds_context"]["clean_exclusions"] for row in rows),
        "supplied_significant_pairs": len(pair_stats),
        "pairs_with_flagged_canonical_rows": sum(bool(pair["sequence_or_record_flagged_canonical_rows"])
                                                for pair in pair_stats),
        "pairs_with_direct_flag_interval_overlap": sum(bool(pair["flag_interval_intersections"])
                                                       for pair in pair_stats),
        "pair_sensitivity": pair_stats,
    }


def executable_version(executable):
    return subprocess.run([executable, "-version"], capture_output=True, text=True, check=True).stdout.strip()


def db_links(record, namespace):
    return sorted({
        link.split(":", 1)[1].strip() for link in record.dbxrefs
        if link.startswith(namespace + ":")
    })


def upstream_records(accessions):
    """Resolve original INSDC provenance one link beyond RefSeq TPA copies."""
    requests = []
    records = {}
    accessions = sorted(accessions)
    for offset in range(0, len(accessions), 60):
        batch = accessions[offset:offset + 60]
        log, body = get(NCBI + "efetch.fcgi", {
            "db": "nuccore", "id": ",".join(batch), "rettype": "gb", "retmode": "text",
        }, json_response=False)
        requests.append(log)
        if body is None:
            continue
        found = []
        for record in SeqIO.parse(io.StringIO(body), "genbank"):
            annotation = record.annotations
            comment = annotation.get("comment", "")
            linked = re.findall(r"DDBJ/EMBL/GenBank entr(?:y|ies)\s+([A-Z]+\d+(?:\.\d+)?)", comment)
            source = next((f.qualifiers for f in record.features if f.type == "source"), {})
            records[record.id.split(".")[0]] = {
                "accession": record.id, "title": record.description,
                "bioprojects": db_links(record, "BioProject"), "biosamples": db_links(record, "BioSample"),
                "sra_runs": db_links(record, "Sequence Read Archive"),
                "upstream_accessions": linked, "references": [
                    {"title": r.title, "pmid": r.pubmed_id, "authors": r.authors}
                    for r in annotation.get("references", [])
                ],
                "keywords": annotation.get("keywords", []),
                "environmental": "environmental_sample" in source,
                "isolation_source": source.get("isolation_source", []),
            }
            found.append(record.id)
        log["returned_accessions"] = found
        log["missing_requested_accessions"] = sorted(set(batch) - {
            accession.split(".")[0] for accession in found
        })
        time.sleep(0.35)
    return records, requests


def resolve_sources(records):
    copies = set()
    for record in records.values():
        copied = re.search(
            r"reference sequence is identical to ([A-Z0-9_.]+)", record.annotations.get("comment", ""),
            re.IGNORECASE,
        )
        if copied:
            copies.add(copied[1].rstrip(".").split(".")[0])
    first, requests = upstream_records(copies)
    sources = {uid for row in first.values() for uid in row["upstream_accessions"]}
    original, logs = upstream_records({uid.split(".")[0] for uid in sources if not uid.startswith(
        ("SRR", "ERR", "DRR")
    )})
    requests.extend(logs)
    all_genbank = first | original
    runs = sorted(
        {uid for uid in sources if uid.startswith(("SRR", "ERR", "DRR"))}
        | {uid for row in all_genbank.values() for uid in row["sra_runs"]}
    )
    run_info = {}
    for offset in range(0, len(runs), 80):
        log, body = get(NCBI + "efetch.fcgi", {
            "db": "sra", "id": ",".join(runs[offset:offset + 80]),
            "rettype": "runinfo", "retmode": "text",
        }, json_response=False)
        requests.append(log)
        if body is not None:
            found = []
            for row in csv.DictReader(io.StringIO(body)):
                if row.get("Run"):
                    found.append(row["Run"])
                    run_info[row["Run"]] = {
                        key: row[key] for key in (
                            "BioProject", "BioSample", "SRAStudy", "LibraryStrategy", "LibrarySource",
                            "ScientificName", "Study_Pubmed_id",
                        )
                    }
            log["returned_accessions"] = found
            log["missing_requested_accessions"] = sorted(set(runs[offset:offset + 80]) - set(found))
        time.sleep(0.35)
    return {"requests": requests, "genbank": all_genbank, "sra": run_info}


def annotate_source(metadata, source_archive):
    copied = metadata["genbank_source_accession"]
    first = source_archive["genbank"].get((copied or "").split(".")[0], {})
    originals = [
        source_archive["genbank"][uid.split(".")[0]] for uid in first.get("upstream_accessions", [])
        if uid.split(".")[0] in source_archive["genbank"]
    ]
    source_rows = [first, *originals]
    runs = {
        uid for row in source_rows for uid in row.get("sra_runs", []) + row.get("upstream_accessions", [])
        if uid.startswith(("SRR", "ERR", "DRR"))
    }
    run_records = {uid: source_archive["sra"][uid] for uid in sorted(runs) if uid in source_archive["sra"]}
    projects = sorted(
        {project for row in source_rows for project in row.get("bioprojects", [])}
        | {r["BioProject"] for r in run_records.values() if r["BioProject"]}
    )
    references = [r for row in source_rows for r in row.get("references", [])]
    titles = " ".join(r["title"].lower() for r in references)
    context = metadata["provenance_flags"]
    if any(r["LibrarySource"] == "METATRANSCRIPTOMIC" for r in run_records.values()):
        context.append("sra_metatranscriptomic")
    if "metatranscriptomic reconstruction reveals rna viruses" in titles:
        context.append("Starr_2019_primary_record")
    if "expansion of the global rna virome" in titles:
        context.append("Neri_2022_primary_record")
    if any("expansion of known ssrna phage" in r["title"].lower() for r in references):
        context.append("Callanan_2020_primary_record")
    if any("leviviricetes taxonomy" in r["title"].lower() for r in references):
        context.append("Callanan_Stockdale_taxonomy_TPA")
    if any(row.get("environmental") for row in source_rows):
        context.append("upstream_environmental")
    if any("MAG" in row.get("keywords", []) for row in source_rows):
        context.append("upstream_MAG")
    metadata.update(
        upstream_bioprojects=projects, upstream_sra_runs=run_records,
        upstream_sequence_accessions=first.get("upstream_accessions", []),
        upstream_references=references,
    )


def augment_archive(archive, records):
    accessions = archive["sequence_sources"]
    for name, accession in NUCLEOTIDE_REFERENCES.items():
        if accession in accessions.get(name, {}).get("fasta", "").partition("\n")[0]:
            continue
        log, data = get(NCBI + "efetch.fcgi", {
            "db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text",
        }, json_response=False)
        if data and data.startswith(">"):
            log["fasta"] = data
        accessions[name] = log
        time.sleep(0.35)
    for name, pdb in (("AP205_PDB_8TOC", "8TOC"), ("Qbeta_PDB_7LHD", "7LHD")):
        url = f"https://files.rcsb.org/download/{pdb}.cif.gz"
        log = {"url": url, "requested_at_utc": datetime.now(UTC).isoformat()}
        try:
            with urlopen(url, timeout=25) as response:
                log["http_status"] = response.status
                payload = response.read()
            log["body_sha256"] = hashlib.sha256(payload).hexdigest()
            cif = MMCIF2Dict(io.StringIO(gzip.decompress(payload).decode()))
            entity, sequence = next(
                (entity, dna(re.sub(r"\s+", "", sequence)))
                for entity, kind, sequence in zip(
                    cif["_entity_poly.entity_id"], cif["_entity_poly.type"],
                    cif["_entity_poly.pdbx_seq_one_letter_code_can"], strict=True,
                ) if "ribonucleotide" in kind.lower() and "deoxy" not in kind.lower()
            )
            log["fasta"] = fasta({f"{pdb}_RNA_entity_{entity}": sequence})
        except (HTTPError, URLError, TimeoutError, OSError, ValueError) as error:
            log["error"] = f"{type(error).__name__}: {error}"
            log.setdefault("http_status", getattr(error, "code", None))
        log["earlier_endpoint"] = accessions.get(name)
        accessions[name] = log
    archive["source_provenance"] = resolve_sources(records)
    archive["preprint_doi_lookups"] = []
    for doi in ("10.64898/2026.10.15.759028", "10.1101/2025.03.30.646209",
                "10.1101/2024.04.17.589867"):
        log, data = get(f"https://api.biorxiv.org/details/biorxiv/{doi}")
        if data is not None:
            log["messages"] = data.get("messages")
            log["returned_records"] = [
                {key: row.get(key) for key in ("doi", "title", "date", "version", "published")}
                for row in data.get("collection", [])
            ]
        archive["preprint_doi_lookups"].append(log)
    return archive


def prior_panel(genomes, archive):
    sources = {
        key: str(SeqIO.read(io.StringIO(log["fasta"]), "fasta").seq)
        for key, log in archive["sequence_sources"].items() if "fasta" in log
    }
    for name, accession in CANONICAL_ACCESSIONS.items():
        sources[name] = genomes[accession]
    # Coordinates are published exact bounds or explicitly named comparison windows.
    bounds = {
        "MS2_TR": ("MS2_publication", 1746, 1764),
        "MS2_Min_Jou_arm1": ("MS2_publication", 1427, 1433),
        "MS2_Min_Jou_arm2": ("MS2_publication", 1738, 1744),
        "MS2_2024_hairpin_survey": ("MS2_publication", 1457, 2171),
        "MS2_M2b_Fig11": ("MS2_publication", 2022, 2109),
        "MS2_M2b_Fig10_window": ("MS2_publication", 2123, 2163),
        "MS2_GDD_Fig9_window": ("MS2_publication", 2755, 2795),
        "MS2_2026_Psi_924_window": ("MS2_publication", 904, 944),
        "Qbeta_M_site": ("Qbeta_PDB_7LHD", 2545, 2867),
        "Qbeta_M_core": ("Qbeta_PDB_7LHD", 2696, 2754),
        "Qbeta_M2b_Fig10_window": ("Qbeta_PDB_7LHD", 2775, 2832),
        "Qbeta_S_site_region": ("Qbeta_PDB_7LHD", 1320, 1344),
        "Qbeta_GDD_Fig9_window": ("Qbeta_PDB_7LHD", 3399, 3439),
        "Qbeta_3prime_fold": ("Qbeta_PDB_7LHD", 2966, 4217),
        "PP7_M2b_Fig11": ("PP7_publication", 2137, 2195),
        "PP7_M2b_Fig10_window": ("PP7_publication", 2199, 2239),
        "PP7_GDD_Fig9_window": ("PP7_publication", 2837, 2877),
        "PP7_3prime_UTR": ("PP7", 3511, 3588),
        "AP205_2024_full_gRNA": ("AP205_PDB_8TOC", 1, 4269),
        "Cute_2025_operator": ("Cute", 2364, 2383),
    }
    # Native PP7 operator sequence reported by Lim and Peabody (2002).
    operator = "TAAGGAGTTTATATGGAAACCCTTA"
    for hit in (operator, operator[1:-1], operator[2:-2]):
        pos = dna(sources.get("PP7_publication", "")).find(hit)
        if pos >= 0:
            bounds["PP7_TR"] = ("PP7_publication", pos + 1, pos + len(hit))
            break
    # Full reference controls also locate a local hit outside the selected motif windows.
    for name in CANONICAL_ACCESSIONS:
        bounds[f"{name}_RefSeq_genome"] = (name, 1, len(sources[name]))
    panel = {}
    coordinates = {}
    for label, (name, start, end) in bounds.items():
        sequence = sources.get(name)
        coordinates[label] = {
            "source": name, "start_1based": start, "end_1based_inclusive": end,
            "available": sequence is not None and end <= len(sequence),
        }
        if coordinates[label]["available"]:
            panel[label] = dna(sequence[start - 1:end])
    return panel, coordinates, sources


def nucleotide_comparison(families, panel, coordinates, workdir, blastn):
    queries = {r["key"].replace("::", "_"): r["sequence"] for rows in families.values() for r in rows}
    # Full exact containment is tested separately because BLAST requires a 7-mer seed.
    hsps = blast_short(queries, panel, workdir, executable=blastn)
    comparisons = defaultdict(list)
    for family, loci in families.items():
        for locus in loci:
            sequence = locus["sequence"]
            key = locus["key"]
            for label, reference in panel.items():
                for direction, query in (
                    ("+", reference), ("-", str(Seq(reference).reverse_complement()))
                ):
                    if len(query) < 11:
                        continue
                    if len(query) <= len(sequence):
                        position = sequence.find(query)
                        kind = "exact_published_sequence_in_locus"
                    else:
                        position = query.find(sequence)
                        kind = "exact_locus_in_published_sequence"
                    if position >= 0:
                        comparisons[family].append({
                            "key": key, "reference": label, "type": kind,
                            "subject_orientation": direction, "offset_0based": position,
                            "match_length": min(len(query), len(sequence)),
                        })
            for hit in hsps.get(key.replace("::", "_"), []):
                if hit["length"] < 18 or hit["evalue"] >= 0.01:
                    continue
                reference = hit["sseqid"]
                start = coordinates[reference]["start_1based"]
                comparisons[family].append({
                    "key": key, "reference": reference, "type": "local_nucleotide_hsp",
                    **hit, "source_start_1based": start + hit["sstart"] - 1,
                    "source_end_1based": start + hit["send"] - 1,
                })
    return dict(comparisons)


def protein_alignment():
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    return aligner


def protein_projection(protein, reference, interval, aligner):
    top = aligner.align(protein, reference)[0]
    query, subject = top.indices
    start, end = interval
    selection = (query >= start - 1) & (query < end) & (subject >= 0)
    pairs = [(int(i), int(j)) for i, j in zip(query[selection], subject[selection], strict=True)]
    return {
        "mapped_residues": len(pairs), "locus_aa_length": end - start + 1,
        "reference_aa": [pairs[0][1] + 1, pairs[-1][1] + 1] if pairs else None,
        "local_identity": sum(protein[i] == reference[j] for i, j in pairs) / len(pairs) if pairs else None,
        "global_identity": top.counts().identities / top.length,
        "global_score": top.score,
    }


def canonical_projection(context, records, cds, genomes, coordinates, sources, aligner):
    if not context.get("rdrp_locus_aa"):
        return {}
    accession = context["rdrp_protein_id"]
    # These RefSeq proteins were identified and checked against genomic translation in map_cds.
    source_record = next(rec for rec in records.values() if accession in {
        pid for f in rec.features for pid in f.qualifiers.get("protein_id", [])
    })
    protein = protein_feature(source_record.features, accession).qualifiers["translation"][0]
    projections = {}
    for name, ref_acc in CANONICAL_ACCESSIONS.items():
        ref_cds = next(c for c in cds[ref_acc] if "replicase" in c["product"])
        ref_protein = protein_feature(
            records[ref_acc].features, ref_cds["protein_id"]
        ).qualifiers["translation"][0]
        mapped = protein_projection(protein, ref_protein, context["rdrp_locus_aa"], aligner)
        if not mapped["reference_aa"]:
            projections[name] = mapped
            continue
        a, b = mapped["reference_aa"]
        start, end = ref_cds["start"] + (a - 1) * 3, ref_cds["start"] + 3 * b
        mapped["refseq_accession"] = ref_acc
        mapped["refseq_genome_nt_1based"] = [start + 1, end]
        mapped["overlapping_published_windows"] = {}
        comparisons = {
            "MS2": "MS2_publication", "PP7": "PP7_publication",
            "Qbeta": "Qbeta_PDB_7LHD", "AP205": "AP205_PDB_8TOC",
        }
        publication = comparisons[name]
        if publication in sources:
            dna_aligner = PairwiseAligner()
            dna_aligner.match_score = 2
            dna_aligner.mismatch_score = -3
            dna_aligner.open_gap_score = -7
            dna_aligner.extend_gap_score = -1
            q, t = dna_aligner.align(dna(genomes[ref_acc]), dna(sources[publication]))[0].indices
            selected = (q >= start) & (q < end) & (t >= 0)
            projected = [int(pos) for pos in t[selected]]
            mapped["publication_reference_nt_1based"] = (
                [min(projected) + 1, max(projected) + 1] if projected else None
            )
            for label, window in coordinates.items():
                if window["source"] == publication:
                    shared = sum(window["start_1based"] <= pos + 1 <= window["end_1based_inclusive"]
                                 for pos in projected)
                    if shared:
                        mapped["overlapping_published_windows"][label] = shared
        projections[name] = mapped
    return projections


def representative_rdrp_context(rows):
    """Pick the median-length clean RdRp locus (deterministic by key) for canonical projection."""
    eligible = [
        r for r in rows
        if r["cds_context"].get("rdrp_locus_aa") and not r["cds_context"]["clean_exclusions"]
    ]
    if not eligible:
        eligible = [r for r in rows if r["cds_context"].get("rdrp_locus_aa")]
    if not eligible:
        return None
    eligible.sort(key=lambda r: (r["locus_length"], r["key"]))
    return eligible[len(eligible) // 2]


def summarize_literature(archive):
    """Extract deduplicated verified citations from archived PubMed, PMC, Europe PMC, and Crossref."""
    by_topic = defaultdict(lambda: {"pubmed": 0, "pmc": 0, "europe_pmc": 0, "crossref": 0, "preprints": 0})
    for search in archive["searches"]:
        topic = search["topic"]
        provider = search["provider"]
        hits = search["hit_count"] or 0
        if "preprints" in provider:
            by_topic[topic]["preprints"] += hits
        else:
            by_topic[topic][provider] = hits

    records = {}
    for page in archive.get("pubmed_summaries", []):
        for rec in page.get("records", []):
            if rec.get("error"):
                continue
            doi = next(
                (a["value"] for a in rec.get("articleids", []) if a.get("idtype") == "doi"),
                None,
            )
            pmc = next(
                (a["value"] for a in rec.get("articleids", []) if a.get("idtype") == "pmc"),
                None,
            )
            key = f"PMID:{rec['uid']}"
            records[key] = {
                "id": key,
                "pmid": rec["uid"],
                "pmcid": pmc,
                "doi": doi,
                "title": rec.get("title", "").strip(),
                "journal": rec.get("fulljournalname") or rec.get("source") or "",
                "pubdate": rec.get("pubdate", ""),
                "source": "pubmed",
            }
    for search in archive["searches"]:
        if not search["provider"].startswith("europe_pmc"):
            continue
        for rec in search.get("all_returned_records", []):
            pmid = rec.get("pmid")
            doi = rec.get("doi")
            key = f"PMID:{pmid}" if pmid else (f"DOI:{doi}" if doi else f"EPMC:{rec.get('id')}")
            if key not in records:
                records[key] = {
                    "id": key,
                    "pmid": pmid,
                    "pmcid": rec.get("pmcid"),
                    "doi": doi,
                    "title": (rec.get("title") or "").strip(),
                    "journal": rec.get("journalTitle") or rec.get("bookOrReportDetails", {}).get("publisher") or "",
                    "pubdate": rec.get("firstPublicationDate") or str(rec.get("pubYear", "")),
                    "source": search["provider"],
                }
    return dict(by_topic), sorted(records.values(), key=lambda r: (r["pubdate"], r["id"]), reverse=True)


def render_adjudication_md(summaries, dossiers, lit_counts, lit_records, archive):
    lines = [
        "# Phase 4 Kill-Check #5 — Artifact & 2023–2026 Literature Novelty Adjudication",
        "",
        f"Generated UTC: `{datetime.now(UTC).isoformat()}` · Scope: 5 frozen primary components (`A107`, `A238`, `A424`, `A462`, `A602`) + 4 calibration controls (`A118`, `A418`, `A144`, `A152`).",
        "",
        "## 1. Sequence Artifact & Metadata Screening Summary",
        "",
        "| Family | Role | NR98 | DUST | Tandem (TRF-style) | Homopolymer (≥6) | Adapter | Record quality | Any seq flag | RdRp loci | CDD Motif A/B/C overlaps |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for fam in FAMILIES:
        s = summaries[fam]
        m = s["rdrp_cdd_motif_overlap_counts"]
        lines.append(
            f"| {fam} | {s['role']} | {s['n_nr98']} | {s['flag_dust_loci']} | {s['flag_tandem_loci']} "
            f"| {s['flag_homopolymer_loci']} | {s['flag_adapter_loci']} | {s['flag_record_quality_loci']} "
            f"| {s['flag_sequence_loci']} ({100 * s['sequence_flagged_fraction']:.1f}%) "
            f"| {s['rdrp_loci']} | A:{m['A']} / B:{m['B']} / C:{m['C']} |"
        )
    lines.extend([
        "",
        "## 2. Canonical *Leviviricetes* RdRp Projection & Published-Window Comparison",
        "",
        "| Family | Rep. locus (RdRp aa / len) | Nearest canonical projections (`MS2` / `Qbeta` / `PP7` / `AP205`) | Direct nt matches to published panel |",
        "|---|---|---|---|",
    ])
    for fam in FAMILIES:
        d = dossiers[fam]
        rep = d.get("representative_rdrp")
        rep_str = (
            f"{rep['key']} (aa {rep['rdrp_locus_aa'][0]}–{rep['rdrp_locus_aa'][1]} / {rep['rdrp_aa_length']})"
            if rep and rep.get("rdrp_locus_aa")
            else "none"
        )
        projs = []
        for name in ("MS2", "Qbeta", "PP7", "AP205"):
            p = d.get("canonical_projections", {}).get(name)
            if p and p.get("reference_aa"):
                ov = p.get("overlapping_published_windows") or {}
                ov_str = f" [overlaps: {', '.join(f'{k}:{v}nt' for k, v in sorted(ov.items()))}]" if ov else ""
                projs.append(f"{name}:aa{p['reference_aa'][0]}–{p['reference_aa'][1]}({p['local_identity']:.0%}){ov_str}")
        nt_hits = d.get("nucleotide_panel_hits", [])
        nt_str = f"{len(nt_hits)} hit(s)" if nt_hits else "0"
        lines.append(f"| {fam} | {rep_str} | {'; '.join(projs) or 'none'} | {nt_str} |")

    lines.extend([
        "",
        "## 3. Archived Literature Query Counts (2023–2026 + Historical Comparators)",
        "",
        "| Topic | PubMed | PMC | Europe PMC (Title/Abs) | Crossref | Preprints |",
        "|---|---:|---:|---:|---:|---:|",
    ])
    for topic, c in sorted(lit_counts.items()):
        lines.append(
            f"| `{topic}` | {c['pubmed']} | {c['pmc']} | {c['europe_pmc']} | {c['crossref']} | {c['preprints']} |"
        )

    lines.extend([
        "",
        f"Total deduplicated PubMed + Europe PMC records archived: **{len(lit_records)}**.",
        "",
        "### Top Archived Relevant Citations (Most Recent First, max 40 shown)",
        "",
    ])
    for rec in lit_records[:40]:
        ids = [x for x in (rec["id"], f"DOI:{rec['doi']}" if rec.get("doi") else None) if x]
        lines.append(f"- **{rec['pubdate']}** — {rec['title']} (*{rec['journal']}*, {', '.join(ids)})")

    lines.extend([
        "",
        "## 4. Per-Candidate Kill-Check #5 Adjudication",
        "",
    ])
    for fam in PRIMARY:
        d = dossiers[fam]
        s = summaries[fam]
        lines.append(f"### {fam} (`{d['killcheck5_verdict']}`)")
        lines.append(f"- **Artifact screen:** DUST `{s['flag_dust_loci']}/{s['n_nr98']}`, TRF-style tandem `{s['flag_tandem_loci']}/{s['n_nr98']}`, homopolymer ≥6 `{s['flag_homopolymer_loci']}/{s['n_nr98']}`, adapter `{s['flag_adapter_loci']}/{s['n_nr98']}`, record quality `{s['flag_record_quality_loci']}/{s['n_nr98']}`.")
        lines.append(f"- **Provenance:** BioProjects `{s['refseq_bioproject_locus_counts']}`, provenance flags `{s['refseq_provenance_flag_locus_counts']}`.")
        lines.append(f"- **RdRp localization:** CDD motif overlaps A=`{s['rdrp_cdd_motif_overlap_counts']['A']}`, B=`{s['rdrp_cdd_motif_overlap_counts']['B']}`, C=`{s['rdrp_cdd_motif_overlap_counts']['C']}`.")
        lines.append(f"- **Published panel comparison:** `{len(d['nucleotide_panel_hits'])}` nucleotide HSP/exact hits; canonical protein projections overlap windows: `{d['projected_window_overlaps']}`.")
        lines.append(f"- **Notes:** {d['adjudication_note']}")
        lines.append("")

    # Also log any failed API endpoints transparently
    failed = [
        (s["topic"], s["provider"], p.get("error") or p.get("http_status"))
        for s in archive["searches"]
        for p in s["pages"]
        if p.get("error") or (p.get("http_status") and p["http_status"] >= 400)
    ]
    if failed:
        lines.extend(["## 5. API Endpoint Errors Logged", ""])
        for topic, provider, err in failed[:30]:
            lines.append(f"- `{topic}` / `{provider}`: `{err}`")
    return "\n".join(lines) + "\n"


def run(run_dir: Path, *, offline_archive: Path | None = None, dustmasker="/opt/homebrew/bin/dustmasker", blastn="blastn"):
    start_time = time.time()
    out = run_dir / "outputs"
    out.mkdir(parents=True, exist_ok=True)

    families, catalog_rows = load_frozen()
    all_accessions = {r["target"] for rows in families.values() for r in rows} | set(CANONICAL_ACCESSIONS.values())
    index, genomes, cds, records = read_refseq(all_accessions)
    stage1 = stage1_overlaps()

    all_seqs = {r["key"]: r["sequence"] for rows in families.values() for r in rows}
    dust = dust_screen(all_seqs, executable=dustmasker)
    with TemporaryDirectory() as tmp:
        workdir = Path(tmp)
        adapters = blast_short(all_seqs, ADAPTER_PANEL, workdir, executable=blastn)
        screened = screen_frozen(families, index, genomes, cds, records, adapters, dust, stage1)

        if offline_archive is not None:
            archive = json.loads(offline_archive.read_text())
        else:
            archive = literature_archive()
            archive = augment_archive(archive, {k: records[k] for k in all_accessions if k not in CANONICAL_ACCESSIONS.values()})

        for rows in screened.values():
            for row in rows:
                annotate_source(row["source_metadata"], archive["source_provenance"])

        panel, coordinates, sources = prior_panel(genomes, archive)
        nt_hits = nucleotide_comparison(families, panel, coordinates, workdir, blastn)

    aligner = protein_alignment()
    summaries = {fam: summarize_loci(fam, rows) for fam, rows in screened.items()}
    lit_counts, lit_records = summarize_literature(archive)

    dossiers = {}
    for fam, rows in screened.items():
        rep = representative_rdrp_context(rows)
        projs = (
            canonical_projection(rep["cds_context"], records, cds, genomes, coordinates, sources, aligner)
            if rep
            else {}
        )
        proj_overlaps = {
            name: p["overlapping_published_windows"]
            for name, p in projs.items()
            if p.get("overlapping_published_windows")
        }
        fam_nt_hits = nt_hits.get(fam, [])
        s = summaries[fam]
        seq_flagged = s["sequence_flagged_fraction"] >= 0.25
        direct_pub_nt = any(h["reference"] != f"{h['reference'].split('_')[0]}_RefSeq_genome" for h in fam_nt_hits)
        if fam not in PRIMARY:
            verdict = "CALIBRATION_CONTROL"
            note = "Evaluated outside the 5-component primary denominator for calibration."
        elif seq_flagged:
            verdict = "ARTIFACT_FLAGGED"
            note = f"{s['flag_sequence_loci']}/{s['n_nr98']} loci triggered sequence artifact flags."
        elif direct_pub_nt:
            verdict = "PUBLISHED_NUCLEOTIDE_MATCH_REVIEW"
            note = "Direct nucleotide match to a published canonical ssRNA phage element; requires manual homology review."
        elif proj_overlaps:
            verdict = "CLEAN_ARTIFACTS_WITH_CANONICAL_LOCUS_PROJECTION_NOTE"
            note = (
                "Passes sequence artifact screening (DUST/tandem/homopolymer/adapter). "
                "Protein-coordinate projection onto canonical Fiersviridae (MS2/Qbeta/PP7/AP205) "
                "overlaps published genomic regions (e.g. conserved RdRp/M-site/GDD/hairpin survey windows) "
                "without direct nucleotide homology; treat structural novelty cautiously pending evolutionary confirmation."
            )
        else:
            verdict = "CLEAN_ARTIFACTS_NO_DIRECT_PUBLISHED_MATCH"
            note = (
                "Passes sequence artifact screening (DUST/tandem/homopolymer/adapter) and shows no direct "
                "nucleotide or canonical-RdRp-projection overlap with catalogued published ssRNA phage motifs."
            )
        dossiers[fam] = {
            "family": fam,
            "role": s["role"],
            "catalog_v2_strict_raw_rfam_pass": catalog_rows[fam]["component_passes_strict_raw_rfam_e001"] == "True",
            "catalog_v2_adjusted_pass": catalog_rows[fam]["component_passes_elib_and_ga"] == "True",
            "artifact_summary": s,
            "representative_rdrp": (
                {
                    "key": rep["key"],
                    "accession": rep["accession"],
                    "rdrp_protein_id": rep["cds_context"]["rdrp_protein_id"],
                    "rdrp_locus_aa": rep["cds_context"]["rdrp_locus_aa"],
                    "rdrp_aa_length": rep["cds_context"]["rdrp_aa_length"],
                    "cdd_motifs": rep["cds_context"]["cdd_motifs"],
                }
                if rep
                else None
            ),
            "canonical_projections": projs,
            "projected_window_overlaps": proj_overlaps,
            "nucleotide_panel_hits": fam_nt_hits,
            "killcheck5_verdict": verdict,
            "adjudication_note": note,
        }

    # Write flat TSVs
    summary_rows = [
        {k: v for k, v in summaries[fam].items() if k != "pair_sensitivity"}
        for fam in FAMILIES
    ]
    locus_rows = []
    for fam in FAMILIES:
        for row in screened[fam]:
            locus_rows.append({
                "family": row["family"],
                "role": row["role"],
                "row": row["row"],
                "key": row["key"],
                "accession": row["accession"],
                "start_0based": row["start_0based"],
                "end_0based_exclusive": row["end_0based_exclusive"],
                "strand": row["strand"],
                "locus_length": row["locus_length"],
                "dust_masked_nt": row["dust_masked_nt"],
                "dust_fraction": round(row["dust_fraction"], 6),
                "flag_dust": row["flag_dust"],
                "flag_tandem": row["flag_tandem"],
                "tandem_worst": row["tandem_worst"],
                "flag_homopolymer": row["flag_homopolymer"],
                "flag_adapter": row["flag_adapter"],
                "flag_record_quality": row["flag_record_quality"],
                "flag_provenance_context": row["flag_provenance_context"],
                "flag_sequence": row["flag_sequence"],
                "flag_sequence_or_record_quality": row["flag_sequence_or_record_quality"],
                "rdrp_locus_aa": row["cds_context"].get("rdrp_locus_aa"),
                "cdd_motif_overlaps": {
                    k: v["overlap_nt"] for k, v in row["cds_context"].get("cdd_motifs", {}).items() if v["overlap_nt"]
                },
                "record_flags": row["source_metadata"]["record_flags"],
                "provenance_flags": row["source_metadata"]["provenance_flags"],
                "upstream_bioprojects": row["source_metadata"].get("upstream_bioprojects", []),
            })

    write_tsv(out / "artifact_screen_summary.tsv", summary_rows)
    write_tsv(out / "artifact_locus_flags.tsv", locus_rows)
    write_json(out / "literature_queries.json", {
        "generated_utc": datetime.now(UTC).isoformat(),
        "topic_hit_counts": lit_counts,
        "deduplicated_record_count": len(lit_records),
        "deduplicated_records": lit_records,
        "prior_panel_coordinates": coordinates,
        "archive": archive,
    })
    (out / "literature_adjudication.md").write_text(
        render_adjudication_md(summaries, dossiers, lit_counts, lit_records, archive)
    )
    write_json(out / "candidate_novelty_dossiers.json", dossiers)

    checksums = {
        str(p.relative_to(out)): digest(p)
        for p in sorted(out.rglob("*"))
        if p.is_file() and p.name != "checksums.json"
    }
    write_json(out / "checksums.json", checksums)

    git_head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    config = {
        "git_head": git_head,
        "run_dir": str(run_dir.relative_to(ROOT)) if run_dir.is_relative_to(ROOT) else str(run_dir),
        "generated_utc": datetime.now(UTC).isoformat(),
        "primary_families": PRIMARY,
        "calibration_controls": CONTROLS,
        "dust_args": list(DUST_ARGS),
        "blast_args": list(BLAST_ARGS),
        "adapter_panel_size": len(ADAPTER_PANEL),
        "versions": {
            "python": sys.version.split()[0],
            "dustmasker": executable_version(dustmasker),
            "blastn": executable_version(blastn).splitlines()[0],
        },
        "input_sha256": {
            "catalog_v2_tsv": digest(CATALOG / "candidate_catalog_v2.tsv"),
            "grammar_rules_catalog": digest(CATALOG / "grammar_rules_catalog.json"),
            "stage1_recruit_overlaps": digest(CATALOG / "stage1_recruit_overlaps.tsv"),
            "rscape_significant_pairs": digest(CATALOG / "rscape_significant_pairs.tsv"),
            "refseq_tier1_index": digest(INDEX),
            "tier1_cds_gff3": digest(REFSEQ / "tier1_cds.gff3"),
        },
    }
    write_json(run_dir / "config.json", config)
    (run_dir / "command.txt").write_text(
        f"# HEAD {git_head}\n" + shlex.join(["uv", "run", "python", "scripts/run_phase4_novelty.py", "--run-dir", str(run_dir)]) + "\n"
    )
    write_json(run_dir / "metrics.json", {
        "elapsed_seconds": round(time.time() - start_time, 3),
        "primary_verdicts": {fam: dossiers[fam]["killcheck5_verdict"] for fam in PRIMARY},
        "sequence_flagged_loci": {fam: summaries[fam]["flag_sequence_loci"] for fam in FAMILIES},
        "literature_topic_counts": lit_counts,
        "deduplicated_literature_records": len(lit_records),
        "output_manifest_sha256": digest(out / "checksums.json"),
    })
    (run_dir / "notes.md").write_text(
        "# Phase 4 Kill-Check #5 Notes\n\n"
        "- Deterministic TRF-style tandem repeat scanner uses `period=2..30`, `min_span=12` (`>=3` copies for `p=2..5`, `>=18 nt` & `>=2` copies for `p=6..30`, `<=10%` mismatches); period-1 homopolymers are screened separately at `>=6 nt`.\n"
        "- All NCBI/Europe PMC/Crossref/bioRxiv queries and RefSeq/INSDC/SRA upstream provenance lookups are archived verbatim in `outputs/literature_queries.json`.\n"
    )
    print(f"Completed Phase 4 Kill-Check #5 in {time.time() - start_time:.1f}s -> {run_dir}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=ROOT / DEFAULT_RUN)
    parser.add_argument("--offline-archive", type=Path, default=None)
    parser.add_argument("--dustmasker", default="/opt/homebrew/bin/dustmasker")
    parser.add_argument("--blastn", default="blastn")
    args = parser.parse_args()
    run(args.run_dir.resolve(), offline_archive=args.offline_archive, dustmasker=args.dustmasker, blastn=args.blastn)


if __name__ == "__main__":
    main()
