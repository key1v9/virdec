"""Reconcile the frozen Phase 4 evidence offline. No candidate can be promoted here."""

import argparse
import json
import re
import shlex
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import run_phase4_novelty as novelty
from run_phase4_novelty import digest, tsv, write_json, write_tsv

from virdec import tools
from virdec.falsify import artifacts, nulls
from virdec.falsify import covariation as cov
from virdec.falsify.covariation import ALL, H2, PRIMARY, ROOT, V2

RUN = ROOT / "experiments/20261226-phase4-novelty-v2"
F = ROOT / "experiments/20261226-phase4-falsification/outputs"
N = ROOT / novelty.DEFAULT_RUN / "outputs"
META = ROOT / "literature/notes/phase4_comparator_metadata.json"
REF = ROOT / "data/manifests/refseq_viral_manifest.json"
PINS = {
    F: "ccc9261341b61dcfa55a5e18f9ba8d6815729abe2c8b69a92aecdf8d3dacf12b",
    N: "3a05cf4e2e766e8962e069a2de83f1c46d2a53a46dcd05060adb69505ee277c2",
    H2: "2abc11d0ad1a45508832d0bf42b1af8cc1fbe08da6c0d01c536c1651a28a4a2e",
    V2: "d6c8e7a0bb81816b6959d40915fbb221c49e8ab5fcf2aecebafb9999606c6f68",
}
DEFINITIONS = {
    "literal_adr0005": (1, 1),
    "period_ge2_no_span_floor": (2, 1),
    "exploratory_trf_style": (2, 12),
}
UNRESOLVED = "UNRESOLVED_REPEAT_DEFINITION_SENSITIVE"


def read(path):
    return json.loads(path.read_text())


def hashes(folder):
    return {
        str(p.relative_to(folder)): digest(p)
        for p in sorted(folder.rglob("*"))
        if p.is_file() and p != folder / "checksums.json"
    }


def inputs():
    """Authenticate both Phase 4 trees and every consumed earlier file before analysis."""
    paths = [META, REF, novelty.INDEX, F.parent / "metrics.json"]
    result = {}
    for folder, expected in PINS.items():
        manifest = folder / "checksums.json"
        if digest(manifest) != expected:
            raise ValueError(manifest)
        pins = read(manifest)
        if folder in (F, N):
            if hashes(folder) != pins:
                raise ValueError(f"Frozen tree mismatch: {folder}")
        else:
            names = (
                [f"alignments/{family}.sto" for family in ALL]
                if folder == H2
                else ["stage1_recruit_overlaps.tsv"]
            )
            pins = {name: pins[name] for name in names}
        paths.append(manifest)
        for name, pin in pins.items():
            if folder in (H2, V2):
                if digest(folder / name) != pin:
                    raise ValueError(name)
                result[str((folder / name).relative_to(ROOT))] = pin
    ref = read(REF)
    files = {r["relative_path"]: r["sha256"] for r in ref["raw_downloads"] + ref["derived_files"]}
    for name in ("tier1_genomes.fna", "tier1_cds.gff3", "viral.1.genomic.gbff.gz"):
        p = novelty.REFSEQ / name
        if digest(p) != files[str(p.relative_to(ROOT))]:
            raise ValueError(p)
        result[str(p.relative_to(ROOT))] = files[str(p.relative_to(ROOT))]
    paths += [Path(m.__file__).resolve() for m in (novelty, artifacts, cov, nulls, tools)]
    paths.append(Path(__file__).resolve())
    return result | {str(p.relative_to(ROOT)): digest(p) for p in paths}


def repeat_flags(seq):
    flags = {
        name: bool(artifacts.tandem_repeat(seq, min_period=p, min_span=s))
        for name, (p, s) in DEFINITIONS.items()
    }
    return dict(
        **flags,
        exact_homotriplet=bool(re.search(r"([ACGT])\1\1", seq)),
        homopolymer_ge6=bool(artifacts.homopolymers(seq)),
    )


def repeats(out, loci, alignments):
    prior = {r["key"]: r for r in tsv(N / "artifact_locus_flags.tsv")}
    sequences = {
        f"{f}::{k}": artifacts.dna(s.replace("-", ""))
        for f, (rows, _) in alignments.items()
        for k, s in rows.items()
    }
    if sequences.keys() != prior.keys() or len(sequences) != len(loci):
        raise ValueError("Frozen NR98 membership mismatch")
    dust = artifacts.dust_screen(sequences)
    with ProcessPoolExecutor(max_workers=4) as pool:
        scans = dict(
            zip(sequences, pool.map(repeat_flags, sequences.values(), chunksize=12), strict=True)
        )
    details, summary = [], []
    for f in ALL:
        counts = Counter()
        for r in loci:
            if r["id"] != f:
                continue
            key = f"{f}::{r['key']}"
            old, flags = prior[key], scans[key]
            if (r["target"], r["start"], r["end"]) != (
                old["accession"],
                old["start_0based"],
                old["end_0based_exclusive"],
            ):
                raise ValueError(key)
            flags.update(
                dust_masked_nt=dust[key]["dust_masked_nt"],
                dust_loci=dust[key]["flag_dust"],
                adapter=old["flag_adapter"] == "True",
                partial_cds=r["partial"] == "True",
            )
            other = flags["dust_loci"] or flags["homopolymer_ge6"] or flags["adapter"]
            for name in DEFINITIONS:
                flags[name + "_sequence"] = flags[name] or other
                flags[name + "_union_partial"] = flags[name] or other or flags["partial_cds"]
            if (
                flags["exploratory_trf_style"] != (old["flag_tandem"] == "True")
                or flags["exploratory_trf_style_sequence"] != (old["flag_sequence"] == "True")
                or flags["dust_masked_nt"] != int(old["dust_masked_nt"])
            ):
                raise ValueError(f"Exploratory replay mismatch: {key}")
            counts.update(flags)
            details.append(dict(family=f, row=r["key"], locus=r["locus"], **flags))
        summary.append(
            dict(
                family=f,
                role="primary" if f in PRIMARY else "control",
                nr98=len(alignments[f][0]),
                **counts,
                cutoff="25% unpreregistered, withdrawn",
                artifact_clearance_status=UNRESOLVED if f in PRIMARY else "CONTROL",
            )
        )
    write_tsv(out / "repeat_screen_v2.tsv", summary)
    write_tsv(out / "repeat_loci_v2.tsv", details)
    return {r["row"]: r for r in details if r["family"] == "A107"}


def sensitivity(out, loci, alignment, flags):
    """Keep the Phase 4 supplied reference and distinguish full from eligible subsets."""
    src, ss = alignment
    refs = cov.pairs(ss)
    meta = {r["key"]: r for r in loci if r["id"] == "A107"}
    raw = out / "rscape"
    raw.mkdir()
    results = []
    for exclusion, flag in (
        ("union", "exploratory_trf_style_union_partial"),
        ("adapters_only", "adapter"),
    ):
        for subset in ("full_fixed", "clean_fixed", "clean_denovo", "clean_non_seed_denovo"):
            if exclusion == "union" and subset == "full_fixed":
                # The union already includes every exclusion from the A107 clean subset.
                if any(not flags[k][flag] and r["clean"] != "True" for k, r in meta.items()):
                    raise ValueError("Full and clean union subsets differ")
                continue
            eligibility = "clean_non_seed" if subset.startswith("clean_non_seed") else "clean"
            group = {
                k: s
                for k, s in src.items()
                if not flags[k][flag] and (subset == "full_fixed" or meta[k][eligibility] == "True")
            }
            prefix = raw / f"{exclusion}_{subset}"
            with TemporaryDirectory() as folder:
                tmp = Path(folder)
                if subset.endswith("_fixed"):
                    msa, mapping = cov.fixed(group, refs)
                else:
                    msa, _ = cov.realign(group, tmp)
                    mapping = cov.project(group, msa, refs)
                mapped = [(m["left"], m["right"]) for m in mapping if m["status"] == "MAPPED"]
                struct = cov.structure(len(next(iter(msa.values()))), mapped)
                info, pairs, err = cov.rscape(msa, struct, tmp, prefix)
            info.pop("status")
            results.append(
                dict(
                    family="A107",
                    analysis="DESCRIPTIVE_EXPLORATORY",
                    exclusion=exclusion,
                    subset=subset,
                    **info,
                    rfview_warning="RFview" in err,
                    pairs=[[r["left"], r["right"], r["E"]] for r in pairs],
                    artifact_clearance_status=UNRESOLVED,
                )
            )
            write_json(
                prefix.with_suffix(".json"),
                {
                    "projection": mapping,
                    "pairs": pairs,
                    "stderr": err.replace(str(tools.tools_dir()), "$VIRDEC_TOOLS_DIR"),
                },
            )
    write_tsv(out / "a107_flag_excluded_rscape.tsv", results)
    return results


def comparator_audit(out, loci, archive):
    snapshot = read(META)
    pages = snapshot.pop("nuccore")
    created = {k: v for page in pages for k, v in page["createdate"].items()}
    targets = {r["target"] for r in loci if r["id"] in PRIMARY}
    if targets != created.keys():
        raise ValueError("Missing or extraneous nuccore accession")
    index, _, _, records = novelty.read_refseq(targets)
    dates = {}
    for key in sorted(targets):
        rec = records[key]
        submitted = sorted(
            {
                m[1]
                for ref in rec.annotations["references"]
                if (m := re.search(r"Submitted \(([^)]+)\)", ref.journal))
            }
        )
        if not submitted or index[key]["tax_class"] != "Leviviricetes":
            raise ValueError(key)
        dates[key] = {
            "organism": index[key]["organism"],
            "nuccore_created": created[key],
            "refseq_locus_date": rec.annotations["date"],
            "submission_dates": submitted,
        }
    data = dict(
        snapshot,
        nuccore=[{k: v for k, v in page.items() if k != "createdate"} for page in pages],
        accessions=dates,
        local_check="find data literature -iname '*synplot*' -o -iname '*scanfold*' -o -iname '*structuromedb*'",
        local_matches_on_20261226=[],
        coordinate_intersections_performed=False,
        interpretation="NCBI createdate and submitted references are date evidence. LOCUS dates can be updates. Later dates cannot rule out older species or synonyms. Survey coverage remains unverified.",
        components={},
    )
    for family in PRIMARY:
        members = sorted({r["target"] for r in loci if r["id"] == family})
        early = [k for k in members if int(created[k][:4]) <= 2014]
        data["components"][family] = {
            "accessions": members,
            "by_2014": early,
            "nc073_or_074": sum(k.startswith(("NC_073", "NC_074")) for k in members),
        }
    records = archive["deduplicated_records"]
    keyed = len({r["id"] for r in records})
    unique = len({(r["doi"] or r["id"]).lower() for r in records})
    data["literature"] = {
        "keyed": keyed,
        "doi_or_id": unique,
        "crossref_rows": [
            len(s["all_returned_records"])
            for s in archive["archive"]["searches"]
            if s["provider"].startswith("crossref")
        ],
        "direct_requests": [s["url"] for s in archive["archive"]["preprint_server_requests"]],
    }
    write_json(out / "comparator_coverage_audit.json", data)
    return data


def hsp(rows, task):
    hits = [r for r in rows if r[task + "_E"]]
    if not hits:
        return f"{task} 0/{len(rows)}"
    best = min(hits, key=lambda r: float(r[task + "_E"]))
    match = json.loads(best[task + "_best"])
    unit = "nt" if task == "blastn" else "aa"
    return (
        f"{task} {len(hits)}/{len(rows)}, min E={best[task + '_E']} "
        f"({best['label']}, {best['model']}, {match['length']} {unit})"
    )


def cm_evidence(family, library, hits, summary, stage):
    parts = []
    for source in ("batch", "standalone"):
        expected = summary[library + "_" + source]
        rows = [
            r
            for r in hits
            if r["id"] == family
            and r["library"] == library
            and r["source"] == source
            and float(r["e_" + source]) < 0.01
        ]
        if len(rows) != int(expected or 0):
            raise ValueError((family, library, source))
        if not expected:
            parts.append("standalone NA (unavailable)")
            continue
        values = [float(r["e_lib"]) for r in rows]
        part = (
            f"{source} raw {len(rows)} ({'FAIL' if rows else 'PASS'}), "
            f"E_lib < 0.01 count {sum(v < 0.01 for v in values)}"
        )
        if rows:
            part += (
                f", E_lib range {min(values)}–{max(values)}. Seed "
                f"{hsp(rows, 'blastn')}, {hsp(rows, 'tblastx')}"
            )
        parts.append(part)
    overlap = {
        r["key"]
        for r in stage
        if r["id"] == family
        and r["library"] == library
        and r["nr98"] == "True"
        and r["cluster_id"] == family
    }
    parts.append(f"Stage-1 NR98 overlaps {len(overlap)}/{novelty.PRIMARY[family]}")
    if library == "rfam":
        parts.append(f"Batch GA {summary['ga']}")
        if family == "A107":
            parts.append(
                "A107+A131 batch covers three accessions (truncated IRES_Bip, reverse L31-Firmicutes, mir-3118). The batch seed BLASTn minimum of 0.001 is in Fremin"
            )
    elif family == "A107":
        parts.append(
            "Standalone non-NR98 seed A107::s14 matches RNAVirus_356 (BLASTn 5.39e-6, 20 nt) and RNAVirus_913 (reverse-frame tBLASTx 6.85e-7, 26 aa)"
        )
    elif family == "A238":
        modal = [
            r
            for r in hits
            if r["id"] == family
            and r["source"] == "batch"
            and r["model"] == "RNAVirus_630"
            and r["strand"] == "+"
        ]
        labels = {r["label"] for r in modal}
        shared = sorted(
            {
                r["key"]
                for r in stage
                if r["model"] == "RNAVirus_630" and r["cluster_id"] + "::" + r["key"] in labels
            }
        )
        parts.append(
            f"RNAVirus_630 has {len(modal)} plus-strand rows across "
            f"{len({r['target'] for r in modal})} accessions, best E_lib "
            f"{min(float(r['e_lib']) for r in modal):.6f}. {hsp(modal, 'tblastx')}, "
            f"{hsp(modal, 'blastn')}. Both model minima come from h255 alone. "
            f"{len(shared)}/{len(modal)} overlap this Stage-1 mask ({', '.join(shared)}). "
            "The lower reverse DNAVirus_4811 E_lib belongs to another model. "
            "Six matches cannot establish independent RNA confirmations"
        )
    return ". ".join(parts) + "."


def panel_evidence(family, dossier):
    hits = dossier["nucleotide_panel_hits"]
    count = len({r["key"] for r in hits})
    text = f"MS2, Qβ, PP7, AP205 and Cute operator panel. {len(hits)} HSPs from {count} queries."
    if family == "A107":
        rep = dossier["representative_rdrp"]
        text += f" Single representative {rep['key']} aa {rep['rdrp_locus_aa'][0]}–{rep['rdrp_locus_aa'][1]}."
        for name in ("MS2", "Qbeta"):
            proj = dossier["canonical_projections"][name]
            text += (
                f" {name} {proj['mapped_residues']}/{proj['locus_aa_length']} residues "
                f"({proj['local_identity']:.1%} identity)."
            )
        text += (
            " MS2 M2b windows overlap by 41 and 43 nt. Qbeta_M_site overlaps by 96 nt, "
            "but only 1 nt touches Qbeta_M_core. Broad projection establishes neither "
            "common RNA ancestry nor novelty."
        )
    if family == "A238":
        ref = sum(r["reference"].endswith("_RefSeq_genome") for r in hits)
        s = dossier["artifact_summary"]
        text += (
            f" {ref} whole RefSeq genome and {len(hits) - ref} broad genomic/3′-fold hits. "
            f"{s['rdrp_cdd_motif_overlap_counts']['A']}/{s['rdrp_cdd_motif_annotated_counts']['A']} "
            f"annotated Motif A loci overlap ({s['rdrp_loci']} polymerase loci). "
            "Conserved RdRp coding sequence plausibly explains similarity."
        )
    return text


def prior_art(out, loci):
    archive = read(N / "literature_queries.json")
    audit = comparator_audit(out, loci, archive)
    hits = tsv(F / "killcheck1_cm_adjudication.tsv")
    summary = {r["id"]: r for r in tsv(F / "killcheck1_summary.tsv")}
    stage = tsv(V2 / "stage1_recruit_overlaps.tsv")
    dossiers = read(N / "candidate_novelty_dossiers.json")
    lit = audit["literature"]
    rows = []
    lines = [
        "# Phase 4 prior-art correction",
        "",
        (
            "All five components remain blocked. Coverage describes evidence availability. "
            "No comparator establishes novelty or functional RNA identity."
        ),
        "",
        (
            "Raw means printed E < 0.01 per model. Batch and standalone searches have different "
            "search spaces. HSP counts use CM rows, including repeated queries. Minima are model-specific "
            "seed comparisons, with a representative shown for ties. See the frozen falsification "
            "killcheck1_cm_adjudication.tsv and killcheck1_summary.tsv, catalog v2 stage1_recruit_overlaps.tsv, "
            "novelty candidate_novelty_dossiers.json and literature_queries.json. "
            "The v2 comparator_coverage_audit.json records requests, date evidence and missing checks."
        ),
        "",
    ]
    for family in PRIMARY:
        lines.extend([f"## {family} · UNRESOLVED", ""])

        def add(name, coverage, check, evidence, identity="UNRESOLVED", family=family):
            rows.append(
                {
                    "family": family,
                    "comparator": name,
                    "coverage_status": coverage,
                    "check_status": check,
                    "identity_adjudication": identity,
                    "novelty_status": "UNRESOLVED",
                    "evidence": evidence,
                }
            )
            lines.extend(
                [f"### {name}", "", f"{coverage} · {check} · {identity}", "", evidence, ""]
            )

        for lib, name in (
            ("rfam", "Rfam 15.2 (4,336 CMs)"),
            ("fremin", "Fremin 2023 (10,006 CMs)"),
        ):
            s = summary[family]
            status = "CHECKED" if s[lib + "_standalone"] else "PARTIAL_COVERAGE"
            raw = "PASS" if s["strict_raw_" + lib + "_pass"] == "True" else "FAIL"
            add(
                name,
                status,
                f"STRICT_RAW_BATCH_{raw}",
                cm_evidence(family, lib, hits, s, stage),
                "RAW_ONLY_UNRESOLVED" if raw == "FAIL" else "UNRESOLVED",
            )
        group = audit["components"][family]
        early = group["by_2014"]
        total = len(group["accessions"])
        reason = (
            "NOT_TESTED_NO_LOCAL_DB_PRE_2014_RECORDS_PRESENT"
            if early
            else "NOT_TESTED_NO_LOCAL_DB_AND_POST_2014_TAXA"
        )
        add(
            "Firth 2014 Synplot2",
            "NOT_COVERED_OR_UNAVAILABLE",
            reason,
            f"PMID 25326325, approximately 700 RNA virus species. {len(early)}/{total} "
            f"NCBI creation dates by 2014 ({', '.join(early) or 'none'}). "
            f"{group['nc073_or_074']}/{total} NC_073/074. No local coordinate intersection. "
            "Dates alone cannot establish species absence or homology.",
        )
        add(
            "RNAStructuromeDB / ScanFold",
            "NOT_COVERED_OR_UNAVAILABLE",
            "NOT_TESTED_NO_LOCAL_DB_COVERAGE_UNVERIFIED",
            f"Europe PMC title/abstract query returned {audit['scanfold']['response']['hitCount']} "
            "records. Downloads request timed out. Leviviricetes genome coverage unverified. "
            "No coordinate intersection.",
        )
        add(
            "Canonical Leviviricetes panel",
            "CHECKED",
            "BOUNDED_PANEL",
            panel_evidence(family, dossiers[family]),
        )
        add(
            "2023–2026 literature sweep",
            "PARTIAL_COVERAGE",
            "BOUNDED_SEARCH",
            f"{lit['keyed']} keyed records ({lit['doi_or_id']} distinct DOI-or-ID keys, including "
            "preprints and journal versions). Eight Crossref searches truncated at 75 rows each. "
            "Direct bioRxiv server window 25–26 December 2026 (two days), supplemented by topic "
            "and DOI searches. Absence cannot establish novelty.",
        )
    write_tsv(out / "prior_art_coverage_v2.tsv", rows)
    (out / "prior_art_adjudication_v2.md").write_text("\n".join(lines))


def verify(run):
    out = run / "outputs"
    if hashes(out) != read(out / "checksums.json") or hashes(run) != read(run / "checksums.json"):
        raise ValueError("Run checksum or file membership mismatch")
    config = read(run / "config.json")
    if config["inputs"] != inputs():
        raise ValueError("Input or source checksum mismatch")
    print("Verified", len(read(out / "checksums.json")), "outputs", digest(out / "checksums.json"))


def build(run):
    out = run / "outputs"
    out.mkdir()
    config = {
        "base_commit": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip(),
        "seed": nulls.SEED,
        "definitions": {k: {"min_period": p, "min_span": s} for k, (p, s) in DEFINITIONS.items()},
        "versions": {k: tools.tool_version(k) for k in ("mafft", "RNAalifold", "R-scape")},
        "dustmasker": novelty.executable_version("/opt/homebrew/bin/dustmasker"),
        "inputs": inputs(),
    }
    write_json(run / "config.json", config)
    (run / "command.txt").write_text(shlex.join(["uv", "run", "python", *sys.argv]) + "\n")
    loci = tsv(F / "locus_eligibility.tsv")
    alignments = {f: cov.read_alignment((H2 / "alignments" / f"{f}.sto").read_text()) for f in ALL}
    flags = repeats(out, loci, alignments)
    results = sensitivity(out, loci, alignments["A107"], flags)
    prior_art(out, loci)
    verdicts = {
        r["id"]: r["verdict"]
        for r in read(F.parent / "metrics.json")["families"]
        if r["id"] in PRIMARY
    }
    if set(verdicts) != set(PRIMARY) or set(verdicts.values()) != {"BLOCKED"}:
        raise ValueError("Frozen primary verdicts changed")
    write_json(out / "checksums.json", hashes(out))
    write_json(
        run / "metrics.json",
        {
            "discoveries": sum(v == "CONFIRMED" for v in verdicts.values()),
            "frozen_verdicts": verdicts,
            "nr98": len(loci),
            "artifact_clearance_status": UNRESOLVED,
            "novelty_status": "UNRESOLVED",
            "a107_descriptive": results,
            "output_manifest_sha256": digest(out / "checksums.json"),
        },
    )
    (run / "notes.md").write_text("""# Phase 4 correction · ADR-0006

This offline replay preserves the original runs. Inputs include a dated metadata extract and
the frozen output manifests, which authenticate all Phase 4 files. Root checksums cover
the run metadata and output tree. The output manifest excludes itself.

The unchanged scanner uses majority mismatch ≤10%, at least two full copies, periods up
to 30 and the three explicit period/span settings in config. Sequence unions include DUST,
homopolymers ≥6 and archived adapters. Partial CDS comes from eligibility, separate from
record warnings. The original 25% cutoff was unpreregistered and is withdrawn.

A107 sensitivities exclude adapters alone or exploratory sequence flags plus partial CDS.
Full and clean coincide after union exclusion. Fixed subsets drop all-gap columns. Realigned
subsets use MAFFT --auto and project the original supplied pairs. One-set R-scape uses
E < 0.05, separation >3 and ≥60% canonical. The sensitivity column uses 0.05/22.
RFview rendering errors are preserved with each numeric report. No alignment nulls were
repeated. These exploratory counts resolve neither artifacts nor novelty. All phylogenetic
series remain inconclusive. There are zero confirmed H2 discoveries.
""")
    write_json(run / "checksums.json", hashes(run))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=RUN)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--overwrite", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run = args.output_dir.resolve()
    if args.verify:
        verify(run)
        return
    if run.exists():
        if not args.overwrite:
            raise FileExistsError(f"{run} exists. Use --overwrite explicitly.")
        if any(run.iterdir()) and not (run / "outputs/repeat_screen_v2.tsv").is_file():
            raise FileExistsError("Refusing to replace an unrelated directory")
    run.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=run.parent) as tmp:
        staged = Path(tmp) / "run"
        staged.mkdir()
        build(staged)
        verify(staged)
        if run.exists():
            if not args.overwrite:
                raise FileExistsError(run)
            run.rename(Path(tmp) / "old")
        try:
            staged.rename(run)
        except OSError:
            if (Path(tmp) / "old").exists():
                (Path(tmp) / "old").rename(run)
            raise


if __name__ == "__main__":
    main()
