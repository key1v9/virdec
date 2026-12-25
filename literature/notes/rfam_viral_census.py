#!/usr/bin/env python3
"""Census of virus-only families in an Rfam release (literature-audit support measurement).

Reproduction
------------
    mkdir -p /tmp/rfamdl && cd /tmp/rfamdl
    for f in family.txt.gz family_ncbi.txt.gz taxonomy.txt.gz \
             clan_membership.txt.gz version.txt.gz; do
      curl -sO "https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/database_files/$f"
    done
    python3 -I literature/notes/rfam_viral_census.py /tmp/rfamdl

Snapshot used for the numbers quoted in `prior_art_and_gaps.md`
---------------------------------------------------------------
Rfam release 15.2 (version.txt: ``2026-12-21\t4336\t132\t15.2``), fetched
2026-12-25T03:33Z from https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/database_files/

    sha256  e38f47279ab8dcbafe405f58b197c8068c13cdbdaedd9451afefeb37bc692423  family.txt.gz
    sha256  8690a4f50036aac46ae49a2aac4afaae836b7420fb4a0a8e70e2818ef8b6e573  family_ncbi.txt.gz
    sha256  36bed212f5e8beb8bfe54dc9ccfa1b5ce60dbfb2795701bd5ea942196bda2264  taxonomy.txt.gz
    sha256  3fb1b2d0db7ffab12dee153a85dfe96c717826e413c9111ba665bb33dabc1207  clan_membership.txt.gz
    sha256  672327d20165be841027fa1551fcb7eba8c3784cceddfee3fdacb9c880f32528  version.txt.gz

NOTE: ``CURRENT`` is a moving target. Phase 2 must pin an explicit release
directory (e.g. ``.../Rfam/15.0/``) in `data/manifests/`, not ``CURRENT``.

Definition
----------
A family is counted as *virus-only* when **every** NCBI taxid that Rfam's
``family_ncbi`` table associates with it resolves to a ``taxonomy`` row whose
tax-string starts with ``Viruses``. This is deliberately conservative: families
that also match cellular hosts (e.g. retroviral elements that hit endogenised
copies) are excluded, so the count is a floor, not a ceiling.
"""

import collections
import gzip
import os
import statistics
import sys

# family.txt column indices (Rfam 15.x schema)
COL_ACC, COL_ID, COL_DESC = 0, 1, 3
COL_NUM_SEED, COL_NUM_FULL, COL_TYPE, COL_NUM_SPECIES = 14, 15, 18, 20

CLADE_SUFFIXES = ("viridae", "viricetes", "virales")


def load_viral_taxids(path):
    viral = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[2].startswith("Viruses"):
                viral[parts[0]] = parts[2]
    return viral


def load_family_taxa(path, viral):
    """family_ncbi.txt columns: ncbi_id, species_name, rfam_acc."""
    viral_hits = collections.defaultdict(set)
    all_hits = collections.defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            taxid, acc = parts[0], parts[2]
            all_hits[acc].add(taxid)
            if taxid in viral:
                viral_hits[acc].add(taxid)
    return viral_hits, all_hits


def load_family_meta(path, keep):
    meta = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= COL_NUM_SPECIES or not parts[COL_ACC].startswith("RF"):
                continue
            if parts[COL_ACC] not in keep:
                continue
            meta[parts[COL_ACC]] = {
                "id": parts[COL_ID],
                "desc": parts[COL_DESC],
                "num_seed": int(parts[COL_NUM_SEED]),
                "num_full": int(parts[COL_NUM_FULL]),
                "num_species": int(parts[COL_NUM_SPECIES]),
                "type": parts[COL_TYPE],
            }
    return meta


def load_clans(path):
    clan_of = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                clan_of[parts[1]] = parts[0]
    return clan_of


def best_clade(tax_string):
    tokens = [t.strip() for t in tax_string.split(";") if t.strip()]
    for suffix in CLADE_SUFFIXES:
        for token in tokens:
            if token.endswith(suffix):
                return token
    return tokens[1] if len(tokens) > 1 else "unclassified"


def main(dirpath, tsv_out=None):
    viral = load_viral_taxids(os.path.join(dirpath, "taxonomy.txt.gz"))
    viral_hits, all_hits = load_family_taxa(
        os.path.join(dirpath, "family_ncbi.txt.gz"), viral)
    virus_only = sorted(a for a in viral_hits if viral_hits[a] == all_hits[a])
    meta = load_family_meta(os.path.join(dirpath, "family.txt.gz"), set(virus_only))
    clan_of = load_clans(os.path.join(dirpath, "clan_membership.txt.gz"))

    with gzip.open(os.path.join(dirpath, "version.txt.gz"), "rt") as fh:
        version_row = fh.read().strip()
    print("Rfam version.txt : %s" % version_row)
    print("viral taxids in taxonomy table : %d" % len(viral))
    print("families touching >=1 viral taxid : %d" % len(viral_hits))
    print("virus-ONLY families : %d" % len(virus_only))
    print("  ...of which in an Rfam clan : %d"
          % sum(1 for a in virus_only if a in clan_of))
    print()

    seeds = [meta[a]["num_seed"] for a in virus_only if a in meta]
    print("num_seed over virus-only families: min=%d median=%d mean=%.1f max=%d"
          % (min(seeds), statistics.median(seeds),
             statistics.mean(seeds), max(seeds)))
    for thr in (5, 10, 15, 20, 50):
        n = sum(1 for s in seeds if s < thr)
        print("  num_seed <%-3d : %3d  (%.0f%%)" % (thr, n, 100 * n / len(seeds)))
    print()

    by_type = collections.Counter(meta[a]["type"] for a in virus_only if a in meta)
    print("RNA type breakdown:")
    for key, count in by_type.most_common():
        print("  %-30s %d" % (key, count))
    print()

    clade_of = {}
    for acc in virus_only:
        counts = collections.Counter(best_clade(viral[t]) for t in viral_hits[acc])
        clade_of[acc] = counts.most_common(1)[0][0]
    print("virus-only families per clade (top 20):")
    for key, count in collections.Counter(clade_of.values()).most_common(20):
        print("  %-28s %d" % (key, count))

    if tsv_out:
        with open(tsv_out, "w", encoding="utf-8") as fh:
            fh.write("rfam_acc\trfam_id\tclade\tclan\trna_type\t"
                     "num_seed\tnum_full\tnum_species\tdescription\n")
            for acc in sorted(virus_only, key=lambda a: (clade_of[a], a)):
                m = meta.get(acc)
                if not m:
                    continue
                fh.write("\t".join([
                    acc, m["id"], clade_of[acc], clan_of.get(acc, "-"),
                    m["type"].rstrip(";"), str(m["num_seed"]),
                    str(m["num_full"]), str(m["num_species"]), m["desc"],
                ]) + "\n")
        print("\nwrote %s" % tsv_out)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
