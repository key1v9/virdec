# Phase 3 discovery gate re-check

**GATE VERDICT — PASS WITH WARNINGS**

Reviewed `4906c399fe7adddc72ec420de6e8c229bdcb66aa` against `da4f862f4198101bc506473012bcbb515f6a9c51` on 2026-12-26. **C1 is closed for the fixed batch.** The [versioned catalog](../../experiments/20261226-h2-catalog-v2/outputs/candidate_catalog_v2.tsv) supplies the missing exclusion decisions and learned productions. Phase 3 can advance to exploratory falsification. **Zero H2 successes are established.** None of the five currently combines a strict Rfam pass with two qualifying supplied pairs, even before the other checks. The historical data cannot establish genome-wide FDR or independent replication.

The [original audit](phase3_discover_skeptic_audit.md) and [ADR-0004](../decisions/0004-phase3-killcheck1-and-phase4-prereg.md) define the issues reviewed. I checked saved inputs, code, hashes and outputs independently. No new searches, recruitment, R-scape runs, nulls or novelty reviews were performed. No phase or ledger action was taken.

## C1, W5 and W6 · Reconstructing both screens

The requested `raw_cm_hits_all.tsv` is named [batched_cmsearch_hits.tsv](../../experiments/20261226-h2-catalog-v2/outputs/batched_cmsearch_hits.tsv) in this commit. The actual strict fields are `passes_strict_raw_rfam_e001` and `component_passes_strict_raw_rfam_e001`. Use the component fields for family decisions. Unprefixed fields describe the representative.

I matched all 1,813 FASTA records to their genomic slices and orientations, verified the 231,408-nt search space, counted 4,336 Rfam and 10,006 Fremin models, and compared all 18 original fields in row order against the three completed ZIP tables. All **43 Rfam, 495 Fremin and 0 GA** rows reconcile. None prints batch E ≥ 0.01. I independently recalculated lengths, raw and adjusted counts, distinct accessions, modal models, minima, strands, labels and flags for all 22 clusters and 21 components. The TSV and JSON agree throughout.

| Adjusted pass, strict Rfam fail | Representative raw rows | Component raw rows | Representative minimum library E | Component minimum library E |
|---|---:|---:|---:|---:|
| A107 + A131 | 4 | 7 | 0.462062 | 0.044869 |
| A118 | 3 | 3 | 0.386215 | 0.386215 |
| A238 | 4 | 4 | 0.585639 | 0.585639 |
| B040 | 2 | 2 | 0.813167 | 0.813167 |

- **C1 closed.** Of 12 adjusted passes, eight also pass strict batch Rfam. A107 adds A131's three Rfam and 17 Fremin rows for component totals of seven and 39. The Rfam minimum is A131's IRES_Bip. The Fremin minimum is A131's DNAVirus_1781 at 0.371024. Each row keeps its own cluster scaling. The seven Rfam rows span three accessions. Repeat evidence cannot be counted as independent.
- **W5 closed for reporting.** Batch raw decisions are limited to printed per-model E < 0.01. The saved standalone A107 Rfam table has 17 such rows versus four batched. The smallest cluster multiplier is 2,644 × 4,336 / 231,408 ≈ 49.54, so an omitted E ≥ 0.01 cannot become an adjusted hit by this rescaling alone. The installed Infernal 1.1.5 manuals (`cmsearch.1` lines 130–136 and `cmscan.1` lines 145–152) support the ADR's matched-space qualification. From 2 × 231,408 to 2 × cluster length × model count, the ratio gives the reported library E at fixed calibration and score. Default scan space varies by query. Equal nominal thresholds do not guarantee equal hit lists or unrounded E-values.
- **W6 closed.** A238 has six RNAVirus_630 rows with modal minimum 0.040953. Its overall Fremin minimum is the reverse DNAVirus_4811 row at 0.014743. The [findings log](../findings-log.md#log) correction gives these accurately. Its “2–4” and “0.39–0.81” apply to representatives only. The original “exact” wording and candidate labels remain in historical line 27. The log makes no cmscan equivalence claim. Neither the appended correction nor the ADR counts adjusted-only negatives as H2 successes.

## W1–W4 · Claims, grammar and provenance

**W1–W2 addressed by superseding text, with a wording caveat.** The append-only log still contains the original selection claim at line 26. Line 28 limits it to sampled-window associations. Leviviricetes has the largest observed differences in the saved summary (−2.348 MFE z, +0.317 bits/node). Of 186 positives in 4,609 primary windows, 51 are reverse-only. Adding grammar changes AUROC from 0.8357 to 0.8327 and AUPRC from 0.1466 to 0.1442. The ADR explicitly rejects an equivalence inference and explains the one-base, either-strand subset label. The correction alone omits that full explanation. Cite it with the ADR and describe no detected improvement. No causal selection inference follows.

**W3 closed for §6 evidence.** I matched the 1,290 representative NR98 records to ungapped Stockholm rows, coordinates, MFE structures and energies. I reversed and separately permuted the documents within each of 21 families and the pooled corpus, bypassing the builder's key sort. Both runs reproduced all rules and per-locus activation maps. An independent parser expanded every serialized production and matched its saved expansion and length. All 392 summary rows, ranks and locus counts agree.

| Scope | TreeRePair | Structural Re-Pair | Structural rules with negative signed savings |
|---|---:|---:|---:|
| Families | 481 | 3,521 | 2,763 |
| Pooled | 220 | 1,958 | 1,626 |

TreeRePair is MDL-gated. Structural Re-Pair uses frequency stopping with minimum count two and retains signed KT changes, as [documented](../../experiments/20261226-h2-catalog-v2/notes.md). The rules describe selected recruits. All 50,906 z30 survivors passed the grammar filters. This comparison supplies no evidence of an incremental discovery advantage or end-to-end discovery order invariance.

**W4 mitigated, historical limitation remains.** All 46 ZIP members match their local originals. All 23 Python snapshots match hashes across eight command blocks. The archive contains A131, eight individual tables, three batch tables and the stage metadata. Across the three screen checkpoints, 0, 4 and 8 prerequisite hashes differ from final outputs. Control and report have zero differences. The prior interrupted run and missing recruit BLAST matrices preclude full historical replay or an independent recount of those scores. Clean v2 replay reads the committed ZIP, so I checked it separately against local evidence.

## W7–W10 · Overlaps, support and interpretation

**W7 closed for the ledger of overlaps.** A fresh interval join of every recruit against both Stage 1 tables reproduced all 196 intersections including 116 opposite-strand intersections. The single printed E = 0.01 row intersects A152 h97 by seven bases and is flagged. A238 has 11 distinct NR98 Fremin overlaps in 12 intersections, A424 has two in three. The other three representatives and A131 have none. All five have Stage 1 accession coverage. A covered accession only establishes that the smaller Stage 1 libraries were searched.

**W8 closed.** All 98 pairs match one-set output and the supplied-structure assignments agree with Stockholm SS_cons and starred power rows. Of 23 supplied and 75 off-structure pairs, 57 triggered separation ≤3 or reported canonical percentage <50%, all off-structure. A238's 225–226 is adjacent, 0.6% canonical, E = 7.89014e−28 and outside the supplied structure. Of 338 complete rows, 336 map to annotated codon positions 1–2. Treat it as a likely coding artifact, with no primary structural credit. The supplied minimum is 5.72088e−6 at 173–209. The flag alone cannot prove causation.

**W9 mitigated and W10 scoped to exploratory work.** The five-member universe and exclusion of four controls are explicit. The table applies the ADR's pair filter to the original alignments as a diagnostic. These are pre-exclusion counts. Expected counts are the reported one-set power estimates.

| Representative | Strict Rfam | Supplied / qualifying | Expected | NR98 overlapping any component seed |
|---|---|---:|---:|---:|
| A107 | Fail | 4 / 4 | 6.6 | 26/160 |
| A238 | Fail | 3 / 2 | 6.5 | 14/339 |
| A424 | Pass | 1 / 1 | 2.1 | 8/19 |
| A462 | Pass | 1 / 1 | 4.5 | 8/14 |
| A602 | Pass | 1 / 1 | 0.4 | 10/11 |

The ADR's 14/160 for A107 is correct for its own seeds. **Excluding seeds from both members removes 26/160 before other filters.** A238's 167–220 has 57.7% canonical support and misses the prospective 60% cutoff despite passing the descriptive 50% flag. A602 has at most one non-seed record and cannot provide the required independent subset evidence here. Preserve depleted or low-power results as inconclusive.

## Phase 4 readiness

ADR-0004 fixes five checks, the denominator, four score/null combinations, 500 draws per locus, two 100-draw alignment vetoes, an expected-count floor of two, and separate replication. It explicitly withholds genome-wide inference. **Before observing null outcomes, lock these remaining choices in a dated clarification.**

1. **Eligibility and missingness.** Define unresolved coverage, partial or ambiguous annotations, adequate conditional variation, minimum usable draws and alignment-null adequacy numerically where applicable. State the disposition of invalid draws and loci. A failed or inadequate check cannot support advancement. Keep all five in adjustment with missing tests assigned p = 1. The three strict passes each have two raw Fremin rows requiring adjudication. A107 and A238 remain literal failures regardless of adjudication.
2. **Alignment decisions.** Freeze the supplied-pair reference, column mapping across realignments, treatment of lost columns and gaps, which subsets face the vetoes, and whether the same two pairs must replicate. Define the independent sample and exclusion boundary before seeing support. The clean and non-seed subsets overlap. Neither is independent replication. Distinguish underpower from a powered failure and use the full component seed union.
3. **Multiplicity and dependence.** Make adjusted maximum-p conjunctions explicitly binding. With valid marginal p-values, the maximum tests the conjunction. Looking only at four separately adjusted lists would not by itself establish conjunction FDR. Shared ancestry, selection and shared accessions undermine automatic calibration. BY sensitivity cannot repair invalid marginal p-values. State how conflicting sensitivity results will be labeled and how multiple confirmatory alignments will be accounted for. The 0.05/22 calculation is descriptive.
4. **Resolution and selection.** At rank one, 5/501 = 0.009980 is just below 0.01. One exceedance misses that rank-one cutoff. The corresponding isolated BY floor is 0.02279. Zero of 100 alignment exceedances gives 1/101, a veto diagnostic only. Across 179,414 windows the rank-one BH threshold is 5.57 × 10⁻⁸. The planned five-component tests cannot meet the spec's all-window proof requirement. The entire adaptive selection history remains uncalibrated. Keep H2 unconfirmed even if a candidate clears these exploratory checks.

## Reproducibility record

The initial checkout was clean. During review an external start event (sequence 110) appeared in `.swarm/events.jsonl`. I did not edit the ledger. No differences were found across the three Phase 2 runs, H2 discovery, H3, splits or manifests. I compared 639 tracked files bytewise by SHA-256 against the original commit, plus all 14 v2 files, builder and tests against the review commit. All 3,476 local H2 output pins, seven H2 inputs, five H3 output pins and nine v2 output pins match. The split SHA-256 is `de0740875709f6ad2b3d73bb5c5467676744b61a20fc2847971b72cebb4f1d04`.

| Artifact | SHA-256 |
|---|---|
| v2 output manifest | `d6c8e7a0bb81816b6959d40915fbb221c49e8ab5fcf2aecebafb9999606c6f68` |
| Catalog TSV | `4eb4b64d23e9ffc08f9c2e8511c20f69ca9473ce3e470ec970031f162be808a0` |
| Evidence ZIP | `f5c397189c2d0e89cbdf364192432c8e073909972e54cd957e162a070097184d` |
| H2 output manifest | `2abc11d0ad1a45508832d0bf42b1af8cc1fbe08da6c0d01c536c1651a28a4a2e` |
| H3 metrics | `0ff08ff6e0de1d0719fa2c3216976fe6e7a2f87f9d5a2ef28b60efe895a5cfbc` |

Both test commands exited 0, with **7/7** targeted and **155/155** total. A clean tracked-input replay in the existing environment matched **14/14 files**, including every output, and the temporary directory was removed. Run from the repository root in a fresh shell with the local environment installed.

```bash
export PYTHONDONTWRITEBYTECODE=1 UV_NO_SYNC=1 PYTEST_ADDOPTS='-p no:cacheprovider -rA'
uv run pytest tests/test_catalog_v2.py
uv run pytest -q
set -eu -o pipefail
d=/tmp/virdec_recheck_v2
mkdir "$d"
trap 'rm -rf "$d"' EXIT
git archive 4906c39 src scripts/build_catalog_v2.py experiments/20261226-h2-{catalog-v2,discover-candidates} data/manifests/refseq_tier1_index.tsv.gz | tar -xf - -C "$d"
PYTHONPATH="$d/src" PYTHONHASHSEED=941 PYTHONDONTWRITEBYTECODE=1 UV_NO_SYNC=1 uv run python "$d/scripts/build_catalog_v2.py" --output-dir "$d/replay"
diff -r "$d/experiments/20261226-h2-catalog-v2" "$d/replay"
find "$d/replay" -type f | wc -l
```

<details>
<summary>Independent checks on the saved evidence, including the ignored local H2 files and original data</summary>

Run from the repository root at the reviewed commit. The grammar permutation check reuses the production encoders directly on alignment-derived inputs. The final expansion check parses their output independently.

```bash
PYTHONDONTWRITEBYTECODE=1 UV_NO_SYNC=1 uv run python - <<'PY'
import csv, hashlib, json, re, subprocess, tarfile, io, math, gzip
from pathlib import Path
from zipfile import ZipFile
from collections import Counter, defaultdict
E=Path('experiments')
H=E/'20261226-h2-discover-candidates'
V=E/'20261226-h2-catalog-v2'
D=H/'outputs'
O=V/'outputs'
Z=ZipFile(O/'h2_evidence.zip')
def read(p): return json.loads(p.read_bytes())
def tab(name): return list(csv.DictReader((O/(name+'.tsv')).open(),delimiter='\t'))
def sha(b): return hashlib.sha256(b).hexdigest()
def rows(s): return [l.split() for l in s.splitlines() if l.strip() and not l.startswith(('#','no significant pairs'))]
cat={x['id']:x for x in read(O/'candidate_catalog_v2.json')}
old={x['id']:x for x in read(D/'candidate_catalog.json')}
items=dict(old,A131=json.loads(Z.read('outputs/searches/A131.json')))
rep={i:k for k,x in old.items() for i in x['cluster_ids']}
assert len(rep)==sum(len(x['cluster_ids']) for x in old.values())==len(items)==22
assert rep.keys()==items.keys()
assert len(cat)==21 and cat.keys()==old.keys()
def flat(v): return ','.join(v) if isinstance(v,list) else '' if v is None else str(v)
assert tab('candidate_catalog_v2')==[{k:flat(v) for k,v in x.items()} for x in cat.values()]

paths=[str(p) for p in E.glob('2026*') if p!=V]+['data/splits','data/manifests']
subprocess.run(['git','diff','--exit-code','da4f862','4906c39','--',*paths],check=True)
for rev,dirs in [('da4f862',paths),('4906c39',[str(V),'scripts/build_catalog_v2.py','tests/test_catalog_v2.py'])]:
    t=tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','archive',rev,*dirs])))
    files=[m for m in t if m.isfile()]
    for m in files: assert sha(t.extractfile(m).read())==sha(Path(m.name).read_bytes()),m.name
    print(rev,len(files))
def check(root,manifest):
    for name,val in manifest.items():
        with (root/name).open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==val,name
    print(root,len(manifest))
pins=read(D/'checksums.json')
check(D,pins)
check(O,read(O/'checksums.json'))
check(E/'20261226-h3-multirealm-profile/outputs',read(E/'20261226-h3-multirealm-profile/metrics.json')['output_sha256'])
check(Path('.'),read(H/'config.json')['inputs'])
assert Z.testzip() is None and len(Z.namelist())==len(set(Z.namelist()))
for n in Z.namelist(): assert Z.read(n)==(H/n).read_bytes(),n
for p in (H/'source').rglob('*'):
    if p.suffix in ('.py','.json'): assert str(p.relative_to(H)) in Z.namelist()
stages='mask scan cluster screen screen-1 screen-2 control report'.split()
sums={}
for stage,block in zip(stages,(H/'command.txt').read_text().split('# HEAD ')[1:],strict=True):
    for h,n in re.findall(r'^# ([0-9a-f]{64}) (.+)$',block,re.M):
        sums['source/'+stage+'/'+Path(n).name]=h
    key='source/'+stage+'/prerequisites.json'
    if key in Z.namelist():
        diff=[n for n,v in json.loads(Z.read(key)).items() if pins.get(n)!=v]
        print(stage,len(diff),diff[:2])
assert sums=={n:sha(Z.read(n)) for n in Z.namelist() if n.endswith('.py')}
print(len(sums),len(Z.namelist()))

rf=Path('data/cache/Rfam15.2_all.cm')
assert sha(rf.read_bytes())==read(D/'screen.json')['rfam_all_sha256']
for p in (rf,Path('data/raw/fremin2023/fremin2023_all.cm')):
    print(p,sum(l.startswith(b'INFERNAL1/') for l in p.open('rb')))
m=read(E/'20261226-h3-multirealm-profile/metrics.json')
print('H3',[(k,sum(x[k] for x in m['primary_counts_by_group'])) for k in ('n_known_any','n_known_reverse_only','n_windows')])
scan=read(D/'scan.json')['counts'].values()
print('H2',[sum(x[k] for x in scan) for k in ('folded','z30_pass','grammar_pass')])
for k in ('cmsearch','cmscan'):
    print(k,sha(Path(f'.tools/infernal/share/man/man1/{k}.1').read_bytes()))
for i in read(V/'metrics.json')['with_supplied_support']:
    print(i,[(r['left'],r['right'],r['canonical_pct']) for r in tab('rscape_significant_pairs') if r['id']==i and r['in_supplied']=='True'])
    print('raw fremin',cat[i]['component_fremin_raw_e001_hits'])
print('adjusted',sum(x['component_passes_elib_and_ga'] for x in cat.values()))
print('both',sum(x['component_passes_elib_and_ga'] and x['component_passes_strict_raw_rfam_e001'] for x in cat.values()))
print('supplied',[i for i,x in cat.items() if x['component_passes_elib_and_ga'] and x['rscape_supplied_cov_pairs']])

from decimal import Decimal as Q
from Bio.SeqIO.FastaIO import SimpleFastaParser
def fasta(p):
    with p.open() as f: return {k.split()[0]:s for k,s in SimpleFastaParser(f)}
fa=fasta(D/'searches/all_recruited.fa')
loci={}
for i,x in items.items():
    for j,r in enumerate(x['members']): loci[f'{i}::s{j}']=r
    for r in x['recruits']: loci[i+'::'+r['key']]=r
assert {k:r['seq'] for k,r in loci.items()}==fa and len(fa)==1813
bp=Counter()
for k,s in fa.items(): bp[k.split('::')[0]]+=len(s)
total=sum(bp.values())
assert total==231408
libs={'rfam':4336,'fremin':10006}
hits=tab('batched_cmsearch_hits')
cl={r['cluster_id']:r for r in tab('cluster_evidence')}
assert cl.keys()==items.keys()
for lib in [*libs,'rfam_ga']:
    raw=Z.read('outputs/searches/all_recruited.'+lib+'.tbl').decode()
    assert raw.rstrip().endswith('# [ok]') and ('--cut_ga' if lib=='rfam_ga' else '-E 0.01') in raw
    assert rows(raw)==[list(r.values())[2:20] for r in hits if r['library']==lib]
    print(lib,len(rows(raw)),sum(Q(f[15])==Q('.01') for f in rows(raw)))
assert len(hits)==538
for r in hits:
    i,key=r['label'].split('::')
    assert i==r['cluster_id'] and r['target']==loci[r['label']]['target']
    assert r['nr98']==str(key in items[i]['nr98']) and int(r['cluster_bp'])==bp[i]
    r['v']=Q(r['e_batch'])*bp[i]*libs[r['library']]/total
    assert math.isclose(float(r['e_lib']),float(r['v']),rel_tol=1e-14)
for i in items:
    a=cl[i]
    assert a['id']==rep[i] and int(a['n_seqs_nr98'])==len(items[i]['nr98'])
    for lib in libs:
        path=f'outputs/searches/{i}.{lib}.tbl'
        if path in Z.namelist():
            n=sum(Q(f[15])<Q('.01') for f in rows(Z.read(path).decode()))
            assert n==int(a[lib+'_standalone_raw_hits'])
        else: assert not a[lib+'_standalone_raw_hits']
    if i in cat:
        assert old[i]['cluster_ids']==cat[i]['cluster_ids']
        assert all(flat(cat[i][k])==v for k,v in a.items() if k in cat[i])
    for group,prefix,data in [([i],'',a)]+([(old[i]['cluster_ids'],'component_',cat[i])] if i in cat else []):
        def ck(k,v):
            got=data[prefix+k]
            if isinstance(v,Q): assert math.isclose(float(got),float(v),rel_tol=1e-14),(i,k,v,got)
            else: assert flat(got)==flat(v),(i,k,v,got)
        ck('rfam_ga_hits',0)
        passed=True
        for lib in libs:
            sub=[r for r in hits if r['cluster_id'] in group and r['library']==lib]
            nr=sum(Q(r['e_batch'])<Q('.01') for r in sub)
            ne=sum(r['v']<Q('.01') for r in sub)
            ck(lib+'_raw_e001_hits' if prefix else 'strict_raw_'+lib+'_e001_hits',nr)
            ck('passes_strict_raw_'+lib+'_e001',nr==0)
            ck(lib+'_elib_hits',ne)
            ck(lib+'_raw_accessions',len({r['target'] for r in sub}))
            passed &= ne==0
            counts=Counter(r['model'] for r in sub)
            mode=min((m for m in counts if counts[m]==max(counts.values())),default=None)
            ck(lib+'_modal_model',mode)
            ck(lib+'_modal_hits',counts[mode])
            ck(lib+'_modal_min_elib',min((r['v'] for r in sub if r['model']==mode),default=None))
            best=min(sub,key=lambda r:(r['v'],r['model'],r['label'],r['strand']),default={})
            ck(lib+'_min_elib',best.get('v'))
            for k in ('model','label','strand'): ck(lib+'_min_elib_'+k,best.get(k))
        ck('passes_elib_and_ga',passed)
for i,r in cat.items():
    if r['component_passes_elib_and_ga'] and not r['component_passes_strict_raw_rfam_e001']:
        print(i,[(k,r[k]) for k in ('strict_raw_rfam_e001_hits','rfam_raw_accessions','component_rfam_raw_e001_hits','component_rfam_raw_accessions','component_rfam_min_elib','component_fremin_min_elib')])
print('fremin',[(k,v) for k,v in cat['A238'].items() if k.startswith('fremin')])
print('merged',[(k,v) for k,v in cat['A107'].items() if k.startswith('component_')])
print('smallest cluster',min(bp.values()))
print('boundary',[(r['library'],r['label']) for r in hits if Q(r['e_batch'])>=Q('.01')])

by=defaultdict(list)
for lib in ('rfam','fremin'):
    for f in rows((D/(lib+'.tbl')).read_text()):
        a,b=sorted(map(int,f[7:9]))
        by[f[0]].append([lib,f[2],a-1,b,f[9],f[15],float(f[15])==.01])
        if float(f[15])>=.01: print('boundary',lib,f[2],f[15])
with gzip.open('data/manifests/refseq_tier1_index.tsv.gz','rt') as stream:
    covered={r['accession'] for r in csv.DictReader(stream,delimiter='\t') if
        r['tier1_category'] in ('small_ssdna_phage','small_dna_phage_other') or
        (r['tier1_category']=='ssrna_phage' and r['tax_class']=='Leviviricetes') or
        (r['tier1_category']=='riboviria_rna' and r['genome_type']=='+ssRNA' and r['family'] in ('Botourmiaviridae','Secoviridae','Betaflexiviridae','Tombusviridae'))}
assert len(covered)==1745
expected=[]
for c in tab('cluster_evidence'):
    i=c['cluster_id']
    x=items[i]
    assert c['stage1_uncovered_accessions']==','.join(sorted({r['target'] for r in x['recruits']}-covered))
    rec=[]
    for r in x['recruits']:
        for mask in by[r['target']]:
            n=len(range(max(mask[2],r['start']),min(mask[3],r['end'])))
            if n: rec.append([rep[i],i,r['key'],r['key'] in x['nr98'],r['target'],r['start'],r['end'],r['strand'],*mask,n])
    expected.extend(tuple(map(str,v)) for v in rec)
    for lib in ('rfam','fremin'):
        for group in ('raw','nr98'):
            ks=[v[2] for v in rec if v[8]==lib and (v[3] or group=='raw')]
            k=f'stage1_{lib}_{group}_'
            assert len(ks)==int(c[k+'intersections']) and len(set(ks))==int(c[k+'overlaps'])
    if i in read(V/'metrics.json')['with_supplied_support'] or i=='A131':
        seeds=[s for m in old[rep[i]]['cluster_ids'] for s in items[m]['members']]
        def shared(r,s): return r['target']==s['target'] and max(r['start'],s['start'])<min(r['end'],s['end'])
        nr=[r for r in x['recruits'] if r['key'] in x['nr98']]
        counts=[sum(any(shared(r,s) for s in group) for r in nr) for group in (x['members'],seeds)]
        assert counts[0]==int(c['nr98_seed_reuse'])
        print(i,len(nr),counts,len(rec),len(set(v[2] for v in rec if v[3])),c['stage1_uncovered_accessions'])
assert Counter(expected)==Counter(tuple(r.values()) for r in tab('stage1_recruit_overlaps'))
print('overlaps',len(expected),sum(v[7]!=v[12] for v in expected),sum(v[14]=='True' for v in expected))

align={}
ledger=tab('rscape_significant_pairs')
for i,x in old.items():
    sto=(D/f'alignments/{i}.sto').read_text()
    align[i]={v[0]:v[1].upper().replace('T','U') for v in rows(sto) if v[0]!='//'}
    assert list(align[i])==x['nr98']
    for r in x['recruits']:
        if r['key'] in align[i]: assert re.sub('[.-]','',align[i][r['key']])==r['seq'].replace('T','U')
    ss=''.join(l.split()[-1] for l in sto.splitlines() if l.startswith('#=GC SS_cons'))
    stack=[]
    given=set()
    for pos,ch in enumerate(ss,1):
        if ch in '(<[{': stack.append(pos)
        if ch in ')>]}': given.add((stack.pop(),pos))
    base=D/f'rscape/{i}/one'
    cov=rows((base/'rscape.cov').read_text())
    power=(base/'rscape.power').read_text()
    flagged={(int(v[1]),int(v[2])) for v in rows(power) if v[0]=='*'}
    keep=[r for r in ledger if r['id']==i]
    assert len(keep)==len(cov)
    for v,r in zip(cov,keep,strict=True):
        l,h,s,e,p,n,w,eff,pct,c=v[-10:]
        pair=int(l),int(h)
        assert (pair in given)==(v[0]=='*')==(pair in flagged)==(r['in_supplied']=='True')
        assert (l,h,s,p,eff,pct.strip('()%'))==tuple(r[k] for k in ['left','right','score','pvalue','nseff','nseff_pct'])
        assert tuple(map(float,[e,n,w,c]))==tuple(float(r[k]) for k in ['E-value','substitutions','power','canonical_pct'])
        assert float(e)<.05 and int(h)-int(l)==int(r['d'])
        assert r['suspect_sl_flag']==str(int(h)-int(l)<=3 or float(c)<50)
    if i in read(V/'metrics.json')['with_supplied_support']:
        print(i,len(flagged),sum(r['in_supplied']=='True' and int(r['d'])>3 and float(r['canonical_pct'])>=60 for r in keep),cat[i]['rscape_expected_cov'],cat[i]['rscape_supplied_min_evalue'])
print(len(ledger),sum(r['in_supplied']=='True' for r in ledger),Counter(r['in_supplied'] for r in ledger if r['suspect_sl_flag']=='True'))
bed=defaultdict(list)
for v in csv.reader(open('data/raw/refseq_viral/tier1_cds.bed'),delimiter='\t'):
    if not v[0].startswith('#'): bed[v[0]].append(v)
ph=Counter()
for r in old['A238']['recruits']:
    s=align['A238'].get(r['key'])
    if not s or not set(s[224:226])<=set('ACGU'): continue
    b,=[v for v in bed[r['target']] if int(v[1])<r['end'] and int(v[2])>r['start']]
    assert b[5:7]==['+','1'] and r['strand']=='+'
    pos=r['start']+len(re.sub('[.-]','',s[:224]))
    ph[tuple((p-int(b[1]))%3+1 if int(b[1])<=p<int(b[2]) else 0 for p in (pos,pos+1))]+=1
print(ph)

import random, RNA
from scripts.build_catalog_v2 import tree_rules,string_rules
from virdec.grammars.tree_repair import rna_tree_to_ordered
from virdec.representations.tokens import structural_tokens
from virdec.representations.tree import build_rna_tree
g=read(O/'grammar_rules_catalog.json')
inputs={}
for i,msa in align.items():
    loc=g['families'][i]['loci']
    assert set(loc)=={i+'::'+key for key in msa}
    rs={r['key']:r for r in old[i]['recruits']}
    for key,seq in msa.items():
        k=i+'::'+key
        db,energy=RNA.fold_compound(re.sub('[.-]','',seq)).mfe()
        for d in [loc[k],g['corpus']['loci'][k]]:
            assert d['structure']==db and d['mfe']==round(energy,3)
            assert all(d[field]==rs[key][field] for field in ('target','start','end','strand'))
        inputs[k]=rna_tree_to_ordered(build_rna_tree(db),view='topo'),structural_tokens(db,split_helices=True)
assert inputs.keys()==g['corpus']['loci'].keys()
out=[]
rng=random.Random(20261226)
stats=Counter()
for i in [*old,'corpus']:
    obj=g['corpus'] if i=='corpus' else g['families'][i]
    loc=obj['loci']
    for j,(name,func) in enumerate([('tree_repair',tree_rules),('structural_repair',string_rules)]):
        keys=sorted(loc,reverse=True)
        for _ in range(2):
            rules,use=func([inputs[k][j] for k in keys])
            assert dict(zip(keys,use,strict=True))=={k:v[name] for k,v in loc.items()}
            for r in rules:
                r['document_frequency']=sum(r['rule'] in counts for counts in use)
            rules.sort(key=lambda r:(-r['document_frequency'],-r['mdl_bits_saved'],r['rule']))
            assert rules==obj[name],(i,name)
            rng.shuffle(keys)
        stats[(i=='corpus',name)]+=len(rules)
        stats[(i=='corpus',name,'negative')]+=sum(r['mdl_bits_saved']<0 for r in rules)
        for rank,r in enumerate([r for r in rules if r['document_frequency']>=2][:10],1):
            rid=r['rule']
            counts=[f'{k}={loc[k][name][rid]}' for k in sorted(loc) if rid in loc[k][name]]
            row=dict(id=i,grammar=name,rank=rank,documents=len(keys),**r,locus_counts=counts)
            out.append({k:flat(v) for k,v in row.items()})
assert out==tab('grammar_rules_summary')
print('summary',len(out),stats)

g=read(O/'grammar_rules_catalog.json')
def parse(s):
    tokens=re.findall(r'[^,()]+|[,()]',s)[::-1]
    def node():
        head=tokens.pop()
        args=[]
        if tokens and tokens[-1]=='(':
            tokens.pop()
            args.append(node())
            while tokens[-1]==',':
                tokens.pop()
                args.append(node())
            assert tokens.pop()==')'
        return head,args
    t=node()
    assert not tokens
    return t
def expand(t,env):
    head,args=t
    a=[expand(v,env) for v in args]
    if head in env: return env[head]
    if head in rules:
        params,body=rules[head]
        return expand(body,dict(zip(params,a,strict=True)))
    label,mask=head.split('@')
    mask=int(mask)
    assert mask.bit_count()==len(a)
    child='('+','.join(a[0])+')' if mask&2 else ''
    return [label+child]+(a[-1] if mask&1 else [])
for obj in [*g['families'].values(),g['corpus']]:
    expansions={}
    for row in sorted(obj['structural_repair'],key=lambda r:int(r['rule'][1:])):
        sym,rhs=row['production'].split(' -> ')
        seq=' '.join(expansions.get(x,x) for x in rhs.split())
        assert sym==row['rule'] and seq==row['expanded'] and len(seq.split())==row['expanded_length']
        expansions[sym]=seq
    rules={}
    for row in sorted(obj['tree_repair'],key=lambda r:int(r['rule'][1:])):
        lhs,rhs=row['production'].split(' -> ')
        sym,x=parse(lhs)
        assert sym==row['rule']
        params=[v[0] for v in x]
        rules[sym]=params,parse(rhs)
        forest=expand(rules[sym][1],{k:['?'+k[1:]] for k in params})
        s=forest[0] if len(forest)==1 else '__SEQ__('+','.join(forest)+')'
        assert s==row['expanded'],(s,row)
        assert len(re.findall(r'[A-Z][^(),]*',s.removeprefix('__SEQ__')))==row['expanded_length']
print('all serialized expansions matched')

from Bio.Seq import reverse_complement
gen=fasta(Path('data/raw/refseq_viral/tier1_genomes.fna'))
for k,r in loci.items():
    seg=gen[r['target']][r['start']:r['end']].upper()
    assert (seg if r.get('strand','+')=='+' else reverse_complement(seg))==fa[k].replace('U','T')
print('coordinates',len(loci))
for name in ['h3_realm_summary','h3_known_vs_bg']:
    data=list(csv.DictReader((E/'20261226-h3-multirealm-profile/outputs'/(name+'.csv')).open()))
    if name=='h3_realm_summary':
        print([(r['group'],r['metric'],round(float(r['accession_mean_real_minus_shuffle']),3)) for r in data if r['metric'] in ('mfe_zscore','tree_repair_bits_per_node')])
    else:
        print([(r['method'],r['auroc'],r['auprc']) for r in data if r['label_set']=='any' and r['method'].startswith('covariates_mfe')])
print('Floors',1/501,5/501,5*sum(1/j for j in range(1,6))/501,.01/179414,1/101)

PY
```

</details>
