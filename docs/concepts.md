---
title: Concepts
layout: default
nav_order: 4
---

# Concepts
{: .no_toc }

The model behind `genomeblocks`. Read this before the module guides: it explains why the API looks the way it does.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

The examples on this page use the small files of the test suite:
`peaks.bed` (seven intervals on chr1 and chr2), `genes.gtf` (three genes),
`loops.bedpe` (four loops), `signal.bw` and `genome.chrom.sizes`.

---

## Everything is a table; the row is the join key

A `Loci` is four numpy columns on a `Genome`, plus named extra columns:

```
codes    int32   chromosome code into the table's Genome
starts   int64   0-based start
ends     int64   end, exclusive
strands  int8    0 '.', 1 '+', 2 '-'
cols     dict    name, score, signalValue, ... — one array per column, aligned to the rows
```

Everything computed from a `Loci` has one row per row of the table, in the
same order: the signal cube `S[i]`, the motif matrix `M.iloc[i]`, the
annotation label `labels[i]`, the vertex `i` of an `Architecture`. There is
no uid → position dictionary to keep in sync; a boolean mask or an array of
row numbers selects the same rows everywhere:

```python
import genomeblocks as gb

L = gb.Loci.make("peaks.bed", keep=True)
S = L.signal(["signal.bw"], n_bins=10, flank=500)       # rows × tracks × bins
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 2 on track 0 (chr2)
S.shape
# -> (7, 1, 10)
open_rows = S[:, 0, :].mean(axis=1) > 5                 # a mask over the rows
L[open_rows]
# -> Loci(n=4, chroms=1, sorted, cols=[name, score])
L["mean_atac"] = S[:, 0, :].mean(axis=1)                # a new column, one value per row
L[0].uid, round(float(L["mean_atac"][0]), 3)
# -> ('chr1:900-1100(+)', 6.55)
```

The other tables are built from `Loci`, and their records point to rows:

| Table | Holds | Linked by |
|---|---|---|
| `Genes` | three interval tables (`spans`, `tss`, `features`) and three record tables (`genes`, `transcripts`, `links`) | a gene or transcript record holds the row of its span and of its TSS; a `links` record joins a transcript to a feature row |
| `Expression` | features × samples layers (`counts`, `tpm`, …) | row `i` is gene record `i`, transcript record `i`, or row `i` of a `Loci` |
| `Pairs` | the distinct anchors `P.anchors` (a `Loci`) and one record per loop | loop `k` is `P.anchors[P.a[k]]` and `P.anchors[P.b[k]]` |
| `Architecture` | vertices = the rows of a `Loci`; edges = `src`, `tgt` and the `ep` columns | `vp` columns are aligned to the `Loci` rows, `ep` columns to the edges |
| `Atlas` | the intervals of many tracks, as one interval index | each interval holds the row of its track |

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/columnar-rows.svg %}
</div><figcaption>
<strong>The row number is the join key.</strong> An Architecture's edges store row numbers of the CRE table, not uids; the annotation labels, the signal cube's first axis and every vertex column have one entry per row, in the table's order. One mask or row array selects the same rows everywhere. The records of a <code>Genes</code> point the same way: <code>genes</code> and <code>transcripts</code> hold the rows of their span and TSS, a transcript the row of its gene, and a <code>links</code> record a transcript row and a feature row.
</figcaption></figure>

`L[i]` hands out a read-only `LocusView` of row `i`; `genes["GENE_A"]` a
`GeneView` with `.tss`, `.transcripts` and `.exons`. Whole-set work never
iterates over views.

```python
genes = gb.Genes.make("genes.gtf")
genes.transcripts["gene"], genes.transcripts["tss"]     # gene record row; row of genes.tss
# -> (array([0, 0, 1, 2]), array([0, 3, 1, 2]))
genes["GENE_A"].tss
# -> Locus(chrom='chr1', start=1000, end=1001, strand='+')
```

---

## Each interval once

A `Loci` never holds the same `(chrom, start, end, strand)` twice, so a uid
(`chr1:900-1100(+)`) names exactly one row. A file or a frame with a
repeated interval raises, unless the caller keeps the first of each with
`on_duplicate="first"`. Data that repeat an interval are records that point
to it: two transcripts that start at one base share one row of `genes.tss`,
and two loops that share an anchor share one row of `P.anchors`.

```python
gb.Loci.from_records([("chr1", 10, 20), ("chr1", 10, 20)])
# -> ValueError: 1 row repeats an earlier interval; the first is chr1:10-20(.) (row 1). A Loci holds each interval once: pass on_duplicate='first' to keep the first row of each interval
gb.Loci.from_records([("chr1", 10, 20), ("chr1", 10, 20)], on_duplicate="first")
# -> Loci(n=1, chroms=1)
pairs = gb.Pairs.make("loops.bedpe")
len(pairs), len(pairs.anchors), pairs.a.tolist(), pairs.b.tolist()
# -> (4, 7, [0, 2, 1, 5], [3, 4, 5, 6])
```

---

## One `Genome` per family of tables, re-coded on contact

Chromosomes are stored as small integer codes into the table's `Genome`
(names ↔ codes, plus sizes when known). Tables made from one another —
`take`, `slop`, `merge`, an `Architecture`'s vertices, the tables of a
`Genes` — share one `Genome`. Tables read separately each get their own,
and an operation between two of them re-codes the other table onto
`self.genome` through a small lookup, adding the names it lacks:

```python
a = gb.Loci.from_records([("chr2", 10, 20), ("chr1", 5, 9)])
b = gb.Loci.from_records([("chr1", 1, 6), ("chrX", 1, 6)])
a.genome.names, b.genome.names
# -> (['chr2', 'chr1'], ['chr1', 'chrX'])
a & b                                 # rows of a that overlap b
# -> Loci(n=1, chroms=1)
a.genome.names                        # b was re-coded onto a's Genome
# -> ['chr2', 'chr1', 'chrX']
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genome-recode.svg %}
</div><figcaption>
<strong>One <code>Genome</code> per family of tables, re-coded on contact.</strong> <code>a</code> and <code>b</code> were read separately, so chr1 is code 1 in <code>a</code> and code 0 in <code>b</code>. <code>Loci._check</code> first runs the naming check (names in another style, <code>1</code> against <code>chr1</code>, would raise here), then builds a lookup from <code>b</code>'s names to <code>a</code>'s codes — appending chrX to <code>a</code>'s Genome — and makes <code>b′</code>, a twin of <code>b</code> with re-coded codes that shares <code>b</code>'s other arrays and is kept for the next call; <code>b</code> itself does not change. The overlap then runs on integer codes of one Genome.
</figcaption></figure>

Pass one `Genome` to several constructors to skip even that:

```python
g = gb.Genome.from_sizes("genome.chrom.sizes")
x = gb.Loci.make("peaks.bed", genome=g)
y = gb.Loci.from_records(["chr1:0-100"], genome=g)
x.genome is y.genome
# -> True
```

Codes are append-only and never change. Sorting uses a separate natural
order (chr1, chr2, …, chr10, …, chrX), so `sort()` gives the same order
whatever the order in which names were first seen.

{: .note }
> There is no session-wide `Genome`. Nothing has to be set up before the first call, and two analyses in one process cannot interfere.

---

## The naming check

Wherever two sets of chromosome names meet — two tables, a table and a
region, a table and a bigWig, BAM, FASTA, cooler or pairs file — the names
are checked:

1. **Another naming style raises.** `chr1` against `1`, or `chrM` against
   `MT`, raises `ValueError` naming both styles and the fix,
   `Loci.rename_chroms(mapping)`. A mismatch never turns silently into an
   empty overlap, a row of zeros or an empty sequence.
2. **Missing names warn.** Rows on chromosomes the other side lacks (a
   bigWig without chrY, a FASTA without a contig) give one `UserWarning`
   with their count; the call goes on and those rows get what an absent
   chromosome gives (no overlap, 0, NaN or `""`).

```python
ens = gb.Loci.from_records([("1", 950, 1050)])
L & ens
# -> ValueError: chromosome names in another naming style: Ensembl style (1) against UCSC style (chr1); rename them first with Loci.rename_chroms({'1': 'chr1'})
L & ens.rename_chroms({"1": "chr1"})
# -> Loci(n=1, chroms=1, sorted, cols=[name, score, mean_atac])
```

---

## Coordinates: 0-based, half-open, everywhere

Every table stores `[start, end)` in BED convention, `Genes` included. A
GTF or GFF3 1-based start becomes `start - 1` while parsing; UCSC genePred
tables are already 0-based. So a gene and a peak compare directly, and the
first base of a chromosome is `[0, 1)`.

**The TSS rule.** A TSS is the 1-bp interval `[t, t+1)` on the strand, with
`t = start` on `+` and `t = end - 1` on `-`:

```python
genes["GENE_A"].tss, genes["GENE_B"].tss
# -> (Locus(chrom='chr1', start=1000, end=1001, strand='+'), Locus(chrom='chr1', start=10999, end=11000, strand='-'))
genes.promoters(1000)[:2].to_records()      # TSS ± 1 kb, clipped at the chromosome start
# -> [('chr1', 0, 2001, '+'), ('chr1', 9999, 12000, '-')]
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/coords-tss.svg %}
</div><figcaption>
<strong>0-based, half-open, and the TSS rule on one axis.</strong> <code>[2, 6)</code> covers bases 2, 3, 4, 5 and has 6 − 2 = 4 of them; <code>[4, 4)</code> has no bases — it is the point between bases 3 and 4 — and lies inside <code>[2, 6)</code>. A gene's TSS is one base: <code>[8, 9)</code> at the start of a '+' gene, <code>[22, 23)</code> at <code>end − 1</code> of a '−' gene.
</figcaption></figure>

Two intervals overlap when `s1 < e2 and s2 < e1`; a zero-length interval
`[p, p)` is a point between two bases and overlaps `[s, e)` when
`s < p < e`.

---

## Inputs are objects

An argument that takes intervals takes a `Loci`; loops a `Pairs`; genes a
`Genes`; a contact matrix a `Contacts` or a path. A single region is a
region string (`"chr1:1,000-2,000"`, `"chr8:127.7-128.1 Mb"`) or a `Locus`.
A table is built once, at the edge of an analysis, and every later call
receives that object:

| Build a `Loci` from | With |
|---|---|
| a BED / narrowPeak / broadPeak file (`.gz` too) | `Loci.make(path)` |
| a pandas, polars or pyarrow frame | `Loci.from_frame(df)` (also `from_polars`, `from_arrow`, `from_bioframe`, `from_pyranges`, `from_bedtool`, `from_anndata`) |
| Locus objects, `(chrom, start, end[, strand])` items, region strings | `Loci.from_records(items)` |
| uids (`chr1:100-200(+)`) | `Loci.from_uids(uids)` |

Anything else raises `TypeError` naming these constructors, and a string is
read as a region, so no function guesses what a path, a frame or a tuple
was meant to be:

```python
L & "peaks.bed"
# -> ValueError: cannot parse region 'peaks.bed'; use 'chr1:1,000-2,000', 'chr1:1.2-1.5 Mb' or a Locus
L.overlap_rows(("chr1", 0, 2000))
# -> TypeError: expected a Loci, a region string ('chr1:1,000-2,000') or a Locus, not tuple: build Locus(chrom, start, end) for one region, or a table with Loci.make / Loci.from_frame / Loci.from_records
L.overlap_rows("chr1:0-2,000")
# -> array([0, 1])
```

---

## The exits: `to_*`

Every table has explicit converters:

| Method | Returns |
|---|---|
| `to_pandas()` | a DataFrame: `chrom`, `start`, `end`, `strand`, then the extra columns |
| `to_polars()` / `to_arrow()` | a polars DataFrame / a pyarrow Table |
| `to_numpy()` | a structured array `(chrom, start, end, strand, ...)` |
| `to_records()` | `(chrom, start, end, strand)` tuples |
| `to_bed(path)`, `save(path)` (parquet), `to_fasta(path, fasta)`, `to_bigwig(path, values)` | a file |

`Genes` adds `to_pandas(table)`, `to_gtf` and `to_bed12`; `Pairs` adds
`to_bedpe`; `Architecture` adds `to_scipy` and `to_frame`; a signal cube
leaves through `interop.cube_to_xarray` / `cube_to_pandas` /
`cube_to_anndata`. Round trips are exact:
`Loci.from_frame(L.to_polars()).equals(L)` is `True`.

---

## Read-only arrays

Every array a table holds is read-only: coordinates, columns, row pointers,
`Architecture.ep` and `vp`, `Expression` layers, a `Library`'s count
matrices. A column is replaced, never edited in place. Because nothing can
change an array under a table, slices, views and copies share memory
safely, and the indexes a table builds on first use never go stale. Arrays
a call returns are new and yours to write.

```python
L["score"][0] = 0
# -> ValueError: assignment destination is read-only
L["score"] = L["score"] * 2                    # replace the column
w = L["mean_atac"].copy(); w[0] = 0            # or edit a copy and assign it back
L["mean_atac"] = w
```

---

## Protocols: other libraries take the tables as they are

Every table (`Loci`, `Genes`, `Pairs`, `Architecture`, `Atlas`,
`Expression`, `Library`) implements, on top of its `to_arrow()`:

| Protocol | Who reads it |
|---|---|
| `__arrow_c_stream__` (Arrow PyCapsule) | polars, pyarrow, DuckDB, pandas ≥ 2.2 |
| `__dataframe__` (dataframe interchange) | seaborn, pandas |
| `__narwhals_dataframe__` | altair, plotly, marimo and other narwhals-based tools |
| `__len__`, `__iter__`, `__getitem__`, `shape`, `columns` (and `__array__` on `Loci`) | Python, numpy |

```python
import polars as pl, duckdb
pl.DataFrame(L).shape
# -> (7, 7)
duckdb.sql("select count(*) from L").fetchall()
# -> [(7,)]
```

For notebooks: a short `repr`, an HTML summary, `head()`, `tail()`,
`describe()`.

---

## One engine per family

The heavy work runs on one library per family: genomeblocks' numpy kernels
for intervals, pybigtools for bigWigs, lightmotif for motif scans, polars
for text files, cooler for contact matrices and graph-tool for graphs. No
call takes an engine argument, and nothing about a result depends on what
else is installed. See [Backends]({{ '/backends/' | relative_url }}) for
which library does what and the rules each follows, and
[Benchmarks]({{ '/benchmarks/' | relative_url }}) for what they cost.

---

## No hidden global state

Nothing in `genomeblocks` has to be configured before the first call, and
nothing a call does changes a later call elsewhere:

- no session-wide `Genome`: each family of tables carries its own;
- no engine switch;
- indexes (the interval layers, the uid → row lookup, a graph's
  adjacency) are built on first use and kept on the object. The arrays they
  are built from are read-only, so they never go stale.

---

## Lazy imports

`import genomeblocks` takes a few milliseconds. Public names are loaded
through `__getattr__` on first use, and heavy dependencies are imported
inside the functions that need them:

```python
import sys, genomeblocks                       # in a fresh interpreter
from genomeblocks import Loci
"pandas" in sys.modules, "matplotlib" in sys.modules, "cooler" in sys.modules
# -> (False, False, False)
```

So a script that only does interval algebra never pays for matplotlib or
cooler.

---

## Chainable pipelines and set algebra

Operations return a table (the same type, or the natural next one), so
stages chain and intermediate state stays out of your namespace:

```python
cre = gb.Loci.make("peaks.bed").slop(100).merge()
A = (gb.Architecture.make(cre, pairs, r=100, verbose=False)
       .annotate(genes, verbose=False)
       .strength(verbose=False))
A
# -> Architecture(name='Skeleton', loci=6, links=4 [3 cis · 1 trans], edge_props=[w, d], vertex_props=[annot, gene, strength])
```

The in-place methods of `Architecture` (`add_mcool`, `normalize`,
`annotate`, `strength`, `prune`) add columns to the same graph and return
it. Python operators map to set operations:

| Operator | `Loci` | `Architecture` |
|---|---|---|
| `a & b` | rows of `a` overlapping `b` (`overlaps`) | vertex and edge intersection |
| `a | b` | set union (`union`, `+`): each interval once | vertex and edge union |
| `a - b` | rows of `a` not overlapping `b` (`difference`) | — |
| `a ^ b` | rows of either not overlapping the other | — |

A CRE set composes directly:
`distal = (atac & h3k27ac) - genes.promoters(1000)`.
