---
title: Tables
parent: Concepts
layout: default
nav_order: 9
permalink: /design/tables/
---

# Tables
{: .no_toc }

genomeblocks stores intervals, genes and loops as numpy tables that share one
`Assembly` and line up by row. Every table
holds each interval once, and every array it holds is read-only. A single row
appears as a `Locus` when you look at it; whole-set work runs on the columns,
on what each table keeps for it.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

```python
import numpy as np
import genomeblocks as gb
assembly = gb.Assembly.from_sizes("genome.chrom.sizes")             # one Assembly for every table
cre      = gb.Loci.make("peaks.bed", keep=True, assembly=assembly)  # sorted, one interval per row
genes    = gb.Genes.make("genes.gtf", assembly=assembly)            # records pointing to interval tables
P        = gb.Pairs.make("loops.bedpe", assembly=assembly)          # loops pointing to one anchor table
cre.assembly is genes.spans.assembly is P.assembly
# -> True
cre.save("cre.parquet"); genes.save("genes/")           # parquet, readable from polars or R
```

## Tables that line up by row
{: .sec-green }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/columnar-rows.svg %}
</div><figcaption>
<strong>The row number is the join key.</strong> Row <em>i</em> of the CREs is row <em>i</em> of every label, nearest-gene and signal column, and a <code>Genome</code> join stores pairs of row numbers, not uids. Joining a result back to its CREs is array indexing, with no dictionary in between. A <code>Genes</code> is six tables linked the same way. The record tables <code>genes</code>, <code>transcripts</code> and <code>links</code> point by row to each other and into the interval tables <code>spans</code>, <code>tss</code> and <code>features</code>.
</figcaption></figure>

### Columns and codes

A `Loci` is four aligned arrays plus the extra columns:

| Column | dtype | Meaning |
|---|---|---|
| `codes` | int32 | chromosome code into the table's `Assembly` |
| `starts` | int64 | 0-based start (BED convention) |
| `ends` | int64 | end, exclusive |
| `strands` | int8 | 0 `.`, 1 `+`, 2 `-` |
| `cols` | `Props` of arrays | `name`, `score`, `gene_name`, ... one value per row |

```python
cre                       # -> Loci(n=7, chroms=2, sorted, cols=[name, score])
cre.codes                 # -> array([0, 0, 0, 0, 0, 1, 1], dtype=int32)
cre.strands               # -> array([1, 2, 1, 0, 2, 1, 1], dtype=int8)
cre.assembly                # -> Assembly(2 chroms: chr1, chr2)
cre["start"][:3]          # -> array([ 900, 1900, 4900])    a column
cre[0]                    # -> Locus[0](chr1:900-1100(+))   a row
cre[0].name, cre[0].score # -> ('p1', 10.0)                 extra columns on the row too
```

`cre[i]` is a `LocusView`: a read-only `Locus` whose `chrom`, `start`, `end`
and `strand` read the columns, so nothing is copied to look at one row.
Derived columns (`chroms`, `centers`, `lengths`, `strand`, `uid`, `names`)
are computed from the arrays on request; `uid` and the `uid → row` map are
built once and kept.

### One interval, one row

A `Loci` holds each interval `(chrom, start, end, strand)` once, so a uid
names one row and uid lookups are exact on every table. Readers check this
with one `np.lexsort` and raise on a repeated interval unless
`on_duplicate="first"`; set operations produce distinct rows by
construction; transforms that would map two rows onto one interval (`slop`,
`resize`, `subtract`, `liftover`) raise and point to `merge()`. Records that
share an interval point to one row of a distinct-interval table by row
number, the shape described in [Tables of tables](#tables-of-tables).

### Read-only arrays, replaced columns

Every array a table holds is a numpy array with `writeable=False`. That is
the four coordinate columns, every extra column, the pointer and record
columns of `Genes`, and the anchor rows and loop columns of `Pairs`. Writing
into one raises numpy's
`ValueError: assignment destination is read-only`. Columns are replaced,
never edited: `L["x"] = arr` adds or replaces a column of that table only;
an input that is already read-only is shared, any other is copied once and
frozen, so the caller's array stays writable. To change coordinates, build a
new table (`slop`, `resize`, or `Loci(...)` from new arrays).

This is what lets tables share arrays freely. `take` with a slice (and so
`head` and `tail`) shares memory with the parent; `take` with a mask or an
index array copies, as numpy does; `copy` shares every array; `slop` and
`resize` reuse `codes`, `strands` and the extra columns and allocate only the
new starts and ends. No table can change another, and no cache (the uids, the
sortedness flag, what a table keeps for interval work) can go stale.

```python
v = cre.head(3)
np.shares_memory(cre.starts, v.starts), np.shares_memory(cre.strands, cre.slop(10).strands)
# -> (True, True)
v.starts[0] = 0
# -> ValueError: assignment destination is read-only
cre["score"] = cre["score"] / 10      # replace the column with a new array
cre["score"][:3]
# -> array([1., 2., 3.])
```

Sorting is by a natural-order rank (`chr1, chr2, ..., chr10, ..., chrX`)
kept on the `Assembly`, so the order never depends on which name was seen
first. `Loci.make` sorts into genome order; the rows of one chromosome are
`L.take(L.codes == L.assembly[chrom])`.

## One Assembly, re-coded on contact
{: .sec-green }

An `Assembly` maps chromosome names to integer codes and holds sizes when it
knows them. Codes are append-only: a new name gets the next free code and
existing codes never change. Tables made from one another (`take`, `slop`,
`merge`, a `Genes`' interval tables, a `Pairs`' anchors) hold the same
`Assembly` object, so their codes are directly
comparable. A table's `assembly` has no setter: its codes point into that
object's names for the table's life.

Tables read separately each get their own `Assembly`. A call between two of
them runs the naming check, then brings the second onto the first: a lookup
table with one entry per chromosome of the other `Assembly`, applied to its
codes in O(n). Names the first `Assembly` has not seen are added to it (the
object is mutated, so every table holding it sees the new names):

```python
other = gb.Loci.from_records([("chr2", 450, 650), ("chrX", 1, 2), ("chr1", 1000, 1050)])
other.assembly.names, other.codes       # -> (['chr2', 'chrX', 'chr1'], array([0, 1, 2], dtype=int32))
cre.overlap_pairs(other)              # -> (array([0, 5]), array([2, 0]))   row 0 of cre ↔ row 2 of other
# -> UserWarning: 1 row of the other table on chromosomes without a size in this table's Assembly (chrX): they match nothing
cre.assembly.names                      # -> ['chr1', 'chr2', 'chrX']          chrX was added
```

The naming check runs first and changes nothing when it fails: two tables in
different naming styles (`chr1` against `1`, `chrM` against `MT`) raise
`ValueError` naming both styles and the fix, `L.rename_chroms(mapping)`.
Under one style, rows on chromosomes outside a known list (the sizes the left
table's `Assembly` holds, a FASTA's names, a `chrom_sizes`) give one
`UserWarning` with their count.

**Two-table calls stay fast on separate Assembly objects.** The re-coded copy of the
other table is kept on that table, together with what it holds for interval
work, so the second and later calls between the same two tables cost what
calls on one `Assembly` cost. Passing one `Assembly` to several readers skips
the first re-coding too:

```python
cre2 = gb.Loci.make("peaks.bed", assembly=assembly)
cre2.assembly is cre.assembly, cre2.equals(cre)          # -> (True, True)
```

There is no session-wide `Assembly` and nothing to set up before the first
call; every table is self-contained and two notebooks' tables never
interfere.

## What a table keeps for interval work
{: .sec-green }

Whole-set operations place every chromosome on one axis
(`assembly.rank[code] · 2⁴⁰ + position`), so overlap, merge and nearest over
the whole genome are a few sorts and `searchsorted` calls in genome order.
Each `Loci` keeps, built on first use: its start order (when it is not sorted
already), its starts and ends on that axis, whether it is nested (some row
lies inside an earlier one), and its layers (rows split so that starts and
ends both ascend within a layer). Pair listing reads one table as runs of its
layers or by the two-case rank kernel, with no dependence on the longest row.
Single-region lookups (`overlap_rows`, `Genes.overlaps`, `Pairs.overlaps`)
read the layers with two bisects per layer. The arrays are read-only, so none
of it goes stale. The kernels are described on
[Design: Loci & Locus]({{ '/design/loci/' | relative_url }}#the-numpy-kernels).

## Tables of tables
{: .sec-green }

Where several records share an interval, the interval is stored once in a
`Loci` and the records point to it by row number, as int64 columns of a
`Props` (a dict of read-only columns with attribute access). Compute on the
distinct intervals once; a per-record value is an index away.

**`Genes`** is six linked tables on one `Assembly`: three record tables
(`genes`, `transcripts`, `links`) pointing by row into three `Loci` of
distinct intervals (`spans`: gene and transcript bodies, `tss`: 1-bp starts,
`features`: exons, CDS and UTRs). A GTF's 1-based starts become 0-based while
parsing, so genes and CREs compare directly.

```python
genes                          # -> Genes(3 genes, 4 transcripts, 7 exons)
genes.transcripts["gene"]      # -> array([0, 0, 1, 2])          the gene row of each transcript
genes.links["transcript"]      # -> array([0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 2, 3, 3])
genes.links["feature"]         # -> array([ 0,  1,  2,  3,  1,  4,  5,  6,  7,  8,  9, 10, 11])
genes.features                 # -> Loci(n=12, chroms=2)         13 feature records, 12 distinct intervals
genes.tss.to_records()[:2]     # -> [('chr1', 1000, 1001, '+'), ('chr1', 10999, 11000, '-')]
```

**`Pairs`** holds its loops as one `Loci` of distinct anchors (`P.anchors`)
and, per loop, the rows of its two anchors (`P.a`, `P.b`, int64) plus loop
columns. An anchor shared by several loops is one row; anything computed on
the anchors reaches the loops by indexing:

```python
P                              # -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score])
P.a, P.b                       # -> (array([0, 2, 1, 5]), array([3, 4, 5, 6]))
m = P.anchors.overlap_any(cre); m[P.a] & m[P.b]      # -> array([ True,  True,  True,  True])
```

**A `Genome` join** meets the rows of two blocks the same way. It holds the
distinct pairs `(row of a, row of b)`, and a join through a `Pairs` block also
holds the loop columns summed per pair, the loop count `n` and the distance
`d` between the two rows. It is built on first use and walked in either
direction as a sparse matrix.

```python
genome = gb.Genome("demo")
genome.add("cre", cre)
genome.add("loops", P)
(genome.cre.where("name == 'p1'") @ genome.loops @ genome.cre).collect()
# ->    cre  loops.score  loops.n  loops.d  cre_2
# -> 0    0          5.0        1   4000.0      2
# -> 1    0          1.0        1      inf      5
```

See [Design: genes]({{ '/design/genes/' | relative_url }}) and
[Design: BEDPE]({{ '/design/bedpe/' | relative_url }}) for each table.

## Save and load as parquet
{: .sec-purple }

`Loci.save` and `Pairs.save` write single parquet files. `Genes.save(path)`
writes a directory with one parquet file per table and `meta.json`.
Everything is plain parquet.

```python
import os
import pyarrow.parquet as pq, polars as pl
sorted(os.listdir("genes/"))
# -> ['features.parquet', 'genes.parquet', 'links.parquet', 'meta.json', 'spans.parquet', 'transcripts.parquet', 'tss.parquet']
pq.read_table("genes/transcripts.parquet").schema.names
# -> ['transcript_id', 'gene', 'span', 'tss']
dict(pl.read_parquet("cre.parquet").schema)
# -> {'chrom': Categorical, 'start': Int64, 'end': Int64, 'strand': Categorical, 'name': String, 'score': Float64}
gb.Genes.load("genes/", assembly=assembly).spans.assembly is assembly
# -> True
```

`load(path, assembly=assembly)` reads a table back onto an `Assembly` of your choice;
with none, it gets its own. A `Loci` file holds no repeated interval, so
`Loci.load` refuses one that does unless `on_duplicate="first"`.

## Costs
{: .sec-navy }

A `Loci` of a million rows is about 21 MB (four columns), plus 16–24 MB for
what it keeps for interval work once used. A loop of a `Pairs` costs 16 bytes
for its two anchor rows, plus its columns. Everything that touches a whole
table is a numpy pass, a sort or a `searchsorted`. The Python-level loops are
the writers of text formats and the bigWig reads, which make one call per
interval and file. The [Benchmarks]({{ '/benchmarks/' | relative_url }}) page
measures each piece against the tools people would otherwise use.
